import streamlit as st
import pandas as pd
import time
from io import StringIO
from multiprocessing import Pool, cpu_count
from barcode_generator import generate_barcodes, gc_content, analyze_barcode_set
from analysis_utils import (
    has_repeat_nucleotides, has_repeated_motifs, check_hairpin, 
    check_heteroduplex, check_homodimer, analyze_primer_index_combination,
    calculate_index_pool_score, calculate_min_edit_distance
)
from database import (
    init_db, find_cached_barcode_set, save_barcode_set,
    get_all_barcode_sets, load_barcode_set_by_id, delete_barcode_set,
    save_primer, get_all_primers, delete_primer, delete_all_primers,
    create_primer_pool, get_all_primer_pools, get_pool_primers,
    add_primer_to_pool, remove_primer_from_pool, delete_primer_pool,
    MANUAL_TARGET_SENTINEL
)


def detect_primer_type(name: str) -> str:
    """Auto-detect primer type from name (F/Forward/R/Reverse)."""
    name_upper = name.upper()
    if '_F' in name_upper or 'FORWARD' in name_upper or name_upper.endswith('F'):
        return 'Forward'
    elif '_R' in name_upper or 'REVERSE' in name_upper or name_upper.endswith('R'):
        return 'Reverse'
    return 'Forward'


def parse_fasta_primers(text: str) -> list:
    """Parse FASTA format primers. Returns list of {name, sequence, type}."""
    primers = []
    lines = text.strip().split('\n')
    current_name = None
    current_seq = []
    
    for line in lines:
        line = line.strip()
        if not line:
            continue
        
        if line.startswith('>'):
            # Save previous primer
            if current_name and current_seq:
                seq = ''.join(current_seq).upper()
                if seq and all(base in 'ATGCRYSWKMBDHVN' for base in seq):
                    primers.append({
                        'name': current_name,
                        'sequence': seq,
                        'type': detect_primer_type(current_name)
                    })
            # Start new primer
            current_name = line[1:].strip()
            current_seq = []
        else:
            current_seq.append(line)
    
    # Save last primer
    if current_name and current_seq:
        seq = ''.join(current_seq).upper()
        if seq and all(base in 'ATGCRYSWKMBDHVN' for base in seq):
            primers.append({
                'name': current_name,
                'sequence': seq,
                'type': detect_primer_type(current_name)
            })
    
    return primers


def parse_twocolumn_primers(text: str) -> list:
    """Parse two-column format (name,sequence or name\\tsequence)."""
    primers = []
    lines = text.strip().split('\n')
    
    for line in lines:
        line = line.strip()
        if not line:
            continue
        
        # Try comma first, then tab
        if ',' in line:
            parts = line.split(',', 1)
        elif '\t' in line:
            parts = line.split('\t', 1)
        else:
            continue
        
        if len(parts) == 2:
            name = parts[0].strip()
            seq = parts[1].strip().upper()
            
            if name and seq and all(base in 'ATGCRYSWKMBDHVN' for base in seq):
                primers.append({
                    'name': name,
                    'sequence': seq,
                    'type': detect_primer_type(name)
                })
    
    return primers


def analyze_index_worker(args):
    """Worker function for parallel analysis of one index with all primers."""
    idx_num, barcode, forward_primers, reverse_primers, analysis_params = args
    
    # Analyze all primers with this index
    fwd_results = []
    for fwd_primer in forward_primers:
        result = analyze_primer_index_combination(
            fwd_primer['Sequence'],
            barcode,
            analysis_params
        )
        result['primer_name'] = fwd_primer['Name']
        fwd_results.append(result)
    
    rev_results = []
    for rev_primer in reverse_primers:
        result = analyze_primer_index_combination(
            rev_primer['Sequence'],
            barcode,
            analysis_params
        )
        result['primer_name'] = rev_primer['Name']
        rev_results.append(result)
    
    # Analyze heteroduplex for all combinations
    heteroduplex_results = []
    for fwd_primer in forward_primers:
        for rev_primer in reverse_primers:
            heteroduplex = check_heteroduplex(
                barcode + fwd_primer['Sequence'],
                barcode + rev_primer['Sequence'],
                match_cutoff=analysis_params['match_cutoff'],
                mv_conc=analysis_params['mv_conc'],
                dv_conc=analysis_params['dv_conc'],
                dntp_conc=analysis_params['dntp_conc'],
                dna_conc=analysis_params['dna_conc'],
                temp_c=analysis_params['temp_c']
            )
            heteroduplex['fwd_name'] = fwd_primer['Name']
            heteroduplex['rev_name'] = rev_primer['Name']
            heteroduplex_results.append(heteroduplex)
    
    # Calculate aggregate score for this index-pool combination
    score_data = calculate_index_pool_score(
        fwd_results, rev_results, heteroduplex_results,
        cross_dimer_results=None,
        cross_dimer_ends_threshold=analysis_params.get('cross_dimer_ends_threshold', -9.0),
        cross_dimer_internal_threshold=analysis_params.get('cross_dimer_internal_threshold', -12.0),
        internal_min_bp_match=analysis_params.get('internal_min_bp_match', 6),
        hairpin_terminal_threshold=analysis_params.get('hairpin_terminal_threshold', -2.0),
        hairpin_terminal_min_stem=analysis_params.get('hairpin_terminal_min_stem', 4),
        hairpin_internal_threshold=analysis_params.get('hairpin_internal_threshold', -3.5),
        hairpin_internal_min_stem=analysis_params.get('hairpin_internal_min_stem', 5),
        three_prime_threshold=analysis_params.get('three_prime_threshold', -4.0),
        gc_min=analysis_params.get('gc_min', 30),
        gc_max=analysis_params.get('gc_max', 70)
    )
    
    return {
        'index': barcode,
        'index_number': idx_num + 1,
        'score_data': score_data,
        'fwd_results': fwd_results,
        'rev_results': rev_results,
        'heteroduplex_results': heteroduplex_results
    }


st.set_page_config(
    page_title="DNA Barcode Generator",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded"
)

# Initialize database
try:
    init_db()
except Exception as e:
    st.warning(f"⚠️ Database connection issue. Saved barcode sets may not be available. Error: {str(e)}")

if 'barcodes' not in st.session_state:
    st.session_state.barcodes = []
if 'barcode_stats' not in st.session_state:
    st.session_state.barcode_stats = {}
if 'primers' not in st.session_state:
    # Load primers from database on startup
    try:
        st.session_state.primers = get_all_primers()
    except Exception as e:
        print(f"Failed to load primers from database: {e}")
        st.session_state.primers = []
if 'primer_pools' not in st.session_state:
    # Load primer pools from database on startup
    try:
        st.session_state.primer_pools = get_all_primer_pools()
    except Exception as e:
        print(f"Failed to load primer pools from database: {e}")
        st.session_state.primer_pools = []
if 'loaded_set_id' not in st.session_state:
    st.session_state.loaded_set_id = None


st.title("🧬 DNA Barcode Generator & Analysis")
st.markdown("**Exhaustive barcode generation with comprehensive quality control for DNA sequencing**")

tab1, tab2, tab3, tab4 = st.tabs(["📊 Index Generator", "🧪 Primer Manager", "💧 Pool Manager", "🔬 Analysis"])


with tab1:
    st.header("Index Barcode Generator")
    st.markdown("Generate optimized DNA barcodes using exhaustive parallel search with Levenshtein distance filtering.")
    
    col1, col2 = st.columns([1, 2])
    
    with col1:
        st.subheader("Parameters")
        
        length = st.number_input(
            "Barcode Length (bp)",
            min_value=6,
            max_value=20,
            value=13,
            help="Length of barcodes to generate"
        )
        
        generate_all = st.checkbox(
            "Generate all possible valid barcodes",
            value=True,
            help="Generate all barcodes that meet the criteria, or specify a target number"
        )
        
        if generate_all:
            number = 999999
            st.info("Will generate all valid barcodes meeting your criteria")
        else:
            number = st.number_input(
                "Number of Barcodes",
                min_value=1,
                max_value=10000,
                value=96,
                help="Target number of barcodes to generate"
            )
        
        min_distance = st.number_input(
            "Minimum Levenshtein Distance",
            min_value=1,
            max_value=10,
            value=7,
            help="Minimum edit distance between any two barcodes"
        )
        
        st.markdown("**GC Content Range**")
        col_gc1, col_gc2 = st.columns(2)
        with col_gc1:
            min_gc = st.number_input(
                "Min GC",
                min_value=0.0,
                max_value=1.0,
                value=0.4,
                step=0.05,
                format="%.2f"
            )
        with col_gc2:
            max_gc = st.number_input(
                "Max GC",
                min_value=0.0,
                max_value=1.0,
                value=0.6,
                step=0.05,
                format="%.2f"
            )
        
        max_homopolymer = st.number_input(
            "Max Homopolymer Length",
            min_value=1,
            max_value=6,
            value=2,
            help="Maximum allowed consecutive identical bases (1 = no repeats allowed)"
        )
        
        processes = st.number_input(
            "CPU Processes",
            min_value=1,
            max_value=16,
            value=4,
            help="Number of parallel processes for generation"
        )
        
        st.info("💡 **Tip:** Generation can take time with strict parameters. Use the Stop button (⏹️) in the top-right to cancel if needed.")
        
        if st.button("🚀 Generate Barcodes", type="primary", use_container_width=True):
            # Check for cached barcode set first
            target_count = None if generate_all else number
            cached_set = None
            try:
                cached_set = find_cached_barcode_set(
                    length=length,
                    min_distance=min_distance,
                    min_gc=min_gc,
                    max_gc=max_gc,
                    max_homopolymer=max_homopolymer,
                    target_count=target_count,
                    generate_all=generate_all
                )
            except Exception as e:
                # Database not available, skip caching
                print(f"Database cache check failed: {e}")
            
            if cached_set:
                # Load from cache
                st.session_state.barcodes = cached_set['barcodes']
                st.session_state.barcode_stats = {
                    'min_distance': cached_set['min_pairwise_distance']
                }
                st.session_state.loaded_set_id = cached_set['id']
                st.success(f"✅ Loaded {cached_set['barcode_count']} barcodes from saved set (created {cached_set['created_at'].strftime('%Y-%m-%d %H:%M')})")
            else:
                # Generate new barcodes
                stop_container = st.container()
                with stop_container:
                    st.warning("⏸️ **Generation in progress.** Click the **Stop** button (⏹️) in the top-right corner to cancel.", icon="ℹ️")
                
                progress_bar = st.progress(0)
                status_text = st.empty()
                
                def update_progress(progress, count):
                    progress_bar.progress(min(progress, 1.0))
                    status_text.text(f"Progress: {progress*100:.1f}% | Barcodes found: {count}")
                
                status_text.text("Generating barcodes...")
                start_time = time.time()
                
                barcodes, stats = generate_barcodes(
                    length=length,
                    number=number,
                    min_distance=min_distance,
                    min_gc=min_gc,
                    max_gc=max_gc,
                    max_homopolymer=max_homopolymer,
                    chunk_size=10000,
                    processes=processes,
                    progress_callback=update_progress
                )
                
                elapsed_time = time.time() - start_time
                
                st.session_state.barcodes = barcodes
                st.session_state.barcode_stats = stats
                
                # Save to database
                if len(barcodes) > 0:
                    try:
                        avg_gc = sum([gc_content(b) for b in barcodes]) / len(barcodes)
                        set_id = save_barcode_set(
                            length=length,
                            min_distance=min_distance,
                            min_gc=min_gc,
                            max_gc=max_gc,
                            max_homopolymer=max_homopolymer,
                            target_count=target_count,
                            generate_all=generate_all,
                            barcodes=barcodes,
                            min_pairwise_distance=stats.get('min_distance', 0),
                            avg_gc_content=avg_gc
                        )
                        st.session_state.loaded_set_id = set_id
                    except Exception as e:
                        # Database save failed, continue anyway
                        print(f"Database save failed: {e}")
                        st.session_state.loaded_set_id = None
                
                progress_bar.progress(1.0)
                status_text.empty()
                
                if generate_all or len(barcodes) >= number:
                    st.success(f"✅ Successfully generated {len(barcodes)} barcodes in {elapsed_time:.2f} seconds!")
                else:
                    st.warning(f"⚠️ Only {len(barcodes)} of {number} requested barcodes found in {elapsed_time:.2f} seconds. Try relaxing parameters.")
        
        st.markdown("---")
        st.subheader("📝 Manual Barcode Input")
        with st.expander("Import Your Own Barcode Set"):
            st.markdown("Enter barcodes (one per line) to import and save your own index set. Statistics will be calculated automatically.")
            
            manual_input = st.text_area(
                "Barcode Sequences",
                height=150,
                placeholder="ACGTACGTACGT\nTGCATGCATGCA\nGATCGATCGATC\n...",
                help="Enter one barcode sequence per line. All must be the same length and contain only A, C, G, T."
            )
            
            if st.button("📊 Analyze & Save Barcode Set", use_container_width=True):
                # Parse input
                lines = [line.strip().upper() for line in manual_input.strip().split('\n') if line.strip()]
                
                # Validate input
                errors = []
                if not lines:
                    errors.append("No barcodes entered")
                else:
                    # Check all same length
                    lengths = set(len(line) for line in lines)
                    if len(lengths) > 1:
                        errors.append(f"Barcodes must all be the same length. Found lengths: {sorted(lengths)}")
                    
                    # Check valid bases
                    valid_bases = set('ACGT')
                    for i, line in enumerate(lines):
                        invalid_chars = set(line) - valid_bases
                        if invalid_chars:
                            errors.append(f"Line {i+1}: Invalid characters {invalid_chars}. Use only A, C, G, T.")
                            break
                
                if errors:
                    for error in errors:
                        st.error(f"❌ {error}")
                else:
                    # Analyze the barcode set
                    status_text = st.empty()
                    status_text.text("Analyzing barcode set...")
                    
                    analysis = analyze_barcode_set(lines)
                    
                    # Update session state
                    st.session_state.barcodes = lines
                    st.session_state.barcode_stats = {'min_distance': analysis['min_pairwise_distance']}
                    
                    # Save to database
                    try:
                        set_id = save_barcode_set(
                            length=analysis['length'],
                            min_distance=analysis['min_pairwise_distance'],
                            min_gc=analysis['min_gc'],
                            max_gc=analysis['max_gc'],
                            max_homopolymer=analysis['max_homopolymer'],
                            target_count=MANUAL_TARGET_SENTINEL,  # Sentinel value for manual imports
                            generate_all=False,
                            barcodes=lines,
                            min_pairwise_distance=analysis['min_pairwise_distance'],
                            avg_gc_content=analysis['avg_gc']
                        )
                        st.session_state.loaded_set_id = set_id
                        status_text.empty()
                        st.success(f"✅ Successfully analyzed and saved {analysis['barcode_count']} barcodes!")
                        
                        # Show statistics
                        st.markdown("**Calculated Statistics:**")
                        stat_cols = st.columns(4)
                        with stat_cols[0]:
                            st.metric("Length", f"{analysis['length']} bp")
                        with stat_cols[1]:
                            st.metric("Min Distance", analysis['min_pairwise_distance'])
                        with stat_cols[2]:
                            st.metric("Max Homopolymer", analysis['max_homopolymer'])
                        with stat_cols[3]:
                            st.metric("Avg GC", f"{analysis['avg_gc']:.3f}")
                    except Exception as e:
                        status_text.empty()
                        st.warning(f"⚠️ Barcodes loaded but database save failed: {str(e)}")
                        st.session_state.loaded_set_id = None
    
    with col2:
        st.subheader("Generated Barcodes")
        
        if st.session_state.barcodes:
            barcode_data = []
            for i, barcode in enumerate(st.session_state.barcodes):
                gc = gc_content(barcode)
                barcode_data.append({
                    'Index': i + 1,
                    'Barcode': barcode,
                    'Length': len(barcode),
                    'GC Content': f"{gc:.3f}"
                })
            
            df = pd.DataFrame(barcode_data)
            
            st.dataframe(df, use_container_width=True, height=400)
            
            st.markdown("**Statistics**")
            stats_col1, stats_col2, stats_col3 = st.columns(3)
            with stats_col1:
                st.metric("Barcodes Generated", len(st.session_state.barcodes))
            with stats_col2:
                st.metric("Min Distance", st.session_state.barcode_stats.get('min_distance', 'N/A'))
            with stats_col3:
                avg_gc = sum([gc_content(b) for b in st.session_state.barcodes]) / len(st.session_state.barcodes)
                st.metric("Avg GC Content", f"{avg_gc:.3f}")
            
            csv_buffer = StringIO()
            df.to_csv(csv_buffer, index=False)
            st.download_button(
                label="📥 Download Barcodes (CSV)",
                data=csv_buffer.getvalue(),
                file_name="barcodes.csv",
                mime="text/csv",
                use_container_width=True
            )
        else:
            st.info("👆 Configure parameters and click 'Generate Barcodes' to start")
        
        # Show saved barcode sets
        st.markdown("---")
        st.subheader("📚 Saved Barcode Sets")
        
        saved_sets = []
        try:
            saved_sets = get_all_barcode_sets()
        except Exception as e:
            st.info("Database not available. Barcode caching is disabled.")
            print(f"Failed to load saved sets: {e}")
        
        if saved_sets:
            df_saved = pd.DataFrame(saved_sets)
            st.dataframe(df_saved, use_container_width=True, height=200)
            
            st.markdown("**Manage Saved Sets**")
            manage_col1, manage_col2 = st.columns(2)
            
            with manage_col1:
                set_ids = [s['id'] for s in saved_sets]
                selected_id = st.selectbox(
                    "Select set to load",
                    options=set_ids,
                    format_func=lambda x: f"Set #{x} - {next((s['barcode_count'] for s in saved_sets if s['id'] == x), 'N/A')} barcodes"
                )
                
                if st.button("📂 Load Selected Set", use_container_width=True):
                    loaded_data = load_barcode_set_by_id(selected_id)
                    if loaded_data:
                        st.session_state.barcodes = loaded_data['barcodes']
                        st.session_state.barcode_stats = {
                            'min_distance': loaded_data['min_pairwise_distance']
                        }
                        st.session_state.loaded_set_id = loaded_data['id']
                        st.success(f"✅ Loaded set #{selected_id} with {loaded_data['barcode_count']} barcodes")
                        st.rerun()
            
            with manage_col2:
                st.markdown("&nbsp;")  # Spacing
                if st.session_state.get('confirm_delete_set') == selected_id:
                    st.warning(f"Delete set #{selected_id}?")
                    confirm_col1, confirm_col2 = st.columns(2)
                    with confirm_col1:
                        if st.button("✅ Yes, delete", use_container_width=True, key="confirm_del_set_yes"):
                            if delete_barcode_set(selected_id):
                                st.session_state.confirm_delete_set = None
                                if st.session_state.loaded_set_id == selected_id:
                                    st.session_state.loaded_set_id = None
                                st.success(f"✅ Deleted set #{selected_id}")
                                st.rerun()
                    with confirm_col2:
                        if st.button("❌ Cancel", use_container_width=True, key="confirm_del_set_no"):
                            st.session_state.confirm_delete_set = None
                            st.rerun()
                else:
                    if st.button("🗑️ Delete Selected Set", use_container_width=True):
                        st.session_state.confirm_delete_set = selected_id
                        st.rerun()
        else:
            st.info("No saved barcode sets yet. Generated sets will be automatically saved here.")


with tab2:
    st.header("Primer Manager")
    st.markdown("Store and manage forward and reverse primers for your experiments.")
    
    col1, col2 = st.columns([1, 2])
    
    with col1:
        st.subheader("Add New Primer")
        
        with st.form("add_primer_form", clear_on_submit=True):
            primer_name = st.text_input("Primer Name", placeholder="e.g., FWD_Gene1")
            primer_type = st.selectbox("Type", ["Forward", "Reverse"])
            primer_region = st.text_input("Region", value="ITS", placeholder="e.g., ITS, 16S, COI")
            primer_seq = st.text_area(
                "Sequence (5' to 3')",
                placeholder="ATGCGATCGATCG",
                help="Enter DNA sequence using IUPAC codes (A, T, G, C, R, Y, S, W, K, M, B, D, H, V, N)"
            ).strip().upper()
            
            submitted = st.form_submit_button("➕ Add Primer", use_container_width=True)
            
            if submitted:
                if not primer_name:
                    st.error("❌ Please enter a primer name")
                elif not primer_region:
                    st.error("❌ Please enter a primer region")
                elif not primer_seq:
                    st.error("❌ Please enter a primer sequence")
                elif not all(base in 'ATGCRYSWKMBDHVN' for base in primer_seq):
                    st.error("❌ Sequence must only contain valid IUPAC nucleotide codes (A, T, G, C, R, Y, S, W, K, M, B, D, H, V, N)")
                else:
                    # Save primer to database
                    try:
                        gc_val = gc_content(primer_seq)
                        primer_id = save_primer(
                            name=primer_name,
                            primer_type=primer_type,
                            sequence=primer_seq,
                            length=len(primer_seq),
                            gc_content=gc_val,
                            region=primer_region
                        )
                        # Add to session state
                        new_primer = {
                            'id': primer_id,
                            'Name': primer_name,
                            'Type': primer_type,
                            'Region': primer_region,
                            'Sequence': primer_seq,
                            'Length': len(primer_seq),
                            'GC Content': f"{gc_val:.3f}"
                        }
                        st.session_state.primers.append(new_primer)
                        st.success(f"✅ Added primer: {primer_name}")
                    except Exception as e:
                        st.error(f"❌ Failed to save primer to database: {str(e)}")
        
        st.markdown("---")
        st.subheader("📋 Bulk Primer Entry")
        
        with st.expander("Add Multiple Primers at Once", expanded=False):
            bulk_format = st.radio(
                "Input Format",
                ["FASTA", "Two-Column (TSV/CSV)"],
                help="FASTA: >name\\nsequence | Two-Column: name,sequence or name\\tsequence",
                key="bulk_format_radio"
            )
            
            bulk_region = st.text_input("Region (for all primers)", value="ITS", key="bulk_region")
            
            if bulk_format == "FASTA":
                st.markdown("**Format:** `>PrimerName`  \n`SEQUENCE`")
                bulk_text = st.text_area(
                    "Paste FASTA entries",
                    placeholder=">ITS5_F\nATGCGATCGATC\n>LR1_R\nTCGATCGATCGA",
                    height=200,
                    key="bulk_fasta"
                )
            else:
                st.markdown("**Format:** `Name,Sequence` or `Name⇥Sequence` (one per line)")
                bulk_text = st.text_area(
                    "Paste two-column entries",
                    placeholder="ITS5_F,ATGCGATCGATC\nLR1_R,TCGATCGATCGA",
                    height=200,
                    key="bulk_twocol"
                )
            
            if st.button("➕ Add Bulk Primers", use_container_width=True):
                if not bulk_text.strip():
                    st.error("❌ Please paste primer data")
                elif not bulk_region.strip():
                    st.error("❌ Please enter a region")
                else:
                    try:
                        # Parse primers
                        if bulk_format == "FASTA":
                            parsed_primers = parse_fasta_primers(bulk_text)
                        else:
                            parsed_primers = parse_twocolumn_primers(bulk_text)
                        
                        if not parsed_primers:
                            st.error("❌ No valid primers found. Check your format.")
                        else:
                            # Batch insert
                            added_count = 0
                            errors = []
                            
                            for p in parsed_primers:
                                try:
                                    gc_val = gc_content(p['sequence'])
                                    primer_id = save_primer(
                                        name=p['name'],
                                        primer_type=p['type'],
                                        sequence=p['sequence'],
                                        length=len(p['sequence']),
                                        gc_content=gc_val,
                                        region=bulk_region
                                    )
                                    st.session_state.primers.append({
                                        'id': primer_id,
                                        'Name': p['name'],
                                        'Type': p['type'],
                                        'Region': bulk_region,
                                        'Sequence': p['sequence'],
                                        'Length': len(p['sequence']),
                                        'GC Content': f"{gc_val:.3f}"
                                    })
                                    added_count += 1
                                except Exception as e:
                                    errors.append(f"{p['name']}: {str(e)}")
                            
                            if added_count > 0:
                                st.success(f"✅ Added {added_count} primer(s)")
                            if errors:
                                st.warning(f"⚠️ {len(errors)} error(s):\n" + "\n".join(errors[:5]))
                            st.rerun()
                    except Exception as e:
                        st.error(f"❌ Parsing error: {str(e)}")
    
    with col2:
        st.subheader("Primer Library")
        
        if st.session_state.primers:
            df_primers = pd.DataFrame(st.session_state.primers)
            # Remove ID column from display
            display_columns = ['Name', 'Type', 'Region', 'Sequence', 'Length', 'GC Content']
            df_primers_display = df_primers[display_columns]
            
            st.dataframe(df_primers_display, use_container_width=True, height=400)
            
            st.markdown("**Actions**")
            action_col1, action_col2 = st.columns(2)
            
            with action_col1:
                csv_buffer = StringIO()
                df_primers_display.to_csv(csv_buffer, index=False)
                st.download_button(
                    label="📥 Export Primers (CSV)",
                    data=csv_buffer.getvalue(),
                    file_name="primers.csv",
                    mime="text/csv",
                    use_container_width=True
                )
            
            with action_col2:
                st.metric("Total Primers", len(st.session_state.primers))
            
            st.markdown("---")
            st.markdown("**Delete Primer**")
            
            delete_col1, delete_col2 = st.columns([3, 1])
            
            with delete_col1:
                primer_names = [p['Name'] for p in st.session_state.primers]
                delete_primer_name = st.selectbox("Select primer to delete", primer_names, label_visibility="collapsed")
            
            with delete_col2:
                if st.session_state.get('confirm_delete_primer') == delete_primer_name:
                    st.warning("Delete?")
                    cp1, cp2 = st.columns(2)
                    with cp1:
                        if st.button("✅ Yes", use_container_width=True, key="confirm_del_primer_yes"):
                            try:
                                primer_to_delete = next((p for p in st.session_state.primers if p['Name'] == delete_primer_name), None)
                                if primer_to_delete and 'id' in primer_to_delete:
                                    delete_primer(primer_to_delete['id'])
                                    st.session_state.primers = [p for p in st.session_state.primers if p['Name'] != delete_primer_name]
                                    st.session_state.confirm_delete_primer = None
                                    st.toast(f"✅ Deleted primer: {delete_primer_name}", icon="✅")
                                    st.rerun()
                            except Exception as e:
                                st.error(f"❌ Failed to delete primer: {str(e)}")
                    with cp2:
                        if st.button("❌ No", use_container_width=True, key="confirm_del_primer_no"):
                            st.session_state.confirm_delete_primer = None
                            st.rerun()
                else:
                    if st.button("🗑️ Delete", use_container_width=True, key="delete_primer_btn"):
                        st.session_state.confirm_delete_primer = delete_primer_name
                        st.rerun()
        else:
            st.info("👆 Add primers using the form on the left")


with tab3:
    st.header("Primer Pool Manager")
    st.markdown("Create and manage pools of primers for analysis. Pools group primers that will be paired with indexes.")
    
    if not st.session_state.primers:
        st.warning("⚠️ Please add primers in the 'Primer Manager' tab first.")
    else:
        col1, col2 = st.columns([1, 2])
        
        with col1:
            st.subheader("Create New Pool")
            
            with st.form("create_pool_form", clear_on_submit=True):
                pool_name = st.text_input("Pool Name", placeholder="e.g., Human_Primers_Set1")
                pool_description = st.text_area(
                    "Description (optional)",
                    placeholder="Brief description of this primer pool"
                )
                
                submitted = st.form_submit_button("➕ Create Pool", use_container_width=True)
                
                if submitted:
                    if not pool_name:
                        st.error("❌ Please enter a pool name")
                    else:
                        try:
                            pool_id = create_primer_pool(pool_name, pool_description)
                            # Reload pools
                            st.session_state.primer_pools = get_all_primer_pools()
                            st.success(f"✅ Created pool: {pool_name}")
                            st.rerun()
                        except Exception as e:
                            st.error(f"❌ Failed to create pool: {str(e)}")
        
        with col2:
            st.subheader("Primer Pools")
            
            if st.session_state.primer_pools:
                # Display pools as a table
                df_pools = pd.DataFrame(st.session_state.primer_pools)
                st.dataframe(df_pools[['name', 'primer_count', 'description', 'created_at']], 
                           use_container_width=True, height=250)
                
                st.markdown("---")
                st.markdown("**Manage Pool Primers**")
                
                # Pool selection
                pool_names = [p['name'] for p in st.session_state.primer_pools]
                selected_pool_name = st.selectbox("Select pool to manage", pool_names)
                selected_pool = next((p for p in st.session_state.primer_pools if p['name'] == selected_pool_name), None)
                
                if selected_pool:
                    pool_id = selected_pool['id']
                    
                    # Get primers in this pool
                    try:
                        pool_primers = get_pool_primers(pool_id)
                    except Exception as e:
                        st.error(f"❌ Failed to load pool primers: {str(e)}")
                        pool_primers = []
                    
                    manage_col1, manage_col2 = st.columns(2)
                    
                    with manage_col1:
                        st.markdown(f"**Add Primers to {selected_pool_name}**")
                        
                        # Get primers not yet in the pool
                        pool_primer_ids = {p['id'] for p in pool_primers}
                        available_primers = [p for p in st.session_state.primers if p['id'] not in pool_primer_ids]
                        
                        if available_primers:
                            # Add method selection
                            add_method = st.radio(
                                "Add primers by:",
                                ["Individual", "Region"],
                                horizontal=True,
                                key=f"add_method_{pool_id}"
                            )
                            
                            if add_method == "Individual":
                                available_names = [f"{p['Name']} ({p['Type']})" for p in available_primers]
                                selected_primer_display = st.selectbox("Select primer to add", available_names)
                                selected_primer_idx = available_names.index(selected_primer_display)
                                selected_primer = available_primers[selected_primer_idx]
                                
                                if st.button("➕ Add to Pool", use_container_width=True, key=f"add_individual_{pool_id}"):
                                    try:
                                        add_primer_to_pool(pool_id, selected_primer['id'])
                                        st.toast(f"✅ Added {selected_primer['Name']} to pool", icon="✅")
                                        st.rerun()
                                    except Exception as e:
                                        st.error(f"❌ Failed to add primer: {str(e)}")
                            
                            else:  # Add by Region
                                # Get unique regions from available primers
                                available_regions = sorted(list(set(p['Region'] for p in available_primers)))
                                
                                if available_regions:
                                    selected_regions = st.multiselect(
                                        "Select region(s) to add",
                                        available_regions,
                                        key=f"region_select_{pool_id}"
                                    )
                                    
                                    if selected_regions:
                                        # Show preview of primers that will be added
                                        primers_to_add = [p for p in available_primers if p['Region'] in selected_regions]
                                        st.info(f"📊 {len(primers_to_add)} primer(s) will be added from {len(selected_regions)} region(s)")
                                        
                                        if st.button("➕ Add All Selected Regions", use_container_width=True, key=f"add_region_{pool_id}"):
                                            try:
                                                added_count = 0
                                                for primer in primers_to_add:
                                                    add_primer_to_pool(pool_id, primer['id'])
                                                    added_count += 1
                                                st.toast(f"✅ Added {added_count} primers to pool", icon="✅")
                                                st.rerun()
                                            except Exception as e:
                                                st.error(f"❌ Failed to add primers: {str(e)}")
                                    else:
                                        st.info("Select one or more regions to add")
                                else:
                                    st.info("No regions available (all primers already in pool)")
                        else:
                            st.info("All primers are already in this pool")
                    
                    with manage_col2:
                        st.markdown(f"**Primers in {selected_pool_name}** ({len(pool_primers)})")
                        
                        if pool_primers:
                            df_pool_primers = pd.DataFrame(pool_primers)
                            st.dataframe(df_pool_primers[['Name', 'Type', 'Sequence']], 
                                       use_container_width=True, height=200)
                            
                            # Remove primer from pool
                            pool_primer_names = [f"{p['Name']} ({p['Type']})" for p in pool_primers]
                            remove_primer_display = st.selectbox("Select primer to remove", pool_primer_names)
                            remove_primer_idx = pool_primer_names.index(remove_primer_display)
                            remove_primer = pool_primers[remove_primer_idx]
                            
                            if st.button("🗑️ Remove from Pool", use_container_width=True):
                                try:
                                    remove_primer_from_pool(pool_id, remove_primer['id'])
                                    st.success(f"✅ Removed {remove_primer['Name']} from pool")
                                    st.rerun()
                                except Exception as e:
                                    st.error(f"❌ Failed to remove primer: {str(e)}")
                        else:
                            st.info("No primers in this pool yet")
                    
                    st.markdown("---")
                    
                    # Delete pool
                    delete_col1, delete_col2 = st.columns([3, 1])
                    with delete_col1:
                        st.markdown(f"**Delete Pool: {selected_pool_name}**")
                    with delete_col2:
                        if st.session_state.get('confirm_delete_pool') == pool_id:
                            st.warning("Delete?")
                            pp1, pp2 = st.columns(2)
                            with pp1:
                                if st.button("✅ Yes", use_container_width=True, key="confirm_del_pool_yes"):
                                    try:
                                        delete_primer_pool(pool_id)
                                        st.session_state.primer_pools = get_all_primer_pools()
                                        st.session_state.confirm_delete_pool = None
                                        st.success(f"✅ Deleted pool: {selected_pool_name}")
                                        st.rerun()
                                    except Exception as e:
                                        st.error(f"❌ Failed to delete pool: {str(e)}")
                            with pp2:
                                if st.button("❌ No", use_container_width=True, key="confirm_del_pool_no"):
                                    st.session_state.confirm_delete_pool = None
                                    st.rerun()
                        else:
                            if st.button("🗑️ Delete Pool", use_container_width=True):
                                st.session_state.confirm_delete_pool = pool_id
                                st.rerun()
                    
            
            # Pool QC Analysis Section - Separate from pool management
            st.markdown("---")
            st.markdown("---")
            st.subheader("🔬 Pool Quality Control (Pre-Multiplexing)")
            st.markdown("Analyze primers WITHOUT indexes for first-pass quality check before multiplex analysis.")
            
            # Pool selection for QC
            qc_pool_names = [p['name'] for p in st.session_state.primer_pools]
            qc_selected_pool_name = st.selectbox("Select pool to analyze", qc_pool_names, key="qc_pool_selector")
            qc_selected_pool = next((p for p in st.session_state.primer_pools if p['name'] == qc_selected_pool_name), None)
            
            if qc_selected_pool:
                qc_pool_id = qc_selected_pool['id']
                
                # Get primers in this pool
                try:
                    qc_pool_primers = get_pool_primers(qc_pool_id)
                except Exception as e:
                    st.error(f"❌ Failed to load pool primers: {str(e)}")
                    qc_pool_primers = []
                
                if qc_pool_primers:
                    analyze_pool_btn = st.button("🔬 Analyze Pool QC", type="primary", use_container_width=True)
                    
                    if analyze_pool_btn:
                        with st.spinner("Analyzing primer pool quality..."):
                            from analysis_utils import analyze_pool_qc
                            
                            # Prepare primer data
                            primer_data = [{'sequence': p['Sequence'], 'name': p['Name'], 'type': p['Type']} for p in qc_pool_primers]
                            
                            # Run QC analysis (target_tm=None means use pool mean)
                            qc_results = analyze_pool_qc(primer_data, target_tm=None)
                            
                            # Store in session state
                            st.session_state.pool_qc_results = {
                                'pool_name': qc_selected_pool_name,
                                'results': qc_results
                            }
                            
                            st.success("✅ Pool QC analysis complete!")
                            st.rerun()
                    
                    # Display QC results if available
                    if 'pool_qc_results' in st.session_state and st.session_state.pool_qc_results:
                        if st.session_state.pool_qc_results['pool_name'] == qc_selected_pool_name:
                            qc_res = st.session_state.pool_qc_results['results']
                            
                            st.markdown("---")
                            st.markdown("### 📊 Pool QC Results")
                            
                            # Overall score and pool mean Tm
                            score_color = "green" if qc_res['overall_score'] >= 70 else ("orange" if qc_res['overall_score'] >= 50 else "red")
                            st.markdown(f"## Overall Score: <span style='color:{score_color}; font-weight:bold;'>{qc_res['overall_score']:.1f}/100</span>", unsafe_allow_html=True)
                            st.info(f"📊 Pool Mean Tm: **{qc_res['target_tm']:.1f}°C** (primers are scored relative to this pool average)")
                            
                            # Component scores
                            st.markdown("#### Component Scores")
                            score_cols = st.columns(3)
                            with score_cols[0]:
                                st.metric("Tm Consistency (22%)", f"{qc_res['tm_score']:.1f}")
                                st.metric("Cross-Pool Dimers (20%)", f"{qc_res['dimer_score']:.1f}")
                            with score_cols[1]:
                                st.metric("3' Stability (20%)", f"{qc_res['three_prime_score']:.1f}")
                                st.metric("Structures (12%)", f"{qc_res['structure_score']:.1f}")
                            with score_cols[2]:
                                st.metric("GC Balance (10%)", f"{qc_res['gc_score']:.1f}")
                                st.metric("Pattern Penalties (8%)", f"{qc_res['pattern_score']:.1f}")
                            
                            st.metric("Primers Analyzed", qc_res['num_primers'])
                            
                            # Trouble spots
                            st.markdown("---")
                            trouble_col1, trouble_col2 = st.columns([3, 1])
                            with trouble_col1:
                                st.markdown("#### ⚠️ Trouble Spots")
                            with trouble_col2:
                                hide_patterns = st.checkbox("Hide pattern issues", value=True, help="Hide palindromes, repeats, and motifs (useful for standard primers that can't be changed)")
                            
                            all_flags = []
                            if qc_res['tm_flags']:
                                all_flags.extend([("Tm Consistency", f) for f in qc_res['tm_flags']])
                            if qc_res['three_prime_flags']:
                                all_flags.extend([("3' Stability", f) for f in qc_res['three_prime_flags']])
                            if qc_res['dimer_flags']:
                                all_flags.extend([("Cross-Dimers", f) for f in qc_res['dimer_flags']])
                            if qc_res['structure_flags']:
                                all_flags.extend([("Secondary Structures", f) for f in qc_res['structure_flags']])
                            if qc_res['gc_flags']:
                                all_flags.extend([("GC Balance", f) for f in qc_res['gc_flags']])
                            if not hide_patterns and qc_res['pattern_flags']:
                                all_flags.extend([("Pattern Issues", f) for f in qc_res['pattern_flags']])
                            
                            if all_flags:
                                for category, flag in all_flags:
                                    st.warning(f"**{category}**: {flag}")
                            else:
                                st.success("✅ No trouble spots detected! Pool looks good.")
                            
                            # Per-primer breakdown
                            st.markdown("---")
                            with st.expander("📋 Per-Primer Details"):
                                primer_details = []
                                for p in qc_res['primer_results']:
                                    primer_details.append({
                                        'Name': p['name'],
                                        'Type': p['type'],
                                        'Length': p['length'],
                                        'Tm (°C)': f"{p['tm']:.1f}" if p['tm'] > 0 else 'N/A',
                                        'GC%': f"{p['gc']:.1f}",
                                        "3' ΔG (kcal/mol)": f"{p['three_prime_dg']:.2f}",
                                        'Hairpin ΔG': f"{p['hairpin_dg']:.2f}",
                                        'G-Quad': '⚠️' if p['has_quad'] else '✅',
                                        'Palindromes': len(p['palindromes']),
                                        'Repeats': len(p['repeats']),
                                        'Motifs': len(p['motifs'])
                                    })
                                df_primer_details = pd.DataFrame(primer_details)
                                st.dataframe(df_primer_details, use_container_width=True)
                else:
                    st.info(f"Pool '{qc_selected_pool_name}' is empty. Add primers to this pool first.")
            else:
                st.info("👆 Create a primer pool using the form on the left")


with tab4:
    st.header("Index-Pool Combination Ranking")
    st.markdown("Analyze ALL indexes against a primer pool and rank them by quality score. Best candidates appear at the top!")
    
    if not st.session_state.barcodes:
        st.warning("⚠️ Please generate barcodes in the 'Index Generator' tab first.")
    elif not st.session_state.primer_pools or len(st.session_state.primer_pools) == 0:
        st.warning("⚠️ Please create a primer pool in the 'Pool Manager' tab first.")
    else:
        # Initialize analysis results in session state
        if 'analysis_results' not in st.session_state:
            st.session_state.analysis_results = None
        
        st.subheader("Hard Rejection Thresholds")
        st.markdown("Configure catastrophic quality thresholds. Indexes violating ANY threshold are REJECTED (score=0) and ranked last.")
        
        reject_col1, reject_col2, reject_col3 = st.columns(3)
        with reject_col1:
            st.markdown("**Cross-Pool Dimers**")
            cross_dimer_ends_threshold = st.number_input("3'-Anchored (kcal/mol)", 
                                                          min_value=-15.0, max_value=-5.0, value=-9.0, step=0.5,
                                                          help="Hard reject 3'-anchored cross-pool dimers if ΔG ≤ this. Ends = start of index or end of primer. Recommended: ≤-9.0 hard reject, -7.0 to -9.0 warning, >-7.0 acceptable",
                                                          key="cross_dimer_ends")
            cross_dimer_internal_threshold = st.number_input("Internal (kcal/mol)", 
                                                              min_value=-15.0, max_value=-8.0, value=-12.0, step=0.5,
                                                              help="Hard reject internal (non-3'-anchored) cross-pool dimers if ΔG ≤ this AND ≥6 bp match. Recommended: ≤-12.0 hard reject, -9.0 to -12.0 warning, >-9.0 acceptable",
                                                              key="cross_dimer_internal")
        with reject_col2:
            st.markdown("**Hairpins**")
            hairpin_terminal_threshold = st.number_input("3'-Terminal (kcal/mol)", 
                                                          min_value=-5.0, max_value=0.0, value=-2.0, step=0.5,
                                                          help="Hard reject 3'-terminal hairpins (can self-prime) if ΔG ≤ this AND stem ≥4 bp. Recommended: ≤-2.0 hard reject, -1.0 to -2.0 warning, >-1.0 acceptable",
                                                          key="hairpin_terminal")
            hairpin_internal_threshold = st.number_input("Internal (kcal/mol)", 
                                                          min_value=-5.0, max_value=-1.0, value=-3.5, step=0.5,
                                                          help="Hard reject internal hairpins (reduce efficiency) if ΔG ≤ this AND stem ≥5 bp. Recommended: ≤-3.5 hard reject, -2.0 to -3.5 warning, >-2.0 acceptable",
                                                          key="hairpin_internal")
        with reject_col3:
            st.markdown("**Other Thresholds**")
            three_prime_threshold = st.number_input("3' End Stability (kcal/mol)", 
                                                      min_value=-8.0, max_value=-2.0, value=-4.0, step=0.5,
                                                      help="Reject if 3' end ΔG < this value (too stable causes mispriming)",
                                                      key="three_prime")
            gc_min = st.number_input("GC% Minimum", min_value=20, max_value=40, value=30, step=5,
                                     help="Reject if GC% < this value",
                                     key="gc_min")
            gc_max = st.number_input("GC% Maximum", min_value=60, max_value=80, value=70, step=5,
                                     help="Reject if GC% > this value",
                                     key="gc_max")
        
        st.markdown("---")
        st.subheader("Core Index Set Selection")
        st.markdown("Choose how many top-scoring indexes to designate for forward and reverse primer cohorts.")
        
        # Calculate dynamic defaults based on available indexes
        num_indexes = len(st.session_state.barcodes)
        default_forward = min(20, max(1, num_indexes // 5))
        default_reverse = min(96, max(1, num_indexes - default_forward - 10))
        
        core_col1, core_col2, core_col3 = st.columns(3)
        with core_col1:
            num_forward = st.number_input("Forward Indexes", min_value=1, max_value=num_indexes, value=default_forward, key="num_fwd", help="Number of top-scoring indexes for forward primers")
        with core_col2:
            num_reverse = st.number_input("Reverse Indexes", min_value=1, max_value=num_indexes, value=default_reverse, key="num_rev", help="Number of top-scoring indexes for reverse primers")
        with core_col3:
            max_alternates = max(0, num_indexes - num_forward - num_reverse)
            num_alternates = st.number_input("Test Alternates", min_value=0, max_value=max_alternates, value=min(10, max_alternates), key="num_alt", help="Number of alternate indexes to test for potential replacements")
        
        st.markdown("---")
        
        # Pool selection
        pool_names = [p['name'] for p in st.session_state.primer_pools]
        selected_pool_name = st.selectbox("Select Primer Pool to Analyze", pool_names)
        selected_pool = next((p for p in st.session_state.primer_pools if p['name'] == selected_pool_name), None)
        
        if selected_pool:
            pool_id = selected_pool['id']
            try:
                pool_primers = get_pool_primers(pool_id)
                forward_primers = [p for p in pool_primers if p['Type'] == 'Forward']
                reverse_primers = [p for p in pool_primers if p['Type'] == 'Reverse']
                
                col_info1, col_info2 = st.columns(2)
                with col_info1:
                    st.info(f"**Pool:** {selected_pool_name} ({len(forward_primers)} fwd, {len(reverse_primers)} rev)")
                with col_info2:
                    st.info(f"**Indexes:** {len(st.session_state.barcodes)} total to analyze")
                
                if not forward_primers or not reverse_primers:
                    st.warning("⚠️ Pool must have both forward and reverse primers")
                else:
                    # Validate core set selection
                    if num_forward + num_reverse > len(st.session_state.barcodes):
                        st.warning(f"⚠️ Total core indexes ({num_forward + num_reverse}) exceeds available indexes ({len(st.session_state.barcodes)})")
                    else:
                        if st.button("🔬 Run Comprehensive Analysis", type="primary", use_container_width=True):
                            analysis_params = {
                                'stem_cutoff': 7,
                                'match_cutoff': 7,
                                'mv_conc': 50.0,
                                'dv_conc': 0.0,
                                'dntp_conc': 0.8,
                                'dna_conc': 50.0,
                                'temp_c': 37.0,
                                # Hard rejection thresholds
                                'cross_dimer_ends_threshold': cross_dimer_ends_threshold,
                                'cross_dimer_internal_threshold': cross_dimer_internal_threshold,
                                'internal_min_bp_match': 6,
                                'hairpin_terminal_threshold': hairpin_terminal_threshold,
                                'hairpin_terminal_min_stem': 4,
                                'hairpin_internal_threshold': hairpin_internal_threshold,
                                'hairpin_internal_min_stem': 5,
                                'three_prime_threshold': three_prime_threshold,
                                'gc_min': gc_min,
                                'gc_max': gc_max
                            }
                            
                            progress_bar = st.progress(0)
                            status_text = st.empty()
                            
                            # Step 1: Analyze all indexes
                            status_text.text(f"Step 1/2: Analyzing {len(st.session_state.barcodes)} indexes using {cpu_count()} CPU cores...")
                            progress_bar.progress(0.1)
                            
                            worker_args = [
                                (idx_num, barcode, forward_primers, reverse_primers, analysis_params)
                                for idx_num, barcode in enumerate(st.session_state.barcodes)
                            ]
                            
                            with Pool(processes=cpu_count()) as pool:
                                all_index_results = pool.map(analyze_index_worker, worker_args)
                            
                            progress_bar.progress(0.5)
                            all_index_results.sort(key=lambda x: x['score_data']['overall_score'], reverse=True)
                            
                            # Step 2: Analyze core set compatibility
                            status_text.text("Step 2/2: Evaluating core set cross-compatibility...")
                            progress_bar.progress(0.6)
                            
                            from analysis_utils import build_core_index_sets, evaluate_core_set_compatibility, evaluate_alternate_replacements
                            
                            core_sets = build_core_index_sets(all_index_results, num_forward, num_reverse)
                            
                            progress_bar.progress(0.7)
                            compatibility = evaluate_core_set_compatibility(
                                core_sets,
                                [{'sequence': p['Sequence']} for p in forward_primers],
                                [{'sequence': p['Sequence']} for p in reverse_primers]
                            )
                            
                            progress_bar.progress(0.85)
                            recommendations = evaluate_alternate_replacements(
                                core_sets,
                                [{'sequence': p['Sequence']} for p in forward_primers],
                                [{'sequence': p['Sequence']} for p in reverse_primers],
                                num_alternates
                            ) if num_alternates > 0 else []
                            
                            progress_bar.progress(1.0)
                            
                            # Store in session state
                            st.session_state.analysis_results = {
                                'pool_name': selected_pool_name,
                                'results': all_index_results,
                                'forward_primers': forward_primers,
                                'reverse_primers': reverse_primers,
                                'core_sets': core_sets,
                                'compatibility': compatibility,
                                'recommendations': recommendations
                            }
                            
                            status_text.empty()
                            progress_bar.empty()
                            st.success(f"✅ Analysis complete! Analyzed {len(st.session_state.barcodes)} indexes with core set compatibility testing")
                            st.rerun()
                    
                    # Display results if available
                    if st.session_state.analysis_results and st.session_state.analysis_results['pool_name'] == selected_pool_name:
                        st.markdown("---")
                        
                        results = st.session_state.analysis_results['results']
                        forward_primers = st.session_state.analysis_results['forward_primers']
                        reverse_primers = st.session_state.analysis_results['reverse_primers']
                        core_sets = st.session_state.analysis_results.get('core_sets')
                        compatibility = st.session_state.analysis_results.get('compatibility')
                        recommendations = st.session_state.analysis_results.get('recommendations', [])
                        all_indexes = [r['index'] for r in results]
                        
                        # Display core sets and compatibility if available
                        if core_sets and compatibility:
                            
                            st.markdown("---")
                            st.subheader("📋 Core Index Sets")
                            
                            # Display forward indexes
                            st.markdown("##### Forward Indexes (Top Scoring)")
                            fwd_roster = []
                            for idx_data in core_sets['forward_indexes']:
                                sd = idx_data['score_data']
                                status_icon = '❌ REJECTED' if sd.get('rejected', False) else '✅ Pass'
                                fwd_roster.append({
                                    'Index': idx_data['index'],
                                    'Status': status_icon,
                                    'Overall Score': f"{sd['overall_score']:.1f}",
                                    'Quality': f"{sd['primer_quality_score']:.1f}",
                                    'Patterns': f"{sd['pattern_score']:.1f}",
                                    'GC': f"{sd['gc_score']:.1f}",
                                    'Tm': f"{sd['tm_score']:.1f}",
                                    'Structures': f"{sd['structure_score']:.1f}",
                                    'Rejection Reason': sd.get('rejection_reasons', [])[0] if sd.get('rejection_reasons') else ''
                                })
                            df_fwd_roster = pd.DataFrame(fwd_roster)
                            st.dataframe(df_fwd_roster, use_container_width=True, height=300)
                            
                            # Display reverse indexes
                            st.markdown("##### Reverse Indexes (Next Best Scoring)")
                            rev_roster = []
                            for idx_data in core_sets['reverse_indexes']:
                                sd = idx_data['score_data']
                                status_icon = '❌ REJECTED' if sd.get('rejected', False) else '✅ Pass'
                                rev_roster.append({
                                    'Index': idx_data['index'],
                                    'Status': status_icon,
                                    'Overall Score': f"{sd['overall_score']:.1f}",
                                    'Quality': f"{sd['primer_quality_score']:.1f}",
                                    'Patterns': f"{sd['pattern_score']:.1f}",
                                    'GC': f"{sd['gc_score']:.1f}",
                                    'Tm': f"{sd['tm_score']:.1f}",
                                    'Structures': f"{sd['structure_score']:.1f}",
                                    'Rejection Reason': sd.get('rejection_reasons', [])[0] if sd.get('rejection_reasons') else ''
                                })
                            df_rev_roster = pd.DataFrame(rev_roster)
                            st.dataframe(df_rev_roster, use_container_width=True, height=300)
                            
                            # Download button for core index sets
                            st.markdown("---")
                            from io import StringIO
                            
                            # Create combined CSV with forward and reverse indexes
                            combined_roster = []
                            
                            # Add forward indexes
                            for idx_data in core_sets['forward_indexes']:
                                sd = idx_data['score_data']
                                status = 'REJECTED' if sd.get('rejected', False) else 'Pass'
                                combined_roster.append({
                                    'Cohort': 'Forward',
                                    'Index': idx_data['index'],
                                    'Status': status,
                                    'Overall Score': sd['overall_score'],
                                    'Quality Score': sd['primer_quality_score'],
                                    'Pattern Score': sd['pattern_score'],
                                    'GC Score': sd['gc_score'],
                                    'Tm Score': sd['tm_score'],
                                    'Structure Score': sd['structure_score'],
                                    '3\' Stability Score': sd['three_prime_score'],
                                    'Cross-Dimer Score': sd['cross_dimer_score'],
                                    'Rejection Reason': sd.get('rejection_reasons', [])[0] if sd.get('rejection_reasons') else ''
                                })
                            
                            # Add reverse indexes
                            for idx_data in core_sets['reverse_indexes']:
                                sd = idx_data['score_data']
                                status = 'REJECTED' if sd.get('rejected', False) else 'Pass'
                                combined_roster.append({
                                    'Cohort': 'Reverse',
                                    'Index': idx_data['index'],
                                    'Status': status,
                                    'Overall Score': sd['overall_score'],
                                    'Quality Score': sd['primer_quality_score'],
                                    'Pattern Score': sd['pattern_score'],
                                    'GC Score': sd['gc_score'],
                                    'Tm Score': sd['tm_score'],
                                    'Structure Score': sd['structure_score'],
                                    '3\' Stability Score': sd['three_prime_score'],
                                    'Cross-Dimer Score': sd['cross_dimer_score'],
                                    'Rejection Reason': sd.get('rejection_reasons', [])[0] if sd.get('rejection_reasons') else ''
                                })
                            
                            df_combined_roster = pd.DataFrame(combined_roster)
                            csv_buffer = StringIO()
                            df_combined_roster.to_csv(csv_buffer, index=False)
                            
                            st.download_button(
                                label="📥 Download Core Index Sets (CSV)",
                                data=csv_buffer.getvalue(),
                                file_name=f"core_indexes_{selected_pool_name}.csv",
                                mime="text/csv",
                                use_container_width=True
                            )
                            
                            st.markdown("---")
                            st.subheader("🔗 Cross-Compatibility Analysis")
                            
                            # Compatibility metrics
                            comp_col1, comp_col2, comp_col3 = st.columns(3)
                            with comp_col1:
                                st.metric(
                                    "Forward-Forward Interactions",
                                    f"{len(compatibility['ff_interactions'])} tested",
                                    f"{len(compatibility['ff_problematic'])} problematic",
                                    delta_color="inverse"
                                )
                                st.metric("F-F Problem Rate", f"{compatibility['ff_problematic_rate']*100:.1f}%")
                            
                            with comp_col2:
                                st.metric(
                                    "Reverse-Reverse Interactions",
                                    f"{len(compatibility['rr_interactions'])} tested",
                                    f"{len(compatibility['rr_problematic'])} problematic",
                                    delta_color="inverse"
                                )
                                st.metric("R-R Problem Rate", f"{compatibility['rr_problematic_rate']*100:.1f}%")
                            
                            with comp_col3:
                                st.metric(
                                    "Forward-Reverse Interactions",
                                    f"{len(compatibility['fr_interactions'])} tested",
                                    f"{len(compatibility['fr_problematic'])} problematic",
                                    delta_color="inverse"
                                )
                                st.metric("F-R Problem Rate", f"{compatibility['fr_problematic_rate']*100:.1f}%")
                            
                            total_ix = compatibility['total_interactions']
                            total_prob = compatibility['total_problematic']
                            prob_pct = (total_prob / total_ix * 100) if total_ix > 0 else 0.0
                            st.metric(
                                "Total Interactions Tested",
                                f"{total_ix}",
                                f"{total_prob} problematic ({prob_pct:.1f}%)",
                                delta_color="inverse"
                            )
                            
                            # Show problematic interactions if any
                            if compatibility['total_problematic'] > 0:
                                with st.expander(f"⚠️ View {compatibility['total_problematic']} Problematic Interactions"):
                                    if compatibility['ff_problematic']:
                                        st.markdown("**Forward-Forward Problematic:**")
                                        for inter in compatibility['ff_problematic'][:10]:  # Show first 10
                                            st.markdown(f"- {inter['index1']} × {inter['index2']}: ΔG = {inter['dg']/1000.0:.2f} kcal/mol")
                                    
                                    if compatibility['rr_problematic']:
                                        st.markdown("**Reverse-Reverse Problematic:**")
                                        for inter in compatibility['rr_problematic'][:10]:
                                            st.markdown(f"- {inter['index1']} × {inter['index2']}: ΔG = {inter['dg']/1000.0:.2f} kcal/mol")
                                    
                                    if compatibility['fr_problematic']:
                                        st.markdown("**Forward-Reverse Problematic:**")
                                        for inter in compatibility['fr_problematic'][:10]:
                                            st.markdown(f"- F:{inter['fwd_index']} × R:{inter['rev_index']}: ΔG = {inter['dg']/1000.0:.2f} kcal/mol")
                            
                            # Replacement recommendations
                            if recommendations:
                                st.markdown("---")
                                st.subheader("💡 Replacement Recommendations")
                                st.markdown(f"Found {len(recommendations)} potential improvements from alternate indexes:")
                                
                                rec_table = []
                                for rec in recommendations[:10]:  # Show top 10
                                    rec_table.append({
                                        'Alternate Index': rec['alternate_index'],
                                        'Alt Score': f"{rec['alternate_score']:.1f}",
                                        'Replace Index': rec['replace_index'],
                                        'Current Score': f"{rec['replace_score']:.1f}",
                                        'Cohort': rec['cohort'].capitalize(),
                                        'Improvement': f"+{rec['score_improvement']:.1f}",
                                        'Justification': rec['justification']
                                    })
                                df_recs = pd.DataFrame(rec_table)
                                st.dataframe(df_recs, use_container_width=True)
                                
                                st.info("💡 **Tip**: Consider testing these alternates to see if they reduce problematic interactions in the core set.")
                            else:
                                st.success("✅ No replacement recommendations - your core set is optimal from the tested alternates!")
                        
                        st.markdown("---")
                        st.subheader("📊 Detailed Primer-Index Combinations (Ranked by Index Score)")
                        
                        # Create detailed table with individual primer-index rows
                        detailed_data = []
                        for rank, r in enumerate(results, 1):
                            index = r['index']
                            sd = r['score_data']
                            
                            # Calculate min edit distance for this index
                            min_edit_dist = calculate_min_edit_distance(index, all_indexes)
                            
                            # Determine status
                            status_icon = '❌ REJECTED' if sd.get('rejected', False) else '✅ Pass'
                            rejection_reason = sd.get('rejection_reasons', [])[0] if sd.get('rejection_reasons') else ''
                            
                            # Add rows for forward primers
                            for fwd_result in r['fwd_results']:
                                repeat_count = len(fwd_result.get('repeat_nucleotides', []))
                                motif_count = len(fwd_result.get('repeated_motifs', []))
                                gc_analysis = fwd_result.get('gc_analysis', {})
                                three_prime = fwd_result.get('three_prime_stability', {})
                                quad = fwd_result.get('g_quadruplex', {})
                                
                                detailed_data.append({
                                    'Rank': rank,
                                    'Index': index,
                                    'Status': status_icon,
                                    'Primer': fwd_result['primer_name'],
                                    'Type': 'Fwd',
                                    'Concatenated': fwd_result['composite_sequence'],
                                    'Min Edit Dist': min_edit_dist,
                                    'Overall Score': f"{sd['overall_score']:.1f}",
                                    'Rejection Reason': rejection_reason,
                                    'Quality': f"{fwd_result['quality_score']:.1f}",
                                    'GC% (30-70)': f"{gc_analysis.get('overall_gc', 0):.1f}",
                                    'GC OK': '✅' if gc_analysis.get('gc_compliant', False) else '❌',
                                    'Tm (°C)': f"{fwd_result.get('melting_temp', 0):.1f}",
                                    'Repeats': repeat_count,
                                    'Motifs': motif_count,
                                    'Hairpin ΔG (kcal/mol) [>-2]': f"{fwd_result['hairpin']['dg']/1000.0:.2f}",
                                    'Hairpin': '❌' if fwd_result['hairpin']['problematic'] else ('⚠️' if fwd_result['hairpin']['has_hairpin'] else '✅'),
                                    'Dimer ΔG (kcal/mol)': f"{fwd_result['homodimer']['dg']/1000.0:.2f}",
                                    'Dimer': '❌' if fwd_result['homodimer']['problematic'] else ('⚠️' if fwd_result['homodimer']['has_homodimer'] else '✅'),
                                    "3' ΔG (kcal/mol) [>-4]": f"{three_prime.get('end_dg', 0)/1000.0:.2f}",
                                    "3' Stab": '❌' if three_prime.get('problematic', False) else '✅',
                                    'G-Quad': '❌' if quad.get('problematic', False) else '✅'
                                })
                            
                            # Add rows for reverse primers
                            for rev_result in r['rev_results']:
                                repeat_count = len(rev_result.get('repeat_nucleotides', []))
                                motif_count = len(rev_result.get('repeated_motifs', []))
                                gc_analysis = rev_result.get('gc_analysis', {})
                                three_prime = rev_result.get('three_prime_stability', {})
                                quad = rev_result.get('g_quadruplex', {})
                                
                                detailed_data.append({
                                    'Rank': rank,
                                    'Index': index,
                                    'Status': status_icon,
                                    'Primer': rev_result['primer_name'],
                                    'Type': 'Rev',
                                    'Concatenated': rev_result['composite_sequence'],
                                    'Min Edit Dist': min_edit_dist,
                                    'Overall Score': f"{sd['overall_score']:.1f}",
                                    'Rejection Reason': rejection_reason,
                                    'Quality': f"{rev_result['quality_score']:.1f}",
                                    'GC% (30-70)': f"{gc_analysis.get('overall_gc', 0):.1f}",
                                    'GC OK': '✅' if gc_analysis.get('gc_compliant', False) else '❌',
                                    'Tm (°C)': f"{rev_result.get('melting_temp', 0):.1f}",
                                    'Repeats': repeat_count,
                                    'Motifs': motif_count,
                                    'Hairpin ΔG (kcal/mol) [>-2]': f"{rev_result['hairpin']['dg']/1000.0:.2f}",
                                    'Hairpin': '❌' if rev_result['hairpin']['problematic'] else ('⚠️' if rev_result['hairpin']['has_hairpin'] else '✅'),
                                    'Dimer ΔG (kcal/mol)': f"{rev_result['homodimer']['dg']/1000.0:.2f}",
                                    'Dimer': '❌' if rev_result['homodimer']['problematic'] else ('⚠️' if rev_result['homodimer']['has_homodimer'] else '✅'),
                                    "3' ΔG (kcal/mol) [>-4]": f"{three_prime.get('end_dg', 0)/1000.0:.2f}",
                                    "3' Stab": '❌' if three_prime.get('problematic', False) else '✅',
                                    'G-Quad': '❌' if quad.get('problematic', False) else '✅'
                                })
                        
                        df_detailed = pd.DataFrame(detailed_data)
                        st.dataframe(df_detailed, use_container_width=True, height=500)
                        
                        st.markdown("**Column Guide:**")
                        st.markdown("- **Status**: ✅ Pass or ❌ REJECTED (hard rejection for catastrophic issues)")
                        st.markdown("- **Rank**: Index ranking based on overall score (1=best)")
                        st.markdown("- **Min Edit Dist**: Minimum Levenshtein distance from this index to all other indexes")
                        st.markdown("- **Overall Score**: Comprehensive aggregate score (0-100, higher is better)")
                        st.markdown("- **GC% (30-70)**: GC content percentage [HARD REJECT if <30% or >70%]")
                        st.markdown("- **Hairpin ΔG [>-2]**: Hairpin stability in kcal/mol [HARD REJECT if < -2.0 kcal/mol]")
                        st.markdown("- **Dimer ΔG**: Homodimer stability in kcal/mol (more negative = stronger interaction)")
                        st.markdown("- **3' ΔG [>-4]**: 3' end stability in kcal/mol [HARD REJECT if < -4.0 kcal/mol, causes mispriming]")
                        st.markdown("- **Tm (°C)**: Melting temperature (consistency across pool is important)")
                        st.markdown("- **Motifs**: Heavily weighted (5x) - dinucleotide repeats like ACAC")
                        st.markdown("- **G-Quad**: G-quadruplex detection (❌ = problematic for Nanopore)")
                        st.markdown("")
                        st.markdown("**Hard Rejection Criteria (Catastrophic Issues Only):**")
                        st.markdown("- Cross-pool dimer < -8 kcal/mol | 3' end < -4 kcal/mol | Hairpin < -2 kcal/mol | GC < 30% or > 70%")
                        st.markdown("")
                        st.markdown("**Scoring System (optimized for Nanopore):**")
                        st.markdown("- Base Quality (20%), Patterns (20%), GC Balance (10%), Tm Consistency (10%)")
                        st.markdown("- Secondary Structures (15%), 3' Stability (15%), Cross-dimers (10%)")
                        
                        # Download detailed results
                        csv_buffer = StringIO()
                        df_detailed.to_csv(csv_buffer, index=False)
                        st.download_button(
                            label="📥 Download Detailed Results (CSV)",
                            data=csv_buffer.getvalue(),
                            file_name=f"detailed_analysis_{selected_pool_name}.csv",
                            mime="text/csv",
                            use_container_width=True
                        )
                        
                        # Expandable details for each index
                        st.markdown("---")
                        st.subheader("🔍 Detailed Results by Index")
                        
                        for rank, result_data in enumerate(results, 1):
                            with st.expander(f"Rank #{rank}: {result_data['index']} (Score: {result_data['score_data']['overall_score']:.1f})", expanded=False):
                                # Score breakdown
                                st.markdown("**Score Breakdown:**")
                                sd = result_data['score_data']
                                score_cols = st.columns(4)
                                with score_cols[0]:
                                    st.metric("Quality", f"{sd.get('primer_quality_score', 0):.1f}")
                                    st.metric("Patterns", f"{sd.get('pattern_score', 0):.1f}")
                                with score_cols[1]:
                                    st.metric("GC Balance", f"{sd.get('gc_score', 0):.1f}")
                                    st.metric("Tm Consistency", f"{sd.get('tm_score', 0):.1f}")
                                with score_cols[2]:
                                    st.metric("Structures", f"{sd.get('structure_score', 0):.1f}")
                                    st.metric("3' Stability", f"{sd.get('three_prime_score', 0):.1f}")
                                with score_cols[3]:
                                    st.metric("Cross-dimers", f"{sd.get('cross_dimer_score', 0):.1f}")
                                    if sd.get('tm_range', 0) > 0:
                                        st.metric("Tm Range (°C)", f"{sd.get('tm_range', 0):.1f}")
                                
                                st.markdown("---")
                                
                                # Forward primers table
                                st.markdown("##### Forward Primers + Index")
                                fwd_summary = []
                                for result in result_data['fwd_results']:
                                    repeat_count = len(result.get('repeat_nucleotides', []))
                                    motif_count = len(result.get('repeated_motifs', []))
                                    gc_analysis = result.get('gc_analysis', {})
                                    three_prime = result.get('three_prime_stability', {})
                                    quad = result.get('g_quadruplex', {})
                                    hairpin = result.get('hairpin', {})
                                    homodimer = result.get('homodimer', {})
                                    
                                    # Determine hairpin type
                                    hairpin_type = "3'-Term" if hairpin.get('is_three_prime_terminal', False) else "Internal"
                                    # Determine dimer type
                                    dimer_type = "3'-Anch" if homodimer.get('is_three_prime_anchored', False) else "Internal"
                                    
                                    fwd_summary.append({
                                        'Primer': result['primer_name'],
                                        'Quality': f"{result['quality_score']:.1f}",
                                        'GC%': f"{gc_analysis.get('overall_gc', 0):.1f}",
                                        'Tm (°C)': f"{result.get('melting_temp', 0):.1f}",
                                        'Repeats': f"⚠️ {repeat_count}" if repeat_count > 0 else '✅',
                                        'Motifs': f"⚠️ {motif_count}" if motif_count > 0 else '✅',
                                        'Hairpin ΔG (kcal/mol)': f"{hairpin.get('dg', 0)/1000.0:.2f}",
                                        'Hairpin Type': hairpin_type if hairpin.get('has_hairpin', False) else '-',
                                        'Hairpin': '❌' if hairpin.get('problematic', False) else ('⚠️' if hairpin.get('has_hairpin', False) else '✅'),
                                        'Dimer ΔG (kcal/mol)': f"{homodimer.get('dg', 0)/1000.0:.2f}",
                                        'Dimer Type': dimer_type if homodimer.get('has_homodimer', False) else '-',
                                        'Dimer': '❌' if homodimer.get('problematic', False) else ('⚠️' if homodimer.get('has_homodimer', False) else '✅'),
                                        "3' ΔG (kcal/mol)": f"{three_prime.get('end_dg', 0)/1000.0:.2f}",
                                        "3' Stab": '❌' if three_prime.get('problematic', False) else '✅',
                                        'G-Quad': '❌' if quad.get('problematic', False) else '✅'
                                    })
                                df_fwd = pd.DataFrame(fwd_summary)
                                st.dataframe(df_fwd, use_container_width=True)
                                
                                # Reverse primers table
                                st.markdown("##### Reverse Primers + Index")
                                rev_summary = []
                                for result in result_data['rev_results']:
                                    repeat_count = len(result.get('repeat_nucleotides', []))
                                    motif_count = len(result.get('repeated_motifs', []))
                                    gc_analysis = result.get('gc_analysis', {})
                                    three_prime = result.get('three_prime_stability', {})
                                    quad = result.get('g_quadruplex', {})
                                    hairpin = result.get('hairpin', {})
                                    homodimer = result.get('homodimer', {})
                                    
                                    # Determine hairpin type
                                    hairpin_type = "3'-Term" if hairpin.get('is_three_prime_terminal', False) else "Internal"
                                    # Determine dimer type
                                    dimer_type = "3'-Anch" if homodimer.get('is_three_prime_anchored', False) else "Internal"
                                    
                                    rev_summary.append({
                                        'Primer': result['primer_name'],
                                        'Quality': f"{result['quality_score']:.1f}",
                                        'GC%': f"{gc_analysis.get('overall_gc', 0):.1f}",
                                        'Tm (°C)': f"{result.get('melting_temp', 0):.1f}",
                                        'Repeats': f"⚠️ {repeat_count}" if repeat_count > 0 else '✅',
                                        'Motifs': f"⚠️ {motif_count}" if motif_count > 0 else '✅',
                                        'Hairpin ΔG (kcal/mol)': f"{hairpin.get('dg', 0)/1000.0:.2f}",
                                        'Hairpin Type': hairpin_type if hairpin.get('has_hairpin', False) else '-',
                                        'Hairpin': '❌' if hairpin.get('problematic', False) else ('⚠️' if hairpin.get('has_hairpin', False) else '✅'),
                                        'Dimer ΔG (kcal/mol)': f"{homodimer.get('dg', 0)/1000.0:.2f}",
                                        'Dimer Type': dimer_type if homodimer.get('has_homodimer', False) else '-',
                                        'Dimer': '❌' if homodimer.get('problematic', False) else ('⚠️' if homodimer.get('has_homodimer', False) else '✅'),
                                        "3' ΔG (kcal/mol)": f"{three_prime.get('end_dg', 0)/1000.0:.2f}",
                                        "3' Stab": '❌' if three_prime.get('problematic', False) else '✅',
                                        'G-Quad': '❌' if quad.get('problematic', False) else '✅'
                                    })
                                df_rev = pd.DataFrame(rev_summary)
                                st.dataframe(df_rev, use_container_width=True)
                                
                                # Heteroduplex table (show only if problematic ones exist)
                                problematic_het = [h for h in result_data['heteroduplex_results'] if h['problematic']]
                                if problematic_het:
                                    st.markdown(f"##### ⚠️ Problematic Heteroduplexes ({len(problematic_het)} found)")
                                    het_summary = []
                                    for het in problematic_het:
                                        het_summary.append({
                                            'Forward': het['fwd_name'],
                                            'Reverse': het['rev_name'],
                                            'ΔG (kcal/mol)': f"{het['dg']/1000.0:.2f}",
                                            'Tm (°C)': f"{het['tm']:.2f}"
                                        })
                                    df_het = pd.DataFrame(het_summary)
                                    st.dataframe(df_het, use_container_width=True)
                                else:
                                    st.success("✅ No problematic heteroduplexes detected")
            
            except Exception as e:
                st.error(f"Failed to load pool primers: {str(e)}")


st.sidebar.markdown("---")
st.sidebar.markdown("### About")
st.sidebar.info(
    """
    **DNA Barcode Generator** uses exhaustive parallel search to generate optimal 
    barcodes with Levenshtein distance filtering, ensuring robust performance 
    in nanopore sequencing applications.
    
    **Features:**
    - Exhaustive barcode generation
    - Primer management
    - Quality control analysis
    - Hairpin & dimer detection
    - Thermodynamic calculations
    """
)
