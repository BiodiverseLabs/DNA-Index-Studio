import streamlit as st
import pandas as pd
import time
from io import StringIO
from barcode_generator import generate_barcodes, gc_content
from analysis_utils import (
    has_repeat_nucleotides, has_repeated_motifs, check_hairpin, 
    check_heteroduplex, check_homodimer, analyze_primer_index_combination
)
from database import (
    init_db, find_cached_barcode_set, save_barcode_set,
    get_all_barcode_sets, load_barcode_set_by_id, delete_barcode_set,
    save_primer, get_all_primers, delete_primer, delete_all_primers
)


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
if 'loaded_set_id' not in st.session_state:
    st.session_state.loaded_set_id = None


st.title("🧬 DNA Barcode Generator & Analysis")
st.markdown("**Exhaustive barcode generation with comprehensive quality control for DNA sequencing**")

tab1, tab2, tab3 = st.tabs(["📊 Index Generator", "🧪 Primer Manager", "🔬 Analysis"])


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
                
                if len(barcodes) >= number:
                    st.success(f"✅ Successfully generated {len(barcodes)} barcodes in {elapsed_time:.2f} seconds!")
                else:
                    st.warning(f"⚠️ Only {len(barcodes)} barcodes found (requested {number}). Try adjusting parameters.")
    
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
                if st.button("🗑️ Delete Selected Set", use_container_width=True):
                    if delete_barcode_set(selected_id):
                        st.success(f"✅ Deleted set #{selected_id}")
                        if st.session_state.loaded_set_id == selected_id:
                            st.session_state.loaded_set_id = None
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
            primer_seq = st.text_area(
                "Sequence (5' to 3')",
                placeholder="ATGCGATCGATCG",
                help="Enter DNA sequence using IUPAC codes (A, T, G, C, R, Y, S, W, K, M, B, D, H, V, N)"
            ).strip().upper()
            
            submitted = st.form_submit_button("➕ Add Primer", use_container_width=True)
            
            if submitted:
                if not primer_name:
                    st.error("❌ Please enter a primer name")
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
                            gc_content=gc_val
                        )
                        # Add to session state
                        new_primer = {
                            'id': primer_id,
                            'Name': primer_name,
                            'Type': primer_type,
                            'Sequence': primer_seq,
                            'Length': len(primer_seq),
                            'GC Content': f"{gc_val:.3f}"
                        }
                        st.session_state.primers.append(new_primer)
                        st.success(f"✅ Added primer: {primer_name}")
                        st.rerun()
                    except Exception as e:
                        st.error(f"❌ Failed to save primer to database: {str(e)}")
    
    with col2:
        st.subheader("Primer Library")
        
        if st.session_state.primers:
            df_primers = pd.DataFrame(st.session_state.primers)
            
            st.dataframe(df_primers, use_container_width=True, height=400)
            
            st.markdown("**Actions**")
            action_col1, action_col2, action_col3 = st.columns(3)
            
            with action_col1:
                if st.button("🗑️ Clear All Primers", use_container_width=True):
                    try:
                        delete_all_primers()
                        st.session_state.primers = []
                        st.success("✅ All primers deleted")
                        st.rerun()
                    except Exception as e:
                        st.error(f"❌ Failed to delete primers: {str(e)}")
            
            with action_col2:
                csv_buffer = StringIO()
                df_primers.to_csv(csv_buffer, index=False)
                st.download_button(
                    label="📥 Export Primers (CSV)",
                    data=csv_buffer.getvalue(),
                    file_name="primers.csv",
                    mime="text/csv",
                    use_container_width=True
                )
            
            with action_col3:
                st.metric("Total Primers", len(st.session_state.primers))
            
            st.markdown("**Delete Specific Primer**")
            if st.session_state.primers:
                primer_names = [p['Name'] for p in st.session_state.primers]
                delete_primer_name = st.selectbox("Select primer to delete", primer_names)
                if st.button("❌ Delete Selected Primer"):
                    try:
                        # Find primer ID
                        primer_to_delete = next((p for p in st.session_state.primers if p['Name'] == delete_primer_name), None)
                        if primer_to_delete and 'id' in primer_to_delete:
                            delete_primer(primer_to_delete['id'])
                        # Remove from session state
                        st.session_state.primers = [p for p in st.session_state.primers if p['Name'] != delete_primer_name]
                        st.success(f"✅ Deleted primer: {delete_primer_name}")
                        st.rerun()
                    except Exception as e:
                        st.error(f"❌ Failed to delete primer: {str(e)}")
        else:
            st.info("👆 Add primers using the form on the left")


with tab3:
    st.header("Primer-Index Combination Analysis")
    st.markdown("Analyze primer-index combinations for quality control: repeats, motifs, hairpins, heteroduplexes, and self-dimerization.")
    
    if not st.session_state.barcodes:
        st.warning("⚠️ Please generate barcodes in the 'Index Generator' tab first.")
    elif not st.session_state.primers:
        st.warning("⚠️ Please add primers in the 'Primer Manager' tab first.")
    else:
        st.subheader("Analysis Parameters")
        
        param_col1, param_col2, param_col3 = st.columns(3)
        with param_col1:
            stem_cutoff = st.number_input("Hairpin Stem Cutoff (bp)", min_value=4, max_value=12, value=7)
        with param_col2:
            mv_conc = st.number_input("Monovalent Cation (mM)", min_value=0.0, max_value=200.0, value=50.0)
        with param_col3:
            temp_c = st.number_input("Temperature (°C)", min_value=20.0, max_value=80.0, value=37.0)
        
        st.markdown("---")
        st.subheader("Select Combinations to Analyze")
        
        col1, col2 = st.columns(2)
        
        with col1:
            forward_primers = [p for p in st.session_state.primers if p['Type'] == 'Forward']
            reverse_primers = [p for p in st.session_state.primers if p['Type'] == 'Reverse']
            
            if not forward_primers:
                st.warning("No forward primers available")
                selected_fwd = None
            else:
                fwd_names = [p['Name'] for p in forward_primers]
                selected_fwd_name = st.selectbox("Forward Primer", fwd_names)
                selected_fwd = next(p for p in forward_primers if p['Name'] == selected_fwd_name)
            
            if not reverse_primers:
                st.warning("No reverse primers available")
                selected_rev = None
            else:
                rev_names = [p['Name'] for p in reverse_primers]
                selected_rev_name = st.selectbox("Reverse Primer", rev_names)
                selected_rev = next(p for p in reverse_primers if p['Name'] == selected_rev_name)
        
        with col2:
            num_barcodes_to_show = min(20, len(st.session_state.barcodes))
            st.info(f"Showing first {num_barcodes_to_show} barcodes for analysis")
            
            barcode_options = [f"Index {i+1}: {bc}" for i, bc in enumerate(st.session_state.barcodes[:num_barcodes_to_show])]
            selected_barcode_str = st.selectbox("Select Index Barcode", barcode_options)
            barcode_idx = int(selected_barcode_str.split(":")[0].replace("Index ", "")) - 1
            selected_barcode = st.session_state.barcodes[barcode_idx]
        
        if st.button("🔬 Run Analysis", type="primary", use_container_width=True):
            if selected_fwd and selected_rev:
                st.markdown("---")
                st.subheader("Analysis Results")
                
                analysis_params = {
                    'stem_cutoff': stem_cutoff,
                    'match_cutoff': 7,
                    'mv_conc': mv_conc,
                    'dv_conc': 0.0,
                    'dntp_conc': 0.8,
                    'dna_conc': 50.0,
                    'temp_c': temp_c
                }
                
                with st.spinner("Analyzing primer-index combination..."):
                    fwd_result = analyze_primer_index_combination(
                        selected_fwd['Sequence'],
                        selected_barcode,
                        analysis_params
                    )
                    
                    rev_result = analyze_primer_index_combination(
                        selected_rev['Sequence'],
                        selected_barcode,
                        analysis_params
                    )
                    
                    heteroduplex = check_heteroduplex(
                        selected_fwd['Sequence'] + selected_barcode,
                        selected_rev['Sequence'],
                        match_cutoff=analysis_params['match_cutoff'],
                        mv_conc=analysis_params['mv_conc'],
                        dv_conc=analysis_params['dv_conc'],
                        dntp_conc=analysis_params['dntp_conc'],
                        dna_conc=analysis_params['dna_conc'],
                        temp_c=analysis_params['temp_c']
                    )
                
                tab_fwd, tab_rev, tab_het = st.tabs(["Forward + Index", "Reverse + Index", "Heteroduplex (Fwd vs Rev)"])
                
                with tab_fwd:
                    st.markdown(f"**Composite Sequence:** `{fwd_result['composite_sequence']}`")
                    st.markdown(f"**Quality Score:** {fwd_result['quality_score']:.1f}/100")
                    
                    col_a, col_b = st.columns(2)
                    with col_a:
                        st.markdown("**🔁 Repeat Nucleotides**")
                        if fwd_result['has_repeat_nucleotides']:
                            st.error("Found consecutive identical bases:")
                            for repeat in fwd_result['repeat_nucleotides']:
                                st.text(f"  • {repeat}")
                        else:
                            st.success("✅ No consecutive repeats")
                        
                        st.markdown("**🔄 Repeated Motifs**")
                        if fwd_result['has_repeated_motifs']:
                            st.error("Found repeating 2-bp motifs:")
                            for motif in fwd_result['repeated_motifs']:
                                st.text(f"  • {motif}")
                        else:
                            st.success("✅ No repeated motifs")
                    
                    with col_b:
                        st.markdown("**🔁 Hairpin Formation**")
                        hairpin = fwd_result['hairpin']
                        if hairpin['problematic']:
                            st.error(f"⚠️ Problematic hairpin detected (ΔG = {hairpin['dg']:.0f} cal/mol)")
                        elif hairpin['has_hairpin']:
                            st.warning(f"Hairpin possible (ΔG = {hairpin['dg']:.0f} cal/mol)")
                        else:
                            st.success("✅ No significant hairpin")
                        st.text(f"Tm: {hairpin['tm']:.2f}°C | ΔG: {hairpin['dg']:.0f} cal/mol")
                        
                        st.markdown("**🔗 Self-Dimerization**")
                        homodimer = fwd_result['homodimer']
                        if homodimer['problematic']:
                            st.error(f"⚠️ Problematic homodimer (ΔG = {homodimer['dg']:.0f} cal/mol)")
                        elif homodimer['has_homodimer']:
                            st.warning(f"Homodimer possible (ΔG = {homodimer['dg']:.0f} cal/mol)")
                        else:
                            st.success("✅ No significant homodimer")
                        st.text(f"Tm: {homodimer['tm']:.2f}°C | ΔG: {homodimer['dg']:.0f} cal/mol")
                
                with tab_rev:
                    st.markdown(f"**Composite Sequence:** `{rev_result['composite_sequence']}`")
                    st.markdown(f"**Quality Score:** {rev_result['quality_score']:.1f}/100")
                    
                    col_a, col_b = st.columns(2)
                    with col_a:
                        st.markdown("**🔁 Repeat Nucleotides**")
                        if rev_result['has_repeat_nucleotides']:
                            st.error("Found consecutive identical bases:")
                            for repeat in rev_result['repeat_nucleotides']:
                                st.text(f"  • {repeat}")
                        else:
                            st.success("✅ No consecutive repeats")
                        
                        st.markdown("**🔄 Repeated Motifs**")
                        if rev_result['has_repeated_motifs']:
                            st.error("Found repeating 2-bp motifs:")
                            for motif in rev_result['repeated_motifs']:
                                st.text(f"  • {motif}")
                        else:
                            st.success("✅ No repeated motifs")
                    
                    with col_b:
                        st.markdown("**🔁 Hairpin Formation**")
                        hairpin = rev_result['hairpin']
                        if hairpin['problematic']:
                            st.error(f"⚠️ Problematic hairpin detected (ΔG = {hairpin['dg']:.0f} cal/mol)")
                        elif hairpin['has_hairpin']:
                            st.warning(f"Hairpin possible (ΔG = {hairpin['dg']:.0f} cal/mol)")
                        else:
                            st.success("✅ No significant hairpin")
                        st.text(f"Tm: {hairpin['tm']:.2f}°C | ΔG: {hairpin['dg']:.0f} cal/mol")
                        
                        st.markdown("**🔗 Self-Dimerization**")
                        homodimer = rev_result['homodimer']
                        if homodimer['problematic']:
                            st.error(f"⚠️ Problematic homodimer (ΔG = {homodimer['dg']:.0f} cal/mol)")
                        elif homodimer['has_homodimer']:
                            st.warning(f"Homodimer possible (ΔG = {homodimer['dg']:.0f} cal/mol)")
                        else:
                            st.success("✅ No significant homodimer")
                        st.text(f"Tm: {homodimer['tm']:.2f}°C | ΔG: {homodimer['dg']:.0f} cal/mol")
                
                with tab_het:
                    st.markdown("**🔀 Heteroduplex Analysis (Forward vs Reverse)**")
                    st.markdown(f"**Forward + Index:** `{fwd_result['composite_sequence']}`")
                    st.markdown(f"**Reverse:** `{selected_rev['Sequence']}`")
                    
                    if heteroduplex['problematic']:
                        st.error(f"⚠️ Problematic heteroduplex detected (ΔG = {heteroduplex['dg']:.0f} cal/mol)")
                    elif heteroduplex['has_heteroduplex']:
                        st.warning(f"Heteroduplex possible (ΔG = {heteroduplex['dg']:.0f} cal/mol)")
                    else:
                        st.success("✅ No significant heteroduplex")
                    
                    col_het1, col_het2 = st.columns(2)
                    with col_het1:
                        st.metric("Tm (°C)", f"{heteroduplex['tm']:.2f}")
                        st.metric("ΔG (cal/mol)", f"{heteroduplex['dg']:.0f}")
                    with col_het2:
                        st.metric("ΔH (cal/mol)", f"{heteroduplex['dh']:.0f}")
                        st.metric("ΔS (cal/K·mol)", f"{heteroduplex['ds']:.2f}")
                
                st.markdown("---")
                st.subheader("Export Results")
                
                results_data = {
                    'Analysis Type': ['Forward+Index Repeats', 'Forward+Index Motifs', 'Forward+Index Hairpin', 
                                     'Forward+Index Homodimer', 'Reverse+Index Repeats', 'Reverse+Index Motifs',
                                     'Reverse+Index Hairpin', 'Reverse+Index Homodimer', 'Heteroduplex'],
                    'Status': [
                        'Fail' if fwd_result['has_repeat_nucleotides'] else 'Pass',
                        'Fail' if fwd_result['has_repeated_motifs'] else 'Pass',
                        'Fail' if fwd_result['hairpin']['problematic'] else 'Pass',
                        'Fail' if fwd_result['homodimer']['problematic'] else 'Pass',
                        'Fail' if rev_result['has_repeat_nucleotides'] else 'Pass',
                        'Fail' if rev_result['has_repeated_motifs'] else 'Pass',
                        'Fail' if rev_result['hairpin']['problematic'] else 'Pass',
                        'Fail' if rev_result['homodimer']['problematic'] else 'Pass',
                        'Fail' if heteroduplex['problematic'] else 'Pass'
                    ],
                    'ΔG (cal/mol)': [
                        'N/A', 'N/A', f"{fwd_result['hairpin']['dg']:.0f}", f"{fwd_result['homodimer']['dg']:.0f}",
                        'N/A', 'N/A', f"{rev_result['hairpin']['dg']:.0f}", f"{rev_result['homodimer']['dg']:.0f}",
                        f"{heteroduplex['dg']:.0f}"
                    ]
                }
                
                results_df = pd.DataFrame(results_data)
                
                csv_buffer = StringIO()
                results_df.to_csv(csv_buffer, index=False)
                st.download_button(
                    label="📥 Download Analysis Results (CSV)",
                    data=csv_buffer.getvalue(),
                    file_name="analysis_results.csv",
                    mime="text/csv"
                )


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
