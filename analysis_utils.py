import re
from typing import List, Dict, Tuple, Optional
import primer3
import Levenshtein


def reverse_complement(seq: str) -> str:
    """Return the reverse complement of a DNA sequence."""
    complement = {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G',
                  'a': 't', 't': 'a', 'g': 'c', 'c': 'g',
                  'N': 'N', 'n': 'n'}
    return ''.join(complement.get(base, base) for base in reversed(seq))


def has_repeat_nucleotides(seq: str) -> Tuple[bool, List[str]]:
    """
    Check if sequence contains consecutive identical nucleotides (AA, GG, CC, TT).
    
    Returns:
        Tuple of (has_repeats, list of repeat positions)
    """
    repeats = []
    pattern = r'(A{2,}|T{2,}|G{2,}|C{2,})'
    
    for match in re.finditer(pattern, seq):
        repeats.append(f"{match.group()} at position {match.start()}-{match.end()-1}")
    
    return len(repeats) > 0, repeats


def has_repeated_motifs(seq: str) -> Tuple[bool, List[str]]:
    """
    Check if sequence contains repeating two-base-pair motifs (e.g., ACAC, TGTG).
    Counts ALL instances of repeated motifs, not just the start of runs.
    
    Returns:
        Tuple of (has_motifs, list of motif positions)
    """
    motifs = []
    
    # Count ALL instances of repeated 2bp motifs (not just start of runs)
    for i in range(len(seq) - 3):
        two_bp = seq[i:i+2]
        next_two_bp = seq[i+2:i+4]
        if two_bp == next_two_bp:
            motif_str = two_bp + next_two_bp
            motifs.append(f"{motif_str} at position {i}-{i+3}")
    
    return len(motifs) > 0, motifs


def starts_with_homopolymer(seq: str, min_length: int = 3) -> bool:
    """
    Check if sequence starts with a homopolymer repeat (e.g., AAA, TTT, GGG, CCC).
    
    Args:
        seq: DNA sequence to check
        min_length: Minimum length of homopolymer to detect (default 3)
    
    Returns:
        True if sequence starts with homopolymer, False otherwise
    """
    if len(seq) < min_length:
        return False
    
    first_base = seq[0]
    for i in range(1, min_length):
        if seq[i] != first_base:
            return False
    
    return True


def analyze_hairpin_type(structure_lines: List[str], seq_len: int, 
                        terminal_region_size: int = 4) -> Dict:
    """
    Analyze hairpin structure to categorize as 3'-terminal or internal.
    
    3'-terminal hairpins are most dangerous (can self-prime).
    Internal hairpins are less risky but can reduce efficiency.
    
    Args:
        structure_lines: ASCII structure lines from primer3 hairpin
        seq_len: Length of the sequence
        terminal_region_size: Number of bases at 3' end to consider as "terminal" (default 4)
    
    Returns:
        Dictionary with hairpin type info including:
        - is_three_prime_terminal: True if hairpin involves 3' end
        - terminal_stem_length: Stem length in terminal region (0 if not terminal)
        - internal_stem_length: Stem length in internal region (0 if terminal)
    """
    if not structure_lines or len(structure_lines) < 3:
        return {'is_three_prime_terminal': False, 'terminal_stem_length': 0, 'internal_stem_length': 0}
    
    try:
        # Hairpin structure format (3 lines):
        # Line 0: sequence (5' to 3')
        # Line 1: pairing symbols (| for stem, space for loop)
        # Line 2: reverse complement pairing
        
        seq_line = structure_lines[0] if len(structure_lines) > 0 else ""
        pairing_line = structure_lines[1] if len(structure_lines) > 1 else ""
        
        # Find stem regions (contiguous | symbols)
        stem_regions = []
        current_stem_start = -1
        current_stem_length = 0
        
        for i, char in enumerate(pairing_line):
            if char == '|':
                if current_stem_start == -1:
                    current_stem_start = i
                current_stem_length += 1
            else:
                if current_stem_length > 0:
                    stem_regions.append((current_stem_start, current_stem_length))
                current_stem_start = -1
                current_stem_length = 0
        
        # Capture final stem if sequence ends with one
        if current_stem_length > 0:
            stem_regions.append((current_stem_start, current_stem_length))
        
        # Check if 3' end is involved in stem and calculate stem lengths separately
        # The 3' end is the rightmost part of the sequence
        is_terminal = False
        terminal_stem_length = 0
        internal_stem_length = 0
        
        if stem_regions:
            seq_end_pos = len(pairing_line) - 1
            terminal_cutoff = seq_end_pos - terminal_region_size
            
            for start, length in stem_regions:
                stem_end = start + length - 1
                # If stem ends within terminal_region_size of sequence end, it's 3'-terminal
                if stem_end >= terminal_cutoff:
                    is_terminal = True
                    terminal_stem_length = max(terminal_stem_length, length)
                else:
                    # This is an internal stem
                    internal_stem_length = max(internal_stem_length, length)
        
        return {
            'is_three_prime_terminal': is_terminal,
            'terminal_stem_length': terminal_stem_length,
            'internal_stem_length': internal_stem_length
        }
    
    except Exception:
        return {'is_three_prime_terminal': False, 'terminal_stem_length': 0, 'internal_stem_length': 0}


def check_hairpin(seq: str, stem_cutoff: int = 7, mv_conc: float = 50.0, 
                 dv_conc: float = 0.0, dntp_conc: float = 0.8, 
                 dna_conc: float = 50.0, temp_c: float = 37.0) -> Dict:
    """
    Check if sequence can form intramolecular hairpins.
    Now categorizes hairpins as 3'-terminal vs internal.
    
    Args:
        seq: DNA sequence
        stem_cutoff: Minimum stem length for hairpin detection (default 7 bp)
        mv_conc: Monovalent cation concentration in mM
        dv_conc: Divalent cation concentration in mM
        dntp_conc: dNTP concentration in mM
        dna_conc: DNA concentration in nM
        temp_c: Temperature in Celsius
    
    Returns:
        Dictionary with hairpin analysis results including position type and stem length
    """
    try:
        result = primer3.calc_hairpin(
            seq,
            mv_conc=mv_conc,
            dv_conc=dv_conc,
            dntp_conc=dntp_conc,
            dna_conc=dna_conc,
            temp_c=temp_c,
            max_loop=30,
            output_structure=True
        )
        
        has_hairpin = result.structure_found and result.tm > 0
        
        structure_lines = []
        if has_hairpin and hasattr(result, 'ascii_structure_lines'):
            structure_lines = [line.split('\t')[1] if '\t' in line else line 
                             for line in result.ascii_structure_lines]
            structure = '\n'.join(structure_lines)
        else:
            structure = "No structure"
        
        # Analyze hairpin position type
        hairpin_info = analyze_hairpin_type(structure_lines, len(seq))
        
        return {
            'has_hairpin': has_hairpin,
            'tm': result.tm if result.structure_found else 0.0,
            'dg': result.dg if result.structure_found else 0.0,
            'dh': result.dh if result.structure_found else 0.0,
            'ds': result.ds if result.structure_found else 0.0,
            'structure': structure,
            'is_three_prime_terminal': hairpin_info['is_three_prime_terminal'],
            'terminal_stem_length': hairpin_info['terminal_stem_length'],
            'internal_stem_length': hairpin_info['internal_stem_length'],
            'problematic': has_hairpin and result.dg < -9000
        }
    except Exception as e:
        return {
            'has_hairpin': False,
            'tm': 0.0,
            'dg': 0.0,
            'dh': 0.0,
            'ds': 0.0,
            'structure': f"Error: {str(e)}",
            'is_three_prime_terminal': False,
            'terminal_stem_length': 0,
            'internal_stem_length': 0,
            'problematic': False
        }


def analyze_dimer_type(structure_lines: List[str], seq1_len: int, seq2_len: int, 
                       end_region_size: int = 4) -> Dict:
    """
    Analyze primer3 structure to categorize dimer as 3'-anchored (ends) or internal.
    
    For concatenated index+primer sequences:
    - 3'-anchored: Interaction involves 5' end (start of index) OR 3' end (end of primer)
    - Internal: Interaction is in the middle, away from both ends
    
    Args:
        structure_lines: ASCII structure lines from primer3
        seq1_len: Length of first sequence
        seq2_len: Length of second sequence
        end_region_size: Number of bases at ends to consider as "anchored" (default 4)
    
    Returns:
        Dictionary with dimer type info: is_three_prime_anchored, contiguous_bp_count
    """
    if not structure_lines or len(structure_lines) < 3:
        return {'is_three_prime_anchored': False, 'contiguous_bp_count': 0}
    
    try:
        # Structure format (3 lines):
        # Line 0: seq1 (5' to 3')
        # Line 1: pairing symbols (| for match, space for mismatch/gap)
        # Line 2: seq2 (3' to 5', displayed left-to-right)
        # IMPORTANT: Do NOT strip() - preserve alignment spacing to correctly identify ends
        
        seq1_line = structure_lines[0] if len(structure_lines) > 0 else ""
        pairing_line = structure_lines[1] if len(structure_lines) > 1 else ""
        seq2_line = structure_lines[2] if len(structure_lines) > 2 else ""
        
        # Find first and last base pair positions in the FULL alignment (including spaces)
        first_bp_pos = -1
        last_bp_pos = -1
        max_contiguous = 0
        current_contiguous = 0
        
        for i, char in enumerate(pairing_line):
            if char == '|':
                if first_bp_pos == -1:
                    first_bp_pos = i
                last_bp_pos = i
                current_contiguous += 1
                max_contiguous = max(max_contiguous, current_contiguous)
            else:
                current_contiguous = 0
        
        # Check if interaction involves ends of the alignment
        # 3'-anchored if binding occurs within end_region_size bases of either edge
        is_anchored = False
        if first_bp_pos >= 0:
            alignment_len = len(pairing_line)
            # Check if first or last base pair is near the alignment edges
            is_anchored = (first_bp_pos < end_region_size or 
                          last_bp_pos >= alignment_len - end_region_size)
        
        return {
            'is_three_prime_anchored': is_anchored,
            'contiguous_bp_count': max_contiguous
        }
    
    except Exception:
        return {'is_three_prime_anchored': False, 'contiguous_bp_count': 0}


def check_heteroduplex(seq1: str, seq2: str, match_cutoff: int = 7,
                      mv_conc: float = 50.0, dv_conc: float = 0.0, 
                      dntp_conc: float = 0.8, dna_conc: float = 50.0, 
                      temp_c: float = 37.0) -> Dict:
    """
    Check if two sequences can form heteroduplexes.
    Now categorizes dimers as 3'-anchored (ends) vs internal.
    
    Args:
        seq1: First DNA sequence
        seq2: Second DNA sequence
        match_cutoff: Minimum match length for heteroduplex detection
        mv_conc: Monovalent cation concentration in mM
        dv_conc: Divalent cation concentration in mM
        dntp_conc: dNTP concentration in mM
        dna_conc: DNA concentration in nM
        temp_c: Temperature in Celsius
    
    Returns:
        Dictionary with heteroduplex analysis results including dimer type categorization
    """
    try:
        result = primer3.calc_heterodimer(
            seq1, seq2,
            mv_conc=mv_conc,
            dv_conc=dv_conc,
            dntp_conc=dntp_conc,
            dna_conc=dna_conc,
            temp_c=temp_c,
            max_loop=30,
            output_structure=True
        )
        
        has_heteroduplex = result.structure_found and result.tm > 0
        
        structure_lines = []
        if has_heteroduplex and hasattr(result, 'ascii_structure_lines'):
            structure_lines = [line.split('\t')[1] if '\t' in line else line 
                             for line in result.ascii_structure_lines]
            structure = '\n'.join(structure_lines)
        else:
            structure = "No structure"
        
        # Analyze dimer type
        dimer_info = analyze_dimer_type(structure_lines, len(seq1), len(seq2))
        
        return {
            'has_heteroduplex': has_heteroduplex,
            'tm': result.tm if result.structure_found else 0.0,
            'dg': result.dg if result.structure_found else 0.0,
            'dh': result.dh if result.structure_found else 0.0,
            'ds': result.ds if result.structure_found else 0.0,
            'structure': structure,
            'is_three_prime_anchored': dimer_info['is_three_prime_anchored'],
            'contiguous_bp_count': dimer_info['contiguous_bp_count'],
            'problematic': has_heteroduplex and result.dg < -9000
        }
    except Exception as e:
        return {
            'has_heteroduplex': False,
            'tm': 0.0,
            'dg': 0.0,
            'dh': 0.0,
            'ds': 0.0,
            'structure': f"Error: {str(e)}",
            'is_three_prime_anchored': False,
            'contiguous_bp_count': 0,
            'problematic': False
        }


def check_homodimer(seq: str, mv_conc: float = 50.0, dv_conc: float = 0.0,
                   dntp_conc: float = 0.8, dna_conc: float = 50.0, 
                   temp_c: float = 37.0) -> Dict:
    """
    Check if sequence can form homodimers (self-dimerization).
    
    Args:
        seq: DNA sequence
        mv_conc: Monovalent cation concentration in mM
        dv_conc: Divalent cation concentration in mM
        dntp_conc: dNTP concentration in mM
        dna_conc: DNA concentration in nM
        temp_c: Temperature in Celsius
    
    Returns:
        Dictionary with homodimer analysis results
    """
    try:
        result = primer3.calc_homodimer(
            seq,
            mv_conc=mv_conc,
            dv_conc=dv_conc,
            dntp_conc=dntp_conc,
            dna_conc=dna_conc,
            temp_c=temp_c,
            max_loop=30,
            output_structure=True
        )
        
        has_homodimer = result.structure_found and result.tm > 0
        
        if has_homodimer and hasattr(result, 'ascii_structure_lines'):
            structure = '\n'.join([line.split('\t')[1] if '\t' in line else line 
                                  for line in result.ascii_structure_lines])
        else:
            structure = "No structure"
        
        return {
            'has_homodimer': has_homodimer,
            'tm': result.tm if result.structure_found else 0.0,
            'dg': result.dg if result.structure_found else 0.0,
            'dh': result.dh if result.structure_found else 0.0,
            'ds': result.ds if result.structure_found else 0.0,
            'structure': structure,
            'problematic': has_homodimer and result.dg < -9000
        }
    except Exception as e:
        return {
            'has_homodimer': False,
            'tm': 0.0,
            'dg': 0.0,
            'dh': 0.0,
            'ds': 0.0,
            'structure': f"Error: {str(e)}",
            'problematic': False
        }


def analyze_gc_content(seq: str, window_size: int = 10) -> Dict:
    """
    Analyze GC content balance and distribution.
    
    Args:
        seq: DNA sequence
        window_size: Size of sliding window for GC distribution analysis
    
    Returns:
        Dictionary with GC analysis results including overall GC%, 
        GC windows, and compliance with optimal range (40-60%)
    """
    if len(seq) == 0:
        return {
            'overall_gc': 0.0,
            'gc_compliant': False,
            'gc_windows': [],
            'extreme_windows': []
        }
    
    gc_count = seq.count('G') + seq.count('C')
    overall_gc = (gc_count / len(seq)) * 100
    
    # Check for extreme GC windows
    extreme_windows = []
    if len(seq) >= window_size:
        for i in range(len(seq) - window_size + 1):
            window = seq[i:i+window_size]
            window_gc = ((window.count('G') + window.count('C')) / window_size) * 100
            if window_gc < 30 or window_gc > 70:
                extreme_windows.append({
                    'position': f"{i}-{i+window_size}",
                    'gc_percent': round(window_gc, 1),
                    'sequence': window
                })
    
    gc_compliant = 40 <= overall_gc <= 60
    
    return {
        'overall_gc': round(overall_gc, 1),
        'gc_compliant': gc_compliant,
        'extreme_windows': extreme_windows,
        'num_extreme_windows': len(extreme_windows)
    }


def has_degenerate_bases(seq: str) -> bool:
    """Check if sequence contains IUPAC degenerate bases."""
    degenerate = set('RYSWKMBDHVN')
    return any(base in degenerate for base in seq.upper())


def calculate_melting_temp(seq: str, mv_conc: float = 50.0, dv_conc: float = 0.0, 
                          dntp_conc: float = 0.8, dna_conc: float = 50.0) -> float:
    """
    Calculate melting temperature (Tm) of a DNA sequence using primer3.
    Handles IUPAC degenerate primers by using approximate model.
    
    Args:
        seq: DNA sequence (may contain IUPAC degenerate codes)
        mv_conc: Monovalent cation concentration in mM
        dv_conc: Divalent cation concentration in mM
        dntp_conc: dNTP concentration in mM
        dna_conc: DNA concentration in nM
    
    Returns:
        Melting temperature in Celsius (-1.0 if cannot calculate)
    """
    # primer3 cannot handle degenerate bases - use approximate model
    if has_degenerate_bases(seq):
        # Approximate Tm using Wallace rule for degenerate primers
        # Tm ≈ 2(A+T) + 4(G+C) - simplified estimate
        seq_upper = seq.upper()  # Normalize to uppercase
        gc_count = seq_upper.count('G') + seq_upper.count('C')
        at_count = seq_upper.count('A') + seq_upper.count('T')
        # Degenerate bases: assume 50% GC contribution
        degen_count = sum(1 for base in seq_upper if base in 'RYSWKMBDHVN')
        approx_tm = 2 * at_count + 4 * gc_count + 3 * degen_count
        # Adjust for salt concentration (rough approximation)
        approx_tm += 16.6 * (mv_conc / 1000.0)
        return round(min(approx_tm, 100.0), 2)  # Cap at 100°C
    
    try:
        tm = primer3.calc_tm(
            seq,
            mv_conc=mv_conc,
            dv_conc=dv_conc,
            dntp_conc=dntp_conc,
            dna_conc=dna_conc
        )
        return round(tm, 2)
    except Exception:
        return -1.0  # Return -1 to indicate calculation failed (not 0 which looks like valid result)


def analyze_three_prime_stability(seq: str, mv_conc: float = 50.0, dv_conc: float = 0.0,
                                  dntp_conc: float = 0.8, dna_conc: float = 50.0, 
                                  temp_c: float = 37.0) -> Dict:
    """
    Analyze 3' end stability which drives priming efficiency and specificity.
    High stability at 3' end can cause nonspecific priming.
    Handles IUPAC degenerate primers by skipping thermodynamic analysis.
    
    Args:
        seq: DNA sequence (may contain IUPAC degenerate codes)
        Thermodynamic parameters for calculations
    
    Returns:
        Dictionary with 3' stability analysis including:
        - ΔG of last 5 bases
        - 3' terminal self-complementarity
        - Stability classification
    """
    if len(seq) < 5:
        return {
            'three_prime_end': seq,
            'end_dg': 0.0,
            'terminal_complement_dg': 0.0,
            'overly_stable': False,
            'problematic': False,
            'degenerate': False
        }
    
    three_prime_end = seq[-5:]
    
    # Check if sequence contains degenerate bases
    if has_degenerate_bases(seq):
        # Cannot perform accurate thermodynamic analysis on degenerate primers
        # Return neutral values - don't penalize degenerate primers
        return {
            'three_prime_end': three_prime_end,
            'end_dg': 0.0,
            'terminal_complement_dg': 0.0,
            'overly_stable': False,
            'problematic': False,
            'degenerate': True,
            'warning': 'Degenerate bases detected - 3\' stability analysis skipped'
        }
    
    # Calculate stability of 3' end using homodimer as proxy
    try:
        end_result = primer3.calc_homodimer(
            three_prime_end,
            mv_conc=mv_conc,
            dv_conc=dv_conc,
            dntp_conc=dntp_conc,
            dna_conc=dna_conc,
            temp_c=temp_c,
            max_loop=30,
            output_structure=False
        )
        end_dg = end_result.dg if end_result.structure_found else 0.0
    except Exception:
        end_dg = 0.0
    
    # Check terminal 3bp self-complementarity
    try:
        terminal_3bp = seq[-3:]
        terminal_result = primer3.calc_homodimer(
            terminal_3bp,
            mv_conc=mv_conc,
            dv_conc=dv_conc,
            dntp_conc=dntp_conc,
            dna_conc=dna_conc,
            temp_c=temp_c,
            max_loop=30,
            output_structure=False
        )
        terminal_dg = terminal_result.dg if terminal_result.structure_found else 0.0
    except Exception:
        terminal_dg = 0.0
    
    # Consider overly stable if ΔG < -7000 cal/mol
    overly_stable = end_dg < -7000 or terminal_dg < -5000
    
    return {
        'three_prime_end': three_prime_end,
        'end_dg': round(end_dg, 1),
        'terminal_complement_dg': round(terminal_dg, 1),
        'overly_stable': overly_stable,
        'problematic': overly_stable,
        'degenerate': False
    }


def detect_g_quadruplex(seq: str) -> Dict:
    """
    Detect G-quadruplex motifs which are problematic for Nanopore sequencing.
    G-quadruplexes form from runs of 4+ Gs with appropriate spacing and cause pore blockage.
    
    Pattern: G{3,}N{1,7}G{3,}N{1,7}G{3,}N{1,7}G{3,}
    
    Args:
        seq: DNA sequence
    
    Returns:
        Dictionary with quadruplex detection results
    """
    # Look for patterns with 3+ Gs separated by 1-7 nucleotides
    quad_pattern = r'G{3,}.{1,7}G{3,}.{1,7}G{3,}.{1,7}G{3,}'
    
    matches = []
    for match in re.finditer(quad_pattern, seq, re.IGNORECASE):
        matches.append({
            'position': f"{match.start()}-{match.end()-1}",
            'sequence': match.group()
        })
    
    # Also check for simple GGGG runs
    simple_quad_pattern = r'G{4,}'
    for match in re.finditer(simple_quad_pattern, seq, re.IGNORECASE):
        if len(match.group()) >= 4:
            matches.append({
                'position': f"{match.start()}-{match.end()-1}",
                'sequence': match.group(),
                'type': 'simple_run'
            })
    
    has_quadruplex = len(matches) > 0
    
    return {
        'has_quadruplex': has_quadruplex,
        'quadruplex_motifs': matches,
        'num_quadruplexes': len(matches),
        'problematic': has_quadruplex
    }


def analyze_primer_index_combination(primer_seq: str, index_seq: str, 
                                    analysis_params: Optional[Dict] = None) -> Dict:
    """
    Comprehensive analysis of an index-primer combination.
    
    Args:
        primer_seq: Primer sequence
        index_seq: Index barcode sequence
        analysis_params: Optional dictionary of analysis parameters
    
    Returns:
        Dictionary with all analysis results
    
    Note:
        Composite sequence is formed as index+primer (not primer+index)
    """
    if analysis_params is None:
        analysis_params = {
            'stem_cutoff': 7,
            'match_cutoff': 7,
            'mv_conc': 50.0,
            'dv_conc': 0.0,
            'dntp_conc': 0.8,
            'dna_conc': 50.0,
            'temp_c': 37.0
        }
    
    composite_seq = index_seq + primer_seq
    
    has_repeats, repeat_list = has_repeat_nucleotides(composite_seq)
    has_motifs, motif_list = has_repeated_motifs(composite_seq)
    
    thermodynamic_params = {
        'mv_conc': analysis_params.get('mv_conc', 50.0),
        'dv_conc': analysis_params.get('dv_conc', 0.0),
        'dntp_conc': analysis_params.get('dntp_conc', 0.8),
        'dna_conc': analysis_params.get('dna_conc', 50.0),
        'temp_c': analysis_params.get('temp_c', 37.0)
    }
    
    hairpin_result = check_hairpin(
        composite_seq,
        stem_cutoff=analysis_params.get('stem_cutoff', 7),
        **thermodynamic_params
    )
    
    homodimer_result = check_homodimer(composite_seq, **thermodynamic_params)
    
    # NEW ANALYSES
    gc_analysis = analyze_gc_content(composite_seq)
    tm = calculate_melting_temp(
        composite_seq,
        mv_conc=thermodynamic_params['mv_conc'],
        dv_conc=thermodynamic_params['dv_conc'],
        dntp_conc=thermodynamic_params['dntp_conc'],
        dna_conc=thermodynamic_params['dna_conc']
    )
    three_prime_analysis = analyze_three_prime_stability(composite_seq, **thermodynamic_params)
    quadruplex_analysis = detect_g_quadruplex(composite_seq)
    
    # Junction base checks (prevent homopolymer runs at index-primer boundary)
    upstream_seq = analysis_params.get('upstream_seq', None)
    junction_checks = check_junction_bases(index_seq, primer_seq, upstream_seq)
    
    return {
        'composite_sequence': composite_seq,
        'index_seq': index_seq,
        'primer_seq': primer_seq,
        'has_repeat_nucleotides': has_repeats,
        'repeat_nucleotides': repeat_list,
        'has_repeated_motifs': has_motifs,
        'repeated_motifs': motif_list,
        'hairpin': hairpin_result,
        'homodimer': homodimer_result,
        'gc_analysis': gc_analysis,
        'melting_temp': tm,
        'three_prime_stability': three_prime_analysis,
        'g_quadruplex': quadruplex_analysis,
        'junction_checks': junction_checks,
        'quality_score': calculate_quality_score({
            'has_repeats': has_repeats,
            'has_motifs': has_motifs,
            'hairpin_dg': hairpin_result['dg'],
            'homodimer_dg': homodimer_result['dg']
        })
    }


def calculate_quality_score(metrics: Dict) -> float:
    """
    Calculate a quality score (0-100) based on analysis metrics.
    Higher is better.
    """
    score = 100.0
    
    if metrics.get('has_repeats', False):
        score -= 15
    
    if metrics.get('has_motifs', False):
        score -= 10
    
    hairpin_dg = metrics.get('hairpin_dg', 0)
    if hairpin_dg < -9000:
        score -= 30
    elif hairpin_dg < -5000:
        score -= 15
    
    homodimer_dg = metrics.get('homodimer_dg', 0)
    if homodimer_dg < -9000:
        score -= 30
    elif homodimer_dg < -5000:
        score -= 15
    
    return max(0.0, score)


def calculate_min_edit_distance(index: str, all_indexes: List[str]) -> int:
    """
    Calculate minimum edit distance from an index to all other indexes.
    
    Args:
        index: The index barcode to compare
        all_indexes: List of all index barcodes in the set
    
    Returns:
        Minimum edit distance to any other index (excludes self)
    """
    if len(all_indexes) <= 1:
        return 0
    
    min_distance = float('inf')
    for other_index in all_indexes:
        if other_index != index:
            distance = Levenshtein.distance(index, other_index)
            min_distance = min(min_distance, distance)
    
    return int(min_distance) if min_distance != float('inf') else 0


def check_junction_bases(index: str, primer: str, upstream_seq: Optional[str] = None) -> Dict:
    """
    Check for problematic adjacent identical bases at primer-index junctions.
    
    Critical for preventing:
    - Homopolymer runs across junctions
    - PCR slippage
    - Sequencing errors
    - Index misassignment
    
    Args:
        index: The barcode/index sequence
        primer: The downstream primer sequence (template-specific region)
        upstream_seq: Optional upstream sequence (e.g., adapter/sequencing region)
    
    Returns:
        Dictionary with junction check results:
        - has_downstream_match: True if index 3' matches primer 5'
        - has_upstream_match: True if upstream 3' matches index 5'
        - downstream_bases: The matching bases (if any)
        - upstream_bases: The matching bases (if any)
    """
    result = {
        'has_downstream_match': False,
        'has_upstream_match': False,
        'downstream_bases': None,
        'upstream_bases': None
    }
    
    if not index or not primer:
        return result
    
    # Check downstream junction: 3' end of index vs 5' end of primer
    # Concatenation is index+primer, so junction is at len(index)
    index_3prime = index[-1]
    primer_5prime = primer[0]
    
    if index_3prime == primer_5prime:
        result['has_downstream_match'] = True
        result['downstream_bases'] = index_3prime
    
    # Check upstream junction: 3' end of upstream vs 5' end of index
    if upstream_seq:
        upstream_3prime = upstream_seq[-1]
        index_5prime = index[0]
        
        if upstream_3prime == index_5prime:
            result['has_upstream_match'] = True
            result['upstream_bases'] = upstream_3prime
    
    return result


def apply_hard_rejection_filters(fwd_results: List[Dict], rev_results: List[Dict], 
                                   heteroduplex_results: List[Dict],
                                   cross_dimer_ends_threshold: float = -9.0,
                                   cross_dimer_internal_threshold: float = -12.0,
                                   internal_min_bp_match: int = 6,
                                   hairpin_terminal_threshold: float = -2.0,
                                   hairpin_terminal_min_stem: int = 4,
                                   hairpin_internal_threshold: float = -3.5,
                                   hairpin_internal_min_stem: int = 5,
                                   three_prime_threshold: float = -4.0,
                                   gc_min: int = 30,
                                   gc_max: int = 70,
                                   reject_junction_matches: bool = True) -> Dict:
    """
    Apply hard rejection filters based on critical thresholds.
    If ANY threshold is breached, the index-pool combination is rejected.
    
    Rejection Criteria (catastrophic issues only):
    - 3'-anchored cross-pool dimer ΔG < cross_dimer_ends_threshold (default: -9.0 kcal/mol)
    - Internal cross-pool dimer ΔG < cross_dimer_internal_threshold AND ≥ internal_min_bp_match bp (default: -12.0 kcal/mol, 6 bp)
    - 3'-terminal hairpin ΔG < hairpin_terminal_threshold AND stem ≥ hairpin_terminal_min_stem bp (default: -2.0 kcal/mol, 4 bp)
    - Internal hairpin ΔG < hairpin_internal_threshold AND stem ≥ hairpin_internal_min_stem bp (default: -3.5 kcal/mol, 5 bp)
    - 3' end ΔG < three_prime_threshold (default: -4 kcal/mol, too stable causes mispriming)
    - GC content < gc_min or > gc_max (default: 30-70%, extreme composition)
    
    Note: Tm consistency is NOT a hard rejection criterion. Different primers naturally
    have different sequences and Tms when concatenated with indexes. Tm variation is
    already appropriately penalized in the soft scoring system (10% weight).
    
    Returns:
        Dictionary with 'rejected' (bool) and 'rejection_reasons' (list of strings)
    """
    rejection_reasons = []
    all_results = fwd_results + rev_results
    
    if not all_results:
        return {'rejected': False, 'rejection_reasons': []}
    
    # Check 1: Cross-pool dimer interactions (distinguish 3'-anchored vs internal)
    for het in heteroduplex_results:
        dg_kcal = het.get('dg', 0) / 1000.0
        is_anchored = het.get('is_three_prime_anchored', False)
        contiguous_bp = het.get('contiguous_bp_count', 0)
        
        if is_anchored:
            # 3'-anchored (ends) dimer
            if dg_kcal < cross_dimer_ends_threshold:
                rejection_reasons.append(f"3'-anchored cross-pool dimer too strong: {dg_kcal:.1f} kcal/mol (threshold: {cross_dimer_ends_threshold})")
                break  # Only report first violation
        else:
            # Internal (non-3'-anchored) dimer
            if dg_kcal < cross_dimer_internal_threshold and contiguous_bp >= internal_min_bp_match:
                rejection_reasons.append(f"Internal cross-pool dimer too strong: {dg_kcal:.1f} kcal/mol with {contiguous_bp} bp match (threshold: {cross_dimer_internal_threshold}, min {internal_min_bp_match} bp)")
                break  # Only report first violation
    
    # Check 2: REMOVED - Tm consistency is handled by soft scoring, not hard rejection
    # Tm variation is already penalized in the scoring system (10% weight).
    # Different primers naturally have different Tms, and this shouldn't be a hard fail.
    
    # Check 3: 3' end stability
    for r in all_results:
        three_prime = r.get('three_prime_stability', {})
        if not three_prime.get('degenerate', False):  # Only check non-degenerate
            end_dg_kcal = three_prime.get('end_dg', 0) / 1000.0
            if end_dg_kcal < three_prime_threshold:
                primer_name = r.get('primer_name', 'Unknown')
                rejection_reasons.append(f"3' end too stable ({primer_name}): {end_dg_kcal:.1f} kcal/mol (threshold: {three_prime_threshold})")
                break
    
    # Check 4: Hairpin stability (distinguish 3'-terminal vs internal)
    for r in all_results:
        hairpin = r.get('hairpin', {})
        hairpin_dg_kcal = hairpin.get('dg', 0) / 1000.0
        is_terminal = hairpin.get('is_three_prime_terminal', False)
        terminal_stem = hairpin.get('terminal_stem_length', 0)
        internal_stem = hairpin.get('internal_stem_length', 0)
        primer_name = r.get('primer_name', 'Unknown')
        
        if is_terminal:
            # 3'-terminal hairpin (most dangerous - can self-prime)
            # Use terminal_stem_length specifically for this check
            if hairpin_dg_kcal < hairpin_terminal_threshold and terminal_stem >= hairpin_terminal_min_stem:
                rejection_reasons.append(f"3'-terminal hairpin too stable ({primer_name}): {hairpin_dg_kcal:.1f} kcal/mol, {terminal_stem} bp terminal stem (threshold: {hairpin_terminal_threshold}, min {hairpin_terminal_min_stem} bp)")
                break
        else:
            # Internal hairpin (less risky but can reduce efficiency)
            # Use internal_stem_length specifically for this check
            if hairpin_dg_kcal < hairpin_internal_threshold and internal_stem >= hairpin_internal_min_stem:
                rejection_reasons.append(f"Internal hairpin too stable ({primer_name}): {hairpin_dg_kcal:.1f} kcal/mol, {internal_stem} bp internal stem (threshold: {hairpin_internal_threshold}, min {hairpin_internal_min_stem} bp)")
                break
    
    # Check 5: GC content extremes
    for r in all_results:
        gc_percent = r.get('gc_analysis', {}).get('overall_gc', 50)
        if gc_percent < gc_min or gc_percent > gc_max:
            primer_name = r.get('primer_name', 'Unknown')
            rejection_reasons.append(f"Extreme GC content ({primer_name}): {gc_percent:.1f}% (range: {gc_min}-{gc_max}%)")
            break
    
    # Check 6: Junction base matches (prevent homopolymer runs at boundaries)
    if reject_junction_matches:
        for r in all_results:
            junction = r.get('junction_checks', {})
            primer_name = r.get('primer_name', 'Unknown')
            
            if junction.get('has_downstream_match', False):
                base = junction.get('downstream_bases', '?')
                rejection_reasons.append(f"Junction homopolymer ({primer_name}): index 3' base '{base}' matches primer 5' base (creates homopolymer run at boundary)")
                break
            
            if junction.get('has_upstream_match', False):
                base = junction.get('upstream_bases', '?')
                rejection_reasons.append(f"Junction homopolymer ({primer_name}): upstream 3' base '{base}' matches index 5' base (creates homopolymer run at boundary)")
                break
    
    return {
        'rejected': len(rejection_reasons) > 0,
        'rejection_reasons': rejection_reasons
    }


def calculate_index_pool_score(fwd_results: List[Dict], rev_results: List[Dict], 
                                heteroduplex_results: List[Dict], 
                                cross_dimer_results: Optional[List[Dict]] = None,
                                cross_dimer_ends_threshold: float = -9.0,
                                cross_dimer_internal_threshold: float = -12.0,
                                internal_min_bp_match: int = 6,
                                hairpin_terminal_threshold: float = -2.0,
                                hairpin_terminal_min_stem: int = 4,
                                hairpin_internal_threshold: float = -3.5,
                                hairpin_internal_min_stem: int = 5,
                                three_prime_threshold: float = -4.0,
                                gc_min: int = 30,
                                gc_max: int = 70,
                                reject_junction_matches: bool = True) -> Dict:
    """
    Calculate comprehensive aggregate score for an index-pool combination.
    
    NEW Weighted scoring system (optimized for Nanopore sequencing):
    - Base primer quality (20%): Average quality scores of all primers
    - Pattern penalties (20%): Repeats and motifs (motifs weighted 5x heavier)
    - GC content balance (10%): Optimal range 40-60%, penalize extreme windows
    - Tm consistency (10%): Melting temperature spread across pool and F/R pairs
    - Secondary structures (15%): Hairpins + G-quadruplexes
    - 3' end stability (15%): Overly stable 3' ends cause nonspecific priming
    - Cross-pool dimers (10%): All primer-primer interactions (F-F, R-R, cross-pairs)
    
    Args:
        fwd_results: List of forward primer analysis results
        rev_results: List of reverse primer analysis results
        heteroduplex_results: List of heteroduplex analysis results (F-R pairs)
        cross_dimer_results: Optional list of all-vs-all primer dimer results
        cross_dimer_threshold: Hard rejection threshold for cross-pool dimers (kcal/mol)
        hairpin_threshold: Hard rejection threshold for hairpins (kcal/mol)
        three_prime_threshold: Hard rejection threshold for 3' stability (kcal/mol)
        gc_min: Minimum GC% for hard rejection
        gc_max: Maximum GC% for hard rejection
    
    Returns:
        Dictionary with aggregate score and comprehensive component breakdown
    """
    total_primers = len(fwd_results) + len(rev_results)
    all_results = fwd_results + rev_results
    
    if total_primers == 0:
        return {
            'overall_score': 0.0,
            'primer_quality_score': 0.0,
            'pattern_score': 0.0,
            'gc_score': 0.0,
            'tm_score': 0.0,
            'structure_score': 0.0,
            'three_prime_score': 0.0,
            'cross_dimer_score': 0.0,
            'rejected': False,
            'rejection_reasons': []
        }
    
    # HARD REJECTION FILTER - Check critical thresholds BEFORE scoring
    rejection_status = apply_hard_rejection_filters(
        fwd_results, rev_results, heteroduplex_results,
        cross_dimer_ends_threshold, cross_dimer_internal_threshold, internal_min_bp_match,
        hairpin_terminal_threshold, hairpin_terminal_min_stem,
        hairpin_internal_threshold, hairpin_internal_min_stem,
        three_prime_threshold,
        gc_min, gc_max,
        reject_junction_matches
    )
    
    # Component 1: Base primer quality (20% weight)
    all_quality_scores = [r['quality_score'] for r in all_results]
    avg_quality = sum(all_quality_scores) / len(all_quality_scores)
    primer_quality_score = avg_quality
    
    # Component 2: Pattern penalties (20% weight)
    total_repeats = sum(len(r.get('repeat_nucleotides', [])) for r in all_results)
    total_motifs = sum(len(r.get('repeated_motifs', [])) for r in all_results)
    repeat_penalty = min(20, total_repeats * 2)    # Max 20 points
    motif_penalty = min(60, total_motifs * 5)      # Max 60 points (heavy weight)
    
    # Additional penalty for indexes starting with homopolymer (e.g., AA, TT, GG, CC)
    # Check composite sequence which starts with index (format: index+primer)
    homopolymer_start_penalty = 0
    if all_results:
        first_composite = all_results[0].get('composite_sequence', '')
        if starts_with_homopolymer(first_composite, min_length=2):
            homopolymer_start_penalty = 20  # 20-point penalty for homopolymer start
    
    pattern_score = max(0, 100 - repeat_penalty - motif_penalty - homopolymer_start_penalty)
    
    # Component 3: GC content balance (10% weight)
    non_compliant_gc = sum(1 for r in all_results if not r.get('gc_analysis', {}).get('gc_compliant', True))
    total_extreme_windows = sum(r.get('gc_analysis', {}).get('num_extreme_windows', 0) for r in all_results)
    gc_penalty = (non_compliant_gc / total_primers) * 50  # 50% penalty for non-compliance
    gc_penalty += min(50, total_extreme_windows * 5)       # 5 points per extreme window (max 50)
    gc_score = max(0, 100 - gc_penalty)
    
    # Component 4: Tm consistency (10% weight)
    # Filter out invalid Tm values (-1 or 0) - don't penalize degenerate primers
    all_tms = [r.get('melting_temp', 0) for r in all_results if r.get('melting_temp', 0) > 0]
    if len(all_tms) > 1:
        tm_range = max(all_tms) - min(all_tms)
        # Penalize if spread > 3°C (ideal is ≤2°C)
        if tm_range > 3:
            tm_penalty = min(100, (tm_range - 3) * 20)  # 20 points per degree over 3°C
        else:
            tm_penalty = 0
        
        # Also check F/R pair Tm differences
        if fwd_results and rev_results:
            fwd_tms = [r.get('melting_temp', 0) for r in fwd_results if r.get('melting_temp', 0) > 0]
            rev_tms = [r.get('melting_temp', 0) for r in rev_results if r.get('melting_temp', 0) > 0]
            if fwd_tms and rev_tms:
                avg_fwd_tm = sum(fwd_tms) / len(fwd_tms)
                avg_rev_tm = sum(rev_tms) / len(rev_tms)
                pair_diff = abs(avg_fwd_tm - avg_rev_tm)
                if pair_diff > 2:
                    tm_penalty += min(50, (pair_diff - 2) * 15)  # Additional penalty for F/R mismatch
    elif len(all_tms) == 0:
        # No valid Tm values - likely all degenerate primers, give neutral score
        tm_penalty = 0  # Don't penalize missing Tm data
    else:
        tm_penalty = 0  # Only one valid Tm, can't assess consistency
    tm_score = max(0, 100 - tm_penalty)
    
    # Component 5: Secondary structures - hairpins + G-quadruplexes (15% weight)
    # Enhanced hairpin scoring with warning and acceptable zones for 3'-terminal and internal
    # 3'-terminal: Hard reject ≤-2.0 (≥4bp stem), Warning -1.0 to -2.0, Acceptable >-1.0
    # Internal: Hard reject ≤-3.5 (≥5bp stem), Warning -2.0 to -3.5, Acceptable >-2.0
    
    hairpin_hard_reject_count = 0
    hairpin_warning_count = 0
    
    for r in all_results:
        hairpin = r.get('hairpin', {})
        dg_kcal = hairpin.get('dg', 0) / 1000.0
        is_terminal = hairpin.get('is_three_prime_terminal', False)
        terminal_stem = hairpin.get('terminal_stem_length', 0)
        internal_stem = hairpin.get('internal_stem_length', 0)
        
        if is_terminal:
            # 3'-terminal hairpin scoring - use terminal_stem_length
            if dg_kcal <= hairpin_terminal_threshold and terminal_stem >= hairpin_terminal_min_stem:
                hairpin_hard_reject_count += 1
            elif -1.0 <= dg_kcal < hairpin_terminal_threshold:
                hairpin_warning_count += 1
            # > -1.0 is acceptable, no penalty
        else:
            # Internal hairpin scoring - use internal_stem_length
            if dg_kcal <= hairpin_internal_threshold and internal_stem >= hairpin_internal_min_stem:
                hairpin_hard_reject_count += 1
            elif -2.0 <= dg_kcal < hairpin_internal_threshold:
                hairpin_warning_count += 1
            # > -2.0 is acceptable, no penalty
    
    # Hairpin penalty: hard rejects = 100 points, warnings = 50 points
    hairpin_penalty = ((hairpin_hard_reject_count * 100) + (hairpin_warning_count * 50)) / total_primers
    
    # Count problematic hairpins for reporting
    problematic_hairpins = sum(1 for r in all_results if r.get('hairpin', {}).get('problematic', False))
    
    # G-quadruplex penalty (unchanged)
    problematic_quads = sum(1 for r in all_results if r.get('g_quadruplex', {}).get('problematic', False))
    quad_penalty = (problematic_quads / total_primers) * 40  # 40% for quads
    
    structure_score = max(0, 100 - hairpin_penalty - quad_penalty)
    
    # Component 6: 3' end stability (15% weight)
    # Only count non-degenerate primers for 3' stability assessment
    non_degen_primers = sum(1 for r in all_results if not r.get('three_prime_stability', {}).get('degenerate', False))
    if non_degen_primers > 0:
        problematic_three_prime = sum(1 for r in all_results if r.get('three_prime_stability', {}).get('problematic', False))
        three_prime_penalty = (problematic_three_prime / non_degen_primers) * 100
        three_prime_score = max(0, 100 - three_prime_penalty)
    else:
        # All primers are degenerate - give neutral score
        problematic_three_prime = 0
        three_prime_score = 100.0
    
    # Component 7: Cross-pool dimers (10% weight) - all F-F, R-R, and heteroduplexes
    # Enhanced scoring with warning and acceptable zones for 3'-anchored and internal dimers
    # 3'-anchored (ends): Hard reject ≤-9.0, Warning -7.0 to -9.0, Acceptable >-7.0
    # Internal: Hard reject ≤-12.0 AND ≥6bp, Warning -9.0 to -12.0, Acceptable >-9.0
    
    cross_dimer_penalty = 0.0
    if cross_dimer_results:
        dimer_results_to_score = cross_dimer_results
    elif heteroduplex_results:
        dimer_results_to_score = heteroduplex_results
    else:
        dimer_results_to_score = []
    
    if dimer_results_to_score:
        total_dimers = len(dimer_results_to_score)
        hard_reject_count = 0
        warning_count = 0
        
        for r in dimer_results_to_score:
            dg_kcal = r.get('dg', 0) / 1000.0
            is_anchored = r.get('is_three_prime_anchored', False)
            contiguous_bp = r.get('contiguous_bp_count', 0)
            
            if is_anchored:
                # 3'-anchored (ends) dimer scoring
                if dg_kcal <= cross_dimer_ends_threshold:
                    hard_reject_count += 1
                elif -7.0 <= dg_kcal < cross_dimer_ends_threshold:
                    warning_count += 1
                # > -7.0 is acceptable, no penalty
            else:
                # Internal (non-3'-anchored) dimer scoring
                if dg_kcal <= cross_dimer_internal_threshold and contiguous_bp >= internal_min_bp_match:
                    hard_reject_count += 1
                elif -9.0 <= dg_kcal < cross_dimer_internal_threshold:
                    warning_count += 1
                # > -9.0 is acceptable, no penalty
        
        # Penalty calculation: hard rejects = 100 points, warnings = 50 points
        cross_dimer_penalty = ((hard_reject_count * 100) + (warning_count * 50)) / total_dimers
        cross_dimer_score = max(0, 100 - cross_dimer_penalty)
    else:
        cross_dimer_score = 100.0
    
    # Calculate weighted overall score
    overall_score = (
        primer_quality_score * 0.20 +
        pattern_score * 0.20 +
        gc_score * 0.10 +
        tm_score * 0.10 +
        structure_score * 0.15 +
        three_prime_score * 0.15 +
        cross_dimer_score * 0.10
    )
    
    # If rejected, force overall score to 0 to ensure it ranks last
    if rejection_status['rejected']:
        overall_score = 0.0
    
    return {
        'overall_score': round(overall_score, 1),
        'primer_quality_score': round(primer_quality_score, 1),
        'pattern_score': round(pattern_score, 1),
        'gc_score': round(gc_score, 1),
        'tm_score': round(tm_score, 1),
        'structure_score': round(structure_score, 1),
        'three_prime_score': round(three_prime_score, 1),
        'cross_dimer_score': round(cross_dimer_score, 1),
        'total_repeats': total_repeats,
        'total_motifs': total_motifs,
        'non_compliant_gc': non_compliant_gc,
        'total_extreme_windows': total_extreme_windows,
        'tm_range': max(all_tms) - min(all_tms) if len(all_tms) > 1 else 0,
        'problematic_hairpins': problematic_hairpins,
        'problematic_quadruplexes': problematic_quads,
        'problematic_three_prime': problematic_three_prime,
        'problematic_cross_dimers': len([r for r in (cross_dimer_results or heteroduplex_results or []) if r.get('problematic', False)]),
        'total_primers': total_primers,
        'rejected': rejection_status['rejected'],
        'rejection_reasons': rejection_status['rejection_reasons']
    }


def precompute_primer_interactions(forward_primers: List[Dict], reverse_primers: List[Dict], 
                                    analysis_params: Dict) -> List[Dict]:
    """
    Precompute all primer-primer heteroduplex interactions (does NOT depend on index).
    This eliminates redundant primer3 calls across all indexes.
    
    Args:
        forward_primers: List of forward primer dicts with 'Sequence' and 'Name'
        reverse_primers: List of reverse primer dicts with 'Sequence' and 'Name'
        analysis_params: Analysis parameters for heteroduplex calculation
    
    Returns:
        List of heteroduplex results for all F×R combinations
    """
    heteroduplex_results = []
    for fwd_primer in forward_primers:
        for rev_primer in reverse_primers:
            # NOTE: Heteroduplex is calculated on PRIMERS ONLY (no index yet)
            # The worker will prepend the index when evaluating each combination
            heteroduplex_results.append({
                'fwd_name': fwd_primer['Name'],
                'rev_name': rev_primer['Name'],
                'fwd_seq': fwd_primer['Sequence'],
                'rev_seq': rev_primer['Sequence']
            })
    
    return heteroduplex_results


def build_core_index_sets(ranked_results: List[Dict], num_forward: int = 20, num_reverse: int = 20) -> Dict:
    """
    Select top-scoring indexes and assign them to forward and reverse primer cohorts.
    
    Args:
        ranked_results: List of index analysis results sorted by score (best first)
        num_forward: Number of indexes to assign to forward primers
        num_reverse: Number of indexes to assign to reverse primers
    
    Returns:
        Dictionary with 'forward_indexes', 'reverse_indexes', and 'alternates'
    """
    if len(ranked_results) < num_forward + num_reverse:
        raise ValueError(f"Need at least {num_forward + num_reverse} indexes, got {len(ranked_results)}")
    
    core_forward = ranked_results[:num_forward]
    core_reverse = ranked_results[num_forward:num_forward + num_reverse]
    alternates = ranked_results[num_forward + num_reverse:]
    
    return {
        'forward_indexes': core_forward,
        'reverse_indexes': core_reverse,
        'alternates': alternates,
        'num_forward': num_forward,
        'num_reverse': num_reverse
    }


def compute_pairwise_compatibility(indexes: List[str], primer_seqs: List[str], 
                                   interaction_type: str = 'heteroduplex') -> List[Dict]:
    """
    Compute pairwise compatibility matrix for index-primer combinations.
    
    Args:
        indexes: List of index sequences
        primer_seqs: List of primer sequences
        interaction_type: 'homodimer' for same-type interactions, 'heteroduplex' for cross-type
    
    Returns:
        List of interaction results with problematic interactions flagged
    """
    results = []
    
    for i, idx1 in enumerate(indexes):
        for j, primer1 in enumerate(primer_seqs):
            seq1 = idx1 + primer1
            
            for k, idx2 in enumerate(indexes):
                if interaction_type == 'homodimer' and k <= i:
                    continue  # Skip duplicate pairs and self-interactions
                
                for m, primer2 in enumerate(primer_seqs):
                    if interaction_type == 'homodimer' and k == i and m <= j:
                        continue
                    
                    seq2 = idx2 + primer2
                    
                    if interaction_type == 'heteroduplex':
                        het_result = check_heteroduplex(seq1, seq2)
                        results.append({
                            'index1': idx1,
                            'index2': idx2,
                            'primer1': primer1,
                            'primer2': primer2,
                            'dg': het_result['dg'],
                            'problematic': het_result['problematic'],
                            'type': 'heteroduplex'
                        })
                    else:
                        # For homodimer-like interactions between same-type primers
                        het_result = check_heteroduplex(seq1, seq2)
                        results.append({
                            'index1': idx1,
                            'index2': idx2,
                            'primer1': primer1,
                            'primer2': primer2,
                            'dg': het_result['dg'],
                            'problematic': het_result['problematic'],
                            'type': 'cross_dimer'
                        })
    
    return results


def evaluate_core_set_compatibility(core_sets: Dict, fwd_primers: List[Dict], 
                                    rev_primers: List[Dict]) -> Dict:
    """
    Evaluate comprehensive compatibility of core index sets with their primer pools.
    
    Args:
        core_sets: Output from build_core_index_sets
        fwd_primers: List of forward primer dicts with 'sequence' key
        rev_primers: List of reverse primer dicts with 'sequence' key
    
    Returns:
        Dictionary with F-F, R-R, and F-R compatibility matrices and statistics
    """
    fwd_indexes = [r['index'] for r in core_sets['forward_indexes']]
    rev_indexes = [r['index'] for r in core_sets['reverse_indexes']]
    fwd_seqs = [p['sequence'] for p in fwd_primers]
    rev_seqs = [p['sequence'] for p in rev_primers]
    
    # Compute F-F interactions
    ff_interactions = compute_pairwise_compatibility(fwd_indexes, fwd_seqs, 'cross_dimer')
    ff_problematic = [r for r in ff_interactions if r['problematic']]
    
    # Compute R-R interactions
    rr_interactions = compute_pairwise_compatibility(rev_indexes, rev_seqs, 'cross_dimer')
    rr_problematic = [r for r in rr_interactions if r['problematic']]
    
    # Compute F-R interactions
    fr_interactions = []
    for f_idx in fwd_indexes:
        for f_primer in fwd_seqs:
            f_seq = f_idx + f_primer
            for r_idx in rev_indexes:
                for r_primer in rev_seqs:
                    r_seq = r_idx + r_primer
                    het_result = check_heteroduplex(f_seq, r_seq)
                    fr_interactions.append({
                        'fwd_index': f_idx,
                        'rev_index': r_idx,
                        'fwd_primer': f_primer,
                        'rev_primer': r_primer,
                        'dg': het_result['dg'],
                        'problematic': het_result['problematic'],
                        'type': 'heteroduplex'
                    })
    
    fr_problematic = [r for r in fr_interactions if r['problematic']]
    
    return {
        'ff_interactions': ff_interactions,
        'ff_problematic': ff_problematic,
        'ff_problematic_rate': len(ff_problematic) / len(ff_interactions) if ff_interactions else 0,
        'rr_interactions': rr_interactions,
        'rr_problematic': rr_problematic,
        'rr_problematic_rate': len(rr_problematic) / len(rr_interactions) if rr_interactions else 0,
        'fr_interactions': fr_interactions,
        'fr_problematic': fr_problematic,
        'fr_problematic_rate': len(fr_problematic) / len(fr_interactions) if fr_interactions else 0,
        'total_interactions': len(ff_interactions) + len(rr_interactions) + len(fr_interactions),
        'total_problematic': len(ff_problematic) + len(rr_problematic) + len(fr_problematic)
    }


def evaluate_alternate_replacements(core_sets: Dict, fwd_primers: List[Dict], 
                                    rev_primers: List[Dict], num_alternates: int = 10) -> List[Dict]:
    """
    Evaluate if alternate indexes could replace core set members to improve overall quality.
    
    Args:
        core_sets: Output from build_core_index_sets
        fwd_primers: List of forward primer dicts
        rev_primers: List of reverse primer dicts
        num_alternates: Number of alternate indexes to test
    
    Returns:
        List of replacement recommendations with justifications
    """
    recommendations = []
    
    alternates_to_test = core_sets['alternates'][:num_alternates]
    
    # Test each alternate as potential replacement for forward indexes
    for alt in alternates_to_test:
        alt_index = alt['index']
        alt_score = alt['score_data']['overall_score']
        
        # Find weakest forward index
        fwd_indexes = core_sets['forward_indexes']
        weakest_fwd = min(fwd_indexes, key=lambda x: x['score_data']['overall_score'])
        weakest_fwd_score = weakest_fwd['score_data']['overall_score']
        
        if alt_score > weakest_fwd_score:
            # Alternate has better individual score - recommend testing
            recommendations.append({
                'alternate_index': alt_index,
                'alternate_score': alt_score,
                'replace_index': weakest_fwd['index'],
                'replace_score': weakest_fwd_score,
                'cohort': 'forward',
                'score_improvement': alt_score - weakest_fwd_score,
                'justification': f"Alternate index {alt_index} scores {alt_score:.1f} vs current {weakest_fwd['index']} at {weakest_fwd_score:.1f}"
            })
    
    # Test each alternate as potential replacement for reverse indexes
    for alt in alternates_to_test:
        alt_index = alt['index']
        alt_score = alt['score_data']['overall_score']
        
        # Find weakest reverse index
        rev_indexes = core_sets['reverse_indexes']
        weakest_rev = min(rev_indexes, key=lambda x: x['score_data']['overall_score'])
        weakest_rev_score = weakest_rev['score_data']['overall_score']
        
        if alt_score > weakest_rev_score:
            recommendations.append({
                'alternate_index': alt_index,
                'alternate_score': alt_score,
                'replace_index': weakest_rev['index'],
                'replace_score': weakest_rev_score,
                'cohort': 'reverse',
                'score_improvement': alt_score - weakest_rev_score,
                'justification': f"Alternate index {alt_index} scores {alt_score:.1f} vs current {weakest_rev['index']} at {weakest_rev_score:.1f}"
            })
    
    # Sort by score improvement
    recommendations.sort(key=lambda x: x['score_improvement'], reverse=True)
    
    return recommendations


def analyze_pool_qc(primers: List[Dict], target_tm: float = 60.0) -> Dict:
    """
    Comprehensive QC analysis of primer pool WITHOUT indexes.
    First-pass quality check before multiplex analysis.
    
    Args:
        primers: List of primer dicts with 'sequence', 'name', 'type' keys
        target_tm: Target melting temperature (default 60°C)
    
    Returns:
        Dictionary with component scores, flags, and per-primer results
    """
    import statistics
    import math
    
    primer_results = []
    all_tms = []
    all_gcs = []
    
    # Analyze each primer individually
    for primer in primers:
        seq = primer['sequence']
        name = primer['name']
        
        # Calculate Tm
        tm = calculate_melting_temp(seq)
        if tm > 0:
            all_tms.append(tm)
        
        # GC content
        gc_analysis = analyze_gc_content(seq)
        all_gcs.append(gc_analysis['overall_gc'])
        
        # 3' end stability
        three_prime = analyze_three_prime_stability(seq)
        three_prime_dg = three_prime.get('end_dg', 0.0) / 1000.0  # Convert to kcal/mol
        
        # Secondary structures
        hairpin = check_hairpin(seq)
        hairpin_dg = hairpin.get('dg', 0.0) / 1000.0  # Convert to kcal/mol
        
        g_quad = detect_g_quadruplex(seq)
        
        # Pattern penalties
        palindromes = detect_palindromes(seq)
        has_repeats, repeats = has_repeat_nucleotides(seq)
        has_motifs, motifs = has_repeated_motifs(seq)
        
        primer_results.append({
            'name': name,
            'sequence': seq,
            'type': primer.get('type', 'Unknown'),
            'tm': tm,
            'gc': gc_analysis['overall_gc'],
            'three_prime_dg': three_prime_dg,
            'hairpin_dg': hairpin_dg,
            'has_quad': g_quad.get('has_quadruplex', False),
            'palindromes': palindromes,
            'repeats': repeats,
            'motifs': motifs,
            'length': len(seq)
        })
    
    # Component 1: Tm consistency (22%)
    tm_score, tm_flags, calculated_target_tm = score_tm_consistency(primer_results, all_tms, target_tm)
    
    # Component 2: 3' end stability (20%)
    three_prime_score, three_prime_flags = score_three_prime_stability(primer_results)
    
    # Component 3: Cross-pool dimers (20%)
    dimer_score, dimer_flags = score_cross_pool_dimers(primers)
    
    # Component 4: Secondary structures (12%)
    structure_score, structure_flags = score_secondary_structures(primer_results)
    
    # Component 5: GC content balance (10%)
    gc_score, gc_flags = score_gc_balance(primer_results, all_gcs)
    
    # Component 6: Pattern penalties (8%)
    pattern_score, pattern_flags = score_pattern_penalties(primer_results)
    
    # Calculate overall score (normalize weights to sum to 1.0)
    # Weights: Tm 22%, 3' 20%, Dimers 20%, Structures 12%, GC 10%, Patterns 8%
    # Total = 92%, normalize by dividing by 0.92
    overall_score = (
        tm_score * 0.22 +
        three_prime_score * 0.20 +
        dimer_score * 0.20 +
        structure_score * 0.12 +
        gc_score * 0.10 +
        pattern_score * 0.08
    ) / 0.92 * 100  # Normalize and scale to 0-100
    
    return {
        'overall_score': round(overall_score, 1),
        'tm_score': round(tm_score * 100, 1),
        'three_prime_score': round(three_prime_score * 100, 1),
        'dimer_score': round(dimer_score * 100, 1),
        'structure_score': round(structure_score * 100, 1),
        'gc_score': round(gc_score * 100, 1),
        'pattern_score': round(pattern_score * 100, 1),
        'tm_flags': tm_flags,
        'three_prime_flags': three_prime_flags,
        'dimer_flags': dimer_flags,
        'structure_flags': structure_flags,
        'gc_flags': gc_flags,
        'pattern_flags': pattern_flags,
        'primer_results': primer_results,
        'num_primers': len(primers),
        'target_tm': round(calculated_target_tm, 1)
    }


def score_tm_consistency(primer_results: List[Dict], all_tms: List[float], target_tm: Optional[float] = None) -> tuple:
    """Score Tm consistency (22% weight). If target_tm is None, uses pool mean."""
    import statistics
    
    if not all_tms:
        return 0.0, ["No valid Tm values calculated"], 0.0
    
    # Use pool mean as target if not specified
    if target_tm is None:
        target_tm = statistics.mean(all_tms)
    
    flags = []
    primer_scores = []
    
    for p in primer_results:
        tm = p['tm']
        if tm <= 0:
            primer_scores.append(0.0)
            continue
        
        deviation = abs(tm - target_tm)
        
        # Full score within ±2°C, linear down to 0 at ±2°C
        s_i = max(0, 1 - deviation / 2.0)
        
        # Heavy penalty for >±3°C
        if deviation > 3.0:
            s_i = min(s_i, 0.2)
            flags.append(f"{p['name']}: Tm {tm:.1f}°C is {deviation:.1f}°C from pool mean ({target_tm:.1f}°C)")
        
        primer_scores.append(s_i)
    
    # Calculate SD bonus
    if len(all_tms) > 1:
        tm_sd = statistics.stdev(all_tms)
        sd_bonus = max(0, 1 - tm_sd / 1.5)
    else:
        tm_sd = 0
        sd_bonus = 1.0
    
    mean_score = sum(primer_scores) / len(primer_scores) if primer_scores else 0
    final_score = mean_score * sd_bonus
    
    if tm_sd > 2.0:
        flags.append(f"Pool Tm SD ({tm_sd:.1f}°C) is high - aim for <1.5°C")
    
    return final_score, flags, target_tm


def score_three_prime_stability(primer_results: List[Dict]) -> tuple:
    """Score 3' end stability (20% weight). Target: -1 to -3.5 kcal/mol."""
    flags = []
    primer_scores = []
    
    for p in primer_results:
        dg = p['three_prime_dg']
        
        # Target window: -3.5 to -1.0 kcal/mol
        if -3.5 <= dg <= -1.0:
            s_i = 1.0
        elif dg < -4.0:
            # Too stable
            s_i = max(0, 1 - (abs(dg) - 3.5) / 1.5)
            flags.append(f"{p['name']}: 3' end too stable ({dg:.2f} kcal/mol)")
        elif dg > -1.0:
            # Too loose
            s_i = max(0, 1 - (-1.0 - dg) / 1.0)
        else:
            s_i = max(0, 1 - (abs(dg) - 3.5) / 1.5)
        
        primer_scores.append(s_i)
        
        # Check for 3' runs
        seq_3prime = p['sequence'][-4:]
        if 'GGG' in seq_3prime or 'CCCC' in seq_3prime:
            flags.append(f"{p['name']}: 3' end has problematic runs (GGG/CCCC)")
    
    mean_score = sum(primer_scores) / len(primer_scores) if primer_scores else 0
    return mean_score, flags


def score_cross_pool_dimers(primers: List[Dict]) -> tuple:
    """Score cross-pool heterodimers (20% weight)."""
    flags = []
    worst_dg = 0.0
    primer_worst_dgs = {}
    
    # Calculate pairwise heterodimers
    for i, p1 in enumerate(primers):
        worst_for_p1 = 0.0
        for j, p2 in enumerate(primers):
            if i == j:
                continue
            
            het = check_heteroduplex(p1['sequence'], p2['sequence'])
            dg_kcal = het['dg'] / 1000.0
            
            if dg_kcal < worst_for_p1:
                worst_for_p1 = dg_kcal
            if dg_kcal < worst_dg:
                worst_dg = dg_kcal
            
            if dg_kcal < -8.0:
                flags.append(f"{p1['name']} × {p2['name']}: Strong dimer ({dg_kcal:.1f} kcal/mol)")
        
        primer_worst_dgs[p1['name']] = worst_for_p1
    
    # Score each primer
    primer_scores = []
    for p in primers:
        dg_worst = primer_worst_dgs.get(p['name'], 0.0)
        # Full score near -5 (weak), 0 near -9 (strong)
        s_i = max(0, min(1, (dg_worst + 9) / 4))
        primer_scores.append(s_i)
    
    # Global worst score
    s_global = max(0, min(1, (worst_dg + 9) / 4))
    
    mean_score = sum(primer_scores) / len(primer_scores) if primer_scores else 0
    final_score = min(mean_score, s_global)
    
    return final_score, flags


def score_secondary_structures(primer_results: List[Dict]) -> tuple:
    """Score secondary structures (12% weight)."""
    flags = []
    primer_scores = []
    
    for p in primer_results:
        hairpin_dg = p['hairpin_dg']
        has_quad = p['has_quad']
        
        # Hairpin scoring
        if hairpin_dg >= -2.0:
            s_h = 1.0
        else:
            s_h = max(0, 1 - (2 - abs(hairpin_dg)) / 2)
            if hairpin_dg < -3.0:
                flags.append(f"{p['name']}: Strong hairpin ({hairpin_dg:.1f} kcal/mol)")
        
        # G-quad penalty
        s_q = 0.7 if has_quad else 1.0
        if has_quad:
            flags.append(f"{p['name']}: G-quadruplex motif detected")
        
        s_i = s_h * s_q
        primer_scores.append(s_i)
    
    mean_score = sum(primer_scores) / len(primer_scores) if primer_scores else 0
    return mean_score, flags


def score_gc_balance(primer_results: List[Dict], all_gcs: List[float]) -> tuple:
    """Score GC content balance (10% weight)."""
    import statistics
    
    flags = []
    primer_scores = []
    
    for p in primer_results:
        gc = p['gc']
        # Full score at 50%, linear down to 0 at 30% or 70%
        s_i = max(0, 1 - abs(gc - 50) / 20)
        
        if gc < 30 or gc > 70:
            flags.append(f"{p['name']}: Extreme GC content ({gc:.1f}%)")
        
        primer_scores.append(s_i)
    
    # SD bonus
    if len(all_gcs) > 1:
        gc_sd = statistics.stdev(all_gcs)
        sd_bonus = max(0, 1 - gc_sd / 10.0)
    else:
        gc_sd = 0
        sd_bonus = 1.0
    
    mean_score = sum(primer_scores) / len(primer_scores) if primer_scores else 0
    final_score = mean_score * sd_bonus
    
    return final_score, flags


def score_pattern_penalties(primer_results: List[Dict]) -> tuple:
    """Score pattern penalties (8% weight)."""
    flags = []
    primer_scores = []
    
    for p in primer_results:
        score = 1.0
        
        # Palindromes
        num_palindromes = len(p['palindromes'])
        if num_palindromes > 0:
            palindrome_penalty = min(0.4, num_palindromes * 0.2)
            score -= palindrome_penalty
            flags.append(f"{p['name']}: {num_palindromes} palindrome(s) detected")
        
        # Repeats and motifs
        num_repeats = len(p['repeats'])
        num_motifs = len(p['motifs'])
        if num_repeats > 2:
            repeat_penalty = min(0.4, (num_repeats - 2) * 0.2)
            score -= repeat_penalty
        if num_motifs > 1:
            motif_penalty = min(0.4, (num_motifs - 1) * 0.2)
            score -= motif_penalty
            flags.append(f"{p['name']}: {num_motifs} tandem repeat motif(s)")
        
        primer_scores.append(max(0, score))
    
    mean_score = sum(primer_scores) / len(primer_scores) if primer_scores else 0
    return mean_score, flags


def score_base_quality(primer_results: List[Dict]) -> tuple:
    """Score base primer quality (8% weight)."""
    flags = []
    primer_scores = []
    
    for p in primer_results:
        score = 1.0
        
        # Length check (target 20-26 nt)
        length = p['length']
        if 20 <= length <= 26:
            length_score = 1.0
        elif length < 18 or length > 30:
            length_score = 0.3
            flags.append(f"{p['name']}: Length ({length} nt) outside recommended range (20-26)")
        else:
            # Taper outside ideal range
            if length < 20:
                length_score = 0.5 + (length - 18) * 0.25
            else:
                length_score = 0.5 + (30 - length) * 0.125
        
        score = length_score
        primer_scores.append(score)
    
    mean_score = sum(primer_scores) / len(primer_scores) if primer_scores else 0
    return mean_score, flags


def detect_palindromes(seq: str, min_length: int = 6) -> List[str]:
    """Detect palindromic sequences ≥ min_length."""
    palindromes = []
    seq_upper = seq.upper()
    
    for i in range(len(seq) - min_length + 1):
        for length in range(min_length, min(len(seq) - i + 1, 12)):  # Max 12 nt palindromes
            subseq = seq_upper[i:i+length]
            rev_comp = reverse_complement(subseq)
            if subseq == rev_comp:
                palindromes.append(subseq)
    
    return list(set(palindromes))  # Unique palindromes
