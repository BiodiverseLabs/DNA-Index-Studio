import re
from typing import List, Dict, Tuple, Optional
import primer3
import Levenshtein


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


def check_hairpin(seq: str, stem_cutoff: int = 7, mv_conc: float = 50.0, 
                 dv_conc: float = 0.0, dntp_conc: float = 0.8, 
                 dna_conc: float = 50.0, temp_c: float = 37.0) -> Dict:
    """
    Check if sequence can form intramolecular hairpins.
    
    Args:
        seq: DNA sequence
        stem_cutoff: Minimum stem length for hairpin detection (default 7 bp)
        mv_conc: Monovalent cation concentration in mM
        dv_conc: Divalent cation concentration in mM
        dntp_conc: dNTP concentration in mM
        dna_conc: DNA concentration in nM
        temp_c: Temperature in Celsius
    
    Returns:
        Dictionary with hairpin analysis results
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
        
        if has_hairpin and hasattr(result, 'ascii_structure_lines'):
            structure = '\n'.join([line.split('\t')[1] if '\t' in line else line 
                                  for line in result.ascii_structure_lines])
        else:
            structure = "No structure"
        
        return {
            'has_hairpin': has_hairpin,
            'tm': result.tm if result.structure_found else 0.0,
            'dg': result.dg if result.structure_found else 0.0,
            'dh': result.dh if result.structure_found else 0.0,
            'ds': result.ds if result.structure_found else 0.0,
            'structure': structure,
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
            'problematic': False
        }


def check_heteroduplex(seq1: str, seq2: str, match_cutoff: int = 7,
                      mv_conc: float = 50.0, dv_conc: float = 0.0, 
                      dntp_conc: float = 0.8, dna_conc: float = 50.0, 
                      temp_c: float = 37.0) -> Dict:
    """
    Check if two sequences can form heteroduplexes.
    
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
        Dictionary with heteroduplex analysis results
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
        
        if has_heteroduplex and hasattr(result, 'ascii_structure_lines'):
            structure = '\n'.join([line.split('\t')[1] if '\t' in line else line 
                                  for line in result.ascii_structure_lines])
        else:
            structure = "No structure"
        
        return {
            'has_heteroduplex': has_heteroduplex,
            'tm': result.tm if result.structure_found else 0.0,
            'dg': result.dg if result.structure_found else 0.0,
            'dh': result.dh if result.structure_found else 0.0,
            'ds': result.ds if result.structure_found else 0.0,
            'structure': structure,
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
    
    return {
        'composite_sequence': composite_seq,
        'has_repeat_nucleotides': has_repeats,
        'repeat_nucleotides': repeat_list,
        'has_repeated_motifs': has_motifs,
        'repeated_motifs': motif_list,
        'hairpin': hairpin_result,
        'homodimer': homodimer_result,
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


def calculate_index_pool_score(fwd_results: List[Dict], rev_results: List[Dict], 
                                heteroduplex_results: List[Dict]) -> Dict:
    """
    Calculate an aggregate score for an index-pool combination.
    
    Weighted scoring system:
    - Individual primer quality (30%): Average quality scores of all primers
    - Repeats and motifs (30%): Penalty for problematic patterns (motifs weighted MUCH more heavily)
    - Hairpin formation (20%): Penalty for strong hairpins
    - Homodimer formation (10%): Penalty for self-dimerization
    - Heteroduplex formation (10%): Penalty for cross-hybridization
    
    Args:
        fwd_results: List of forward primer analysis results
        rev_results: List of reverse primer analysis results
        heteroduplex_results: List of heteroduplex analysis results
    
    Returns:
        Dictionary with aggregate score and component breakdown
    """
    total_primers = len(fwd_results) + len(rev_results)
    
    if total_primers == 0:
        return {
            'overall_score': 0.0,
            'primer_quality_score': 0.0,
            'pattern_score': 0.0,
            'hairpin_score': 0.0,
            'homodimer_score': 0.0,
            'heteroduplex_score': 0.0,
            'total_repeats': 0,
            'total_motifs': 0,
            'problematic_hairpins': 0,
            'problematic_homodimers': 0,
            'problematic_heteroduplexes': 0
        }
    
    # Component 1: Average primer quality (30% weight)
    all_quality_scores = [r['quality_score'] for r in fwd_results + rev_results]
    avg_quality = sum(all_quality_scores) / len(all_quality_scores)
    primer_quality_score = avg_quality
    
    # Component 2: Pattern issues - Repeats and Motifs (30% weight)
    total_repeats = sum(len(r.get('repeat_nucleotides', [])) for r in fwd_results + rev_results)
    total_motifs = sum(len(r.get('repeated_motifs', [])) for r in fwd_results + rev_results)
    
    # Penalize based on frequency (motifs weighted MUCH more heavily)
    repeat_penalty = min(20, total_repeats * 2)    # Max 20 point penalty
    motif_penalty = min(60, total_motifs * 5)      # Max 60 point penalty (HEAVY weight)
    pattern_score = 100 - repeat_penalty - motif_penalty
    
    # Component 3: Hairpin formation (20% weight)
    problematic_hairpins = sum(1 for r in fwd_results + rev_results if r['hairpin']['problematic'])
    hairpin_penalty = (problematic_hairpins / total_primers) * 100
    hairpin_score = 100 - hairpin_penalty
    
    # Component 4: Homodimer formation (10% weight)
    problematic_homodimers = sum(1 for r in fwd_results + rev_results if r['homodimer']['problematic'])
    homodimer_penalty = (problematic_homodimers / total_primers) * 100
    homodimer_score = 100 - homodimer_penalty
    
    # Component 5: Heteroduplex formation (10% weight)
    if heteroduplex_results:
        problematic_heteroduplexes = sum(1 for r in heteroduplex_results if r['problematic'])
        heteroduplex_penalty = (problematic_heteroduplexes / len(heteroduplex_results)) * 100
        heteroduplex_score = 100 - heteroduplex_penalty
    else:
        problematic_heteroduplexes = 0
        heteroduplex_score = 100.0
    
    # Calculate weighted overall score
    overall_score = (
        primer_quality_score * 0.30 +
        pattern_score * 0.30 +
        hairpin_score * 0.20 +
        homodimer_score * 0.10 +
        heteroduplex_score * 0.10
    )
    
    return {
        'overall_score': round(overall_score, 1),
        'primer_quality_score': round(primer_quality_score, 1),
        'pattern_score': round(pattern_score, 1),
        'hairpin_score': round(hairpin_score, 1),
        'homodimer_score': round(homodimer_score, 1),
        'heteroduplex_score': round(heteroduplex_score, 1),
        'total_repeats': total_repeats,
        'total_motifs': total_motifs,
        'problematic_hairpins': problematic_hairpins,
        'problematic_homodimers': problematic_homodimers,
        'problematic_heteroduplexes': problematic_heteroduplexes,
        'total_primers': total_primers
    }
