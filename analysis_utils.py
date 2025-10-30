import re
from typing import List, Dict, Tuple, Optional
import primer3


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
    
    Returns:
        Tuple of (has_motifs, list of motif positions)
    """
    motifs = []
    
    for i in range(len(seq) - 3):
        two_bp = seq[i:i+2]
        next_two_bp = seq[i+2:i+4]
        if two_bp == next_two_bp:
            motif_str = two_bp + next_two_bp
            if i == 0 or seq[i-2:i] != two_bp:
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
    Comprehensive analysis of a primer-index combination.
    
    Args:
        primer_seq: Primer sequence
        index_seq: Index barcode sequence
        analysis_params: Optional dictionary of analysis parameters
    
    Returns:
        Dictionary with all analysis results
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
    
    composite_seq = primer_seq + index_seq
    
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
