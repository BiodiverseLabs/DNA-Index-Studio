import itertools
import multiprocessing as mp
from typing import List, Tuple, Set, Optional
import Levenshtein
from functools import partial


def reverse_complement(seq: str) -> str:
    """Return the reverse complement of a DNA sequence."""
    complement = {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G'}
    return ''.join(complement.get(base, base) for base in reversed(seq))


def gc_content(seq: str) -> float:
    """Calculate GC content of a sequence."""
    gc_count = seq.count('G') + seq.count('C')
    return gc_count / len(seq) if len(seq) > 0 else 0.0


def has_long_homopolymer(seq: str, max_length: int) -> bool:
    """Check if sequence has homopolymer runs longer than max_length."""
    count = 1
    for i in range(1, len(seq)):
        if seq[i] == seq[i-1]:
            count += 1
            if count > max_length:
                return True
        else:
            count = 1
    return False


def min_levenshtein_distance(seq: str, existing_barcodes: List[str]) -> float:
    """Calculate minimum Levenshtein distance to any existing barcode or its reverse complement."""
    if not existing_barcodes:
        return float('inf')
    
    distances = []
    seq_rc = reverse_complement(seq)
    
    for barcode in existing_barcodes:
        distances.append(Levenshtein.distance(seq, barcode))
        distances.append(Levenshtein.distance(seq_rc, barcode))
    
    return min(distances)


def analyze_barcode_set(barcodes: List[str]) -> dict:
    """
    Analyze a set of barcodes to determine their properties.
    
    Args:
        barcodes: List of barcode sequences
    
    Returns:
        Dictionary with calculated statistics:
        - length: Barcode length (assumes all same length)
        - barcode_count: Number of barcodes
        - min_pairwise_distance: Minimum Levenshtein distance between any pair
        - min_gc: Minimum GC content
        - max_gc: Maximum GC content
        - avg_gc: Average GC content
        - max_homopolymer: Maximum homopolymer length found
    """
    if not barcodes:
        return {
            'length': 0,
            'barcode_count': 0,
            'min_pairwise_distance': 0,
            'min_gc': 0.0,
            'max_gc': 0.0,
            'avg_gc': 0.0,
            'max_homopolymer': 0
        }
    
    # Calculate length (use first barcode, assuming all same length)
    length = len(barcodes[0])
    
    # Calculate GC content for all barcodes
    gc_values = [gc_content(b) for b in barcodes]
    min_gc = min(gc_values)
    max_gc = max(gc_values)
    avg_gc = sum(gc_values) / len(gc_values)
    
    # Calculate minimum pairwise Levenshtein distance
    min_distance = float('inf')
    for i in range(len(barcodes)):
        for j in range(i + 1, len(barcodes)):
            dist = Levenshtein.distance(barcodes[i], barcodes[j])
            # Also check reverse complement
            dist_rc = Levenshtein.distance(barcodes[i], reverse_complement(barcodes[j]))
            min_distance = min(min_distance, dist, dist_rc)
    
    if min_distance == float('inf'):
        min_distance = 0  # Only one barcode or none
    
    # Find maximum homopolymer length across all barcodes
    max_homopolymer = 1  # At minimum, every sequence has single bases
    for barcode in barcodes:
        count = 1
        for i in range(1, len(barcode)):
            if barcode[i] == barcode[i-1]:
                count += 1
                max_homopolymer = max(max_homopolymer, count)
            else:
                max_homopolymer = max(max_homopolymer, count)  # Check current run before reset
                count = 1
        # Check final run at end of sequence
        max_homopolymer = max(max_homopolymer, count)
    
    return {
        'length': length,
        'barcode_count': len(barcodes),
        'min_pairwise_distance': int(min_distance),
        'min_gc': min_gc,
        'max_gc': max_gc,
        'avg_gc': avg_gc,
        'max_homopolymer': max_homopolymer
    }


def process_chunk(chunk: List[str], existing_barcodes: List[str], 
                 min_distance: int, min_gc: float, max_gc: float, 
                 max_homopolymer: int) -> List[str]:
    """Process a chunk of candidate sequences and return valid barcodes."""
    valid_barcodes = []
    
    for seq in chunk:
        gc = gc_content(seq)
        
        if gc < min_gc or gc > max_gc:
            continue
            
        if has_long_homopolymer(seq, max_homopolymer):
            continue
        
        if min_levenshtein_distance(seq, existing_barcodes + valid_barcodes) >= min_distance:
            valid_barcodes.append(seq)
    
    return valid_barcodes


def generate_sequence_chunks(length: int, chunk_size: int):
    """Generate DNA sequences in chunks to avoid memory issues."""
    bases = ['A', 'C', 'G', 'T']
    chunk = []
    
    for seq_tuple in itertools.product(bases, repeat=length):
        chunk.append(''.join(seq_tuple))
        if len(chunk) >= chunk_size:
            yield chunk
            chunk = []
    
    if chunk:
        yield chunk


def generate_barcodes(length: int = 13,
                     number: int = 96,
                     min_distance: int = 7,
                     min_gc: float = 0.4,
                     max_gc: float = 0.6,
                     max_homopolymer: int = 4,
                     chunk_size: int = 10000,
                     processes: Optional[int] = None,
                     progress_callback=None) -> Tuple[List[str], dict]:
    """
    Generate DNA barcodes using exhaustive search with parallel processing.
    
    Args:
        length: Length of barcodes to generate
        number: Target number of barcodes
        min_distance: Minimum Levenshtein distance between barcodes
        min_gc: Minimum GC content (0-1)
        max_gc: Maximum GC content (0-1)
        max_homopolymer: Maximum allowed homopolymer length
        chunk_size: Number of sequences per work chunk
        processes: Number of worker processes (None = CPU count)
        progress_callback: Optional callback function for progress updates
    
    Returns:
        Tuple of (list of barcodes, statistics dict)
    """
    if processes is None:
        processes = mp.cpu_count()
    
    barcodes = []
    total_sequences = 4 ** length
    sequences_checked = 0
    
    stats = {
        'length': length,
        'number_requested': number,
        'min_distance': min_distance,
        'min_gc': min_gc,
        'max_gc': max_gc,
        'max_homopolymer': max_homopolymer,
        'total_possible': total_sequences,
        'sequences_checked': 0,
        'barcodes_found': 0
    }
    
    worker_func = partial(process_chunk, 
                         existing_barcodes=[], 
                         min_distance=min_distance,
                         min_gc=min_gc,
                         max_gc=max_gc,
                         max_homopolymer=max_homopolymer)
    
    if processes > 1:
        with mp.Pool(processes=processes) as pool:
            chunk_count = 0
            for chunk_results in pool.imap(worker_func, generate_sequence_chunks(length, chunk_size)):
                for new_barcode in chunk_results:
                    if min_levenshtein_distance(new_barcode, barcodes) >= min_distance:
                        barcodes.append(new_barcode)
                        if len(barcodes) >= number:
                            stats['sequences_checked'] = sequences_checked
                            stats['barcodes_found'] = len(barcodes)
                            return barcodes[:number], stats
                
                chunk_count += 1
                sequences_checked = min(chunk_count * chunk_size, total_sequences)
                if progress_callback:
                    progress = min(sequences_checked / total_sequences, 1.0)
                    progress_callback(progress, len(barcodes))
    else:
        for chunk in generate_sequence_chunks(length, chunk_size):
            chunk_results = worker_func(chunk)
            for new_barcode in chunk_results:
                if min_levenshtein_distance(new_barcode, barcodes) >= min_distance:
                    barcodes.append(new_barcode)
                    if len(barcodes) >= number:
                        stats['sequences_checked'] = sequences_checked
                        stats['barcodes_found'] = len(barcodes)
                        return barcodes[:number], stats
            
            sequences_checked += len(chunk)
            if progress_callback:
                progress = min(sequences_checked / total_sequences, 1.0)
                progress_callback(progress, len(barcodes))
    
    stats['sequences_checked'] = sequences_checked
    stats['barcodes_found'] = len(barcodes)
    
    return barcodes, stats
