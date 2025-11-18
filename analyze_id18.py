import Levenshtein
from collections import defaultdict

def reverse_complement(seq):
    """Return the reverse complement of a DNA sequence."""
    complement = {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G'}
    return ''.join(complement.get(base, base) for base in reversed(seq))

barcodes = ["AGCAATCGCGCAC", "AGTGGACCAACAA", "ATAATATTCGGCA", "ATGCTAGACATCG", "ATGTTAAATGGAG", "CAATCGATGGGCC", "CAGGAACAACGCC", "CCGAGATTGGCCG", "CCTCCAACCGCTG", "CTTGAGGTGAAGA", "ACCGGATCTGCGA", "GCGCTCTCCTACG", "AGTAACTTGTTCC", "GGCCTATTAAGTT", "GTATTCGCCTGGT", "GCAAGCCTGATTC", "TATCGCAAGAACA", "TCCAGAGAAGAGA", "CAAGTCCACTATG", "TGCTAATACCAAT", "AACCAGCGCCTAG", "AACCATTCTCACC", "AACCTGGAAGCCT", "AAGGCTGTATAAG", "AAGGTACCGGCGA", "AATGCAATATGTC", "AATTCACGGAGAA", "ACAAGGTTGACGC", "ACACAACTGAGGT", "ACACACCACCTCC", "ACGTACATCCACA", "ACTCACTTGTAAT", "ACTCGCGGTGCCA", "ACTTGAAGGCCAA", "AGAACAGCATCGA", "CAAGAGTCAATGT", "CAGAGTTCTTAAT", "CATCTTCTGCCTT", "CATTGTAGAGTGA", "CCACCTCTTCGCG", "CCAGCGCAATTCC", "CCGCGGTAAGTAA", "CCTAGGCGGAGGT", "CCTCTCGGCGGTT", "CCTGAATCATCTA", "CCTTAGCATTGTT", "CGCTACCGCACCA", "CGGAATTAGATAT", "CGGATTGGTAGGC", "CGGTCGCGCCATT", "CGTAAGAGGCGGA", "CGTGCTTATCTTG", "CGTTAACCATAAT", "CGTTGTATTGCTA", "CTAAGACTAAGGA", "CTATGTCCGTATT", "CTCCTTATTATCC", "CTGGCCAAGACGC", "CTTACAAGCAGTT", "CTTCTATTGTTGT", "GAAGGATAGCCTG", "GACCACACCGGAT", "GAGAACTTCGGAG", "GAGACACGGACTT", "GAGAGTGGATACC", "GAGATGGTAGTTA", "GCAATAAGGAGCG", "GCAGCAGGTTATT", "GCCATTGCCGTAA", "GCCTCCTGGTGAG", "GCCTCTTCGAATA", "GCGTTGCAGCTCC", "GCTGCGGACACAC", "GGAGATAATCGAA", "GGATAGAGGTATG", "GGCACCACGCGTT", "GGCGTGCTCTTCA", "GGTGAAGGTGGTC", "GTAGGTGTGGCTT", "GTATGTTGGATAA", "GTCAACAATTCTG", "GTCGTGAAGCTAG", "GTGGTGTCCGCAG", "GTGTCAAGGTCCG", "GTTCGGTCCACCG", "TAATGTTGCCAAC", "TACCGGCCTAATC", "TAGTAAGGAAGAT", "TATCGGATACAGT", "TCAATTAACAACC", "TCATGAGTAGCAC", "TCCAATGCTCGGT", "TCCGATCACGTGC", "TCTGGTTGCTACT", "TGCGATGTCTGAC", "TGGTCAACCTTGC", "TGGTTAGAACCAG", "TTATTCCTTCCGC", "TTCTTGGCCGCGG", "TTGCACGCAAGGC", "TTGCCGCCGACCT", "TTGGTGGCTTGAT", "TTGTGGCGGCGTC", "TTTCGGCATCGGC", "AACGGCCTTGAGG", "ACCAAGCAACCGG", "ACGCATGGCGTGG", "CGGATTCAAGAGG", "GAATACTCCGAGG", "GGAATCGTTCCGG", "GTAGAGATCACGG", "TATGTGTAACAGG", "TGAACGGAGATGG", "TTATCATAGCCGG", "TTGCCAGCTTAGG", "ATTCTTCTTATGG"]

# For each barcode, find its minimum distance to any other barcode
min_distances = []

for i in range(len(barcodes)):
    min_dist = float('inf')
    closest_idx = None
    comparison_type = None
    
    for j in range(len(barcodes)):
        if i == j:
            continue
        
        # Forward vs Forward
        dist = Levenshtein.distance(barcodes[i], barcodes[j])
        if dist < min_dist:
            min_dist = dist
            closest_idx = j
            comparison_type = 'forward-forward'
        
        # Forward vs Reverse Complement
        dist_rc = Levenshtein.distance(barcodes[i], reverse_complement(barcodes[j]))
        if dist_rc < min_dist:
            min_dist = dist_rc
            closest_idx = j
            comparison_type = 'forward-RC'
    
    min_distances.append({
        'index': i,
        'barcode': barcodes[i],
        'min_distance': min_dist,
        'closest_index': closest_idx,
        'closest_barcode': barcodes[closest_idx],
        'comparison_type': comparison_type
    })

# Sort by minimum distance to find the most problematic ones
min_distances.sort(key=lambda x: x['min_distance'])

print("MOST PROBLEMATIC BARCODES (sorted by smallest minimum distance):\n")
print("=" * 100)

# Show top 20 most problematic
for idx, item in enumerate(min_distances[:20], 1):
    print(f"\nRank {idx}:")
    print(f"  Index #{item['index']}: {item['barcode']}")
    print(f"  Minimum distance to rest: {item['min_distance']}")
    print(f"  Closest to Index #{item['closest_index']}: {item['closest_barcode']} ({item['comparison_type']})")

# Show overall statistics
print("\n" + "=" * 100)
print(f"\nOVERALL STATISTICS:")
print(f"  Total barcodes: {len(barcodes)}")
print(f"  Global minimum pairwise distance: {min_distances[0]['min_distance']}")
print(f"  Barcodes with min distance = 2: {sum(1 for x in min_distances if x['min_distance'] == 2)}")
print(f"  Barcodes with min distance = 3: {sum(1 for x in min_distances if x['min_distance'] == 3)}")
print(f"  Barcodes with min distance = 4: {sum(1 for x in min_distances if x['min_distance'] == 4)}")
print(f"  Barcodes with min distance >= 5: {sum(1 for x in min_distances if x['min_distance'] >= 5)}")

print(f"\nMost problematic indexes to remove: {', '.join(str(x['index']) for x in min_distances[:10])}")
