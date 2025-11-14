import Levenshtein

def reverse_complement(seq):
    """Return the reverse complement of a DNA sequence."""
    complement = {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G'}
    return ''.join(complement.get(base, base) for base in reversed(seq))

barcodes = ["CAGTCTACAGATC", "ACGTCACATACAG", "GAGTGCTGTGTCT", "GTCATCGTCACTA", "GAGAGTGTATCGT", "GTACGATCATGTC", "AGCGATCGCATGA", "CTCGATAGTAGCT", "TCGACTCTGTAGT", "ATGCATCAGTACG", "TAGTGCGCATATG", "GATCGAGAGTGCA", "TATCGAGTGCATC", "CACGTCTAGTAGT", "CGCATAGTGCTGA", "TCAGTACGTGTCA", "AGATGTGTGACGT", "ACGAGTGCTACTG", "GACAGTCATGTGT", "TATGTCTACGAGT", "GTCTGACAGTACG", "TGTACGTCAGTGT", "GACGTGATGACTC", "GCGTACACTGTAT", "GTCGAGTACTCAC", "CTCAGTCGATGAC", "ACGACTGTCACGT", "TACGAGTAGCTGT", "TCAGTGACGTCGT", "TCGATGTGCTACG", "ACTCGTAGTACTG", "CTAGTCTCGTCAG", "TGTCACAGTCACG", "TCATGACTGTCGC", "TACGACTCTGCAG", "GTGACGCATATCG", "TCTACGTCACGTA", "GACATGAGTCGAT", "TATGCAGCGTACA", "ATACGTGACGTCA", "GTCGTATCTGAGC", "TAGCTGTGTCGAT", "TGTCTAGTGCACG", "CGTAGATACGAGT", "TGCAGTACGTGAT", "ACTGCACGATATC", "TCACGAGTACACG", "TGTACAGCTCGAT", "CTGCAGATGACGT", "CGACAGTGCTACT", "ACAGCATGTGTCA", "GCGTATCAGTAGC", "GACATCTCGTGTG", "TACGTCAGTAGAC", "GATCAGTGACTGC", "CTACGTCTCAGTA", "TGCATAGTCGACT", "GAGCATGTCGTAT", "ACGTCAGTAGTAG", "AGTACGTCGTGAT", "GATCACGTGTATC", "CAGTACGTATGCA", "GTCATGCACGTAT", "CTATGCAGTAGTC", "AGTCTGACTGTGC", "TCGACGTATCTGC", "AGTCAGTCGTACG", "CACGATCTGTGAT", "ATGTCGTAGAGTC", "CAGTGTCGATATG", "TCAGACGTACTGC", "GTGCAGACTATCG", "CGTCAGACTGTAT", "GTCGTGATATCGC", "ACTGAGTCGATGC", "GCACAGTCGATAT", "CGACTGTATGCAG", "TCGACGACTATGC", "GAGTCAGTCATGC", "ATGCATGAGTCGT", "CTGATGTGACGAT", "GATCACGACTGTG", "ACTGCAGTCGTAT", "CGTAGTATGTCGC", "GTATGAGTCGCTG", "CAGATGAGTCGTG", "TACTGAGCGTATC", "CGTGTACGACATG", "TGATGTACGCAGT", "TGTGACGTCAGAT", "CTGTATGCACGTA", "TGACTATGCAGTC", "AGCGTCATGACGT", "TACTGTGACATGC", "GTCAGTGACGCTA", "GCTATCGAGTCAG", "ATCTGCAGACGTG", "TACGTGTCAGATC", "GATGCAGTAGTGC", "CTACGCAGTACGT", "GAGTCGTATGCAG", "ACGTATGCAGTAG", "CTGTGCTAGTCGA", "TGTAGTCGTCAGT", "GCTGACATGTACG", "TGTCTGACGCATC", "GACATGTGACTCG", "CTAGTCGCAGTGT", "ACACTGAGTCGTA", "ACAGTCTAGTGTG", "GTCAGACTATGCG", "AGTCGACGTGACA", "ACAGTCTCACACT", "AGCGCAGATAGCT", "CGACACTCGATCA", "CGTAGACTAGTAG", "TCGTAGCAGTGAT", "CAGCAGAGCATCA", "AGTAGCGTCTCAT", "TATGATGCGCGAT", "TGTCGCTGACAGT", "TCGCATATCTGAC", "TGTGATCGTCTAC", "TCTGCATGCTGAC", "ATATCACTGCGAG", "CGATGCTAGAGAC", "ACATCTCACTGTG", "CTCTATCTAGCTG", "CGTACGTATAGTG", "GACTACATGAGTC"]

# Find all pairs with distance 2
pairs_with_dist_2 = []

for i in range(len(barcodes)):
    for j in range(i + 1, len(barcodes)):
        # Forward vs Forward
        dist = Levenshtein.distance(barcodes[i], barcodes[j])
        if dist == 2:
            pairs_with_dist_2.append({
                'type': 'forward-forward',
                'i': i,
                'j': j,
                'seq1': barcodes[i],
                'seq2': barcodes[j],
                'dist': dist
            })
        
        # Forward vs Reverse Complement
        dist_rc = Levenshtein.distance(barcodes[i], reverse_complement(barcodes[j]))
        if dist_rc == 2:
            pairs_with_dist_2.append({
                'type': 'forward-RC',
                'i': i,
                'j': j,
                'seq1': barcodes[i],
                'seq2': reverse_complement(barcodes[j]),
                'seq2_original': barcodes[j],
                'dist': dist_rc
            })

print(f"Found {len(pairs_with_dist_2)} pair(s) with distance 2:\n")

for idx, pair in enumerate(pairs_with_dist_2, 1):
    print(f"Pair {idx} ({pair['type']}):")
    print(f"  Barcode {pair['i']}: {pair['seq1']}")
    print(f"  Barcode {pair['j']}: {pair['seq2']}")
    if 'seq2_original' in pair:
        print(f"  (Original: {pair['seq2_original']})")
    print(f"  Distance: {pair['dist']}")
    
    # Show differences
    diffs = []
    for k, (c1, c2) in enumerate(zip(pair['seq1'], pair['seq2'])):
        if c1 != c2:
            diffs.append(f"pos {k}: {c1} vs {c2}")
    print(f"  Differences: {', '.join(diffs)}")
    print()
