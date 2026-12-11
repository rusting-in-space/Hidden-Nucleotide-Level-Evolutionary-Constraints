"""
Short descriptive variation summary per gene (milestone 2).
 
Run from the project root:  python3 scripts/variation_summary.py
"""
 
SEGMENTS = ["HA", "NP", "NA"]
ALN_DIR = "matej/alignments"
 
# Standard genetic code (NCBI table 1). Bases are in the order T, C, A, G,
# so the codons run TTT, TTC, TTA, TTG, TCT, ... and get these amino acids:
AMINO_ACIDS = ("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTT"
               "NNKKSSRRVVVVAAAADDEEGGGG")
CODON_TABLE = {}
i = 0
for b1 in "TCAG":
    for b2 in "TCAG":
        for b3 in "TCAG":
            CODON_TABLE[b1 + b2 + b3] = AMINO_ACIDS[i]
            i = i + 1
 
 
def read_fasta(path):
    records = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                records.append([line[1:], ""])
            elif line:
                records[-1][1] = records[-1][1] + line.upper()
    return records



def summarise(records):
    n_codons = len(records[0][1]) // 3
    var_aa = 0          # amino acid changes
    syn_only = 0        # codon changes, amino acid does not
    fourfold = 0        # positions where all 4 bases give the same amino acid
    fourfold_var = 0    # ... and the third base actually varies
    proteins = set()

    for c in range(n_codons):
        codons = set()
        for name, seq in records:
            codon = seq[c * 3:c * 3 + 3]
            if codon in CODON_TABLE:        # skips codons with N, R, Y ...
                codons.add(codon)
        if len(codons) == 0:
            continue

        amino_acids = set()
        prefixes = set()
        thirds = set()
        for codon in codons:
            amino_acids.add(CODON_TABLE[codon])
            prefixes.add(codon[:2])
            thirds.add(codon[2])
 
        if len(amino_acids) > 1:
            var_aa = var_aa + 1
        elif len(codons) > 1:
            syn_only = syn_only + 1
 
        if len(prefixes) == 1:
            prefix = prefixes.pop()
            possible = set()
            for base in "ACGT":
                possible.add(CODON_TABLE[prefix + base])
            if len(possible) == 1:
                fourfold = fourfold + 1
                if len(thirds) > 1:
                    fourfold_var = fourfold_var + 1
 
    for name, seq in records:
        protein = ""
        for c in range(n_codons):
            protein = protein + CODON_TABLE.get(seq[3 * c:3 * c + 3], "X")
        proteins.add(protein)
 
    return len(records), n_codons, var_aa, syn_only, fourfold, fourfold_var, len(proteins)
 
 
print(f"{'gene':<6}{'seqs':>6}{'codons':>8}{'var aa':>12}{'syn only':>10}"
      f"{'fourfold variable':>20}{'unique prot':>13}")
for segment in SEGMENTS:
    records = read_fasta(f"{ALN_DIR}/{segment}_codon_aln.fasta")
    n, codons, var_aa, syn_only, ff, ff_var, unique = summarise(records)
    aa = f"{var_aa} ({100 * var_aa / codons:.0f}%)"
    ffs = f"{ff_var}/{ff} ({100 * ff_var / ff:.0f}%)"
    print(f"{segment:<6}{n:>6}{codons:>8}{aa:>12}{syn_only:>10}{ffs:>20}{unique:>13}")
 




