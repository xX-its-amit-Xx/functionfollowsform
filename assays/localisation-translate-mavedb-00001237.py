"""Translate the VarChAMP (urn:mavedb:00001237-a-1) BRCA1 nucleotide HGVS rows to
amino-acid changes, using the deposit's OWN target sequence.  No offset is fitted:
n.1 is the first base of the supplied 2,097-nt sequence, which begins ATG and
translates to BRCA1 residue 1 onward, so the reference amino acid produced by the
translation is checked against the reference base in the HGVS string.  Any row
whose reference base does not match the sequence is reported, not silently kept.
"""
import csv, re, sys

CODON = {}
bases = 'TCAG'
aas = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
i = 0
for b1 in bases:
    for b2 in bases:
        for b3 in bases:
            CODON[b1 + b2 + b3] = aas[i]
            i += 1

seq = open(sys.argv[1]).read().strip().upper()
scores = sys.argv[2]
outp = sys.argv[3]
pat = re.compile(r'^BRCA1:n\.(\d+)([ACGT])>([ACGT])$')

rows, bad = [], []
with open(scores, newline='', encoding='utf-8') as fh:
    for r in csv.DictReader(fh):
        m = pat.match(r['hgvs_nt'] or '')
        if not m:
            continue
        npos, refb, altb = int(m.group(1)), m.group(2), m.group(3)
        if npos > len(seq):
            bad.append((r['hgvs_nt'], 'beyond target sequence length %d' % len(seq)))
            continue
        if seq[npos - 1] != refb:
            bad.append((r['hgvs_nt'], 'reference base mismatch: sequence has %s' % seq[npos - 1]))
            continue
        codon_i = (npos - 1) // 3           # 0-based codon index
        off = (npos - 1) % 3
        codon = seq[codon_i * 3: codon_i * 3 + 3]
        mut = list(codon); mut[off] = altb; mut = ''.join(mut)
        ref_aa, alt_aa = CODON[codon], CODON[mut]
        pos = codon_i + 1
        if ref_aa == alt_aa:
            bad.append((r['hgvs_nt'], 'synonymous (%s%d)' % (ref_aa, pos)))
            continue
        if alt_aa == '*':
            bad.append((r['hgvs_nt'], 'nonsense %s%d*' % (ref_aa, pos)))
            continue
        rows.append(dict(gene='BRCA1', uniprot='P38398-7', position=pos, ref_aa=ref_aa,
                         alt_aa=alt_aa, readout='localisation', value=r['score'],
                         unit='mislocalisation_distance_plus_hit_' + ('TRUE' if r['Mislocalization_hit'].strip().lower() == 'true' else 'FALSE'),
                         direction='higher_is_worse',
                         system='U2OS, mNeonGreen-tagged variant from a lentiviral construct, fluorescence microscopy, CellProfiler protein-channel profile',
                         cell_line='U2OS', n_replicates='',
                         source_id='urn_mavedb_00001237-a-1'))

cols = ['gene','uniprot','position','ref_aa','alt_aa','readout','value','unit','direction','system','cell_line','n_replicates','source_id']
with open(outp, 'w', newline='', encoding='utf-8') as fh:
    w = csv.DictWriter(fh, fieldnames=cols); w.writeheader()
    for r in rows: w.writerow(r)

print("target sequence length:", len(seq), "codons:", len(seq) // 3)
print("first 20 residues translated:", ''.join(CODON[seq[i:i+3]] for i in range(0, 60, 3)))
print("missense rows written:", len(rows))
print("positions span:", min(r['position'] for r in rows), "-", max(r['position'] for r in rows))
hits = [r for r in rows if r['unit'].endswith('TRUE')]
print("Mislocalization_hit TRUE:", [(r['ref_aa'], r['position'], r['alt_aa'], r['value']) for r in hits])
print("\nrows NOT usable as missense:")
for b in bad: print("  ", b)
