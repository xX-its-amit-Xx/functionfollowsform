"""Parse the Lacoste/Haghighi (cpg0026) per-well localisation annotations to the
assays/BRIEF.md schema.  Data path is passed as argv[1]; run with python -P.

Readout model, stated explicitly because it is an INFERENCE and not a column:
  the file carries a free-text localisation annotation per well, for the wild-type
  protein and for each mutant, in the same batch and plate.  A mutant is called
  mislocalised when its standardised location set differs from the WILD-TYPE WELL
  OF THE SAME GENE IN THE SAME BATCH.  value = 1 means different from wild type,
  0 means same.  direction = higher_is_worse.
  Wells annotated "not expressed" carry value NA for localisation and are written
  instead as an `abundance` row with value 0 (not detected), because the paper
  states that over 90% of non-expressed clones were technical, so a non-expressed
  well is NOT evidence of instability.
"""
import csv, sys, re, collections

PANEL = set("""ARNT BAK1 BAX BCL2L1 BCL2L2 BRCA1 BRCA2 CD33 CD81 CUL3 EEF2 ELOF1 ERBB2 FAS FBXO42
FOXA2 HNRNPU HPRT1 HRAS ICAM1 KPNB1 KRAS MCL1 MED12 NF1 NF2 NFE2L2 NRAS NUDT5 PAX8 PELP1 PEX10 PEX6
PIK3CA PMAIP1 POLR1C PSMA6 RNH1 RPS20 SF3B1 SLC25A28 SNRPD1 SOX10 STEAP3 TFRC TNFSF10 YAP1""".split())

AA3 = {}
SUB = re.compile(r'^([A-Z])(\d+)([A-Z])$')

# controlled vocabulary used to standardise the free text to comparable sets.
# keys are substrings searched case-insensitively in the annotation.
VOCAB = [
    ("plasma membrane", "plasma_membrane"), (" pm", "plasma_membrane"), ("pm,", "plasma_membrane"),
    ("nucleoli", "nucleoli"),
    ("nucleoplasm", "nucleus"), ("nuclear membrane", "nuclear_membrane"), ("nucleus", "nucleus"),
    ("cytoplasm", "cytoplasm"), ("cytosol", "cytoplasm"),
    ("golgi", "golgi"), ("mitochond", "mitochondria"), ("vesicle", "vesicles"),
    ("foci", "foci"), ("cytoskelet", "cytoskeleton"), ("perinuclear", "perinuclear"),
    (" er", "ER"), ("endoplasmic", "ER"),
]

HEDGE = re.compile(r'[a-z ]+\?')

def std(txt):
    t = (txt or "").strip().lower()
    # an annotation term followed by a question mark is the annotator hedging
    # ("golgi?").  Comparing it as if it were a call manufactures hits, so drop it.
    t = HEDGE.sub(' ', t)
    if not t:
        return None, "empty"
    if "not expressed" in t:
        return frozenset(), "not_expressed"
    s = set()
    for k, v in VOCAB:
        if k in t:
            s.add(v)
    if "not nucleoli" in t:
        s.discard("nucleoli")
    if t in ("na", "n/a"):
        return None, "NA"
    if not s:
        return None, "unparsed:" + t
    return frozenset(s), "ok"

path = sys.argv[1]
wells = []
with open(path, newline='', encoding='utf-8-sig', errors='replace') as fh:
    for r in csv.DictReader(fh):
        g = (r.get('Gene') or '').strip()
        if g in PANEL:
            wells.append(r)

# wild-type reference per (gene, batch)
wt = {}
for r in wells:
    if (r.get('Class') or '').strip().lower() == 'wild-type':
        locset, flag = std(r.get('Metadata_Location'))
        wt.setdefault((r['Gene'], r['batch']), []).append((locset, flag, r.get('Metadata_Efficiency')))

out = []
unpaired = collections.Counter()
notexp = []
unparsed = []
for r in wells:
    g, batch = r['Gene'], r['batch']
    if (r.get('Class') or '').strip().lower() != 'mutant':
        continue
    # The PILOT_1 rows of this CSV carry only the PRIMARY location, while the raw
    # workbook carries up to seven locations per well.  Comparing the truncated
    # field to wild type gives wrong answers (it calls NF2 L535P unchanged, which
    # the authors confirmed as a hit, and calls ICAM1 G214R changed, which they did
    # not confirm).  So PILOT_1 is taken from the workbook only.
    if batch.upper().startswith('PILOT'):
        unpaired['pilot_rows_taken_from_workbook_instead:' + g] += 1
        continue
    var = (r.get('Variant') or '').strip()
    sub = var[len(g):].strip() if var.startswith(g) else ''
    m = SUB.match(sub)
    if not m:
        unpaired['unparsable_variant:' + var] += 1
        continue
    ref_aa, pos, alt_aa = m.group(1), int(m.group(2)), m.group(3)
    if ref_aa == alt_aa:
        unpaired['synonymous_written_as_protein:' + var] += 1
        continue
    locset, flag = std(r.get('Metadata_Location'))
    refs = wt.get((g, batch))
    if not refs:
        unpaired['no_wt_well_in_batch:' + g + '/' + batch] += 1
        continue
    wt_sets = [s for s, f, e in refs if f == 'ok']
    wt_notexp = any(f == 'not_expressed' for s, f, e in refs)
    if flag == 'not_expressed':
        notexp.append((g, var, batch))
        out.append(dict(gene=g, uniprot='', position=pos, ref_aa=ref_aa, alt_aa=alt_aa,
                        readout='abundance', value=0, unit='detected_by_immunofluorescence_0_or_1',
                        direction='lower_is_worse', system='HeLa, transient 3xFLAG-V5 C-terminally tagged ORF, immunofluorescence, manual annotation (' + batch + ')',
                        cell_line='HeLa', n_replicates=r.get('rep') or '', source_id='cpg0026_lacoste_haghighi'))
        continue
    if flag != 'ok':
        unparsed.append((g, var, batch, r.get('Metadata_Location'), flag))
        continue
    if not wt_sets:
        unpaired['wt_well_not_interpretable:' + g + '/' + batch + ('(wt_not_expressed)' if wt_notexp else '')] += 1
        continue
    same = any(locset == s for s in wt_sets)
    out.append(dict(gene=g, uniprot='', position=pos, ref_aa=ref_aa, alt_aa=alt_aa,
                    readout='other:loc_vs_wt_derived', value=0 if same else 1,
                    unit='differs_from_wildtype_well_same_batch_0_or_1_DERIVED_BY_US',
                    direction='higher_is_worse',
                    system='HeLa, transient 3xFLAG-V5 C-terminally tagged ORF, immunofluorescence, manual annotation (' + batch + ')',
                    cell_line='HeLa', n_replicates=r.get('rep') or '',
                    source_id='cpg0026_lacoste_haghighi'))

# ---- the AUTHORS' OWN call, from the raw annotation workbook (PILOT_1 plates only).
# Hit-initial = flagged as mislocalised in the first round; Hit-confirmed = still
# mislocalised after the secondary validation round.  This is the authoritative
# readout; the derived comparison above is only a stand-in where it is missing.
author = []
if len(sys.argv) > 3:
    import openpyxl
    wb = openpyxl.load_workbook(sys.argv[3], read_only=True, data_only=True)
    ws = wb['All']
    it = ws.iter_rows(values_only=True)
    hdr = list(next(it))
    ix = {h: i for i, h in enumerate(hdr)}
    for row in it:
        g = str(row[ix['Gene']] or '').strip()
        if g not in PANEL:
            continue
        if str(row[ix['Class']] or '').strip().lower() != 'mutant':
            continue
        sub = str(row[ix['Mutation']] or '').strip()
        m = SUB.match(sub)
        if not m or m.group(1) == m.group(3):
            continue
        conf = row[ix['Hit-confirmed']]
        init = row[ix['Hit-initial']]
        val = 1 if (conf not in (None, '', 0)) else 0
        author.append(dict(gene=g, uniprot='', position=int(m.group(2)), ref_aa=m.group(1),
                           alt_aa=m.group(3), readout='localisation', value=val,
                           unit='author_confirmed_mislocalisation_hit_0_or_1',
                           direction='higher_is_worse',
                           system='HeLa, transient 3xFLAG-V5 C-terminally tagged ORF, immunofluorescence, two independent observers plus CellProfiler, secondary validation round (PILOT_1 / RC4_IF plates)',
                           cell_line='HeLa', n_replicates='',
                           source_id='cpg0026_lacoste_haghighi_RC4_IF_annotations'))
    print("\nAUTHOR-CALLED rows (PILOT_1 workbook):", len(author))
    for a in author:
        print("   %s %s%d%s  hit_confirmed=%d" % (a['gene'], a['ref_aa'], a['position'], a['alt_aa'], a['value']))

out = author + out

cols = ['gene','uniprot','position','ref_aa','alt_aa','readout','value','unit','direction','system','cell_line','n_replicates','source_id']
with open(sys.argv[2], 'w', newline='', encoding='utf-8') as fh:
    w = csv.DictWriter(fh, fieldnames=cols)
    w.writeheader()
    for row in out:
        w.writerow(row)

print("rows written:", len(out))
print("  localisation rows:", sum(1 for r in out if r['readout'] == 'localisation'))
print("  abundance rows (not expressed):", sum(1 for r in out if r['readout'] == 'abundance'))
print("  distinct genes:", sorted({r['gene'] for r in out}))
print("  distinct (gene,pos,ref,alt):", len({(r['gene'],r['position'],r['ref_aa'],r['alt_aa']) for r in out}))
print("  mislocalised (value=1) localisation rows:", [(r['gene'],r['ref_aa'],r['position'],r['alt_aa'],r['system'][-40:]) for r in out if r['readout']=='localisation' and r['value']==1])
print("\nDROPPED / NOT USABLE:")
for k, v in sorted(unpaired.items()):
    print("  ", k, v)
print("\nUNPARSED ANNOTATIONS:")
for u in unparsed:
    print("  ", u)
print("\nNOT-EXPRESSED WELLS:", notexp)
