"""Parse the IntAct/IMEx mutations dataset to assays/BRIEF.md schema, restricted to
FLUORESCENCE AND PROXIMITY BASED BINDING methods. argv: <mutations.tsv> <methods.json> <outdir>
Run with python -P. The TSV is untrusted data."""
import csv, sys, json, os, collections

GENES = set("""ARNT BAK1 BAX BCL2L1 BCL2L2 BRCA1 BRCA2 CD33 CD81 CUL3 EEF2 ELOF1 ERBB2 FAS FBXO42
FOXA2 HNRNPU HPRT1 HRAS ICAM1 KPNB1 KRAS MCL1 MED12 NF1 NF2 NFE2L2 NRAS NUDT5 PAX8 PELP1 PEX10 PEX6
PIK3CA PMAIP1 POLR1C PSMA6 RNH1 RPS20 SF3B1 SLC25A28 SNRPD1 SOX10 STEAP3 TFRC TNFSF10 YAP1""".split())

AA = set("ACDEFGHIKLMNPQRSTVWY")

# My assay type: readout taken by fluorescence, luminescence or split-reporter proximity.
FLUOR_PROX = {
    "2 hybrid": "two-hybrid (split transcription factor, reporter-gene readout)",
    "two hybrid array": "two-hybrid array (split transcription factor, reporter-gene readout)",
    "validated two hybrid": "two-hybrid, independently validated",
    "1 hybrid": "one-hybrid (reporter-gene readout)",
    "gal4 vp16 complement": "GAL4/VP16 transcription-factor complementation",
    "ub reconstruction": "split-ubiquitin reconstruction (protein complementation)",
    "bifc": "bimolecular fluorescence complementation (split fluorescent protein)",
    "fret": "fluorescence resonance energy transfer",
    "fluorescence": "fluorescence (method not further specified in the record)",
    "fluorescence spectr": "fluorescence spectroscopy",
    "fluorescence imaging": "fluorescence imaging",
    "fps": "fluorescence polarisation spectroscopy",
    "facs": "fluorescence-activated cell sorting",
    "confocal microscopy": "confocal fluorescence microscopy",
    "lumier": "LUMIER (luciferase-tagged prey, luminescence readout of a tagged pull-down)",
    "pla": "proximity ligation assay",
    "proximity-dependent biotin identification": "BioID proximity biotinylation (proximity, NOT direct contact)",
}

# direction-bearing effect classes -> ordinal. lower = less binding = worse.
EFFECT = {
    "mutation disrupting(MI:0573)": (-2, "mutation disrupting interaction"),
    "mutation disrupting strength(MI:1128)": (-2, "mutation disrupting interaction strength"),
    "mutation decreasing(MI:0119)": (-1, "mutation decreasing interaction"),
    "mutation decreasing strength(MI:1133)": (-1, "mutation decreasing interaction strength"),
    "mutation with no effect(MI:2226)": (0, "mutation with no effect"),
    "mutation increasing(MI:0382)": (1, "mutation increasing interaction"),
    "mutation increasing strength(MI:1132)": (1, "mutation increasing interaction strength"),
}
DROP = {"mutation(MI:0118)": "effect on the interaction NOT stated by the curator",
        "mutation causing(MI:2227)": "creates an interaction absent in wild type; not on the same scale",
        "mutation decreasing rate(MI:1130)": "enzymatic RATE, not binding strength",
        "mutation disrupting rate(MI:1129)": "enzymatic RATE, not binding strength",
        "mutation increasing rate(MI:1131)": "enzymatic RATE, not binding strength"}

tsv, mjson, outdir = sys.argv[1], sys.argv[2], sys.argv[3]
info = json.load(open(mjson))["info"]
csv.field_size_limit(10_000_000)

out = {}
drop = collections.Counter()
meth_rows = collections.Counter()
gene_partners = collections.defaultdict(set)
with open(tsv, encoding="utf-8", newline="") as fh:
    rd = csv.reader(fh, delimiter="\t")
    hdr = next(rd)
    for r in rd:
        if len(r) < len(hdr):
            drop["short line"] += 1
            continue
        d = dict(zip(hdr, r))
        gene = (d.get("Affected protein symbol") or "").split("(")[0].strip().upper()
        if gene not in GENES:
            continue
        if "9606" not in (d.get("Affected protein organism") or ""):
            drop["affected protein not human"] += 1
            continue
        ac = (d.get("Interaction AC") or "").strip()
        nfo = info.get(ac)
        if not nfo:
            drop["interaction AC not resolved by the web service"] += 1
            continue
        m = nfo.get("method")
        if m not in FLUOR_PROX:
            drop[f"detection method outside this assay type: {m}"] += 1
            continue
        ft = (d.get("Feature type") or "").strip()
        if ft in DROP:
            drop[f"effect class unusable: {ft}"] += 1
            continue
        if ft not in EFFECT:
            drop[f"effect class unknown: {ft}"] += 1
            continue
        rng = (d.get("Feature range(s)") or "").strip()
        orig = (d.get("Original sequence") or "").strip().upper()
        res = (d.get("Resulting sequence") or "").strip().upper()
        if "," in rng or "-" not in rng:
            drop["range not a single contiguous span"] += 1
            continue
        a, _, b = rng.partition("-")
        if a != b or not a.isdigit():
            drop["not a single-residue change"] += 1
            continue
        if len(orig) != 1 or len(res) != 1 or orig not in AA or res not in AA or orig == res:
            drop["not a single standard-amino-acid substitution"] += 1
            continue
        # partner = the other side of the binary interaction
        up = (d.get("Affected protein AC") or "").replace("uniprotkb:", "").strip()
        sideA = (nfo.get("idA") or "").split("-")[0] == up.split("-")[0]
        partner = nfo.get("B") if sideA else nfo.get("A")
        p_sp = nfo.get("spB") if sideA else nfo.get("spA")
        if not partner or partner.startswith(("EBI-", "CHEBI", "P7", "Q9")) and "-PRO_" in str(partner):
            drop["partner has no gene symbol in the record"] += 1
            continue
        partner = partner.split("(")[0].strip()
        if "-PRO_" in partner or partner.startswith("EBI-"):
            drop["partner recorded only as an accession / processed chain, no symbol"] += 1
            continue
        pu = partner.upper()
        if pu.endswith("_DNA") or "_HUMAN_DNA" in pu:
            drop["partner is a DNA bait (one-hybrid), not a protein partner"] += 1
            continue
        if pu.endswith("_HUMAN"):
            drop[f"partner given only as a UniProt entry name, no gene symbol: {pu}"] += 1
            continue
        val, lbl = EFFECT[ft]
        meth_rows[m] += 1
        gene_partners[gene].add(pu)
        key = (gene, pu)
        out.setdefault(key, []).append({
            "gene": gene, "uniprot": up, "position": a, "ref_aa": orig, "alt_aa": res,
            "readout": f"binding:{pu}", "value": val, "unit": "imex_effect_class_ordinal",
            "direction": "lower_is_worse",
            "system": f"{FLUOR_PROX[m]}; host {nfo.get('host')}; partner species {p_sp}; PSI-MI {nfo.get('method_mi')}",
            "cell_line": "", "n_replicates": "",
            "source_id": f"imex_mutations__{ac}__{d.get('#Feature AC','').strip()}",
            "_effect": lbl, "_pmid": d.get("PubMedID", "").strip(), "_ac": ac,
        })

os.makedirs(outdir, exist_ok=True)
COLS = ["gene", "uniprot", "position", "ref_aa", "alt_aa", "readout", "value", "unit",
        "direction", "system", "cell_line", "n_replicates", "source_id"]
tot = 0
summary = []
allrows = []
for (gene, pu), rows in sorted(out.items()):
    ded = {}
    for x in rows:
        ded[(x["position"], x["ref_aa"], x["alt_aa"], x["value"], x["_ac"])] = x
    rows = list(ded.values())
    allrows.extend(rows)
    tot += len(rows)
    summary.append((gene, pu, len(rows), sorted({x['_pmid'] for x in rows}),
                    collections.Counter(x['_effect'] for x in rows)))
fn = os.path.join(outdir, "binding-imex-parsed.csv")
with open(fn, "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=COLS, extrasaction="ignore")
    w.writeheader()
    for x in sorted(allrows, key=lambda z: (z["gene"], z["readout"], int(z["position"]))):
        w.writerow(x)

print("ROWS WRITTEN:", tot, "->", fn)
print("\n--- gene / partner / rows / PubMed IDs / effect classes ---")
for g, p, n, pm, eff in summary:
    print(f"{g:8s} binding:{p:12s} {n:4d}  pmid={','.join(pm)[:60]}  {dict(eff)}")
print("\n--- rows per detection method (before dedup) ---")
for k, v in meth_rows.most_common():
    print(f"{v:5d}  {k}")
print("\n--- why rows were dropped (top 25) ---")
for k, v in drop.most_common(25):
    print(f"{v:6d}  {k}")
print("\nGENES WITH AT LEAST ONE ROW:", sorted({g for g, p, n, pm, e in summary}))
