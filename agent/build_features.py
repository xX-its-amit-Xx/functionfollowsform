"""Join the public per-change features for every menu gene into one file for hillclimb_logo.py.

Sources, all public and none of them a measurement in the box:
  UniProt canonical sequences   (fetch_structures.py's *.uniprot.json downloads)
  AlphaMissense                 (Cheng et al. 2023, DeepMind's public aa-substitution table,
                                 filtered to these genes); trained on primate variation and
                                 structure, not on any base-editor screen
  RSA and AlphaFold pLDDT       for the three targets only, from knowledge/protein/

AlphaFold model files were not reachable from this network (HTTP 403 on every file endpoint), so
the other genes carry no structural columns; their burial and pLDDT are left missing, which the
search reads as zero after z-scoring.

  python -I agent/build_features.py agent/out/menu.json <uniprot-dir> <am_box_genes.tsv> <out.json>
"""
import glob
import json
import os
import sys

KNOW = "/Users/hoangdang/Documents/ai-coscientist/knowledge/protein"
TARGETS = {"HNRNPU": "hnrnpu", "KPNB1": "kpnb1", "SF3B1": "sf3b1"}


def mapping(gene, seq, res):
    def score(f):
        return sum(1 for p, r in res.items()
                   if 1 <= f(int(p)) <= len(seq) and seq[f(int(p)) - 1] == r["ref_aa"]) / len(res)
    cands = [lambda p, o=o: p + o for o in range(-80, 81)]
    if gene == "HNRNPU":
        cands.insert(0, lambda p: p if p < 213 else p + 19)
    best = max(cands, key=score)
    return best, score(best)


def main():
    menu = json.load(open(sys.argv[1], encoding="utf-8"))
    up = {}
    for f in glob.glob(os.path.join(sys.argv[2], "*.uniprot.json")):
        gene = os.path.basename(f).split(".")[0]
        res = json.load(open(f, encoding="utf-8")).get("results", [])
        if res:
            up[gene] = (res[0]["primaryAccession"], res[0]["sequence"]["value"])
    am = {}
    for line in open(sys.argv[3], encoding="utf-8"):
        p = line.rstrip("\n").split("\t")
        if len(p) >= 3:
            try:
                am[(p[0], p[1])] = float(p[2])
            except ValueError:
                pass
    out = {}
    for gene in sorted(menu["genes"]):
        if gene not in up:
            print(f"{gene:9s} no UniProt sequence")
            continue
        acc, seq = up[gene]
        res = menu["genes"][gene]["residues"]
        f, share = mapping(gene, seq, res)
        if share < 0.95:
            print(f"{gene:9s} {acc} numbering at best {share:.0%}; skipped")
            continue
        rsa = plddt = None
        if gene in TARGETS:
            rsa = {int(k): v for k, v in json.load(open(
                os.path.join(KNOW, f"{TARGETS[gene]}_rsa.json"), encoding="utf-8")).items()}
            plddt = json.load(open(os.path.join(KNOW, f"{TARGETS[gene]}_alphafold_plddt.json"),
                                   encoding="utf-8"))
        keep, n_am = {}, 0
        for p, r in res.items():
            c = f(int(p))
            if not (1 <= c <= len(seq)) or seq[c - 1] != r["ref_aa"]:
                continue
            scores = {a: am.get((acc, f"{r['ref_aa']}{c}{a}")) for a in r["alt_aa"] if a != "*"}
            n_am += sum(v is not None for v in scores.values())
            keep[p] = {"canonical": c, "am": scores,
                       "plddt": plddt[c - 1] if plddt and c <= len(plddt) else None,
                       "contacts": (-rsa[c] if rsa and c in rsa else None)}
        out[gene] = {"uniprot": acc, "length": len(seq), "numbering_match": round(share, 3),
                     "residues": keep}
        print(f"{gene:9s} {acc} numbering {share:.0%}, {len(keep)} residues, "
              f"{n_am} AlphaMissense scores")
    json.dump(out, open(sys.argv[4], "w"))
    print(f"wrote {sys.argv[4]}: {len(out)} genes")


if __name__ == "__main__":
    main()
