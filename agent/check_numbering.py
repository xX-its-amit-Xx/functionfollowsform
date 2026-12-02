"""Which reference sequence do the screen's residue numbers belong to?

The box warns that HNRNPU's residue numbers follow isoform Q00839-2 and not the canonical
Q00839-1, and that an agent reading the canonical sequence gets the wrong amino acid at every
HNRNPU residue. The structural map in the preamble is only safe if that is true, and it is the one
thing the UniProt record cannot settle on its own.

The menu carries `ref_aa`, the amino acid the screen's own numbering puts at each residue, so the
question is decidable for nothing: score each candidate sequence by how many of the menu's residues
it agrees with. A 19-residue internal shift would show up as near-total agreement on one frame and
a collapse on the other past the junction.

  python -I agent/check_numbering.py agent/out/menu.json <dir of UniProt .fasta files>
"""
import json
import os
import sys

CANDIDATES = {"HNRNPU": ["Q00839-2", "Q00839"], "KPNB1": ["Q14974"], "SF3B1": ["O75533"]}


def read_fasta(path):
    with open(path, encoding="utf-8") as f:
        return "".join(line.strip() for line in f if not line.startswith(">"))


def main():
    menu = json.load(open(sys.argv[1], encoding="utf-8"))
    fasta_dir = sys.argv[2]
    worst = 1.0
    for gene, accessions in CANDIDATES.items():
        residues = {int(p): r["ref_aa"] for p, r in menu["genes"][gene]["residues"].items()}
        print(f"\n{gene}: {len(residues)} residues carry a reference amino acid in the screen data")
        for acc in accessions:
            seq = read_fasta(os.path.join(fasta_dir, f"{acc}.fasta"))
            hits = sum(1 for pos, aa in residues.items() if 1 <= pos <= len(seq)
                       and seq[pos - 1] == aa)
            over = sum(1 for pos in residues if pos > len(seq))
            frac = hits / len(residues)
            print(f"  {acc:10s} {len(seq):5d} aa   agrees at {hits}/{len(residues)} "
                  f"({frac:6.1%})   {over} residue numbers past its end")
            if acc == accessions[0]:
                worst = min(worst, frac)
    print("\nThe first accession of each gene is the frame the box says its numbers use.")
    if worst < 1.0:
        sys.exit(f"\nThat frame does not agree everywhere (worst gene {worst:.1%}); the structural "
                 f"map in the preamble would be misaligned. Do not ship it.")
    print("Every one of them agrees at every residue, so the box's stated frames are correct and "
          "the\npreamble's domain boundaries line up with the menu.")


if __name__ == "__main__":
    main()
