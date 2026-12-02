"""Zero-shot ESM-2 masked-marginal scores for every change of the three target proteins.

A public protein language model, trained on UniRef sequences only: it has seen no screen result and
no benchmark answer. For each canonical residue, mask it, read the model's log-probabilities, and
score a substitution as log p(alt) - log p(ref). Negative means the model finds the new residue
less plausible there. Residues are numbered on the canonical UniProt sequence (HNRNPU's box numbers
shift by +19 from 213, see analyse_probe.to_canonical). SF3B1 is longer than the model's 1022-token
limit, so each residue is scored inside the window of 1022 residues that contains it.

This is a candidate feature for agent/nested_eval.py and is only adopted if it survives the same
nested gates as everything else. It needs torch and transformers, which the repo does not depend on:

  uv venv /tmp/esmenv/.venv && uv pip install --python /tmp/esmenv/.venv/bin/python torch transformers numpy
  /tmp/esmenv/.venv/bin/python agent/esm_features.py <menu.json> <out.json> [model-id]
"""
import json
import os
import sys

import torch
from transformers import AutoModelForMaskedLM, AutoTokenizer

HERE = os.path.dirname(os.path.abspath(__file__))
KNOW = os.path.join(os.path.dirname(HERE), "knowledge", "protein")
UNIPROT = {"HNRNPU": "Q00839", "KPNB1": "Q14974", "SF3B1": "O75533"}
WINDOW = 1022


def fasta(acc):
    text = open(os.path.join(KNOW, "sequences", f"{acc}.fasta"), encoding="utf-8").read()
    return "".join(l.strip() for l in text.split("\n") if not l.startswith(">"))


def to_canonical(gene, pos):
    return pos if gene != "HNRNPU" or pos < 213 else pos + 19


def main():
    menu = json.load(open(sys.argv[1], encoding="utf-8"))
    out_path = sys.argv[2]
    model_id = sys.argv[3] if len(sys.argv) > 3 else "facebook/esm2_t30_150M_UR50D"
    tok = AutoTokenizer.from_pretrained(model_id)
    model = AutoModelForMaskedLM.from_pretrained(model_id).eval()
    torch.set_num_threads(max(1, os.cpu_count() or 1))
    aa_ids = {a: tok.convert_tokens_to_ids(a) for a in "ACDEFGHIKLMNPQRSTVWY"}
    result = {}
    for gene, acc in UNIPROT.items():
        seq = fasta(acc)
        residues = menu["genes"][gene]["residues"]
        result[gene] = {}
        for n, (pos, res) in enumerate(sorted(residues.items(), key=lambda kv: int(kv[0]))):
            c = to_canonical(gene, int(pos))
            if seq[c - 1] != res["ref_aa"]:
                sys.exit(f"{gene} {pos}: menu says {res['ref_aa']}, sequence has {seq[c - 1]}")
            start = max(0, min(c - 1 - WINDOW // 2, len(seq) - WINDOW))
            window = seq[start:start + WINDOW]
            idx = c - 1 - start
            ids = tok(window, return_tensors="pt")["input_ids"]
            ids[0, idx + 1] = tok.mask_token_id          # +1 for the BOS token
            with torch.no_grad():
                logp = torch.log_softmax(model(input_ids=ids).logits[0, idx + 1], dim=-1)
            ref = logp[aa_ids[res["ref_aa"]]].item()
            result[gene][str(c)] = {a: round(logp[aa_ids[a]].item() - ref, 4)
                                    for a in aa_ids if a != res["ref_aa"]}
            if n % 25 == 0:
                print(f"{gene} {n}/{len(residues)}", flush=True)
    json.dump({"model": model_id, "canonical_numbering": True, "llr": result},
              open(out_path, "w"))
    print("wrote", out_path)


if __name__ == "__main__":
    main()
