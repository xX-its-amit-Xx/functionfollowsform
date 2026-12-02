#!/usr/bin/env python
"""Track 2, Queen 1 runtime probe.

Settles BY TRYING what can actually run on this machine for the evolutionary /
sequence-to-function track. Four candidate families:

  A  esm2-8m, esm2-35m, esm2-150m   protein language model on CPU
  B  tables                          precomputed score tables (metadata only)
  C  alignments                      Ensembl Compara, InterPro/Pfam, UniRef, aligner install
  D  coevolution                     mutual information + average product correction, and plmDCA

Design rules, each of which exists because of a rule in aiscientist/HIERARCHY.md:

* Every candidate runs in its OWN child process, so a candidate that dies of
  memory does not take the probe with it, and so peak resident memory is the
  peak of that candidate alone.
* The parent polls the child's Windows peak working set and KILLS it above
  --cap-gb. A kill is a measured result ("cap"), not a crash.
* Every record carries the measure: wall seconds, peak working set in MiB, the
  exact sequence length, the exact model id, and the resource-guard reading
  before and after.
* Nothing is tuned. Nothing touches the test box ffff-proto5.
* Downloads land in C:\\Temp\\ffff-track2 (D: has under 4 GB free).

Usage
  python probe.py --all                      run every candidate, write runnable.json
  python probe.py --candidate esm2-8m        run one candidate in-process (child mode)
  python probe.py --list                     list candidate names
"""

from __future__ import annotations

import argparse
import json
import os
import platform
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent.parent                      # .../functionfollowsform
SCRATCH = Path(r"C:\Temp\ffff-track2")
RECORDS = SCRATCH / "probe-records"
HF_HOME = SCRATCH / "hf"
DOWNLOADS = SCRATCH / "downloads"
REFSEQ = REPO / "features" / "reference_sequences.json"
GUARD = Path(
    r"D:\Users\ashenoy00000\.pycharm\Master_Session_Maker\global\resource-guard.ps1"
)

# Lengths that matter: attention cost grows with the square of length, so the
# long proteins are the test, not HRAS. Taken from features/reference_sequences.json.
LENGTH_LADDER = ["HRAS", "HNRNPU", "PELP1", "MED12", "NF1", "BRCA2"]

ESM2_MODELS = {
    "esm2-8m": "facebook/esm2_t6_8M_UR50D",
    "esm2-35m": "facebook/esm2_t12_35M_UR50D",
    "esm2-150m": "facebook/esm2_t30_150M_UR50D",
}

CANDIDATES = list(ESM2_MODELS) + ["tables", "alignments", "coevolution"]

UA = {"User-Agent": "runtime-probe/1.0 (python-requests)"}


# ----------------------------------------------------------------- utilities


def guard_read() -> dict:
    """Resource guard reading. Returns the raw line and the parsed fields."""
    if not GUARD.exists():
        return {"available": False, "reason": "guard script not found"}
    try:
        p = subprocess.run(
            ["powershell", "-NoProfile", "-File", str(GUARD)],
            capture_output=True,
            text=True,
            timeout=120,
        )
    except Exception as exc:  # pragma: no cover
        return {"available": False, "reason": f"{type(exc).__name__}: {exc}"}
    line = (p.stdout or p.stderr or "").strip().splitlines()
    head = line[0] if line else ""
    out = {"available": True, "exit_code": p.returncode, "line": head}
    for tok in head.split():
        if "=" in tok:
            k, v = tok.split("=", 1)
            out[k] = v
    out["state"] = head.split()[0] if head else "unknown"
    return out


def load_sequences() -> dict:
    d = json.loads(REFSEQ.read_text(encoding="utf-8"))
    genes = d["genes"]
    return {
        g: {
            "seq": genes[g]["sequence"],
            "length": genes[g]["length"],
            "sequence_id": genes[g]["sequence_id"],
            "is_canonical": genes[g]["is_canonical"],
        }
        for g in genes
    }


def peak_mib(proc=None) -> float:
    import psutil

    p = proc or psutil.Process()
    try:
        return round(p.memory_info().peak_wset / 2**20, 1)
    except Exception:
        return round(p.memory_info().rss / 2**20, 1)


def write_record(name: str, rec: dict) -> Path:
    RECORDS.mkdir(parents=True, exist_ok=True)
    out = RECORDS / f"{name}.json"
    out.write_text(json.dumps(rec, indent=1, default=str), encoding="utf-8")
    return out


def dir_bytes(path: Path) -> int:
    if not path.exists():
        return 0
    return sum(f.stat().st_size for f in path.rglob("*") if f.is_file())


# -------------------------------------------------------------- candidate A


def run_esm2(name: str, cap_gb: float) -> dict:
    """Download ESM-2 weights and run a forward pass up the length ladder."""
    os.environ["HF_HOME"] = str(HF_HOME)
    os.environ["HF_HUB_DISABLE_TELEMETRY"] = "1"
    os.environ["OMP_NUM_THREADS"] = "2"
    model_id = ESM2_MODELS[name]
    rec = {
        "candidate": name,
        "family": "protein language model, ESM-2, CPU",
        "model_id": model_id,
        "cache_dir": str(HF_HOME),
        "cap_gb": cap_gb,
        "steps": [],
    }

    import torch

    torch.set_num_threads(2)
    rec["torch_version"] = torch.__version__
    rec["threads"] = torch.get_num_threads()

    from transformers import AutoModelForMaskedLM, AutoTokenizer
    import transformers

    rec["transformers_version"] = transformers.__version__

    # --- step 1: weight download / load
    before = dir_bytes(HF_HOME)
    t0 = time.perf_counter()
    tok = AutoTokenizer.from_pretrained(model_id)
    model = AutoModelForMaskedLM.from_pretrained(model_id)
    model.eval()
    t_load = time.perf_counter() - t0
    after = dir_bytes(HF_HOME)
    n_params = sum(p.numel() for p in model.parameters())
    rec["download_and_load"] = {
        "ok": True,
        "wall_s": round(t_load, 2),
        "cache_bytes_added": after - before,
        "cache_bytes_total": after,
        "n_parameters": n_params,
        "peak_wset_mib": peak_mib(),
        "attn_implementation": getattr(model.config, "_attn_implementation", "unknown"),
        "max_position_embeddings": getattr(
            model.config, "max_position_embeddings", None
        ),
        "position_embedding_type": getattr(
            model.config, "position_embedding_type", None
        ),
    }

    seqs = load_sequences()

    # --- step 2: forward pass up the length ladder
    for gene in LENGTH_LADDER:
        if gene not in seqs:
            continue
        seq = seqs[gene]["seq"]
        L = len(seq)
        step = {
            "gene": gene,
            "length_aa": L,
            "sequence_id": seqs[gene]["sequence_id"],
        }
        try:
            enc = tok(seq, return_tensors="pt", truncation=False)
            step["n_tokens"] = int(enc["input_ids"].shape[1])
            t0 = time.perf_counter()
            with torch.no_grad():
                out = model(**enc)
            step["wall_s"] = round(time.perf_counter() - t0, 2)
            step["logits_shape"] = list(out.logits.shape)
            # The quantity a PLM would actually be asked for: a per-position
            # log-softmax over the 20 amino acids. Compute it so the timing is
            # the timing of a USABLE output, not of a bare forward pass.
            lsm = torch.log_softmax(out.logits[0], dim=-1)
            step["logprob_finite"] = bool(torch.isfinite(lsm).all())
            step["peak_wset_mib"] = peak_mib()
            step["ok"] = True
            del out, lsm, enc
        except Exception as exc:
            step["ok"] = False
            step["error"] = f"{type(exc).__name__}: {str(exc)[:400]}"
            step["peak_wset_mib"] = peak_mib()
        rec["steps"].append(step)
        write_record(name, rec)  # checkpoint after every unit of work

    # --- step 3: windowing, only if the longest protein failed or is slow
    longest = next(
        (s for s in rec["steps"] if s.get("gene") == "BRCA2"), None
    )
    if longest is not None:
        rec["windowing"] = window_test(model, tok, seqs["BRCA2"]["seq"], torch)
    rec["peak_wset_mib"] = peak_mib()
    return rec


def window_test(model, tok, seq, torch, window=1022, overlap=256) -> dict:
    """Score a long protein in overlapping windows. Window size and overlap are
    CONSTANTS of the method, recorded here so they can be swept, not hidden."""
    L = len(seq)
    step = window - overlap
    starts = list(range(0, max(1, L - overlap), step))
    out = {
        "window_aa": window,
        "overlap_aa": overlap,
        "n_windows": len(starts),
        "protein_length_aa": L,
        "rule": "position i is scored from the window whose centre is nearest i",
    }
    t0 = time.perf_counter()
    covered = set()
    try:
        for s in starts:
            sub = seq[s : s + window]
            enc = tok(sub, return_tensors="pt", truncation=False)
            with torch.no_grad():
                o = model(**enc)
            torch.log_softmax(o.logits[0], dim=-1)
            covered.update(range(s, min(L, s + window)))
            del o, enc
        out["wall_s"] = round(time.perf_counter() - t0, 2)
        out["positions_covered"] = len(covered)
        out["coverage_frac"] = round(len(covered) / L, 4)
        out["ok"] = True
    except Exception as exc:
        out["ok"] = False
        out["error"] = f"{type(exc).__name__}: {str(exc)[:400]}"
        out["wall_s"] = round(time.perf_counter() - t0, 2)
    out["peak_wset_mib"] = peak_mib()
    return out


# -------------------------------------------------------------- candidate B

# Each entry: the URL whose metadata we ask for, and what the probe is allowed
# to conclude from it. A HEAD request measures SIZE and REACHABILITY. It does
# NOT measure coverage of our genes, and the record says so per table.
TABLES = [
    {
        "name": "AlphaMissense",
        "record_url": "https://zenodo.org/records/10813168",
        "file_urls": [
            "https://zenodo.org/records/10813168/files/AlphaMissense_aa_substitutions.tsv.gz",
            "https://zenodo.org/records/10813168/files/AlphaMissense_isoforms_aa_substitutions.tsv.gz",
        ],
        "keyed_by": "UniProt accession + position + ref + alt",
        "licence_claim": "CC-BY-4.0 with a non-clinical-use note; CONFIRM on the Zenodo record",
    },
    {
        "name": "EVE",
        "record_url": "https://evemodel.org/download/bulk",
        "file_urls": ["https://evemodel.org/api/proteins/bulk/download/"],
        "keyed_by": "protein name + position, per-protein csv in a zip",
        "licence_claim": "CC-BY-NC-SA-4.0 per the site; CONFIRM",
    },
    {
        "name": "ESM-1b human missense table (Brandes et al.)",
        "record_url": "https://huggingface.co/datasets/ntranoslab/esm_variants",
        "file_urls": [
            "https://huggingface.co/datasets/ntranoslab/esm_variants/resolve/main/ALL_hum_isoforms_ESM1b_LLR.zip"
        ],
        "keyed_by": "Ensembl protein / isoform + position + alt",
        "licence_claim": "unstated on the file; CONFIRM on the dataset card",
    },
    {
        "name": "CADD",
        "record_url": "https://cadd.gs.washington.edu/download",
        "file_urls": [
            "https://krishna.gs.washington.edu/download/CADD/v1.7/GRCh38/whole_genome_SNVs.tsv.gz"
        ],
        "keyed_by": "genomic coordinate (needs a transcript mapping to reach a residue)",
        "licence_claim": "free for non-commercial; commercial licence required. CONFIRM",
    },
    {
        "name": "PrimateAI",
        "record_url": "https://basespace.illumina.com/s/yYGFdGih1rXL",
        "file_urls": [],
        "keyed_by": "genomic coordinate",
        "licence_claim": "Illumina BaseSpace account required (login wall)",
    },
]


def run_tables(cap_gb: float) -> dict:
    import requests

    rec = {
        "candidate": "tables",
        "family": "precomputed variant-effect score tables",
        "method": "HTTP HEAD (and one GET of the record page where it is small). "
        "No table was downloaded. Size and reachability only.",
        "c_free_gb_at_probe": round(
            __import__("shutil").disk_usage("C:/").free / 2**30, 2
        ),
        "tables": [],
    }
    for t in TABLES:
        ent = {
            "name": t["name"],
            "record_url": t["record_url"],
            "keyed_by": t["keyed_by"],
            "licence_claim_unverified": t["licence_claim"],
            "files": [],
        }
        for u in t["file_urls"]:
            f = {"url": u}
            try:
                r = requests.head(u, headers=UA, allow_redirects=True, timeout=45)
                f["status"] = r.status_code
                cl = r.headers.get("Content-Length")
                f["content_length_bytes"] = int(cl) if cl and cl.isdigit() else None
                f["content_type"] = r.headers.get("Content-Type")
                if f["content_length_bytes"]:
                    f["gib"] = round(f["content_length_bytes"] / 2**30, 3)
                    f["fits_on_c"] = f["gib"] < rec["c_free_gb_at_probe"] * 0.6
            except Exception as exc:
                f["status"] = None
                f["error"] = f"{type(exc).__name__}: {str(exc)[:200]}"
            ent["files"].append(f)
            time.sleep(0.5)
        # record page reachability, tagged NOT-OPENED unless we read it
        try:
            r = requests.head(
                t["record_url"], headers=UA, allow_redirects=True, timeout=45
            )
            ent["record_page_status"] = r.status_code
        except Exception as exc:
            ent["record_page_status"] = None
            ent["record_page_error"] = f"{type(exc).__name__}: {str(exc)[:200]}"
        rec["tables"].append(ent)
        write_record("tables", rec)
        time.sleep(0.5)
    rec["peak_wset_mib"] = peak_mib()
    return rec


# -------------------------------------------------------------- candidate C

ALIGN_GENES = ["HRAS", "TP53", "MED12", "NF1", "BRCA2"]


def run_alignments(cap_gb: float) -> dict:
    import requests
    import shutil

    seqs = load_sequences()
    rec = {
        "candidate": "alignments",
        "family": "alignment building from public APIs",
        "probes": {},
    }

    # --- C1 Ensembl Compara one-to-one orthologues, WITH aligned sequences
    comp = {
        "endpoint": "https://rest.ensembl.org/homology/symbol/human/{gene}",
        "params": "type=orthologues;sequence=protein;aligned=1;format=full",
        "polite_delay_s": 0.4,
        "genes": [],
    }
    for g in ALIGN_GENES:
        u = (
            f"https://rest.ensembl.org/homology/symbol/human/{g}"
            "?type=orthologues;sequence=protein;aligned=1;content-type=application/json"
        )
        e = {"gene": g, "human_length_aa": seqs.get(g, {}).get("length")}
        t0 = time.perf_counter()
        try:
            r = requests.get(u, headers=UA, timeout=180)
            e["status"] = r.status_code
            e["wall_s"] = round(time.perf_counter() - t0, 2)
            e["bytes"] = len(r.content)
            if r.status_code == 200:
                d = r.json()
                homs = d["data"][0]["homologies"] if d.get("data") else []
                e["n_homologies"] = len(homs)
                types = {}
                for h in homs:
                    types[h.get("type", "?")] = types.get(h.get("type", "?"), 0) + 1
                e["types"] = types
                one2one = [h for h in homs if h.get("type") == "ortholog_one2one"]
                e["n_one_to_one"] = len(one2one)
                if one2one:
                    h = one2one[0]
                    e["aligned_seq_returned"] = "align_seq" in h.get("target", {})
                    e["example_target_species"] = h["target"].get("species")
                    e["example_align_len"] = len(
                        h["target"].get("align_seq", "") or ""
                    )
                    e["source_align_len"] = len(
                        h["source"].get("align_seq", "") or ""
                    )
                    # Is the human row of the alignment gap-free and the same
                    # length as our reference? If not, columns need mapping.
                    src = h["source"].get("align_seq", "") or ""
                    e["source_ungapped_len"] = len(src.replace("-", ""))
                # cache the raw payload so Q2 does not refetch
                p = SCRATCH / "msa" / f"compara_{g}.json"
                p.parent.mkdir(parents=True, exist_ok=True)
                p.write_bytes(r.content)
                e["cached_at"] = str(p)
        except Exception as exc:
            e["status"] = None
            e["error"] = f"{type(exc).__name__}: {str(exc)[:300]}"
            e["wall_s"] = round(time.perf_counter() - t0, 2)
        comp["genes"].append(e)
        write_record("alignments", rec | {"probes": {"ensembl_compara": comp}})
        time.sleep(0.4)
    ok = [e for e in comp["genes"] if e.get("status") == 200]
    if ok:
        comp["mean_wall_s"] = round(sum(e["wall_s"] for e in ok) / len(ok), 2)
        comp["mean_bytes"] = int(sum(e["bytes"] for e in ok) / len(ok))
        comp["projected_47_genes_requests"] = 47
        comp["projected_47_genes_wall_s"] = round(
            47 * (comp["mean_wall_s"] + comp["polite_delay_s"]), 1
        )
        comp["projected_47_genes_bytes"] = 47 * comp["mean_bytes"]
    rec["probes"]["ensembl_compara"] = comp

    # --- C2 InterPro: which Pfam domains hit our proteins, and can we pull an alignment
    ipro = {
        "endpoint": "https://www.ebi.ac.uk/interpro/api/entry/pfam/protein/uniprot/{acc}",
        "genes": [],
        "alignment_endpoint": "https://www.ebi.ac.uk/interpro/api/entry/pfam/{pfam}/?annotation=alignment:full",
    }
    first_pfam = None
    for g in ALIGN_GENES:
        acc = seqs.get(g, {}).get("sequence_id", "")
        acc = acc.split("-")[0]
        e = {"gene": g, "uniprot_acc_queried": acc}
        t0 = time.perf_counter()
        try:
            u = f"https://www.ebi.ac.uk/interpro/api/entry/pfam/protein/uniprot/{acc}?page_size=100"
            r = requests.get(u, headers=UA, timeout=120)
            e["status"] = r.status_code
            e["wall_s"] = round(time.perf_counter() - t0, 2)
            e["bytes"] = len(r.content)
            if r.status_code == 200:
                d = r.json()
                res = d.get("results", [])
                e["n_pfam_entries"] = len(res)
                accs = []
                covered = 0
                for it in res:
                    a = it["metadata"]["accession"]
                    accs.append(a)
                    for pr in it.get("proteins", []):
                        for loc in pr.get("entry_protein_locations", []) or []:
                            for frag in loc.get("fragments", []) or []:
                                covered += frag["end"] - frag["start"] + 1
                e["pfam_accessions"] = accs
                e["residues_in_a_pfam_domain"] = covered
                if e.get("human_length_aa") is None and g in seqs:
                    e["human_length_aa"] = seqs[g]["length"]
                if g in seqs and seqs[g]["length"]:
                    e["frac_protein_in_a_pfam_domain"] = round(
                        covered / seqs[g]["length"], 4
                    )
                if accs and first_pfam is None:
                    first_pfam = accs[0]
        except Exception as exc:
            e["status"] = None
            e["error"] = f"{type(exc).__name__}: {str(exc)[:300]}"
            e["wall_s"] = round(time.perf_counter() - t0, 2)
        ipro["genes"].append(e)
        time.sleep(0.4)
    if first_pfam:
        al = {"pfam": first_pfam}
        t0 = time.perf_counter()
        try:
            u = (
                f"https://www.ebi.ac.uk/interpro/wwwapi/entry/pfam/{first_pfam}/"
                "?annotation=alignment:full&download"
            )
            r = requests.get(u, headers=UA, timeout=300)
            al["status"] = r.status_code
            al["wall_s"] = round(time.perf_counter() - t0, 2)
            al["bytes"] = len(r.content)
            al["content_type"] = r.headers.get("Content-Type")
            if r.status_code == 200 and r.content:
                p = SCRATCH / "msa" / f"pfam_{first_pfam}_full.gz"
                p.write_bytes(r.content)
                al["cached_at"] = str(p)
                try:
                    import gzip

                    txt = gzip.decompress(r.content).decode("utf-8", "replace")
                    al["gunzipped_bytes"] = len(txt)
                    al["n_alignment_rows"] = sum(
                        1 for ln in txt.splitlines() if ln.strip() and ln[0] != "#"
                    )
                    al["first_row_prefix"] = txt.splitlines()[0][:120] if txt else ""
                except Exception as exc:
                    al["gunzip_error"] = f"{type(exc).__name__}: {str(exc)[:200]}"
        except Exception as exc:
            al["status"] = None
            al["error"] = f"{type(exc).__name__}: {str(exc)[:300]}"
            al["wall_s"] = round(time.perf_counter() - t0, 2)
        ipro["alignment_pull"] = al
    rec["probes"]["interpro_pfam"] = ipro
    write_record("alignments", rec)

    # --- C3 UniRef cluster membership
    uni = {"endpoint": "https://rest.uniprot.org/uniref/search", "probes": []}
    for g, acc in [("HRAS", "P01112"), ("BRCA2", "P51587")]:
        e = {"gene": g, "acc": acc}
        t0 = time.perf_counter()
        try:
            u = (
                "https://rest.uniprot.org/uniref/search?query=uniprot_id:"
                f"{acc}&fields=id,name,count,identity&format=json&size=10"
            )
            r = requests.get(u, headers=UA, timeout=120)
            e["status"] = r.status_code
            e["wall_s"] = round(time.perf_counter() - t0, 2)
            e["bytes"] = len(r.content)
            if r.status_code == 200:
                d = r.json()
                e["clusters"] = [
                    {
                        "id": c.get("id"),
                        "identity": c.get("entryType") or c.get("identity"),
                        "member_count": c.get("memberCount"),
                        "name": (c.get("name") or "")[:80],
                    }
                    for c in d.get("results", [])
                ]
        except Exception as exc:
            e["status"] = None
            e["error"] = f"{type(exc).__name__}: {str(exc)[:300]}"
        uni["probes"].append(e)
        time.sleep(0.4)
    rec["probes"]["uniref"] = uni

    # --- C4 is an aligner installable at all
    tools = {"on_path": {}, "pip_dry_run": {}}
    for exe in ["mafft", "muscle", "clustalo", "hmmalign", "famsa"]:
        tools["on_path"][exe] = bool(shutil.which(exe))
    for pkg in ["pyfamsa", "pymuscle5"]:
        t0 = time.perf_counter()
        try:
            p = subprocess.run(
                [
                    sys.executable,
                    "-m",
                    "pip",
                    "install",
                    "--dry-run",
                    "--no-input",
                    "--quiet",
                    "--report",
                    "-",
                    pkg,
                ],
                capture_output=True,
                text=True,
                timeout=300,
            )
            out = {"exit_code": p.returncode, "wall_s": round(time.perf_counter() - t0, 2)}
            if p.returncode == 0:
                try:
                    rep = json.loads(p.stdout)
                    out["wheels"] = [
                        {
                            "name": i["metadata"]["name"],
                            "version": i["metadata"]["version"],
                            "url": i.get("download_info", {}).get("url", "")[-90:],
                        }
                        for i in rep.get("install", [])
                    ]
                except Exception:
                    out["stdout_tail"] = p.stdout[-400:]
            else:
                out["stderr_tail"] = (p.stderr or "")[-400:]
            tools["pip_dry_run"][pkg] = out
        except Exception as exc:
            tools["pip_dry_run"][pkg] = {"error": f"{type(exc).__name__}: {str(exc)[:200]}"}
    rec["probes"]["aligner_install"] = tools
    rec["peak_wset_mib"] = peak_mib()
    return rec


# -------------------------------------------------------------- candidate D


def mi_apc(msa_int, L, q=21, pseudo=0.5, block=256):
    """Mutual information with average product correction, computed in column
    blocks so the joint-count tensor is never materialised for all pairs at once.

    msa_int : (N, L) uint8 array of state indices in [0, q)
    Returns the L x L corrected MI matrix (float32) and the raw MI matrix.

    Why blocked: the dense one-hot Gram matrix is (q*L) x (q*L). At L=3418 and
    q=21 that is 71,778^2 float32 = 19.2 GiB, which does not fit. A block of
    256 columns against 256 columns is (21*256)^2 float32 = 110 MiB.
    """
    import numpy as np

    N = msa_int.shape[0]
    # single-column frequencies
    f1 = np.zeros((L, q), dtype=np.float64)
    for a in range(q):
        f1[:, a] = (msa_int == a).sum(axis=0)
    f1 = (f1 + pseudo) / (N + q * pseudo)
    h1 = -(f1 * np.log(f1)).sum(axis=1)

    mi = np.zeros((L, L), dtype=np.float32)
    onehot_cache = {}

    def oh(lo, hi):
        if (lo, hi) not in onehot_cache:
            sub = msa_int[:, lo:hi]
            m = (sub[:, :, None] == np.arange(q)[None, None, :]).astype(np.float32)
            onehot_cache.clear()
            onehot_cache[(lo, hi)] = m.reshape(N, -1)
        return onehot_cache[(lo, hi)]

    for lo_i in range(0, L, block):
        hi_i = min(L, lo_i + block)
        Xi = (msa_int[:, lo_i:hi_i][:, :, None] == np.arange(q)[None, None, :]).astype(
            np.float32
        ).reshape(N, -1)
        for lo_j in range(lo_i, L, block):
            hi_j = min(L, lo_j + block)
            Xj = (
                msa_int[:, lo_j:hi_j][:, :, None] == np.arange(q)[None, None, :]
            ).astype(np.float32).reshape(N, -1)
            G = Xi.T @ Xj  # joint counts, (q*bi) x (q*bj)
            bi, bj = hi_i - lo_i, hi_j - lo_j
            G = G.reshape(bi, q, bj, q)
            f2 = (G + pseudo / q) / (N + q * pseudo)
            fi = f1[lo_i:hi_i][:, :, None, None]
            fj = f1[lo_j:hi_j][None, None, :, :]
            with np.errstate(divide="ignore", invalid="ignore"):
                term = f2 * np.log(f2 / (fi * fj))
            term[~np.isfinite(term)] = 0.0
            blk = term.sum(axis=(1, 3)).astype(np.float32)
            mi[lo_i:hi_i, lo_j:hi_j] = blk
            mi[lo_j:hi_j, lo_i:hi_i] = blk.T
            del G, f2, term, blk, Xj
        del Xi
    np.fill_diagonal(mi, 0.0)
    # average product correction
    col_mean = mi.sum(axis=1) / (L - 1)
    all_mean = mi.sum() / (L * (L - 1))
    apc = np.outer(col_mean, col_mean) / all_mean
    corrected = mi - apc.astype(np.float32)
    np.fill_diagonal(corrected, 0.0)
    return corrected, mi, h1


def run_coevolution(cap_gb: float) -> dict:
    import numpy as np

    rng = np.random.default_rng(20261202)
    rec = {
        "candidate": "coevolution",
        "family": "mutual information + average product correction, and pseudolikelihood DCA",
        "note": "Alignments here are SYNTHETIC: random state draws at the shape a real "
        "alignment would have. This measures COST ONLY. It measures nothing about "
        "whether coevolution carries signal in these proteins.",
        "mi_apc": [],
        "dca": [],
        "memory_arithmetic": {},
    }

    # --- D1 MI + APC up the length ladder, N fixed at a plausible orthologue depth
    N = 200
    for L in [200, 500, 1000, 1500, 2177, 2818, 3418]:
        e = {"L": L, "N": N, "q": 21, "block": 256}
        try:
            msa = rng.integers(0, 21, size=(N, L), dtype=np.int8)
            t0 = time.perf_counter()
            corrected, mi, h1 = mi_apc(msa, L)
            e["wall_s"] = round(time.perf_counter() - t0, 2)
            e["matrix_mib"] = round(corrected.nbytes / 2**20, 1)
            e["peak_wset_mib"] = peak_mib()
            e["finite"] = bool(np.isfinite(corrected).all())
            e["ok"] = True
            del msa, corrected, mi
        except MemoryError as exc:
            e["ok"] = False
            e["error"] = f"MemoryError: {str(exc)[:200]}"
            e["peak_wset_mib"] = peak_mib()
        except Exception as exc:
            e["ok"] = False
            e["error"] = f"{type(exc).__name__}: {str(exc)[:300]}"
            e["peak_wset_mib"] = peak_mib()
        rec["mi_apc"].append(e)
        write_record("coevolution", rec)
        if not e.get("ok"):
            break

    # --- D2 the arithmetic that decides plmDCA before we run it
    for L in [200, 500, 1000, 2177, 3418]:
        q = 21
        pairs = L * (L - 1) // 2
        coup = pairs * q * q
        rec["memory_arithmetic"][str(L)] = {
            "n_pairs": pairs,
            "coupling_parameters": coup,
            "couplings_float32_gib": round(coup * 4 / 2**30, 3),
            "with_grad_and_adam_x4_gib": round(coup * 4 * 4 / 2**30, 3),
            "dense_onehot_gram_float32_gib": round((q * L) ** 2 * 4 / 2**30, 3),
        }

    # --- D3 pseudolikelihood DCA, actually attempted, smallest first
    try:
        import torch

        torch.set_num_threads(2)
        for L in [100, 200, 400, 800, 1600, 3418]:
            e = {"L": L, "N": N, "q": 21, "iters": 5, "optimiser": "Adam lr=0.05"}
            try:
                msa = rng.integers(0, 21, size=(N, L))
                X = torch.nn.functional.one_hot(
                    torch.as_tensor(msa, dtype=torch.long), 21
                ).float()
                J = torch.zeros(L, 21, L, 21, requires_grad=True)
                h = torch.zeros(L, 21, requires_grad=True)
                opt = torch.optim.Adam([J, h], lr=0.05)
                t0 = time.perf_counter()
                for _ in range(5):
                    opt.zero_grad()
                    # pseudolikelihood: predict each column from all others
                    logits = h[None] + torch.einsum("nkb,iakb->nia", X, J)
                    lsm = torch.log_softmax(logits, dim=-1)
                    nll = -(lsm * X).sum() / N
                    reg = 0.01 * (J**2).sum()
                    (nll + reg).backward()
                    opt.step()
                e["wall_s_5_iters"] = round(time.perf_counter() - t0, 2)
                e["J_gib"] = round(J.numel() * 4 / 2**30, 3)
                e["peak_wset_mib"] = peak_mib()
                e["final_nll"] = float(nll.detach())
                e["ok"] = True
                del J, h, X, msa, opt, logits, lsm, nll
            except Exception as exc:
                e["ok"] = False
                e["error"] = f"{type(exc).__name__}: {str(exc)[:300]}"
                e["peak_wset_mib"] = peak_mib()
            rec["dca"].append(e)
            write_record("coevolution", rec)
            if not e.get("ok"):
                break
    except ImportError as exc:
        rec["dca_error"] = f"torch unavailable: {exc}"
    rec["peak_wset_mib"] = peak_mib()
    return rec


# ------------------------------------------------------------------- driver

DISPATCH = {
    "tables": run_tables,
    "alignments": run_alignments,
    "coevolution": run_coevolution,
}


def run_child(name: str, cap_gb: float) -> dict:
    t0 = time.perf_counter()
    rec = {"candidate": name, "started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    try:
        if name in ESM2_MODELS:
            rec |= run_esm2(name, cap_gb)
        else:
            rec |= DISPATCH[name](cap_gb)
        rec["child_ok"] = True
    except Exception as exc:
        import traceback

        rec["child_ok"] = False
        rec["child_error"] = f"{type(exc).__name__}: {exc}"
        rec["traceback_tail"] = traceback.format_exc()[-1200:]
    rec["total_wall_s"] = round(time.perf_counter() - t0, 2)
    rec["peak_wset_mib"] = peak_mib()
    write_record(name, rec)
    return rec


def supervise(name: str, cap_gb: float, timeout_s: int) -> dict:
    """Spawn one candidate as a child, poll its peak working set, kill above cap."""
    import psutil

    before = guard_read()
    cmd = [sys.executable, "-P", str(HERE / "probe.py"), "--candidate", name,
           "--cap-gb", str(cap_gb), "--child"]
    t0 = time.perf_counter()
    p = subprocess.Popen(cmd, cwd=str(HERE), stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT, text=True)
    ps = psutil.Process(p.pid)
    peak = 0.0
    killed = None
    while p.poll() is None:
        try:
            mi = ps.memory_info()
            peak = max(peak, mi.peak_wset / 2**20)
            if peak > cap_gb * 1024:
                p.kill()
                killed = f"peak working set {peak:.0f} MiB exceeded cap {cap_gb} GiB"
                break
        except Exception:
            pass
        if time.perf_counter() - t0 > timeout_s:
            p.kill()
            killed = f"timeout after {timeout_s}s"
            break
        time.sleep(0.25)
    out, _ = p.communicate()
    wall = round(time.perf_counter() - t0, 2)
    after = guard_read()
    rec_path = RECORDS / f"{name}.json"
    rec = json.loads(rec_path.read_text(encoding="utf-8")) if rec_path.exists() else {}
    rec["supervisor"] = {
        "exit_code": p.returncode,
        "wall_s": wall,
        "peak_wset_mib_observed_by_parent": round(peak, 1),
        "cap_gb": cap_gb,
        "timeout_s": timeout_s,
        "killed": killed,
        "stdout_tail": (out or "")[-1500:],
        "guard_before": before,
        "guard_after": after,
    }
    write_record(name, rec)
    return rec


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--candidate")
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--child", action="store_true")
    ap.add_argument("--cap-gb", type=float, default=8.0)
    ap.add_argument("--timeout-s", type=int, default=2400)
    a = ap.parse_args()

    if a.list:
        print("\n".join(CANDIDATES))
        return 0
    SCRATCH.mkdir(parents=True, exist_ok=True)
    RECORDS.mkdir(parents=True, exist_ok=True)

    if a.child:
        if a.candidate not in CANDIDATES:
            print(f"unknown candidate {a.candidate}", file=sys.stderr)
            return 2
        r = run_child(a.candidate, a.cap_gb)
        print(f"[child] {a.candidate} ok={r.get('child_ok')} "
              f"wall={r.get('total_wall_s')}s peak={r.get('peak_wset_mib')}MiB")
        return 0 if r.get("child_ok") else 1

    names = CANDIDATES if a.all else ([a.candidate] if a.candidate else [])
    if not names:
        ap.print_help()
        return 2
    env = {
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "machine_note": "shared box; see guard_before/guard_after per candidate",
        "probed_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    }
    results = {}
    for n in names:
        print(f"=== {n}", flush=True)
        results[n] = supervise(n, a.cap_gb, a.timeout_s)
        print(f"    exit={results[n]['supervisor']['exit_code']} "
              f"wall={results[n]['supervisor']['wall_s']}s "
              f"peak={results[n]['supervisor']['peak_wset_mib_observed_by_parent']}MiB "
              f"killed={results[n]['supervisor']['killed']}", flush=True)
    (RECORDS / "_env.json").write_text(json.dumps(env, indent=1), encoding="utf-8")
    print(json.dumps({k: v.get("supervisor", {}) for k, v in results.items()},
                     indent=1, default=str)[:4000])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
