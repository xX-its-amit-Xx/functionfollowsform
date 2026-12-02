"""Unified repository health check across all four FunctionFollowsForm workstreams.

Run from the repository root:
    python -P check_all.py

Checks, in order, with zero network access and zero API calls:
  1. Strict RFC 8259 JSON validity (forbids bare NaN / Infinity) across all tracked folders.
  2. Ground-truth, case-study and research-unit provenance & verbatim-quote rules (FULL/PART only).
  3. Cross-workstream reference chemistry & genetic-code reachability consistency.
  4. Built BroadBox sandboxes leak audit (harness/leak_audit.py on starter/sandboxes/ffff-proto*).
  5. sandbox_eval unit test suite (standard library unittest).
  6. mechanismbox knowledge-layer and budgeted-episode suites (including live sandbox_eval scoring).
  7. variantbox test suite (pytest).

Exit status 0 if every check passes, 1 otherwise.
"""
from __future__ import annotations

import glob
from itertools import product
import json
import os
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
SKIP_DIRS = {".git", "node_modules", ".venv", "__pycache__", "starter", "_backup", "outputs"}


def section(title: str) -> None:
    print(f"\n=== {title} ===")


def check_rfc8259_json() -> int:
    section("1. Strict RFC 8259 JSON compliance")
    bad: list[tuple[str, str]] = []
    checked = 0
    for dirpath, dirnames, filenames in os.walk(ROOT):
        dirnames[:] = [d for d in dirnames if d not in SKIP_DIRS and not d.endswith(".egg-info")]
        for fname in filenames:
            if not fname.endswith(".json"):
                continue
            fpath = Path(dirpath) / fname
            checked += 1
            try:
                text = fpath.read_text(encoding="utf-8")
                json.loads(
                    text,
                    parse_constant=lambda c: (_ for _ in ()).throw(
                        ValueError(f"non-RFC8259 constant {c}")
                    ),
                )
            except Exception as exc:
                bad.append((str(fpath.relative_to(ROOT)), str(exc)))
    if bad:
        for rel, err in bad:
            print(f"  FAIL  {rel}: {err}")
        return len(bad)
    print(f"  ok    {checked} JSON files conform strictly to RFC 8259 (no NaN/Infinity)")
    return 0


def check_provenance_and_validators() -> int:
    section("2. Provenance, schema & verbatim-quote audit")
    failures = 0

    gt = subprocess.run(
        [sys.executable, "-P", str(ROOT / "groundtruth" / "validate.py")],
        cwd=ROOT,
        capture_output=True,
        text=True,
    )
    if gt.returncode != 0:
        print(f"  FAIL  groundtruth/validate.py:\n{gt.stdout}\n{gt.stderr}")
        failures += 1
    else:
        summary_line = (gt.stdout.strip().splitlines() or ["ok"])[-1]
        print(f"  ok    groundtruth/validate.py ({summary_line})")

    req_cs = ("id", "title", "system", "observation", "explanation_status", "evidence_tier", "source")
    valid_reads = {"FULL", "PART", "SCAN", "ABSTRACT", "SUMMARY", "SECONDHAND", "NOT-OPENED"}
    cs_files = sorted((ROOT / "casestudies").glob("*.json"))
    cs_bad = []
    for fpath in cs_files:
        rec = json.loads(fpath.read_text(encoding="utf-8"))
        miss = [k for k in req_cs if not rec.get(k)]
        src = rec.get("source") or {}
        rd = src.get("read")
        if miss:
            cs_bad.append(f"{fpath.name}: missing {miss}")
        if rec.get("explanation_status") not in ("explained", "partly", "unexplained"):
            cs_bad.append(f"{fpath.name}: invalid explanation_status")
        if rec.get("evidence_tier") not in ("T1", "T2", "T3"):
            cs_bad.append(f"{fpath.name}: invalid evidence_tier")
        if rd not in valid_reads or not src.get("url"):
            cs_bad.append(f"{fpath.name}: invalid source url/read")
        if src.get("quote") and rd not in ("FULL", "PART"):
            cs_bad.append(f"{fpath.name}: verbatim quote on {rd} read")
        if fpath.stem != rec.get("id"):
            cs_bad.append(f"{fpath.name}: stem != id {rec.get('id')!r}")
    if cs_bad:
        for msg in cs_bad:
            print(f"  FAIL  casestudies/{msg}")
        failures += len(cs_bad)
    else:
        print(f"  ok    {len(cs_files)} case studies pass schema and FULL/PART quote rules")

    u_files = sorted((ROOT / "research").glob("u*.json"))
    u_bad = []
    for fpath in u_files:
        doc = json.loads(fpath.read_text(encoding="utf-8"))
        for idx, ex in enumerate(doc.get("excerpts") or []):
            if ex.get("read") not in ("FULL", "PART"):
                u_bad.append(f"{fpath.name}: excerpts[{idx}] has read={ex.get('read')!r}")
    if u_bad:
        for msg in u_bad:
            print(f"  FAIL  research/{msg}")
        failures += len(u_bad)
    else:
        print(f"  ok    {len(u_files)} research units have only FULL/PART verbatim excerpts")

    return failures


def check_chemistry_reconciliation() -> int:
    section("3. Cross-workstream chemistry & genetic-code consistency")
    sys.path.insert(0, str(ROOT / "src"))
    sys.path.insert(0, str(ROOT / "variantbox" / "src"))
    from mechanismbox import chemistry as mb_chem
    from variantbox import sequtil as vb_seq

    sc = json.loads((ROOT / "knowledge" / "protein" / "substitution_chemistry.json").read_text(encoding="utf-8"))
    failures = 0

    for a in mb_chem.RESIDUES:
        for b in mb_chem.RESIDUES:
            v1 = mb_chem.BLOSUM62[(a, b)]
            v2 = sc["blosum62"]["matrix"][a][b]
            v3 = vb_seq.blosum62(a, b)
            if not (v1 == v2 == v3):
                print(f"  FAIL  BLOSUM62 mismatch at ({a},{b}): {v1} vs {v2} vs {v3}")
                failures += 1
    for a in mb_chem.RESIDUES:
        if mb_chem.HYDROPATHY[a] != sc["properties"]["by_residue"][a]["hydropathy_kd"]:
            print(f"  FAIL  Hydropathy mismatch at {a}")
            failures += 1
        if mb_chem.VOLUME[a] != sc["properties"]["by_residue"][a]["volume_A3"]:
            print(f"  FAIL  Volume mismatch at {a}")
            failures += 1

    bases = "TCAG"
    aa_table = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
    codons = {"".join(c): aa_table[i] for i, c in enumerate(product(bases, repeat=3))}
    cbe_pairs = set()
    for cod, aa in codons.items():
        if aa == "*":
            continue
        for idx, nt in enumerate(cod):
            for mut in bases:
                if (nt, mut) in {("C", "T"), ("G", "A")}:
                    alt = codons[cod[:idx] + mut + cod[idx + 1 :]]
                    if alt != "*" and alt != aa:
                        cbe_pairs.add(f"{aa}->{alt}")
    recorded_cbe = set(sc.get("mutagenesis_reachability", {}).get("cbe_pairs", []))
    if cbe_pairs != recorded_cbe or len(cbe_pairs) != 26:
        print(f"  FAIL  CBE reachability mismatch: computed {len(cbe_pairs)}, recorded {len(recorded_cbe)}")
        failures += 1

    if failures == 0:
        print("  ok    400/400 BLOSUM62 cells, 20/20 volumes & hydropathies, and 26/380 CBE pairs match")
    return failures


def check_leak_audits() -> int:
    section("4. Built BroadBox sandbox leak audits")
    boxes = sorted(
        Path(p)
        for p in glob.glob(str(ROOT / "starter" / "sandboxes" / "ffff-proto*"))
        if "backup" not in os.path.basename(p) and "bak" not in os.path.basename(p)
    )
    built = [b for b in boxes if (b / "private").is_dir()]
    if not built:
        print("  skip  no built starter/sandboxes/ffff-proto*/private folders present")
        return 0
    failures = 0
    for box in built:
        res = subprocess.run(
            [sys.executable, "-P", str(ROOT / "harness" / "leak_audit.py"), "--box", box.name],
            cwd=ROOT,
            capture_output=True,
            text=True,
        )
        if res.returncode != 0:
            print(f"  FAIL  leak_audit --box {box.name}:\n{res.stdout}\n{res.stderr}")
            failures += 1
        else:
            last = (res.stdout.strip().splitlines() or ["clean"])[-1]
            print(f"  ok    {box.name}: {last}")
    return failures


def run_suite(label: str, cmd: list[str], extra_env: dict[str, str] | None = None) -> int:
    section(label)
    env = dict(os.environ)
    if extra_env:
        env.update(extra_env)
    res = subprocess.run(cmd, cwd=ROOT, env=env, capture_output=True, text=True)
    if res.returncode != 0:
        print(f"  FAIL  {' '.join(cmd)}\n{res.stdout[-2000:]}\n{res.stderr[-2000:]}")
        return 1
    lines = [ln.strip() for ln in (res.stdout + "\n" + res.stderr).splitlines() if ln.strip()]
    tail = lines[-1] if lines else "passed"
    print(f"  ok    {tail}")
    return 0


def main() -> int:
    failures = 0
    failures += check_rfc8259_json()
    failures += check_provenance_and_validators()
    failures += check_chemistry_reconciliation()
    failures += check_leak_audits()
    failures += run_suite(
        "5. sandbox_eval unit test suite",
        [sys.executable, "-P", "-m", "unittest", "discover", "-s", "sandbox_eval/tests"],
    )
    failures += run_suite(
        "6a. mechanismbox knowledge-layer suite",
        [sys.executable, "-P", "tests/test_knowledge.py"],
        {"PYTHONPATH": str(ROOT / "src")},
    )
    failures += run_suite(
        "6b. mechanismbox episode + sandbox_eval integration suite",
        [sys.executable, "-P", "tests/test_episode.py"],
        {"PYTHONPATH": str(ROOT / "src")},
    )
    failures += run_suite(
        "7. variantbox pytest suite",
        [sys.executable, "-P", "-m", "pytest", "variantbox/tests", "-q"],
        {"PYTHONPATH": str(ROOT / "variantbox" / "src")},
    )

    print("\n" + "=" * 64)
    if failures:
        print(f"FAILED: {failures} check group(s) reported problems.")
        return 1
    print("ALL CHECKS PASSED across all four workstreams.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
