"""Write a local, human-readable report of EXACTLY what ground truth is inside a built box.

    python -P harness/box_report.py --box ffff-proto2

Writes <box>/private/GROUND-TRUTH-REPORT.html and opens nothing. It lands inside private/, which
.gitignore excludes, because it lists the held-out answers in full: this is the owner's view, not
the agent's, and it must never be published or committed.
"""
import argparse, csv, collections, datetime, html, json, os, statistics as st

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--box", default="ffff-proto2")
    a = ap.parse_args()
    box = os.path.join(ROOT, "starter", "sandboxes", a.box)
    priv = os.path.join(box, "private")
    if not os.path.isdir(priv):
        raise SystemExit(f"{priv} does not exist: build the box first (see RUNNING.md).")

    cfg = json.load(open(os.path.join(box, "sandbox.json"), encoding="utf-8"))
    table = list(csv.DictReader(open(os.path.join(priv, "lfc.csv"), encoding="utf-8")))
    held = {}
    for f in sorted(os.listdir(priv)):
        if f.endswith("_cases.json"):
            held[f[:-11]] = json.load(open(os.path.join(priv, f), encoding="utf-8"))
    truth = {}
    for r in table:
        truth[(r["gene"], int(r["position"]), r["alt_aa"])] = (float(r["lfc"]), int(float(r["n_guides"])))

    # The fatal cut and the per-case labels come from the box's own meta file, never from a guess:
    # an earlier version read the first number it found in the code and got -0.041 instead of
    # -0.8547, which silently relabelled most of the set.
    meta = json.load(open(os.path.join(priv, "case_meta.json"), encoding="utf-8"))
    thr = meta.get("cut")
    CASES = meta.get("cases") or {}

    rows, per = [], collections.defaultdict(lambda: collections.Counter())
    for gene, cases in held.items():
        for c in cases:
            k = (c["input"]["gene"], int(c["input"]["position"]), c["input"]["alt_aa"])
            lfc, ng = truth.get(k, (None, None))
            cm = CASES.get(c["id"]) or {}
            if lfc is None and cm.get("lfc") is not None:
                lfc = cm["lfc"]
            if ng is None:
                ng = cm.get("n_guides")
            # prefer the box's own label; fall back to the cut only if it is absent
            fatal = cm.get("fatal")
            if fatal is None:
                fatal = None if lfc is None or thr is None else lfc < thr
            fatal = bool(fatal) if fatal is not None else None
            kind = "stop-gain" if c["input"]["alt_aa"] == "*" else "missense"
            rows.append(dict(id=c["id"], gene=k[0], pos=k[1], alt=k[2], lfc=lfc, n=ng,
                             fatal=fatal, kind=kind))
            per[gene][kind] += 1
            if fatal:
                per[gene]["fatal"] += 1
            if ng == 1:
                per[gene]["single-guide"] += 1
    rows.sort(key=lambda r: (r["gene"], r["pos"]))
    allng = collections.Counter(r["n"] for r in rows if r["n"])
    lf = [r["lfc"] for r in rows if r["lfc"] is not None]

    def esc(x):
        return html.escape(str(x))
    tr = "".join(
        f"<tr class='{'f' if r['fatal'] else ''}'><td>{esc(r['id'])}<td>{esc(r['gene'])}<td>{r['pos']}"
        f"<td>{esc(r['alt'])}<td>{r['kind']}<td class=n>{'' if r['lfc'] is None else f'{r[chr(34)+chr(34)] if False else r[chr(39)+chr(39)] if False else r[chr(108)+chr(102)+chr(99)]:+.4f}'}"
        f"<td class=n>{r['n'] or ''}<td><b>{'FATAL' if r['fatal'] else 'not fatal' if r['fatal'] is not None else '?'}</b>"
        for r in rows)
    pergene = "".join(
        f"<tr><td>{esc(g)}<td class=n>{c['missense']}<td class=n>{c['stop-gain']}<td class=n>{c['fatal']}"
        f"<td class=n>{c['single-guide']}" for g, c in sorted(per.items()))
    doc = f"""<!doctype html><meta charset=utf-8><title>Ground truth in {esc(a.box)}</title>
<style>body{{font:14px/1.5 system-ui,sans-serif;max-width:1000px;margin:1em auto;padding:0 1em}}
table{{border-collapse:collapse;width:100%;margin:.5em 0}}td,th{{border-bottom:1px solid #ccc;padding:3px 6px;text-align:left}}
.n{{text-align:right;font-variant-numeric:tabular-nums}}tr.f{{background:#fee}}
.warn{{background:#fff4e5;border-left:4px solid #d98e04;padding:.6em 1em;margin:1em 0}}
code{{background:#f4f4f4;padding:0 3px}}</style>
<h1>Ground truth inside <code>{esc(a.box)}</code></h1>
<p>Generated {datetime.datetime.now():%Y-%m-%d %H:%M} from the box's own <code>private/</code> folder.
This is the owner's view. It lists the hidden answers in full, so it sits inside <code>private/</code>,
which <code>.gitignore</code> excludes. <b>Do not publish or commit it.</b></p>

<div class=warn><b>What these numbers are, and are not.</b> Each value is the mean log fold change
(LFC) of the guides making that one amino-acid change, pooled over the screens used. A negative LFC
means cells carrying the edit were lost. It is <b>not</b> a measure of how the cell died, and the
screens' conditions (plain growth versus drug or stressor) could not be verified, so an LFC may
reflect drug resistance rather than viability.</div>

<h2>Where it comes from</h2>
<ul>
<li>Hanna et al. 2021 base-editing screens, repackaged as Zenodo dataset 4, CC BY 4.0. Public data only.</li>
<li>Curated by <code>data/curate_zenodo.py</code>, box built by <code>research/u20_build2.py</code>; both
in this repository, so every number here regenerates deterministically.</li>
<li>Replay table: <b>{len(table):,}</b> rows over <b>{len({r['gene'] for r in table})}</b> genes.</li>
<li>Fatal threshold read from the box: <b>LFC &lt; {thr}</b>, the 5th percentile of the screens' own
non-targeting control guides.</li>
</ul>

<h2>Per target protein</h2>
<table><tr><th>protein<th class=n>missense held out<th class=n>stop-gain held out<th class=n>fatal
<th class=n>resting on ONE guide{pergene}</table>

<h2>All {len(rows)} held-out cases</h2>
<p>LFC spread: median {st.median(lf):+.3f}, min {min(lf):+.3f}, max {max(lf):+.3f}.
Guides per case: {dict(sorted(allng.items()))}.</p>
<div class=warn><b>The ceiling.</b> {allng.get(1,0)} of {len(rows)} cases
({100*allng.get(1,0)/max(len(rows),1):.0f}%) rest on a <b>single guide</b>. Requiring two or more
guides raises a physics baseline from MCC 0.120 to 0.298 on identical features, so label noise, not
the features, limits what any agent can score here.</div>
<table><tr><th>case<th>gene<th class=n>position<th>to<th>kind<th class=n>LFC<th class=n>guides<th>label{tr}</table>

<h2>What we do NOT have</h2>
<ul>
<li><b>Read counts</b> behind each LFC: the release gives the score, not the counts.</li>
<li><b>Replicates</b>: one score per guide per screen; no technical repeats.</li>
<li><b>Screen conditions</b>: which screens were plain growth and which were drug or stressor screens
could not be established from the release, the README or the abstract (the paper is paywalled).</li>
<li><b>A death route</b> for any case: guide depletion cannot distinguish apoptosis from arrest,
senescence or slower division, which is why task 3 is not scored against this oracle.</li>
</ul>
"""
    out = os.path.join(priv, "GROUND-TRUTH-REPORT.html")
    open(out, "w", encoding="utf-8").write(doc)
    print(f"wrote {out}\n  {len(rows)} held-out cases, {len(table):,} table rows, threshold {thr}")
    print(f"  single-guide cases: {allng.get(1,0)} of {len(rows)}")
    for g, c in sorted(per.items()):
        print(f"  {g}: {c['missense']} missense, {c['stop-gain']} stop-gain, {c['fatal']} fatal")


if __name__ == "__main__":
    main()
