"""Is the ffff-proto2 hold-out set reproducible, or is the committed example simply stale?

`broadbox check` fails test B1 because `sandboxes/ffff-proto2/examples/submission.json` names
HNRNPU_G56R and HNRNPU_G185E while the built box holds out HNRNPU_G56E and HNRNPU_G185K.
RUNNING.md promises the build is deterministic. This script decides the question without touching
the built box: it re-derives the hold-out sets from the public CSV with the same code path as
`research/u20_build2.py`, twice in a row, and once more with a stable sort, and prints the three
sets so they can be compared with the box's own list and with the committed example.

  uv run --with pandas python -I agent/probe_build_determinism.py <guide_lfc.csv>

Writes nothing. Reads only the public curated CSV.
"""
import sys

import numpy as np
import pandas as pd

SCREENS = ["HAP1", "MELJUSO", "OVCAR8"]
EDITOR = "be3"
TARGETS = {"HNRNPU": 32, "KPNB1": 30, "SF3B1": 34}
SEED = 20


def measured_changes(src):
    """The per-change table u20_build2.py builds, with its gene filter, byte for byte."""
    d = pd.read_csv(src)
    d = d[(d.editor == EDITOR) & d.cell_line.isin(SCREENS)]
    ctrl = d[d.category == "No Mutation"]
    ed = d[d.first_edit_pos.notna()].copy()
    ed["position"] = ed.first_edit_pos.astype(int)
    ed["alt_aa"] = ed.first_edit_alt
    ed["ref_aa"] = ed.first_edit_ref

    auc = {}
    for g, gg in ed.groupby("gene"):
        a = []
        for s in SCREENS:
            ns = gg[(gg.cell_line == s) & (gg.alt_aa == "*")].LFC.values
            c = ctrl[ctrl.cell_line == s].LFC.values
            if len(ns) >= 3:
                r = pd.Series(np.concatenate([ns, c])).rank().values[:len(ns)]
                a.append(1 - (r.sum() - len(ns) * (len(ns) + 1) / 2) / (len(ns) * len(c)))
        auc[g] = float(np.mean(a)) if a else None
    usable = sorted(g for g, a in auc.items() if a is not None)

    rows = (ed.groupby(["gene", "position", "ref_aa", "alt_aa"])
            .agg(lfc=("LFC", "mean"), n_guides=("guide_id", "nunique"), n_obs=("LFC", "size"))
            .reset_index())
    rows["lfc"] = rows.lfc.round(4)
    rows = rows[rows.gene.isin(usable)].reset_index(drop=True)
    cut = round(float(np.percentile(ctrl.LFC.values, 5)), 4)
    rows["fatal"] = (rows.lfc < cut).astype(int)
    return rows, cut, len(ctrl)


def sample_holdout(gg, n, seed, sort_kind):
    """u20_build2.py's sampler. `sort_kind` is the one thing this probe varies."""
    rng = np.random.RandomState(seed)
    gg = gg.sort_values("position", kind=sort_kind).reset_index(drop=True)
    stop, mis = gg[gg.alt_aa == "*"], gg[gg.alt_aa != "*"]
    frac = n / len(gg)
    n_stop = min(len(stop) - 2, max(2, int(round(len(stop) * frac))))
    n_mis = n - n_stop

    def spread(df, k):
        if k <= 0 or not len(df):
            return df.iloc[[]]
        if k >= len(df):
            return df
        blocks = np.array_split(np.arange(len(df)), k)
        return df.iloc[sorted({int(rng.choice(b)) for b in blocks if len(b)})]

    return pd.concat([spread(stop, n_stop), spread(mis, n_mis)]).drop_duplicates(
        subset=["position", "alt_aa"])


def holdout_ids(rows, sort_kind):
    out = {}
    for gene, n_hold in TARGETS.items():
        hold = sample_holdout(rows[rows.gene == gene], n_hold, SEED, sort_kind).sort_values("position")
        out[gene] = [f"{gene}_{r.ref_aa}{int(r.position)}{r.alt_aa}" for _, r in hold.iterrows()]
    return out


def main():
    src = sys.argv[1]
    rows, cut, n_ctrl = measured_changes(src)
    print(f"pandas {pd.__version__}  numpy {np.__version__}")
    print(f"controls n={n_ctrl}  cut={cut}")
    print(f"{len(rows)} changes in {rows.gene.nunique()} usable genes")

    a = holdout_ids(rows, "quicksort")          # exactly what u20_build2.py does
    b = holdout_ids(rows, "quicksort")          # same call again, same process
    c = holdout_ids(rows, "stable")             # the tie order a stable sort would give

    for gene in TARGETS:
        same = "identical" if a[gene] == b[gene] else "DIFFERENT"
        print(f"\n{gene}: two quicksort runs are {same}")
        print(f"  quicksort: {' '.join(a[gene])}")
        if c[gene] != a[gene]:
            only_q = [x for x in a[gene] if x not in c[gene]]
            only_s = [x for x in c[gene] if x not in a[gene]]
            print(f"  stable differs: quicksort-only {only_q}  stable-only {only_s}")
        else:
            print("  stable sort gives the same set")

    # Where ties exist at all: positions of a target gene carrying more than one alt_aa.
    for gene in TARGETS:
        gg = rows[rows.gene == gene]
        ties = gg.groupby("position").size()
        print(f"{gene}: {int((ties > 1).sum())} of {len(ties)} measured positions carry "
              f"more than one amino-acid change, so sort ties exist")


if __name__ == "__main__":
    main()
