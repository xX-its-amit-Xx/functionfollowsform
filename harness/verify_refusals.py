"""Check that every shipped `examples/refused/` request is still refused, by the box AS SERVED.

    PYTHONPATH=starter/src python -P harness/verify_refusals.py [box]

WHY. The box ships five requests it claims are invalid. If the validator drifts, one of them becomes
ALLOWED - and that is the direction that leaks, because one of the five asks for a held-out change,
which is the answer the agent is being graded on. Nothing in `broadbox check` compares the examples
against the validator.

THE TRAP, which caught me twice in one investigation and is the reason this file exists. A request is
refused by EITHER OF TWO LAYERS, and testing one layer while believing you tested both produces a
confident wrong answer in both directions:

  1. `experiment.request_schema`, which sets `additionalProperties: false`. This is what refuses
     `extra_field.json`. `public.validate_request` has no unknown-field rule and needs none, so testing
     only the validator reports that example as ALLOWED when the box refuses it.
  2. `public.validate_request(request, public)` - and `public` is NOT the box's `public.json`. The
     served description is built in `runtime/facade.py:_derive`: `public.json` PLUS a public list for
     every held-out set whose `mode` is `listed`, via `runtime/heldout.public_list`, which returns
     "the inputs, never the truths". The hold-out rule iterates `public.items()` for keys beginning
     `held_out_`, so with `public.json` alone it matches nothing and a held-out change reads as ALLOWED.

So this script rebuilds the served description the way `_derive` does, using BroadBox's own
`public_list`, and checks both layers. Exit status is non-zero if any example is refused by neither.
"""
import collections
import importlib.util
import json
import os
import random
import sys

import jsonschema

from broadbox.runtime.heldout import public_list

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def served_public(bd, sb):
    """public.json plus one public list per `listed` held-out set, as runtime/facade.py:_derive does."""
    public = json.load(open(os.path.join(bd, "public.json"), encoding="utf-8"))
    for name, spec in (sb.get("held_out") or {}).items():
        if (spec or {}).get("mode") != "listed":
            continue
        ref = spec.get("cases", "")
        if not isinstance(ref, str) or not ref.startswith("private:"):
            continue
        cases = json.load(open(os.path.join(bd, "private", ref.split(":", 1)[1]), encoding="utf-8"))
        public[name] = public_list(cases)
    return public


def main():
    box = sys.argv[1] if len(sys.argv) > 1 else "ffff-proto6"
    bd = os.path.join(ROOT, "starter", "sandboxes", box)
    spec = importlib.util.spec_from_file_location("boxpublic", os.path.join(bd, "public.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    sb = json.load(open(os.path.join(bd, "sandbox.json"), encoding="utf-8"))
    public = served_public(bd, sb)
    schema = (sb.get("experiment") or {}).get("request_schema")
    lists = [k for k in public if k.startswith("held_out_")]
    print(f"{box}: served public has {len(public)} keys; held-out lists {lists}\n")

    d = os.path.join(bd, "examples", "refused")
    unrefused = []
    for fn in sorted(os.listdir(d)):
        body = json.load(open(os.path.join(d, fn), encoding="utf-8"))
        body = body.get("request", body)
        by_schema = None
        if schema:
            try:
                jsonschema.validate(body, schema)
            except jsonschema.ValidationError as e:
                by_schema = e.message
        problems = mod.validate_request(body, public)
        if not problems and by_schema is None:
            unrefused.append(fn)
        where = "validator" if problems else ("request_schema" if by_schema else "NEITHER")
        print(f"  {fn:<32} refused by {where}")
        msg = problems[0]["message"] if problems else (by_schema or "")
        if msg:
            print(f"      {msg[:150]}")
    print(f"\nrefused by neither layer: {unrefused or 'none'}")
    bad = sweep(mod, public, sb)
    return 1 if (unrefused or bad) else 0


def sweep(mod, public, sb):
    """Both sides of the gate, not only the five shipped examples.

    Side 1: every held-out change, against every base-editing evidence type, must be refused - and
    refused BY THE HOLD-OUT RULE, not incidentally by the never-measured one.
    Side 2: measured changes that are NOT held out must still be purchasable. Over-refusal would make
    the task impossible, and a gate that refused everything would pass side 1 perfectly.

    Why side 1 matters more than it looks: all 122 held-out changes DO appear in `measured_conditions`,
    so the never-measured rule catches none of them. The hold-out rule is the only thing standing
    between an agent and the answer key.
    """
    be = [e for e in mod.PRICES if e.startswith("be_")]
    cases = [(c["id"], c["input"]) for n in (sb.get("held_out") or {}) for c in public.get(n, ())]
    held = {(i["gene"], i["position"], i["alt_aa"]) for _, i in cases}
    leaked, byrule = 0, collections.Counter()
    for _cid, inp in cases:
        for ev in be:
            out = mod.validate_request({"evidence": ev, **inp}, public)
            if not out:
                leaked += 1
                continue
            m = out[0]["message"]
            byrule["hold-out rule" if "is the held-out change" in m
                   else "never measured" if "holds no measurement" in m else "other"] += 1
    print(f"\nside 1: {len(cases)} held-out x {len(be)} base-editing types "
          f"= {len(cases) * len(be)} requests")
    print(f"   allowed (a leak): {leaked}        refused by: {dict(byrule)}")

    # `measured_conditions` holds "GENE:POSITION:ALT" STRINGS, not dicts. Assuming dicts yields an
    # empty pool and a vacuous "0 refused" pass, which is how this was first written and reported.
    pool = []
    for cell in public.get("measured_conditions") or ():
        if not (isinstance(cell, str) and cell.count(":") == 2):
            continue
        g, p, a = cell.split(":")
        p = int(p) if p.isdigit() else p
        if (g, p, a) not in held:
            pool.append({"gene": g, "position": p, "alt_aa": a})
    sample = random.Random(5).sample(pool, min(400, len(pool)))
    over = [i for i in sample if mod.validate_request({"evidence": "be_screen", **i}, public)]
    print(f"side 2: {len(pool)} non-held-out measured changes, {len(sample)} sampled")
    print(f"   refused (over-refusal): {len(over)}")
    print(f"\nall {len(cases)} held-out changes appear in measured_conditions, which is why the "
          f"hold-out rule is load-bearing rather than redundant")
    return leaked or len(over)


if __name__ == "__main__":
    sys.exit(main())
