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
import importlib.util
import json
import os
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
    return 1 if unrefused else 0


if __name__ == "__main__":
    sys.exit(main())
