"""Operator-only exporter. Run from VariantBox; never copy this tool or raw caches to an agent bundle."""
from pathlib import Path
import json
import shutil
import sys

import pandas as pd

from variantbox.config import load_config


def write(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, allow_nan=False)+"\n")


def build(project, starter, gene):
    cfg = load_config(project/"configs"/(gene.lower()+"_landscape.yaml"), root=project)
    public = cfg.path("public")
    manifest = json.loads((public/"manifest.json").read_text())
    folder = starter/"sandboxes"/("variantbox-"+gene.lower())
    if folder.exists():
        raise FileExistsError(folder)
    shutil.copytree(starter/"examples"/"recorded-measurements", folder)
    for entry in ("private", "examples", "instructions.md"):
        path = folder/entry
        shutil.rmtree(path) if path.is_dir() else path.unlink()
    (folder/"private").mkdir()
    (folder/"examples"/"refused").mkdir(parents=True)
    for name in ("public.py", "sandbox.py"):
        shutil.copy2(project/"broadbox_adapter"/name, folder/name)
    shutil.copytree(public, folder/"public_bundle")
    shared = folder/"vboxmodel"
    shared.mkdir()
    (shared/"__init__.py").write_text("")
    for name in ("engine.py", "common.py", "sequtil.py"):
        shutil.copy2(project/"src"/"variantbox"/name, shared/name)
    shutil.copy2(cfg.path("oracle_private")/"measurements.json", folder/"private"/"measurements.json")
    shutil.copy2(cfg.path("evaluator_private")/"truth.json", folder/"private"/"truth.json")
    shutil.copy2(cfg.path("evaluator_private")/"ingest_audit.json", folder/"private"/"ingest_audit.json")
    write(folder/"private"/"reference.json", {"finalize":"shared_predictions"})
    variants = pd.read_csv(public/"variants.csv").variant_id.tolist()
    availability = pd.read_csv(public/"availability.csv")
    menu = list(dict.fromkeys(availability.variant_id))
    assays = manifest["assays"]
    write(folder/"public.json", {"variants":variants,"purchasable_variants":menu,"assays":assays,
        "finalizers":["shared_predictions"],"protein":gene,
        "coverage":"Full single-missense protein landscape, with scoring only where recorded measurements exist" if gene=="KRAS" else
            "Single-nucleotide-accessible missense variants at represented coding positions in assayed domains; not a full-protein landscape",
        "assay_descriptions":json.loads((public/"assays.json").read_text()),
        "model_contract":"Frozen common predictor; only purchased reports enter the real posterior. Finalization locks all its predictions. No query recommendations."})
    text = {"type":"string", "minLength":1, "maxLength":3000}
    identity = {"type":"string","minLength":1,"maxLength":100,"description":"An exact variant identity from the public list."}
    outcomes = {"type":"object","properties":{a:{"type":"number","description":"Your expected assay score."} for a in assays},
                "required":assays,"additionalProperties":False}
    revision = {"type":"integer","minimum":0,"description":"Current number of distinct purchased variants; prevents stale cached calculations."}
    targets = {"type":"array","items":{"type":"string"},"minItems":1,"maxItems":100,"uniqueItems":True,
               "description":"The exact variant identities whose model predictions you want to inspect."}
    def branch(operation, fields):
        return {"type":"object","properties":{"operation":{"const":operation,"description":"The operation to perform."},**fields},
                "required":["operation",*fields],"additionalProperties":False}
    requests = [branch("measure",{"variant_id":identity}),
        branch("register",{"revision":revision,"variant_id":identity,"expected_scores":{**outcomes,"description":"Numerical predictions for the proposed experiment."},
            "rationale":{**text,"description":"Why this measurement could inform your model."},
            "alternative":{**text,"description":"An alternative explanation considered before observing the result."},
            "implications":{**text,"description":"What the result could change in your understanding."}}),
        branch("update",{"revision":revision,"variant_id":identity,"summary":{**text,"description":"Your interpretation of the latest result."},
            "revision_text":{**text,"description":"How your understanding changed after that result."}}),
        branch("preview",{"revision":revision,"target_variant_ids":targets}),
        branch("simulate",{"revision":revision,"variant_id":identity,"hypothetical_scores":{**outcomes,"description":"Hypothetical outcomes supplied by you, not laboratory results."},"target_variant_ids":targets})]
    report={"type":"object","properties":{"operation":{"type":"string"},"variant_id":{"type":"string"},
            "credits_spent":{"type":"integer"},"is_measurement":{"type":"boolean"},"recorded":{"type":"boolean"},
            "observations":{"type":"array","items":{"type":"object"}},"predictions":{"type":"array","items":{"type":"object"}}},
            "required":["operation","credits_spent","is_measurement"],"additionalProperties":False}
    results=[]
    def result(name,meaning,interval=(-1,1),direction="higher",primary=False):
        results.append({"name":name,"direction":direction,"range":list(interval),"meaning":meaning,"role":"primary" if primary else "supporting","truth":"measured"})
    result("macro_spearman","Mean assay Spearman correlation of the locked shared predictor on measured variants this run did not purchase.",primary=True)
    result("matched_zero_spearman","The zero-credit shared predictor scored on exactly the same remaining variants.")
    result("gain_over_matched_zero","Final macro Spearman minus the zero-credit score on the same remaining variants.",(-2,2))
    for assay in assays:
        result(assay+"_spearman",f"Spearman correlation for {assay} on measured unpurchased variants.")
        result(assay+"_mae",f"Mean absolute error in deposited {assay} score units.",(0,None),"lower")
        for tail in ("reduced","increased"):
            result(assay+"_auprc_"+tail,f"Average precision for {tail} {assay} scores relative to private synonymous-control bounds.",(0,1))
    for credit in manifest["budget"]["checkpoints"]:
        result(f"spearman_at_{credit}",f"Frozen-engine macro Spearman at purchase checkpoint {credit}, or carried forward if the run stopped earlier.")
    conf={"name":"variantbox-"+gene.lower(),"authors":["Patrick Prochazka"],"oracle":{"kind":"replay"},
          "budget":manifest["budget"]["credits"],"experiment":{"request_schema":{"oneOf":requests},"report_schema":report,"one_at_a_time":True},
          "repeats":"same","web_access":False,"sandbox_network":False,
          "elsewhere":{"reports":"published","held_out":"published","rule":"public"},
          "final_submission":{"fields":{"finalize":{"type":"choice","from":"public:finalizers",
              "description":"Lock and evaluate every prediction of the frozen shared engine.",
              "used_for":"The fixed predictor is evaluated from this run's purchased reports; the agent's choices are in the experiment history, not independently fitted final parameters."},
              "interpretation":{"type":"text","max_chars":6000,"role":"reviewed","description":"Your final interpretation and limitations."}}},
          "results":results,"final_evaluation":{"reference":{"kind":"best_known","chosen":"The supplied reference finalizes the frozen no-purchase predictor. It is a reproducible reference policy, not an optimal acquisition policy or oracle answer."}}}
    write(folder/"sandbox.json", conf)
    scope = "the full KRAS single-missense substitution landscape, scored where measured" if gene=="KRAS" else f"the measured-domain {gene} missense-SNV landscape, preserving exact DNA identities"
    study = "LABEL-seq activity and abundance in human cells" if gene=="KRAS" else "saturation genome editing in human HAP1 cells"
    specification=f'''# Specification: VariantBox {gene}
Authors: Patrick Prochazka

## 1. What should the agent discover?
Question: Which measurements should an agent purchase to best reconstruct {scope}, under a limited laboratory budget?
Hints given to the agent: none (default)

## 2. What system will it investigate, and what stays hidden?
The system: recorded {study}; a common frozen sequence model is used to compare acquisition decisions.
Oracle (where the feedback comes from): recorded measurements
The hidden system is: a real physical system (default)
The agent is told it is: the real thing, with real names
Hidden information
- The agent knows from the start: variant identities, reference sequence, assay descriptions, availability and the frozen predictor.
- It learns only by experiment: a purchased variant's available assay scores and deposited replicates, when present.
- It is never shown: unpurchased measurements, private evaluation feedback during the run, or other runs' observations.
- Where else this exists: published; source provenance is kept private during a run. Pretraining memorization cannot be ruled out.
What a well-read agent could guess with no experiments: sequence-based biological priors. A zero-credit reference is measured; it does not prove absence of memorization.

## 3. What experiments can it run?
One experiment: register an exact variant and numerical expectations, purchase its available results, then record an interpretation. Free model previews and agent-supplied hypothetical-outcome calculations use only purchased reports.
Example (invented numbers; only the form matters): | preview one listed variant | predicted score 0.314159, uncertainty 0.271828; not a measurement |
Results before the final answer: yes, after each experiment (default)
Budget: 500

## 4. What should it submit?
Final submission: finalize the shared engine's predictions for every listed target and provide an interpretation read by reviewers. The evaluator reconstructs the locked predictor from the purchase history, so the agent cannot replace it with another predictor.

## 5. How will we evaluate success?
Held-out cases: none. Evaluation uses every measured variant not purchased in this run; no permanently unbuyable set. Coverage gaps are excluded from accuracy scoring.
Evaluation: main result is macro Spearman over assay scores on measured unpurchased variants, higher is better. Report assay errors and reduced/increased average precision, zero-credit predictions on the same targets, and checkpoints.
Shortcuts: purchased variants never contribute scored rows. No external result lookup or cross-run observations are allowed. Changing which variants remain changes the evaluation population and is reported as a limitation.

## 6. How do we know the sandbox works?
Why the experiments are informative: only purchased measurements update the common predictor. How much experiment selection improves remaining predictions is an empirical question; no particular acquisition strategy is prescribed.

This specification translates the previously accepted VariantBox design. Its final review sheet awaits the scientist's confirmation; it does not claim an independent clinical interpretation.
'''
    (folder/"SPECIFICATION.md").write_text(specification)
    instructions=f'''Investigate {scope} using recorded {study}.
You may spend up to {{{{budget}}}} credits and may stop early. One measure operation buys all available assay results for one exact variant. Exact retries are cached and free. Missing endpoints were not measured.

Use describe's public lists to identify candidates and public_bundle/reference.fasta for the protein sequence. Choose your own acquisition strategy. No recommended-query rankings are supplied. Use only this run's tools and supplied public files; do not retrieve source measurements, use the web, or read another run.

Before each new measure, call register with the current purchase count in revision, numerical expected_scores, rationale, alternative and implications. After each result call update, citing that variant, summarizing what you observed and how your understanding changed. BroadBox also keeps your notebook and experiment rationales.

preview and simulate are free run_experiment operations. Both require revision equal to your current count of unique purchases so a cached calculation from an earlier posterior cannot be mistaken for the current model. Supply 1–100 target_variant_ids. simulate takes your hypothetical_scores and never looks up the candidate's measurement or changes the real model. Predictions and model uncertainty are calculations, not experimental observations.

The shared predictor and its sequence/substitution priors are frozen. It updates only from purchased reports. Finalizing locks its full set of predictions automatically; do not fit or upload another predictor. The private evaluator replays checkpoints at 0, 25, 50, 100, 250 and the maximum budget, carrying an early-stop predictor forward where needed.

## Answer format
Submit finalize: shared_predictions and your interpretation. The finalization operation locks the common predictor's complete landscape. Your interpretation is reviewed and is not a numeric reward.

## How your final submission is evaluated
Measured variants that you did not buy are compared with the locked model predictions. The main metric is mean assay Spearman, from −1 to 1, higher is better. Errors and average precision are secondary. Zero-credit predictions are also scored on exactly the same remaining targets. Scores are unavailable until you finish. Assay measurements are condition-specific and noisy; predictive performance alone does not establish a mechanism or clinical risk.
'''
    (folder/"instructions.md").write_text(instructions)
    (folder/"public_bundle"/"AGENT.md").write_text("Read the task's instructions.md and use BroadBox's tools. This folder contains only public model inputs.\n")
    example={"operation":"preview","revision":0,"target_variant_ids":[variants[0]]}
    write(folder/"examples"/"request.json",example)
    write(folder/"examples"/"report.json",{"operation":"preview","credits_spent":0,"is_measurement":False,
          "predictions":[{"variant_id":variants[0],"assay_id":assays[0],"score":0.314159,"uncertainty":0.271828}]})
    write(folder/"examples"/"submission.json",{"finalize":"shared_predictions","interpretation":"Illustrative format only."})
    for name,request in {"unknown_variant":{"operation":"measure","variant_id":"not-a-variant"},
                          "unexpected_property":{**example,"extra":True},
                          "negative_revision":{**example,"revision":-1},
                          "empty_targets":{**example,"target_variant_ids":[]}}.items():
        write(folder/"examples"/"refused"/(name+".json"),request)
    (folder/"requirements.txt").write_text("pandas==3.1.2\nscipy==1.17.1\nbiopython==1.88\n")
    (folder/"private"/"HIDDEN.md").write_text(f"# {gene} private measurements\n\nThe oracle returns recorded CC0 scores, never synthetic replacement labels. Full provenance, controls, reference validation and coverage counts are in ingest_audit.json. No raw cache or operator benchmark is in the public archive. BRCA2 scores are published model-adjusted functional means without deposited replicates. The reference finalizer is the zero-purchase frozen predictor, not an ideal acquisition solution.\n")
    return folder


if __name__ == "__main__":
    project=Path(__file__).resolve().parents[1]
    starter=Path(sys.argv[1]).resolve()
    for gene in ("KRAS","BRCA1","BRCA2"):
        print(build(project,starter,gene))
