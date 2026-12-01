Investigate the measured-domain BRCA2 missense-SNV landscape, preserving exact DNA identities using recorded saturation genome editing in human HAP1 cells.
You may spend up to {{budget}} credits and may stop early. One measure operation buys all available assay results for one exact variant. Exact retries are cached and free. Missing endpoints were not measured.

Use describe's public lists and reference_sequence to identify candidates. Choose your own acquisition strategy. No recommended-query rankings are supplied. Use only this run's tools and supplied public files; do not retrieve source measurements, use the web, or read another run.

Before each new measure, call register with the current purchase count in revision, numerical expected_scores, rationale, alternative and implications. After each result call update, citing that variant, summarizing what you observed and how your understanding changed. BroadBox also keeps your notebook and experiment rationales.

preview and simulate are free run_experiment operations. Both require revision equal to your current count of unique purchases so a cached calculation from an earlier posterior cannot be mistaken for the current model. Supply a nonempty target_variant_ids list within the stated request limit. simulate takes your hypothetical_scores and never looks up the candidate's measurement or changes the real model. Predictions and model uncertainty are calculations, not experimental observations.

The shared predictor and its sequence/substitution priors are frozen. It updates only from purchased reports. Finalizing locks its full set of predictions automatically; do not fit or upload another predictor. The private evaluator replays checkpoints at the frozen checkpoints in describe's public checkpoint list, carrying an early-stop predictor forward where needed.

## Answer format
Submit finalize: shared_predictions and your interpretation (at most {{final_submission.fields.interpretation.max_chars}} characters). The finalization operation locks the common predictor's complete landscape. Your interpretation is reviewed and is not a numeric reward.

## How your final submission is evaluated
Measured variants that you did not buy are compared with the locked model predictions. The main metric is mean assay Spearman, from −1 to 1, higher is better. Errors and average precision are secondary. Zero-credit predictions are also scored on exactly the same remaining targets. Scores are unavailable until you finish. Assay measurements are condition-specific and noisy; predictive performance alone does not establish a mechanism or clinical risk.
