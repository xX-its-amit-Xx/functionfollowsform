"""Private, post-submission comparison against the completed baseline runs."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from .common import write_json
from .evaluate import evaluate
from .plotting import plot_results


def compare_run(cfg, run_id, usage_file=None):
    agent = evaluate(cfg, run_id)
    folder = cfg.path('runs')
    baselines = json.loads((folder/'benchmark.json').read_text())
    for run in baselines['runs']:
        baseline = json.loads((folder/run['run_id']/'scores.json').read_text())
        if baseline['dataset_hash'] != agent['dataset_hash']:
            raise ValueError('Agent and baseline datasets differ')
    usage = json.loads(Path(usage_file).read_text()) if usage_file else {}
    rows = []
    for policy in ('static','random','diversity','adaptive'):
        group = [r for r in baselines['runs'] if r['policy'] == policy]
        if not group:
            continue
        rows.append({'policy':policy, 'runs':len(group), 'purchases':group[0]['spent'],
                     'spearman':float(np.mean([r['final_spearman'] for r in group])),
                     'spearman_sd':float(np.std([r['final_spearman'] for r in group],ddof=1)) if len(group)>1 else None,
                     'matched_gain':float(np.mean([r['matched_gain'] for r in group]))})
    rows.append({'policy':'Codex agent' if usage.get('backend')=='codex' or any(u.get('backend')=='codex' for u in usage.get('api_usage',[])) else 'LLM agent',
                 'runs':1, 'purchases':agent['credits_spent'], 'spearman':agent['final']['macro_spearman'],
                 'spearman_sd':None, 'matched_gain':agent['delta_final_minus_matched_zero']})
    charts = plot_results(cfg, run_id)
    calls = usage.get('api_usage', [])
    token_usage = {'calls':len(calls), 'input_tokens':sum(u.get('input_tokens',0) for u in calls),
                   'cached_input_tokens':sum(u.get('cached_input_tokens',0) for u in calls),
                   'output_tokens':sum(u.get('output_tokens',0) for u in calls)}
    report = {'run_id':run_id, 'dataset_hash':agent['dataset_hash'], 'rows':rows, 'audit':agent['audit'],
              'agent_per_assay':agent['final']['per_assay'], 'token_usage':token_usage, 'plots':charts['plots'],
              'limitations':['One agent run and three random seeds; no claim of statistical superiority.',
                             'Strategies leave different variants unpurchased; matched-baseline gains only partly address this.',
                             'Predictive performance does not establish mechanistic discovery.']}
    write_json(folder/'agent-comparison.json', report)
    def number(x):
        return 'undefined' if x is None else f'{x:.3f}'
    lines = ['# VariantBox agent comparison', '', f'Agent run: `{run_id}`.', '',
             f"Scores use measured variants that were unpurchased at each checkpoint. Maximum experimental budget: {agent['credits_total']} variants.", '',
             '| Strategy | Runs | Purchases | Mean Spearman | Gain over matched zero-credit predictions |',
             '| --- | ---: | ---: | ---: | ---: |']
    for row in rows:
        value = number(row['spearman'])
        if row['spearman_sd'] is not None:
            value += ' ± ' + number(row['spearman_sd'])
        lines.append(f"| {row['policy']} | {row['runs']} | {row['purchases']} | {value} | {number(row['matched_gain'])} |")
    lines += ['', 'Random ± values are sample standard deviations across seeds.', '',
              '![Learning curves](plots/learning-curves-with-agent.png)', '',
              f"Trace valid: **{agent['audit']['valid']}**. Shared-engine replay: **{agent['audit'].get('shared_engine_replay',False)}**.", '',
              f"Recorded model decisions: {token_usage['calls']}; input tokens: {token_usage['input_tokens']:,}; output tokens: {token_usage['output_tokens']:,}.", '',
              *report['limitations'], '']
    (folder/'AGENT-COMPARISON.md').write_text('\n'.join(lines))
    return report
