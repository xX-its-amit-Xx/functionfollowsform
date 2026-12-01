"""Operator-only plots of completed, frozen benchmark results."""
from __future__ import annotations

import json
import os
from pathlib import Path

import numpy as np

from .common import write_json

COLORS = {'static': '#8792a2', 'random': '#3187bd', 'diversity': '#168878', 'adaptive': '#8863bd', 'llm': '#d06442'}
LABELS = {'static': 'Zero credit', 'random': 'Random', 'diversity': 'Diversity', 'adaptive': 'Adaptive', 'llm': 'External agent'}


def plot_results(cfg, run_id=None, out=None):
    runs = cfg.path('runs')
    benchmark = json.loads((runs/'benchmark.json').read_text())
    reports = []
    for row in benchmark['runs']:
        report = json.loads((runs/row['run_id']/'scores.json').read_text())
        reports.append(report)
    if run_id:
        path = runs/run_id/'scores.json'
        if not path.exists():
            raise PermissionError('Only evaluated final submissions can be plotted; this run has no released scores')
        reports.append(json.loads(path.read_text()))
    if not reports or len({r['dataset_hash'] for r in reports}) != 1:
        raise ValueError('Plots require scored runs from the same frozen dataset')
    output = Path(out) if out else runs/'plots'
    output.mkdir(parents=True, exist_ok=True)
    os.environ.setdefault('MPLCONFIGDIR', str(runs/'.matplotlib'))
    try:
        import matplotlib
    except ImportError:
        raise RuntimeError('Install plotting support with uv pip install -e ".[plot]"') from None
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MultipleLocator

    plt.rcParams.update({'font.family':'DejaVu Sans', 'font.size':10, 'axes.titlesize':12,
                         'axes.labelsize':10, 'axes.spines.top':False, 'axes.spines.right':False,
                         'axes.edgecolor':'#d7dce2', 'axes.labelcolor':'#334155', 'xtick.color':'#64748b',
                         'ytick.color':'#64748b', 'svg.fonttype':'none'})
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 6.0), facecolor='white')
    fig.subplots_adjust(left=.08, right=.97, top=.76, bottom=.23, wspace=.26)
    fig.suptitle('Learning the KRAS mutation landscape', x=.08, y=.965, ha='left', fontsize=20, fontweight='bold', color='#182b40')
    fig.text(.08, .90, 'Activity + abundance  |  Shared prediction engine  |  Individual variant purchases', color='#607086', fontsize=10)
    handles, labels, summary = [], [], {}
    bounds = [[], []]
    for policy in ('static', 'random', 'diversity', 'adaptive', 'llm'):
        group = [r for r in reports if r['policy'] == policy]
        if not group:
            continue
        xs = np.array([p['credits'] for p in group[0]['checkpoints']])
        if any([p['credits'] for p in r['checkpoints']] != xs.tolist() for r in group):
            raise ValueError('Cannot mix different checkpoint schedules')
        summary[policy] = {'n_runs': len(group), 'credits': xs.tolist()}
        for index, metric in enumerate(('spearman', 'matched_gain')):
            vals = [[p['scores']['macro_spearman'] if metric == 'spearman' else p['delta_macro_spearman'] for p in r['checkpoints']] for r in group]
            values = np.array([[np.nan if v is None else v for v in row] for row in vals], dtype=float)
            mean = np.mean(values, axis=0)
            color = COLORS[policy]
            line, = axes[index].plot(xs, mean, color=color, lw=2.4 if policy!='static' else 1.7,
                                     linestyle='--' if policy=='static' else '-', marker=None if policy=='static' else 'o',
                                     markersize=4.5, zorder=3)
            summary[policy][metric] = [float(v) if np.isfinite(v) else None for v in mean]
            bounds[index].extend(mean[np.isfinite(mean)].tolist())
            if len(group)>1:
                sd = np.std(values, axis=0, ddof=1)
                axes[index].fill_between(xs, mean-sd, mean+sd, color=color, alpha=.13, linewidth=0)
                summary[policy][metric+'_sd'] = [float(v) if np.isfinite(v) else None for v in sd]
                bounds[index].extend((mean-sd)[np.isfinite(mean-sd)].tolist())
                bounds[index].extend((mean+sd)[np.isfinite(mean+sd)].tolist())
            if index == 0:
                handles.append(line)
                labels.append(LABELS[policy] + (f' ({len(group)} seeds)' if len(group)>1 else ''))
    axes[0].set_title('Prediction quality', loc='left', pad=15, fontweight='bold', color='#263c50')
    axes[1].set_title('Improvement on matched remaining targets', loc='left', pad=15, fontweight='bold', color='#263c50')
    axes[0].set_ylabel('Mean Spearman correlation')
    axes[1].set_ylabel('Change in mean Spearman correlation')
    axes[0].set_ylim(min(0, min(bounds[0], default=0)-.03) if min(bounds[0], default=0) < 0 else 0, max(.65, max(bounds[0], default=.6)+.04))
    axes[1].set_ylim(min(-.09, min(bounds[1], default=0)-.03), max(.45, max(bounds[1], default=.4)+.04))
    for ax in axes:
        ax.set_xlabel('Experimental budget (variants)', labelpad=10)
        ax.set_xticks(xs)
        ax.set_xlim(-4, max(xs)+5)
        ax.yaxis.set_major_locator(MultipleLocator(.1))
        ax.grid(axis='y', color='#e9edf2', linewidth=.8, zorder=0)
        ax.tick_params(axis='both', length=0, pad=7)
    fig.legend(handles, labels, loc='upper left', bbox_to_anchor=(.075,.855), ncol=len(labels), frameon=False,
               handlelength=2.2, columnspacing=1.8, fontsize=10)
    note = 'Shading: ±1 standard deviation across 3 random seeds. Other strategies: one run each.'
    fig.text(.08,.115,note,fontsize=9,color='#607086')
    fig.text(.08,.075,'Purchased variants are excluded. The right panel compares against zero-credit predictions on the same targets.',fontsize=9,color='#607086')
    if not run_id:
        fig.text(.08,.035,'Baseline runs only; external-agent API integration is pending.',fontsize=9,color='#a6603e')
    else:
        fig.text(.08,.035,'Remaining target identities differ across strategies. A single agent run does not establish a reliable advantage.',fontsize=9,color='#607086')
    stem = 'learning-curves-with-agent' if run_id else 'baseline-learning-curves'
    files = {}
    for extension in ('png','svg'):
        path = output/(stem+'.'+extension)
        fig.savefig(path,dpi=180,facecolor='white',bbox_inches='tight')
        files[extension] = str(path)
    plt.close(fig)
    write_json(output/(stem+'.json'), {'dataset_id':benchmark['dataset_id'], 'agent_included':bool(run_id), 'curves':summary})
    return {'plots':files, 'agent_included':bool(run_id), 'policies':list(summary)}
