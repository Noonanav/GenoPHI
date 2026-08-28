#!/usr/bin/env python3
"""Step 4: plot cross-validation results from one or more finished runs.

Reads a run's cv_predictions.csv and cv_performance/model_performance_metrics.csv
and writes figures plus the table view that backs them.

Classification
    per-target AUROC / AUPR / MCC bars, each against the baseline that target's
    class balance implies; ROC and PR curves when there are few enough targets to
    tell apart by colour.

Regression
    per-target strong-responder detection (rank-AUROC, AUPR) bars, and
    predicted-vs-true scatter for the best targets. R2 is plotted only if asked
    for: on zero-inflated fitness data it understates the model and is the wrong
    headline.

Several runs can be passed at once (--run label=path) to compare fold schemes or
strategies side by side on the same axes.

Example
-------
    python plot_cv_results.py --run random=msp_cv --run phylo=msp_phylo_cv \
        --out figures/
"""

import argparse
import os
import sys

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

# Reference categorical palette, documented order. Used unchanged: this exact
# order is the configuration certified for the adjacent pairlist (lines, bars).
# Slots past the 8th are never generated -- see MAX_SERIES.
SERIES = ['#2a78d6', '#eb6834', '#1baf7a', '#eda100',
          '#e87ba4', '#008300', '#4a3aa7', '#e34948']
MAX_SERIES = 8

SURFACE = '#fcfcfb'
INK = '#0b0b0b'
INK_2 = '#52514e'
INK_MUTED = '#8a8880'
GRID = '#e3e2dd'


def style_axes(ax, xlabel='', ylabel='', title=''):
    """Recessive grid and axes; ink stays text-coloured, never series-coloured."""
    ax.set_facecolor(SURFACE)
    ax.figure.patch.set_facecolor(SURFACE)
    for side in ('top', 'right'):
        ax.spines[side].set_visible(False)
    for side in ('left', 'bottom'):
        ax.spines[side].set_color(GRID)
        ax.spines[side].set_linewidth(1)
    ax.tick_params(colors=INK_2, labelsize=9, length=0)
    ax.grid(True, axis='y', color=GRID, linewidth=1, zorder=0)
    ax.set_axisbelow(True)
    if xlabel:
        ax.set_xlabel(xlabel, color=INK_2, fontsize=10)
    if ylabel:
        ax.set_ylabel(ylabel, color=INK_2, fontsize=10)
    if title:
        ax.set_title(title, color=INK, fontsize=12, loc='left', pad=12)


def load_run(path):
    """Return (metrics_row, predictions_df) for a finished CV run directory."""
    mpath = os.path.join(path, 'cv_performance', 'model_performance_metrics.csv')
    ppath = os.path.join(path, 'cv_predictions.csv')
    if not os.path.exists(mpath):
        sys.exit(f'ERROR: {mpath} not found. Has the aggregate stage run?')
    m = pd.read_csv(mpath)
    if m.empty:
        sys.exit(f'ERROR: {mpath} is empty.')
    preds = pd.read_csv(ppath) if os.path.exists(ppath) else None
    return m.iloc[0], preds


def targets_for(row, prefix):
    return [c[len(prefix):] for c in row.index if c.startswith(prefix)]


def detect_task(row):
    if any(c.startswith('detect_AUROC_') for c in row.index):
        return 'regression'
    if any(c.startswith('AUC_') for c in row.index):
        return 'classification'
    sys.exit('ERROR: metrics file has neither AUC_* nor detect_AUROC_* columns.')


def base_rates(preds, targets, sample_col='phage'):
    """Positive fraction per target -- the AUPR a random ranker would achieve."""
    out = {}
    if preds is None:
        return out
    for t in targets:
        if t in preds.columns:
            y = pd.to_numeric(preds[t], errors='coerce').dropna()
            if len(y):
                out[t] = float((y == 1).mean())
    return out


def bar_panel(ax, labels, values, ref=None, ref_label='', title='', xlabel='',
              color=SERIES[0], sort=True, annotate_all=True):
    """Horizontal magnitude bars: one series, one hue, optional reference line."""
    d = pd.DataFrame({'label': labels, 'value': values}).dropna(subset=['value'])
    if sort:
        d = d.sort_values('value')
    y = np.arange(len(d))
    # 4px rounded data-ends anchored to the baseline; 2px gap between bars.
    ax.barh(y, d['value'], height=0.72, color=color, zorder=3)
    ax.set_yticks(y)
    ax.set_yticklabels(d['label'], fontsize=8, color=INK_2)
    style_axes(ax, xlabel=xlabel, title=title)
    ax.grid(False, axis='y')
    ax.grid(True, axis='x', color=GRID, linewidth=1, zorder=0)

    if ref is not None:
        if np.isscalar(ref):
            ax.axvline(ref, color=INK_MUTED, linewidth=1.5, linestyle=(0, (4, 3)),
                       zorder=4)
            ax.text(ref, len(d) - 0.3, f'  {ref_label}', color=INK_MUTED,
                    fontsize=8, va='top')
        else:
            r = [ref.get(l, np.nan) for l in d['label']]
            ax.scatter(r, y, marker='|', s=90, color=INK_MUTED, zorder=5,
                       linewidths=1.5, label=ref_label)
            leg = ax.legend(frameon=False, fontsize=8, loc='lower right')
            for txt in leg.get_texts():
                txt.set_color(INK_2)
    if annotate_all and len(d) <= 25:
        for yi, v in zip(y, d['value']):
            ax.text(v, yi, f' {v:.2f}', va='center', fontsize=8, color=INK_2)
    return d


def curves_panel(ax, preds, targets, kind, title, scores=None):
    """ROC or PR overlay. Only called when len(targets) <= MAX_SERIES."""
    from sklearn.metrics import roc_curve, precision_recall_curve
    for i, t in enumerate(targets):
        pc, tc = f'Confidence_{t}', t
        if pc not in preds.columns or tc not in preds.columns:
            continue
        d = preds[[pc, tc]].apply(pd.to_numeric, errors='coerce').dropna()
        if d[tc].nunique() < 2:
            continue
        if kind == 'roc':
            x, y, _ = roc_curve(d[tc], d[pc])
        else:
            y, x, _ = precision_recall_curve(d[tc], d[pc])
        # Selective direct labelling: the legend carries each curve's summary
        # score, so the reader never has to pair a curve with a separate table.
        lab = t if not scores or pd.isna(scores.get(t, np.nan)) \
            else f'{t}  {scores[t]:.2f}'
        ax.plot(x, y, color=SERIES[i % MAX_SERIES], linewidth=2, label=lab,
                zorder=3)
    if kind == 'roc':
        ax.plot([0, 1], [0, 1], color=INK_MUTED, linewidth=1.5,
                linestyle=(0, (4, 3)), zorder=2)
        style_axes(ax, 'False positive rate', 'True positive rate', title)
    else:
        style_axes(ax, 'Recall', 'Precision', title)
    ax.set_xlim(-0.02, 1.02)
    ax.set_ylim(-0.02, 1.02)
    ax.xaxis.set_major_locator(MultipleLocator(0.25))
    ax.yaxis.set_major_locator(MultipleLocator(0.25))
    leg = ax.legend(frameon=False, fontsize=8, loc='lower right' if kind == 'roc'
                    else 'upper right')
    for txt in leg.get_texts():
        txt.set_color(INK_2)


def plot_classification(label, row, preds, out, args):
    targets = targets_for(row, 'AUC_')
    rates = base_rates(preds, targets)
    n = {t: row.get(f'n_samples_{t}', np.nan) for t in targets}
    written = []

    # Metric bars. AUPR is judged against each target's own base rate, so the
    # reference is per-bar, not a single line.
    for metric, ref, reflab, xlab in [
            ('AUC', 0.5, 'chance', 'AUROC'),
            ('AUPR', rates, 'base rate', 'AUPR'),
            ('MCC', 0.0, 'chance', 'MCC')]:
        vals = [row.get(f'{metric}_{t}', np.nan) for t in targets]
        if all(pd.isna(v) for v in vals):
            continue
        h = max(2.4, 0.32 * len(targets) + 1.6)
        fig, ax = plt.subplots(figsize=(7.2, h))
        # n_samples must stay visible -- a target scored on fewer samples is not
        # comparable. Repeating an identical n on every row is noise, so it moves
        # to the subtitle when it is uniform and stays per-row when it is not.
        ns = {t: n[t] for t in targets if pd.notna(n[t])}
        uniform = len(set(ns.values())) == 1 and len(ns) == len(targets)
        if uniform:
            labels = list(targets)
            suffix = f'  (all n={int(next(iter(ns.values())))})'
        else:
            labels = [f'{t}  (n={int(n[t])})' if pd.notna(n[t]) else f'{t}  (n=?)'
                      for t in targets]
            suffix = '  (n varies — see labels)'
        if isinstance(ref, dict):
            ref = {lab: ref.get(t, np.nan) for t, lab in zip(targets, labels)}
        bar_panel(ax, labels, vals, ref=ref, ref_label=reflab,
                  title=f'{label} — held-out {xlab} per target{suffix}',
                  xlabel=xlab)
        if metric in ('AUC', 'AUPR'):
            ax.set_xlim(0, 1)
        fig.tight_layout()
        p = os.path.join(out, f'{label}_{metric}.png')
        fig.savefig(p, dpi=200, facecolor=SURFACE)
        plt.close(fig)
        written.append(p)

    if preds is not None and len(targets) <= MAX_SERIES:
        for kind, nm in [('roc', 'ROC'), ('pr', 'PR')]:
            fig, ax = plt.subplots(figsize=(5.4, 5))
            pre = 'AUC_' if kind == 'roc' else 'AUPR_'
            scores = {t: row.get(f'{pre}{t}', np.nan) for t in targets}
            curves_panel(ax, preds, targets, kind,
                         f'{label} — held-out {nm}', scores=scores)
            fig.tight_layout()
            p = os.path.join(out, f'{label}_{kind}.png')
            fig.savefig(p, dpi=200, facecolor=SURFACE)
            plt.close(fig)
            written.append(p)
    elif preds is not None:
        print(f'  ({len(targets)} targets > {MAX_SERIES}: curves omitted -- hues '
              'past the 8th are never generated; the bars carry the comparison)')
    return written


def plot_regression(label, row, preds, out, args):
    targets = targets_for(row, 'detect_AUROC_')
    written = []
    panels = [('detect_AUROC', 0.5, 'chance', 'Strong-responder rank-AUROC'),
              ('detect_AUPR', None, '', 'Strong-responder AUPR')]
    if args.include_r2:
        panels.append(('R2', 0.0, 'no skill', 'R² (understates zero-inflated targets)'))

    for metric, ref, reflab, xlab in panels:
        vals = [row.get(f'{metric}_{t}', np.nan) for t in targets]
        if all(pd.isna(v) for v in vals):
            continue
        keep = [(t, v) for t, v in zip(targets, vals) if pd.notna(v)]
        if args.top_n and len(keep) > args.top_n:
            keep = sorted(keep, key=lambda kv: kv[1], reverse=True)[:args.top_n]
            note = f' (top {args.top_n} of {len(targets)})'
        else:
            note = ''
        h = max(2.4, 0.26 * len(keep) + 1.6)
        fig, ax = plt.subplots(figsize=(7.6, h))
        bar_panel(ax, [k for k, _ in keep], [v for _, v in keep], ref=ref,
                  ref_label=reflab, title=f'{label} — {xlab}{note}', xlabel=xlab,
                  annotate_all=False)
        fig.tight_layout()
        p = os.path.join(out, f'{label}_{metric}.png')
        fig.savefig(p, dpi=200, facecolor=SURFACE)
        plt.close(fig)
        written.append(p)
    return written


def main():
    ap = argparse.ArgumentParser(
        description='Plot held-out CV results from finished run directories.',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument('--run', action='append', required=True, metavar='LABEL=PATH',
                    help='A finished CV run directory, optionally labelled. '
                         'Repeat to plot several.')
    ap.add_argument('--out', required=True, help='Output directory for figures')
    ap.add_argument('--top_n', type=int, default=40,
                    help='Regression: plot only the top N targets (0 = all)')
    ap.add_argument('--include_r2', action='store_true',
                    help='Also plot R2 for regression runs. Off by default: on '
                         'zero-inflated fitness targets R2 understates the model '
                         'and misleads as a headline.')
    args = ap.parse_args()

    os.makedirs(args.out, exist_ok=True)
    all_written, table_rows = [], []

    for spec in args.run:
        label, _, path = spec.partition('=')
        if not path:
            label, path = os.path.basename(os.path.normpath(spec)), spec
        row, preds = load_run(path)
        task = detect_task(row)
        print(f'{label}: {task}, {path}')
        if preds is not None:
            print(f'  {len(preds)} pooled held-out predictions')

        if task == 'classification':
            all_written += plot_classification(label, row, preds, args.out, args)
        else:
            all_written += plot_regression(label, row, preds, args.out, args)
        table_rows.append(pd.Series(row).rename(label))

    # The table view that backs the figures -- required, not optional: several
    # palette slots sit below 3:1 contrast on a light surface, so identity and
    # values must also be readable as text.
    tbl = os.path.join(args.out, 'metrics_table.csv')
    pd.concat(table_rows, axis=1).to_csv(tbl)
    print(f'\n{len(all_written)} figure(s) + table -> {args.out}')
    for p in all_written:
        print(f'  {p}')
    print(f'  {tbl}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
