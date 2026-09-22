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

# Sequential single hue, light -> dark (documented ramp steps 100..700). Used
# for density, where the lightest step means "near zero" and may recede to the
# surface. Never a rainbow.
SEQ = ['#cde2fb', '#b7d3f6', '#9ec5f4', '#86b6ef', '#6da7ec', '#5598e7',
       '#3987e5', '#2a78d6', '#256abf', '#1c5cab', '#184f95', '#104281',
       '#0d366b']

# Diverging pair for signed magnitude (fitness): warm/cool poles with a NEUTRAL
# GRAY midpoint, so zero reads as "nothing" rather than as a hue. The palette
# specifies the pair (blue <-> red, midpoint #f0efec) and tables the blue arm;
# the red arm below is anchored on its documented reds (#e34948 slot 8, #d03b3b
# critical) because no red ramp is tabled. Never a rainbow.
DIV_NEG = ['#0d366b', '#104281', '#184f95', '#1c5cab', '#256abf', '#2a78d6',
           '#3987e5', '#5598e7', '#6da7ec', '#86b6ef', '#9ec5f4', '#b7d3f6',
           '#cde2fb']
DIV_MID = '#f0efec'
DIV_POS = ['#fbdcdc', '#f6c2c2', '#f0a7a7', '#e98d8d', '#e36b6b', '#dc5252',
           '#d03b3b', '#bd3232', '#a82a2a', '#932323', '#7d1c1c', '#671515',
           '#500f0f']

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


DIAG = {}


def diag(label, key, value):
    """Record a value the run already computed, so it lands in a table.

    Everything here is computed anyway for the figures and the console summary;
    this only persists it. A number nobody can cite from a file is a number that
    exists only in somebody's scrollback.
    """
    DIAG.setdefault(label, {})[key] = value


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


def true_series(preds, t):
    """Held-out truth for one target. Writers differ on the column name."""
    for col in (f'True_{t}', t):
        if preds is not None and col in preds.columns:
            return pd.to_numeric(preds[col], errors='coerce')
    return None


def recompute_detection(preds, targets, threshold, direction='positive'):
    """Detection metrics against an ABSOLUTE hit cutoff, from held-out truth.

    GenoPHI's built-in detect_* metrics define 'strong' RELATIVELY -- the top
    ``strong_top_frac`` of samples by true value, the same count for every target
    regardless of how many hits that target actually has. When a lab has a real
    hit cutoff (e.g. fitness > 4), that proxy is wrong in both directions: it
    over-labels targets with few hits (penalising the model for correctly ranking
    non-hits low) and under-labels targets with many.

    Recomputing here needs no re-run and no package change: cv_predictions.csv
    carries both the held-out truth and the predictions.
    """
    try:
        from sklearn.metrics import roc_auc_score, average_precision_score
    except ImportError:
        return {}
    out = {}
    for t in targets:
        y = true_series(preds, t)
        yp = pd.to_numeric(preds.get(f'Prediction_{t}'), errors='coerce')
        if y is None or yp is None:
            continue
        ok = y.notna() & yp.notna()
        y, yp = y[ok].values, yp[ok].values
        if direction == 'absolute':
            hit, score = (np.abs(y) > threshold).astype(int), np.abs(yp)
        else:
            hit, score = (y > threshold).astype(int), yp
        n_hit = int(hit.sum())
        if n_hit < 2 or n_hit == len(hit):
            continue
        out[t] = {'auroc': float(roc_auc_score(hit, score)),
                  'aupr': float(average_precision_score(hit, score)),
                  'n_hits': n_hit, 'hit_rate': n_hit / len(hit)}
    return out


def responder_counts(preds, targets, threshold):
    """Genuine strong responders per target, from the held-out truth.

    The detection metrics define 'strong' RELATIVELY -- the top fraction by true
    value -- so every target gets a score, including ones where nothing actually
    happens. Those land near chance and drag any mean that includes them. This
    counts responders on an ABSOLUTE threshold so unscorable targets can be
    separated out.
    """
    out = {}
    for t in targets:
        y = true_series(preds, t)
        if y is not None:
            out[t] = int((y.abs() > threshold).sum())
    return out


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


def scatter_panel(label, row, preds, targets, out, args):
    """Predicted vs true for the best-detected targets, as small multiples.

    Past a handful of series colour cannot carry identity, so these are facets,
    not an overlay. They show what the summary metrics cannot: whether the model
    is separating the strong responders or just tracking the near-zero bulk.
    """
    scored = [(t, row.get(f'detect_AUROC_{t}', np.nan)) for t in targets]
    scored = [(t, v) for t, v in scored if pd.notna(v)]
    if not scored or preds is None:
        return []
    scored.sort(key=lambda kv: kv[1], reverse=True)
    picks = [t for t, _ in scored[:6]]

    ncol = 3
    nrow = int(np.ceil(len(picks) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(3.4 * ncol, 3.2 * nrow),
                             squeeze=False)
    for ax in axes.flat:
        ax.set_visible(False)
    for i, t in enumerate(picks):
        ax = axes[i // ncol][i % ncol]
        ax.set_visible(True)
        y = true_series(preds, t)
        p = pd.to_numeric(preds.get(f'Prediction_{t}'), errors='coerce')
        if y is None or p is None:
            continue
        d = pd.DataFrame({'y': y, 'p': p}).dropna()
        lo = float(min(d.y.min(), d.p.min()))
        hi = float(max(d.y.max(), d.p.max()))
        pad = 0.05 * (hi - lo or 1)
        ax.plot([lo - pad, hi + pad], [lo - pad, hi + pad], color=INK_MUTED,
                linewidth=1.5, linestyle=(0, (4, 3)), zorder=2)
        # >=8px markers with a surface ring so overlapping points stay countable
        ax.scatter(d.y, d.p, s=42, color=SERIES[0], alpha=0.85, zorder=3,
                   edgecolors=SURFACE, linewidths=1.2)
        style_axes(ax, 'True', 'Predicted',
                   f'{t[:28]}\nrank-AUROC {row[f"detect_AUROC_{t}"]:.2f}')
        ax.title.set_fontsize(9)
        ax.set_xlim(lo - pad, hi + pad)
        ax.set_ylim(lo - pad, hi + pad)
    fig.suptitle(f'{label} — held-out predicted vs true, best-detected targets',
                 color=INK, fontsize=12, x=0.01, ha='left')
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    path = os.path.join(out, f'{label}_scatter.png')
    fig.savefig(path, dpi=200, facecolor=SURFACE)
    plt.close(fig)
    return [path]


def profile_correlations(preds, targets, hit_threshold):
    """Per-SAMPLE correlation between the predicted and true profile.

    Every other metric here is per-target across samples: "how well is gene X
    predicted across phages". The profile view is the transpose -- "for THIS
    phage, how good is its whole predicted profile" -- which is the question
    actually being asked when the goal is to predict profiles for unprofiled
    genomes. A dataset can look mediocre per-gene and excellent per-profile.
    """
    from scipy.stats import pearsonr, spearmanr
    cols = [t for t in targets if t in preds.columns
            and f'Prediction_{t}' in preds.columns]
    if len(cols) < 5:
        return None
    Y = preds[cols].apply(pd.to_numeric, errors='coerce').values
    P = preds[[f'Prediction_{t}' for t in cols]].apply(pd.to_numeric,
                                                       errors='coerce').values
    sample_col = preds.columns[0]
    rows = []
    for i in range(len(preds)):
        y, q = Y[i], P[i]
        ok = ~np.isnan(y) & ~np.isnan(q)
        if ok.sum() < 5 or np.std(y[ok]) == 0 or np.std(q[ok]) == 0:
            continue
        rows.append({'sample': str(preds[sample_col].iloc[i]),
                     'pearson': pearsonr(y[ok], q[ok])[0],
                     'spearman': spearmanr(y[ok], q[ok])[0],
                     'n_hits': int((y[ok] > hit_threshold).sum())})
    return pd.DataFrame(rows) if rows else None


def plot_profiles(label, prof, preds, targets, out, args):
    """Sorted per-sample profile correlation, split by whether the sample has hits.

    A sample whose true profile is flat has nothing to correlate against, so its
    low value is not a prediction failure. Splitting the two makes that legible
    instead of letting the flat ones drag a single summary number.
    """
    metric = args.profile_metric
    d = prof.sort_values(metric).reset_index(drop=True)
    has = d.n_hits > 0
    fig, ax = plt.subplots(figsize=(7.6, max(3.0, 0.16 * len(d) + 1.8)))
    y = np.arange(len(d))
    ax.scatter(d[metric][has], y[has.values], s=46, color=SERIES[0], zorder=3,
               edgecolors=SURFACE, linewidths=1.2,
               label=f'has >= 1 hit (n={int(has.sum())})')
    ax.scatter(d[metric][~has], y[~has.values], s=46, color=SERIES[1], zorder=3,
               edgecolors=SURFACE, linewidths=1.2,
               label=f'no hits (n={int((~has).sum())})')
    for grp, colr in [(has, SERIES[0]), (~has, SERIES[1])]:
        if grp.sum():
            med = float(d[metric][grp].median())
            ax.axvline(med, color=colr, linewidth=1.5, linestyle=(0, (4, 3)),
                       zorder=2)
    ax.set_yticks(y)
    ax.set_yticklabels(d['sample'], fontsize=7, color=INK_2)
    style_axes(ax, f'{metric} (predicted vs true profile)', '',
               f'{label} — per-sample profile correlation '
               f'(dashed = group median)')
    ax.grid(False, axis='y')
    ax.grid(True, axis='x', color=GRID, linewidth=1, zorder=0)
    ax.set_xlim(-1.02, 1.02)
    leg = ax.legend(frameon=False, fontsize=8, loc='upper left')
    for t in leg.get_texts():
        t.set_color(INK_2)
    fig.tight_layout()
    path = os.path.join(out, f'{label}_profile_{metric}.png')
    fig.savefig(path, dpi=200, facecolor=SURFACE)
    plt.close(fig)

    # Example profiles: best, median and worst among samples that HAVE hits --
    # the ones where the profile is a real signal rather than flat noise.
    wh = prof[prof.n_hits > 0].sort_values(metric, ascending=False)
    cols = [t for t in targets if t in preds.columns
            and f'Prediction_{t}' in preds.columns]
    if len(wh) < 3 or not cols:
        return [path]
    picks = [('best', wh.iloc[0]), ('median', wh.iloc[len(wh) // 2]),
             ('worst', wh.iloc[-1])]
    sample_col = preds.columns[0]

    fig, axes = plt.subplots(1, 3, figsize=(11.4, 3.9), squeeze=False)
    for ax, (tag, rec) in zip(axes[0], picks):
        m = preds[sample_col].astype(str) == rec['sample']
        if not m.any():
            ax.set_visible(False)
            continue
        yt = preds.loc[m, cols].apply(pd.to_numeric, errors='coerce').values[0]
        yp = preds.loc[m, [f'Prediction_{t}' for t in cols]].apply(
            pd.to_numeric, errors='coerce').values[0]
        ok = ~np.isnan(yt) & ~np.isnan(yp)
        lo = float(min(yt[ok].min(), yp[ok].min()))
        hi = float(max(yt[ok].max(), yp[ok].max()))
        pad = 0.05 * (hi - lo or 1)
        ax.plot([lo - pad, hi + pad], [lo - pad, hi + pad], color=INK_MUTED,
                linewidth=1.5, linestyle=(0, (4, 3)), zorder=2)
        ax.scatter(yt[ok], yp[ok], s=34, color=SERIES[0], alpha=0.85, zorder=3,
                   edgecolors=SURFACE, linewidths=1.0)
        style_axes(ax, 'True', 'Predicted',
                   f'{tag}: {rec["sample"]}\n{metric} {rec[metric]:.2f}, '
                   f'{int(rec["n_hits"])} hits')
        ax.title.set_fontsize(9)
        ax.set_xlim(lo - pad, hi + pad)
        ax.set_ylim(lo - pad, hi + pad)
    fig.suptitle(f'{label} — example predicted profiles (one point = one target)',
                 color=INK, fontsize=12, x=0.01, ha='left')
    fig.tight_layout(rect=(0, 0, 1, 0.9))
    p2 = os.path.join(out, f'{label}_profile_examples.png')
    fig.savefig(p2, dpi=200, facecolor=SURFACE)
    plt.close(fig)
    return [path, p2]


def leg_handles_fix(ax):
    """Legend swatches must be opaque even when the marks are near-transparent."""
    return ax.collections


def pooled_panel(label, preds, targets, out, args):
    """Every (sample, target) prediction in one panel.

    The per-target and per-sample views each average over one axis; this averages
    over neither. With thousands of points a scatter is a solid blob, so past
    --pooled_max_points it switches to a hexbin density on a single-hue ramp --
    the honest form for overlapping marks.
    """
    from scipy.stats import pearsonr, spearmanr
    cols = [t for t in targets if t in preds.columns
            and f'Prediction_{t}' in preds.columns]
    if not cols:
        return []
    Y = preds[cols].apply(pd.to_numeric, errors='coerce').values.ravel()
    P = preds[[f'Prediction_{t}' for t in cols]].apply(
        pd.to_numeric, errors='coerce').values.ravel()
    ok = ~np.isnan(Y) & ~np.isnan(P)
    Y, P = Y[ok], P[ok]
    if len(Y) < 10:
        return []

    cut = args.hit_threshold if args.hit_threshold is not None else \
        args.responder_threshold
    hit = Y > cut
    r = pearsonr(Y, P)[0]
    rho = spearmanr(Y, P)[0]

    style = args.pooled_style
    if style == 'auto':
        style = 'density' if len(Y) > args.pooled_max_points else 'scatter'

    lo = float(min(Y.min(), P.min()))
    hi = float(max(Y.max(), P.max()))
    pad = 0.04 * (hi - lo or 1)
    fig, ax = plt.subplots(figsize=(6.2, 5.8))

    if style == 'density':
        from matplotlib.colors import LinearSegmentedColormap, LogNorm
        cmap = LinearSegmentedColormap.from_list('seq', SEQ)
        hb = ax.hexbin(Y, P, gridsize=48, cmap=cmap, norm=LogNorm(),
                       mincnt=1, linewidths=0, zorder=3)
        cb = fig.colorbar(hb, ax=ax, shrink=0.82, pad=0.02)
        cb.set_label('points per bin (log)', color=INK_2, fontsize=9)
        cb.ax.tick_params(colors=INK_2, labelsize=8, length=0)
        cb.outline.set_visible(False)
        # Hits are the minority and the point of the exercise -- outline where
        # they sit so the density does not bury them.
        ax.scatter(Y[hit], P[hit], s=10, facecolors='none',
                   edgecolors=SERIES[1], linewidths=0.6, alpha=0.55, zorder=4,
                   label=f'hit (y > {cut:g}), n={int(hit.sum())}')
        leg = ax.legend(frameon=False, fontsize=8, loc='upper left')
        for t in leg.get_texts():
            t.set_color(INK_2)
    else:
        # Alpha and size are CONSTANT, not scaled to point count: apparent
        # density is then comparable between panels, so a sparser-looking cloud
        # means fewer points rather than a different rendering. Hits keep more
        # opacity than the bulk -- they are the minority the panel exists to show.
        a, sz = args.pooled_alpha, args.pooled_size
        ax.scatter(Y[~hit], P[~hit], s=sz, color=SERIES[0], alpha=a,
                   linewidths=0, zorder=3,
                   label=f'not a hit (n={int((~hit).sum())})')
        ax.scatter(Y[hit], P[hit], s=sz * 1.5, color=SERIES[1],
                   alpha=min(1.0, a * 2.2), linewidths=0, zorder=4,
                   label=f'hit (y > {cut:g}), n={int(hit.sum())}')
        for h in leg_handles_fix(ax):
            h.set_alpha(1.0)
        leg = ax.legend(frameon=False, fontsize=8, loc='upper left')
        for t in leg.get_texts():
            t.set_color(INK_2)

    ax.plot([lo - pad, hi + pad], [lo - pad, hi + pad], color=INK_MUTED,
            linewidth=1.5, linestyle=(0, (4, 3)), zorder=5)
    style_axes(ax, 'True', 'Predicted',
               f'{label} — all held-out predictions\n'
               f'{len(Y):,} points ({len(preds)} samples x {len(cols)} targets), '
               f'r={r:.2f}, rho={rho:.2f}')
    ax.title.set_fontsize(11)
    ax.set_xlim(lo - pad, hi + pad)
    ax.set_ylim(lo - pad, hi + pad)
    fig.tight_layout()
    path = os.path.join(out, f'{label}_pooled.png')
    fig.savefig(path, dpi=200, facecolor=SURFACE)
    plt.close(fig)
    print(f'  pooled: {len(Y):,} predictions, r={r:.3f}, rho={rho:.3f} '
          f'({style})')
    diag(label, 'pooled_n', len(Y))
    diag(label, 'pooled_pearson', round(float(r), 4))
    diag(label, 'pooled_spearman', round(float(rho), 4))
    diag(label, 'pooled_n_hits', int(hit.sum()))
    # Between-sample spread and mutual similarity of predicted profiles: how far
    # the model has collapsed toward emitting one average profile for everyone.
    Ym = preds[cols].apply(pd.to_numeric, errors='coerce').values.astype(float)
    Pm = preds[[f'Prediction_{t}' for t in cols]].apply(
        pd.to_numeric, errors='coerce').values.astype(float)
    Ym, Pm = np.nan_to_num(Ym), np.nan_to_num(Pm)
    sd_m, sd_p = float(Ym.std(axis=0).mean()), float(Pm.std(axis=0).mean())
    Cp, Cm = np.corrcoef(Pm), np.corrcoef(Ym)
    iu = np.triu_indices_from(Cp, 1)
    diag(label, 'between_sample_sd_measured', round(sd_m, 4))
    diag(label, 'between_sample_sd_predicted', round(sd_p, 4))
    diag(label, 'predicted_sd_frac_of_measured',
         round(sd_p / sd_m, 4) if sd_m else float('nan'))
    diag(label, 'median_pairwise_r_predicted', round(float(np.median(Cp[iu])), 4))
    diag(label, 'median_pairwise_r_measured', round(float(np.median(Cm[iu])), 4))
    return [path]


def hit_curves(label, preds, targets, out, args):
    """Pooled ROC and PR for regression, treating hits as the positive class.

    Regression runs summarise detection as detect_AUROC / detect_AUPR per target;
    these are the curves behind those numbers, pooled over every (sample, target)
    pair. The PR curve is the one to read before choosing an operating point --
    predictions are shrunk toward zero by ensemble averaging, so the threshold
    that recovers hits is NOT the biological cutoff used to define them.
    """
    from sklearn.metrics import (roc_curve, precision_recall_curve,
                                 roc_auc_score, average_precision_score)
    cols = [t for t in targets if t in preds.columns
            and f'Prediction_{t}' in preds.columns]
    if not cols:
        return []
    Y = preds[cols].apply(pd.to_numeric, errors='coerce').values.ravel()
    P = preds[[f'Prediction_{t}' for t in cols]].apply(
        pd.to_numeric, errors='coerce').values.ravel()
    ok = ~np.isnan(Y) & ~np.isnan(P)
    Y, P = Y[ok], P[ok]
    cut = args.hit_threshold if args.hit_threshold is not None else \
        args.responder_threshold
    hit = (Y > cut).astype(int)
    if hit.sum() < 2 or hit.sum() == len(hit):
        return []
    auc = roc_auc_score(hit, P)
    ap = average_precision_score(hit, P)
    rate = hit.mean()
    written = []

    fig, ax = plt.subplots(figsize=(5.4, 5))
    fpr, tpr, _ = roc_curve(hit, P)
    ax.plot(fpr, tpr, color=SERIES[0], linewidth=2, zorder=3)
    ax.plot([0, 1], [0, 1], color=INK_MUTED, linewidth=1.5,
            linestyle=(0, (4, 3)), zorder=2)
    style_axes(ax, 'False positive rate', 'True positive rate',
               f'{label} — pooled ROC, hits (y > {cut:g})\n'
               f'AUROC {auc:.3f}, {int(hit.sum()):,} hits of {len(hit):,}')
    ax.title.set_fontsize(11)
    ax.set_xlim(-0.02, 1.02); ax.set_ylim(-0.02, 1.02)
    fig.tight_layout()
    pth = os.path.join(out, f'{label}_hit_roc.png')
    fig.savefig(pth, dpi=200, facecolor=SURFACE); plt.close(fig)
    written.append(pth)

    fig, ax = plt.subplots(figsize=(5.8, 5.4))
    prec, rec, thr = precision_recall_curve(hit, P)
    ax.plot(rec, prec, color=SERIES[0], linewidth=2, zorder=3)
    ax.axhline(rate, color=INK_MUTED, linewidth=1.5, linestyle=(0, (4, 3)),
               zorder=2)
    ax.text(0.02, rate, f'  base rate {rate:.2f}', color=INK_MUTED, fontsize=8,
            va='bottom')
    # Direct-label a few operating points: the curve alone does not say which
    # predicted value produces them, and the useful threshold is not the cutoff
    # that defined the hits.
    for want in args.mark_thresholds:
        i = int(np.searchsorted(thr, want))
        if 0 <= i < len(prec) - 1:
            ax.scatter([rec[i]], [prec[i]], s=52, color=SERIES[1], zorder=5,
                       edgecolors=SURFACE, linewidths=1.2)
            ax.annotate(f'>{want:g}', (rec[i], prec[i]),
                        textcoords='offset points', xytext=(7, -3),
                        fontsize=8, color=INK_2)
    style_axes(ax, 'Recall', 'Precision',
               f'{label} — pooled PR, hits (y > {cut:g})\n'
               f'AUPR {ap:.3f} vs base {rate:.3f} ({ap / rate:.1f}x)\n'
               'labels = predicted-value threshold')
    ax.title.set_fontsize(11)
    ax.set_xlim(-0.02, 1.02); ax.set_ylim(-0.02, 1.02)
    fig.tight_layout()
    pth = os.path.join(out, f'{label}_hit_pr.png')
    fig.savefig(pth, dpi=200, facecolor=SURFACE); plt.close(fig)
    written.append(pth)

    # The operating-point table the curves are read against.
    rows = []
    for th in sorted(set(list(args.mark_thresholds) + [0.5, 1, 2, 3, 4, 5, 6])):
        c = P > th
        TP = int((c & (hit == 1)).sum()); FP = int((c & (hit == 0)).sum())
        FN = int((~c & (hit == 1)).sum())
        if TP == 0:
            continue
        pr_, rc_ = TP / (TP + FP), TP / (TP + FN)
        rows.append({'predicted_gt': th, 'called': TP + FP, 'TP': TP, 'FP': FP,
                     'precision': round(pr_, 4), 'recall': round(rc_, 4),
                     'F1': round(2 * pr_ * rc_ / (pr_ + rc_), 4)})
    if rows:
        t = pd.DataFrame(rows)
        tp = os.path.join(out, f'{label}_operating_points.csv')
        t.to_csv(tp, index=False)
        best = t.loc[t.F1.idxmax()]
        print(f'  pooled hit detection: AUROC {auc:.3f}, AUPR {ap:.3f} '
              f'(base {rate:.3f}, {ap / rate:.1f}x)')
        print(f'    best F1 at predicted > {best.predicted_gt:g}: '
              f'precision {best.precision:.3f}, recall {best.recall:.3f}')
        diag(label, 'pooled_hit_AUROC', round(float(auc), 4))
        diag(label, 'pooled_hit_AUPR', round(float(ap), 4))
        diag(label, 'hit_base_rate', round(float(rate), 4))
        diag(label, 'pooled_hit_AUPR_over_base', round(float(ap / rate), 3))
        diag(label, 'best_F1_threshold', float(best.predicted_gt))
        diag(label, 'best_F1_precision', float(best.precision))
        diag(label, 'best_F1_recall', float(best.recall))
        diag(label, 'best_F1', float(best.F1))
        written.append(tp)
    return written


def clade_structure(label, preds, targets, out, args):
    """Is the phenotype structure the same as the phylogenetic structure?

    Clusters samples on the MEASURED matrix, then compares that partition to the
    clade labels. If the two agree, lineage and phenotype are confounded and a
    leave-one-clade-out fold is also a leave-one-phenotype-out fold -- which is
    the difference between "the model only recognises lineage" and "the fold was
    unanswerable".
    """
    from scipy.cluster.hierarchy import linkage, fcluster, leaves_list
    from scipy.spatial.distance import pdist
    from sklearn.metrics import adjusted_rand_score, adjusted_mutual_info_score
    from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm, ListedColormap

    gm = pd.read_csv(args.group_metadata)
    gcol = args.group_column if args.group_column in gm.columns else gm.columns[-1]
    scol = args.group_strain_column if args.group_strain_column in gm.columns \
        else gm.columns[0]
    gmap = dict(zip(gm[scol].astype(str), gm[gcol].astype(str)))

    cols = [t for t in targets if t in preds.columns]
    Y = np.nan_to_num(preds[cols].apply(pd.to_numeric, errors='coerce').values.astype(float))
    samples = preds[preds.columns[0]].astype(str).tolist()
    keep = [i for i, s_ in enumerate(samples) if s_ in gmap]
    Y, samples = Y[keep], [samples[i] for i in keep]
    clades = [gmap[s_] for s_ in samples]
    uc = sorted(set(clades))
    if len(uc) < 2 or len(samples) < 4:
        return []

    if args.heatmap_max_targets and Y.shape[1] > args.heatmap_max_targets:
        sel = np.sort(np.argsort(-Y.std(axis=0))[:args.heatmap_max_targets])
        Y, cols = Y[:, sel], [cols[i] for i in sel]

    D = pdist(Y, metric='euclidean')
    Z = linkage(D, method='average')
    pheno = fcluster(Z, t=len(uc), criterion='maxclust')
    ari = adjusted_rand_score(clades, pheno)
    ami = adjusted_mutual_info_score(clades, pheno)
    print(f'  clade vs phenotype structure: ARI {ari:.3f}, AMI {ami:.3f} '
          f'({len(uc)} clades, {len(set(pheno))} phenotype clusters)')
    diag(label, 'clade_vs_phenotype_ARI', round(float(ari), 4))
    diag(label, 'clade_vs_phenotype_AMI', round(float(ami), 4))
    diag(label, 'n_clades', len(uc))

    ro_ph = leaves_list(Z)                                   # phenotype order
    ro_cl = sorted(range(len(samples)), key=lambda i: (clades[i], samples[i]))
    co = leaves_list(linkage(pdist(Y.T, metric='euclidean'), method='average'))

    cmap = LinearSegmentedColormap.from_list('div', DIV_NEG + [DIV_MID] + DIV_POS)
    norm = TwoSlopeNorm(vmin=min(float(Y.min()), -0.1), vcenter=0.0,
                        vmax=float(np.abs(Y).max()))
    cl_colors = ListedColormap([SERIES[i % MAX_SERIES] for i in range(len(uc))])
    cl_idx = {c: i for i, c in enumerate(uc)}

    h = max(4.0, 0.14 * len(samples) + 2.4)
    # A dedicated spacer column between the two halves: the right half's row
    # labels sit to the LEFT of its clade strip and would otherwise run into the
    # left heatmap. wspace alone cannot do this, since strip and heatmap must
    # stay flush within each half.
    fig, axes = plt.subplots(
        1, 5, figsize=(17.0, h),
        gridspec_kw={'width_ratios': [0.05, 1, args.clade_panel_gap, 0.05, 1],
                     'wspace': 0.04})
    axes[2].set_visible(False)
    halves = [(axes[0], axes[1]), (axes[3], axes[4])]
    for k, (ro, name) in enumerate([(ro_ph, 'rows clustered by PHENOTYPE'),
                                    (ro_cl, 'rows grouped by CLADE')]):
        strip, hm = halves[k]
        lab = [clades[i] for i in ro]
        strip.imshow(np.array([[cl_idx[c] for c in lab]]).T, aspect='auto',
                     cmap=cl_colors, interpolation='nearest',
                     vmin=-0.5, vmax=len(uc) - 0.5)
        strip.set_xticks([])
        strip.set_yticks(np.arange(len(ro)))
        strip.set_yticklabels([samples[i] for i in ro], fontsize=6, color=INK_2)
        strip.tick_params(length=0)
        im = hm.imshow(Y[np.ix_(ro, co)], aspect='auto', cmap=cmap, norm=norm,
                       interpolation='nearest')
        hm.set_xticks([]); hm.set_yticks([])
        hm.set_title(name, color=INK, fontsize=10, loc='left', pad=8)
        for sp in list(strip.spines.values()) + list(hm.spines.values()):
            sp.set_visible(False)

    handles = [plt.Line2D([0], [0], marker='s', linestyle='', markersize=7,
                          color=SERIES[i % MAX_SERIES],
                          label=f'{c} (n={clades.count(c)})')
               for i, c in enumerate(uc)]
    leg = fig.legend(handles=handles, frameon=False, fontsize=8, ncol=min(len(uc), 8),
                     loc='lower center', bbox_to_anchor=(0.5, -0.01))
    for t in leg.get_texts():
        t.set_color(INK_2)
    fig.suptitle(f'{label} — MEASURED profiles, coloured by clade\n'
                 f'clade vs phenotype agreement: ARI {ari:.2f}  '
                 f'(1 = identical partitions, 0 = independent)',
                 color=INK, fontsize=11, x=0.01, ha='left')
    fig.patch.set_facecolor(SURFACE)
    path = os.path.join(out, f'{label}_clade_structure.png')
    fig.savefig(path, dpi=200, facecolor=SURFACE, bbox_inches='tight')
    plt.close(fig)
    return [path]


def heatmap_panels(label, preds, targets, out, args):
    """True vs predicted profile matrices, side by side, one shared scale.

    The row and column ORDER is derived from the TRUE matrix alone and then
    applied unchanged to the predicted one. Clustering each panel separately
    would let the predicted panel arrange itself into whatever structure it has,
    which flatters the model; holding the order fixed asks the honest question --
    does the predicted matrix reproduce the structure the true data has?
    """
    from scipy.cluster.hierarchy import linkage, leaves_list
    from scipy.spatial.distance import pdist
    from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

    cols = [t for t in targets if t in preds.columns
            and f'Prediction_{t}' in preds.columns]
    if len(cols) < 3 or len(preds) < 3:
        return []
    Y = preds[cols].apply(pd.to_numeric, errors='coerce').values.astype(float)
    P = preds[[f'Prediction_{t}' for t in cols]].apply(
        pd.to_numeric, errors='coerce').values.astype(float)
    Y = np.nan_to_num(Y)
    P = np.nan_to_num(P)
    samples = preds[preds.columns[0]].astype(str).tolist()

    if args.heatmap_max_targets and len(cols) > args.heatmap_max_targets:
        keep = np.argsort(-Y.std(axis=0))[:args.heatmap_max_targets]
        keep = np.sort(keep)
        print(f'  heatmap: showing {len(keep)} of {len(cols)} targets '
              f'(most variable); --heatmap_max_targets 0 for all')
        Y, P = Y[:, keep], P[:, keep]
        cols = [cols[i] for i in keep]

    def order(M, axis):
        X = M if axis == 0 else M.T
        if X.shape[0] < 3:
            return np.arange(X.shape[0])
        d = pdist(X, metric='euclidean')
        if not np.all(np.isfinite(d)) or np.allclose(d, 0):
            return np.arange(X.shape[0])
        return leaves_list(linkage(d, method='average'))

    ro, co = order(Y, 0), order(Y, 1)
    Yo, Po = Y[np.ix_(ro, co)], P[np.ix_(ro, co)]
    slab = [samples[i] for i in ro]
    tlab = [cols[i] for i in co]

    vmax = float(max(np.abs(Yo).max(), np.abs(Po).max()))
    vmin = float(min(Yo.min(), Po.min()))
    vmin = min(vmin, -0.1)
    cmap = LinearSegmentedColormap.from_list(
        'div', DIV_NEG + [DIV_MID] + DIV_POS)
    norm = TwoSlopeNorm(vmin=vmin, vcenter=0.0, vmax=vmax)

    # Both panels carry BOTH axes. The panels only mean anything read against
    # each other, so a reader must be able to confirm row i and column j are the
    # same sample and target on each side -- labelling one panel makes a
    # mismatch invisible. Right-panel row labels go on the right edge so the
    # two matrices stay adjacent.
    label_x = len(tlab) <= args.heatmap_label_max
    h = max(3.6, 0.14 * len(slab) + (3.2 if label_x else 1.9))
    w = max(11.0, 0.13 * len(tlab) * 2 + 5.0)
    fig, axes = plt.subplots(1, 2, figsize=(min(w, 26), h),
                             gridspec_kw={'wspace': 0.10})
    for ax, M, name in [(axes[0], Yo, 'measured'), (axes[1], Po, 'predicted')]:
        im = ax.imshow(M, aspect='auto', cmap=cmap, norm=norm,
                       interpolation='nearest')
        ax.set_title(name, color=INK, fontsize=11, loc='left', pad=8)
        for sp in ax.spines.values():
            sp.set_visible(False)
        if label_x:
            ax.set_xticks(np.arange(len(tlab)))
            ax.set_xticklabels([t[:30] for t in tlab], rotation=90, fontsize=5,
                               color=INK_2)
        else:
            ax.set_xticks([])
        ax.tick_params(length=0)
    axes[0].set_yticks(np.arange(len(slab)))
    axes[0].set_yticklabels(slab, fontsize=6, color=INK_2)
    if args.heatmap_label_both:
        axes[1].set_yticks(np.arange(len(slab)))
        axes[1].set_yticklabels(slab, fontsize=6, color=INK_2)
        axes[1].yaxis.tick_right()
        axes[1].tick_params(axis='y', length=0, labelsize=6, colors=INK_2)
    else:
        axes[1].set_yticks([])
    if not label_x:
        print(f'  heatmap: {len(tlab)} targets exceeds --heatmap_label_max '
              f'({args.heatmap_label_max}); column labels omitted')

    # Pad clear of the right panel's row labels -- the colorbar is drawn after
    # them and will otherwise sit on top.
    cb = fig.colorbar(im, ax=axes, shrink=0.72,
                      pad=0.075 if args.heatmap_label_both else 0.02)
    cb.set_label('fitness', color=INK_2, fontsize=9)
    cb.ax.tick_params(colors=INK_2, labelsize=8, length=0)
    cb.outline.set_visible(False)
    fig.suptitle(f'{label} — held-out profiles, {len(slab)} samples x '
                 f'{len(tlab)} targets\n'
                 'rows and columns clustered on the MEASURED matrix; the same '
                 'order is applied to both panels',
                 color=INK, fontsize=11, x=0.01, ha='left')
    fig.patch.set_facecolor(SURFACE)
    path = os.path.join(out, f'{label}_heatmap.png')
    fig.savefig(path, dpi=200, facecolor=SURFACE, bbox_inches='tight')
    plt.close(fig)
    print(f'  heatmap: {len(slab)} x {len(tlab)}, scale {vmin:.1f}..{vmax:.1f} '
          'centred at 0')
    return [path]


def plot_regression(label, row, preds, out, args):
    targets = targets_for(row, 'detect_AUROC_')
    written = []

    recomputed = {}
    if args.hit_threshold is not None and preds is not None:
        recomputed = recompute_detection(preds, targets, args.hit_threshold,
                                         args.hit_direction)
        if recomputed:
            rep = [row.get(f'detect_AUROC_{t}', np.nan) for t in recomputed]
            new = [v['auroc'] for v in recomputed.values()]
            sym = '|y|' if args.hit_direction == 'absolute' else 'y'
            print(f'  detection recomputed on hits = {sym} > '
                  f'{args.hit_threshold:g} ({len(recomputed)} scorable targets)')
            print(f'    mean AUROC: {np.nanmean(rep):.3f} as reported '
                  f'(relative top fraction)  ->  {np.mean(new):.3f} on real hits')
            diag(label, 'hit_threshold', float(args.hit_threshold))
            diag(label, 'mean_detect_AUROC_reported_topfrac',
                 round(float(np.nanmean(rep)), 4))
            diag(label, 'mean_detect_AUROC_on_hits', round(float(np.mean(new)), 4))
            diag(label, 'n_scorable_targets_recomputed', len(recomputed))
            # Overwrite so bars, scatter ordering and the table all agree.
            for t, v in recomputed.items():
                row[f'detect_AUROC_{t}'] = v['auroc']
                row[f'detect_AUPR_{t}'] = v['aupr']
            targets = [t for t in targets if t in recomputed]
        else:
            print('  (could not recompute hit-based detection; '
                  'showing reported metrics)')

    counts = ({t: v['n_hits'] for t, v in recomputed.items()} if recomputed
              else responder_counts(preds, targets, args.responder_threshold))
    if counts and args.min_responders > 0:
        keep = [t for t in targets if counts.get(t, 0) >= args.min_responders]
        dropped = len(targets) - len(keep)
        if dropped:
            cut = (args.hit_threshold if recomputed else args.responder_threshold)
            why = ('too few hits for a stable estimate' if recomputed else
                   'nothing real to detect, so they are scored against an '
                   'arbitrary top fraction and sit near chance')
            print(f'  {dropped} of {len(targets)} target(s) have <'
                  f'{args.min_responders} hits at cutoff {cut:g} and are '
                  f'excluded: {why}')
            vals = [row.get(f'detect_AUROC_{t}', np.nan) for t in targets]
            kept = [row.get(f'detect_AUROC_{t}', np.nan) for t in keep]
            print(f'  mean detect_AUROC: {np.nanmean(vals):.3f} over all '
                  f'{len(targets)}  ->  {np.nanmean(kept):.3f} over {len(keep)} '
                  'scorable')
            diag(label, 'mean_detect_AUROC_all_targets',
                 round(float(np.nanmean(vals)), 4))
            diag(label, 'mean_detect_AUROC_scorable_only',
                 round(float(np.nanmean(kept)), 4))
            diag(label, 'n_targets_total', len(targets) + dropped)
            diag(label, 'n_targets_excluded_too_few_hits', dropped)
        targets = keep
    if not targets:
        print('  no scorable targets; nothing plotted')
        return []
    if recomputed:
        sym = '|y|' if args.hit_direction == 'absolute' else 'y'
        what = f'hits ({sym} > {args.hit_threshold:g})'
    else:
        what = 'strong responders (top fraction)'
    panels = [('detect_AUROC', 0.5, 'chance', f'rank-AUROC, {what}'),
              ('detect_AUPR', None, '', f'AUPR, {what}')]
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

    written += scatter_panel(label, row, preds, targets, out, args)

    if preds is not None and args.group_metadata:
        written += clade_structure(label, preds,
                                   targets_for(row, 'detect_AUROC_'), out, args)

    if preds is not None and not args.no_heatmap:
        written += heatmap_panels(label, preds,
                                  targets_for(row, 'detect_AUROC_'), out, args)

    if preds is not None:
        written += hit_curves(label, preds,
                              targets_for(row, 'detect_AUROC_'), out, args)
        written += pooled_panel(label, preds,
                                targets_for(row, 'detect_AUROC_'), out, args)

    if preds is not None and not args.no_profiles:
        prof = profile_correlations(
            preds, targets_for(row, 'detect_AUROC_'),
            args.hit_threshold if args.hit_threshold is not None
            else args.responder_threshold)
        if prof is not None:
            has = prof.n_hits > 0
            print(f'  profile correlation ({args.profile_metric}): median '
                  f'{prof[args.profile_metric].median():.3f} over '
                  f'{len(prof)} samples')
            diag(label, 'profile_metric', args.profile_metric)
            diag(label, 'profile_r_median_all',
                 round(float(prof[args.profile_metric].median()), 4))
            diag(label, 'n_samples_profiled', len(prof))
            if has.any() and (~has).any():
                print(f'     with >=1 hit (n={int(has.sum())}): '
                      f'{prof[args.profile_metric][has].median():.3f}   '
                      f'no hits (n={int((~has).sum())}): '
                      f'{prof[args.profile_metric][~has].median():.3f}')
                diag(label, 'profile_r_median_with_hits',
                     round(float(prof[args.profile_metric][has].median()), 4))
                diag(label, 'profile_r_median_no_hits',
                     round(float(prof[args.profile_metric][~has].median()), 4))
                diag(label, 'n_samples_with_hits', int(has.sum()))
                diag(label, 'n_samples_no_hits', int((~has).sum()))
            prof.to_csv(os.path.join(out, f'{label}_profile_correlations.csv'),
                        index=False)
            written += plot_profiles(
                label, prof, preds, targets_for(row, 'detect_AUROC_'), out, args)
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
    ap.add_argument('--hit_threshold', type=float, default=None,
                    help='Regression: recompute detection metrics against this '
                         'ABSOLUTE hit cutoff (e.g. 4) instead of the relative '
                         'top-fraction the pipeline used. Set this to your lab '
                         "hit definition -- the pipeline's relative proxy labels "
                         'the same number of samples strong for every target '
                         'regardless of how many hits it actually has.')
    ap.add_argument('--hit_direction', default='positive',
                    choices=['positive', 'absolute'],
                    help="'positive' counts y > threshold (right for positive-"
                         "selection scores); 'absolute' counts |y| > threshold")
    ap.add_argument('--min_responders', type=int, default=3,
                    help='Regression: exclude targets with fewer than this many '
                         'genuine strong responders. They are scored against an '
                         'arbitrary top fraction and sit near chance, dragging '
                         'any mean that includes them. 0 keeps all.')
    ap.add_argument('--responder_threshold', type=float, default=4.0,
                    help='Regression: |value| above this counts as a genuine '
                         'strong responder')
    ap.add_argument('--group_metadata', default=None,
                    help='strain,group CSV (the CV fold definition). Adds a '
                         'clade-annotated view of the MEASURED data and reports '
                         'how far phenotype structure and lineage agree.')
    ap.add_argument('--clade_panel_gap', type=float, default=0.30,
                    help='Width of the gap between the two halves of the '
                         'clade-structure figure, as a fraction of a heatmap '
                         "panel's width. Raise it if long sample names collide.")
    ap.add_argument('--group_strain_column', default='strain')
    ap.add_argument('--group_column', default='group')
    ap.add_argument('--heatmap_max_targets', type=int, default=60,
                    help='Heatmap: cap targets at the N most variable (0 = all)')
    ap.add_argument('--heatmap_label_max', type=int, default=80,
                    help='Heatmap: label columns when there are at most this '
                         'many (rows are always labelled on both panels)')
    ap.add_argument('--heatmap_label_both', action='store_true',
                    help='Repeat row labels on the predicted panel. Off by '
                         'default (the order is identical by construction); '
                         'useful when you want to verify that by eye.')
    ap.add_argument('--no_heatmap', action='store_true',
                    help='Skip the measured-vs-predicted heatmap panels')
    ap.add_argument('--mark_thresholds', type=float, nargs='*',
                    default=[2.0, 3.0, 4.0, 5.0],
                    help='Predicted values to mark on the PR curve and tabulate '
                         'as operating points')
    ap.add_argument('--pooled_style', default='auto',
                    choices=['auto', 'scatter', 'density'],
                    help='Pooled all-predictions panel: scatter, hexbin density, '
                         'or auto by point count')
    ap.add_argument('--pooled_alpha', type=float, default=0.15,
                    help='Pooled scatter: marker alpha. Constant by design so '
                         'panels from different runs are visually comparable.')
    ap.add_argument('--pooled_size', type=float, default=8.0,
                    help='Pooled scatter: marker area. Constant, as above.')
    ap.add_argument('--pooled_max_points', type=int, default=4000,
                    help='Above this many points, auto switches to density')
    ap.add_argument('--profile_metric', default='pearson',
                    choices=['pearson', 'spearman'],
                    help='Regression: correlation used for the per-sample '
                         'profile view')
    ap.add_argument('--no_profiles', action='store_true',
                    help='Skip the per-sample profile-correlation panel')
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

    if DIAG:
        dg = os.path.join(args.out, 'run_diagnostics.csv')
        pd.DataFrame(DIAG).to_csv(dg)
        print(f'  diagnostics -> {dg}')
    print(f'\n{len(all_written)} figure(s) + table -> {args.out}')
    for p in all_written:
        print(f'  {p}')
    print(f'  {tbl}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
