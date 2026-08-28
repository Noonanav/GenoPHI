#!/usr/bin/env python3
"""Build phylogenetic CV groups (clades) from a newick tree.

Random k-fold asks "can the model predict a phage like ones it has seen?".
Leave-one-clade-out asks "can it predict an UNSEEN LINEAGE?" -- the harder and
usually more honest question, because a model can score well on random folds by
learning lineage markers rather than mechanism.

This writes the ``strain,group`` CSV that submit_run.py's --group_metadata
expects: patristic distances between tips -> hierarchical clustering -> K
clades, with clades below --min_size merged into their nearest neighbour.

IMPORTANT: any sample missing from this file is dropped from cross-validation
entirely -- neither held out nor used for modeling. This script therefore
refuses to write a file that does not cover every sample in --samples.

Use --scan first to see how K trades off against clade sizes, then pick one.

Example
-------
    python build_groups_from_tree.py --tree 95phages.fastme-tree.newick \
        --samples prepared/mrsn321_fitness/phenotype.csv --scan

    python build_groups_from_tree.py --tree 95phages.fastme-tree.newick \
        --samples prepared/mrsn321_fitness/phenotype.csv \
        --n_groups 8 --out groups_mrsn321_k8.csv
"""

import argparse
import os
import sys
from collections import Counter

import numpy as np
import pandas as pd

try:
    from Bio import Phylo
except ImportError:
    sys.exit('ERROR: biopython is required (pip install biopython)')
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform


def load_samples(path, sample_column):
    """Sample ids from a phenotype CSV, a prepared dir, or a plain text list."""
    if os.path.isdir(path):
        path = os.path.join(path, 'phenotype.csv')
    if path.endswith('.csv'):
        df = pd.read_csv(path)
        if sample_column not in df.columns:
            sys.exit(f"ERROR: '{sample_column}' not in {path}. "
                     f'Columns: {list(df.columns)[:10]}')
        return [str(x) for x in df[sample_column]]
    with open(path) as fh:
        return [ln.strip() for ln in fh if ln.strip()]


def patristic(tree, tips):
    """Symmetric matrix of pairwise patristic distances between named tips."""
    n = len(tips)
    lookup = {t.name: t for t in tree.get_terminals()}
    D = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            d = tree.distance(lookup[tips[i]], lookup[tips[j]])
            D[i, j] = D[j, i] = d
    return D


def merge_small(labels, D, min_size):
    """Fold clades below min_size into the nearest larger clade.

    A one-member clade is a fold with a single held-out sample; several of those
    make the per-fold metrics meaningless, so they are absorbed rather than left
    to produce unscorable folds.
    """
    labels = labels.copy()
    while True:
        counts = Counter(labels)
        small = [g for g, c in counts.items() if c < min_size]
        if not small or len(counts) <= 2:
            break
        g = min(small, key=lambda x: counts[x])
        members = np.where(labels == g)[0]
        others = np.where(labels != g)[0]
        if not len(others):
            break
        # nearest other clade by mean inter-clade distance
        best, best_d = None, np.inf
        for og in set(labels[others]):
            om = np.where(labels == og)[0]
            d = D[np.ix_(members, om)].mean()
            if d < best_d:
                best, best_d = og, d
        labels[members] = best
    return labels


def summarize(tips, labels):
    counts = Counter(labels)
    return (f'{len(counts)} groups, sizes '
            f'{sorted(counts.values(), reverse=True)}')


def main():
    ap = argparse.ArgumentParser(
        description='Build leave-one-clade-out CV groups from a newick tree.',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument('--tree', required=True, help='Newick tree covering the samples')
    ap.add_argument('--samples', required=True,
                    help='Prepared dir, phenotype CSV, or text list of sample ids')
    ap.add_argument('--sample_column', default='phage')
    ap.add_argument('--out', help='Output strain,group CSV (omit with --scan)')
    ap.add_argument('--n_groups', type=int, default=10,
                    help='Number of clades to cut the tree into')
    ap.add_argument('--min_size', type=int, default=3,
                    help='Clades smaller than this are merged into their nearest '
                         'neighbour (a 1-member clade is a 1-sample fold)')
    ap.add_argument('--linkage', default='ward',
                    choices=['ward', 'average', 'complete', 'single'])
    ap.add_argument('--strain_column', default='strain',
                    help="Id column name in the output; must match "
                         "submit_run.py --group_strain_column")
    ap.add_argument('--group_column', default='group')
    ap.add_argument('--scan', action='store_true',
                    help='Report group counts/sizes across a range of K and exit')
    args = ap.parse_args()

    samples = load_samples(args.samples, args.sample_column)
    tree = Phylo.read(args.tree, 'newick')
    tip_names = {t.name for t in tree.get_terminals() if t.name}
    print(f'tree: {len(tip_names)} tips')
    print(f'samples: {len(samples)}')

    missing = [s for s in samples if s not in tip_names]
    if missing:
        sys.exit(f'ERROR: {len(missing)} sample(s) have no tip in the tree: '
                 f'{missing}\n'
                 '       Every sample must be grouped -- ungrouped samples are\n'
                 '       DROPPED from cross-validation entirely. Extend the tree\n'
                 '       or drop these samples from the phenotype table first.')

    tips = [s for s in samples]
    extra = len(tip_names) - len(tips)
    if extra:
        print(f'  ({extra} tree tips are not in the sample set; ignored)')

    D = patristic(tree, tips)
    Z = linkage(squareform(D, checks=False), method=args.linkage)

    if args.scan:
        print('\nK   after merging (min_size=%d)' % args.min_size)
        for k in range(2, min(len(tips), 25) + 1):
            lab = merge_small(fcluster(Z, t=k, criterion='maxclust'),
                              D, args.min_size)
            print(f'{k:2d}  {summarize(tips, lab)}')
        print('\nPick a K where no clade holds most of the data and none is tiny,')
        print('then re-run with --n_groups K --out <file>.')
        return 0

    if not args.out:
        sys.exit('ERROR: --out is required (or use --scan)')

    labels = merge_small(fcluster(Z, t=args.n_groups, criterion='maxclust'),
                         D, args.min_size)
    print(f'\n{summarize(tips, labels)}')

    counts = Counter(labels)
    big = max(counts.values())
    if big > 0.5 * len(tips):
        print(f'  WARNING one clade holds {big}/{len(tips)} samples. That fold '
              'trains on half the data\n          and the rest train on almost '
              'all of it -- consider a larger K.')
    if len(counts) < 3:
        print(f'  WARNING only {len(counts)} folds; CV will be very coarse.')

    out = pd.DataFrame({args.strain_column: tips,
                        args.group_column: [f'clade_{l}' for l in labels]})
    assert len(out) == len(samples), 'internal: group file must cover every sample'
    out.to_csv(args.out, index=False)
    print(f'\nwrote {args.out} ({len(out)} samples, {len(counts)} groups)')
    print('  every sample is grouped -- none will be dropped from CV')
    print(f'\nNext: submit_run.py ... --group_metadata {args.out} '
          f'--group_strain_column {args.strain_column} '
          f'--group_column {args.group_column}')
    print('  (fold count becomes the number of groups; --n_folds is ignored)')
    return 0


if __name__ == '__main__':
    sys.exit(main())
