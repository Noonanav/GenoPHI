---
name: genophi-multioutput
description: Run the GenoPHI multi-output workflow end to end — predict several phenotypes per genome (receptors, host range, TnSeq/CRISPRi fitness profiles), cross-validate honestly, train deployable models, and plot the result. Use when asked to model multiple targets from genomes, cross-validate multi-target models, prepare a phenotype table against the phage genome manifest, reshape an assay matrix for modeling, build phylogenetic CV folds, or interpret multi-output CV output. Covers multilabel classification and multi-target regression.
---

# GenoPHI multi-output workflow

Walk the user through: **reshape → prepare → cross-validate → train → plot**.
Human documentation is `README.md` beside this file.

**Where this lives.** The scripts are in the same directory as this file, in a
checkout of the GenoPHI repo on branch `multioutput-support`. On this system
that worktree is:

```
/auto/sahara/namib/home/anoonan/BRaVE/machine_learning/genophi-multioutput
```

with the primary checkout (`.../genophi`, branch `nested-cv`) beside it — that
one does **not** have the multi-output code. If neither path exists, ask; do not
guess.

Scripts in `<worktree>/workflows/multioutput/`:

| Script | Step |
|---|---|
| `reshape_matrix.py` | 0 — raw assay matrix → samples-as-rows |
| `prepare_inputs.py` | 1 — validate, resolve genomes, extract FASTAs |
| `build_groups_from_tree.py` | optional — clade folds from a newick tree |
| `submit_run.py` | 2 (`--mode cv`) and 3 (`--mode final`) |
| `plot_cv_results.py` | 4 — figures + table |

## Non-negotiables

1. **Never edit anything under `genophi/`** without describing the change and
   getting explicit user approval. The package is extensively debugged. These
   wrapper scripts are yours to edit freely.
2. **Never report metrics from a `--mode final` run**, or from anything under
   `fold_*/modeling/`. Both are in-sample and will look excellent regardless of
   whether the model generalises. Only `cv_performance/` counts. See
   *Two kinds of numbers* below.
3. **Never run step 2 or 3 if step 1 did not report `READY`.** Do not reach for
   `--skip_prepare_check`.
4. **Always `--dry_run`** a cluster submission and show the user the generated
   script first. For a local run, state the fold/fit count instead.
5. **Never invent a SLURM `--account` or `--environment`.** Both are required
   and both have failure modes that look like something else.
6. **Output to cluster scratch, never `$HOME`.**

## Before you start — verify the environment

```bash
python -c "import genophi; print(genophi.__file__)"
genophi --help | grep multioutput-cv
```

The path must be inside a checkout on branch `multioutput-support`. If it is
not, stop — the multi-output modules are **entirely absent** from `main` and
`nested-cv`, so every job will die at import with
`ModuleNotFoundError: No module named 'genophi'`, which reads like a broken
install rather than a wrong branch.

**`PYTHONPATH` does not fix this** — editable installs register an import finder
that outranks it. Never suggest it. The fix is activating the right environment.

## Step 0 — reshape, if needed

GenoPHI needs **one row per genome, one column per target**. RB-TnSeq and CRISPRi
exports are usually the transpose, with media-control columns like `LB`.

```bash
python reshape_matrix.py --input <raw.csv> --samples_in {rows|columns} \
    --drop_samples <controls> --output <clean.csv>
```

`--samples_in` has no default and cannot be inferred safely. **Read the file and
decide**, then say which you concluded and why. Getting it wrong produces a
matrix of genomes that do not exist.

Also here: `--fillna 0` for gaps (regression needs a dense matrix; 0 means "no
confident effect"), `--top_n_targets N --top_by max` to reduce target count (use
`max`, not `absmax` — absmax surfaces extreme negatives), and target-name
sanitisation, on by default because independent modeling turns each target name
into a directory name.

## Step 1 — prepare inputs

```bash
python prepare_inputs.py --phenotype_table <table.csv> --sample_column <id col> \
    --host_pattern <short host substring> --output_dir <prepared dir> \
    [--task_type regression] [--faa_source_dir <dir>] [--allow_missing_genomes]
```

Then **read `prepare_report.json`** and report, in this order:

1. `status` — anything but `"ready"` blocks the next step.
2. `dropped_no_genome` — **name every dropped sample.** Silent drops are the
   most common way a run quietly becomes wrong.
3. `nested_targets` — if non-empty, say which targets overlap and that per-target
   metrics are not independent evidence.
4. Per-target counts — flag any target with under 5 in either class.

Flag guidance:

- `--host_pattern` is a case-insensitive **substring** of the manifest `Host`
  column. Host strings are inconsistent (`Mycobacterium`,
  `Mycolicibacterium smegmatis mc2155`, …), so use a short stem (`yco`, `oli`,
  `seudomon`), never a full host name. Sanity-check the reported row count.
- **Before accepting a dropped sample, check for a local genome.** Projects keep
  genomes the manifest does not have. `--faa_source_dir <dir>` matches
  `<sample>.{faa,fasta,fa,gbk}` for anything the manifest misses — this rescued
  a phage that manifest-only resolution had silently dropped.
- Never pre-filter the manifest on `Latest == 'latest'`; it is blank for many
  valid single-row entries. `prepare_inputs.py` handles this.
- Use the live `manifest.tsv`; the timestamped siblings are older backups.
- Regression targets must be dense — missing values are an error.

## Step 2 — cross-validation (the numbers you report)

### Choose an executor

**Ask which the user wants; do not assume cluster access.**

```bash
# local: no allocation, serial, safe to interrupt and resume
python submit_run.py --prepared_dir <dir> --mode cv --strategy independent \
    --executor local --output_dir <dir>_cv

# cluster
python submit_run.py --prepared_dir <dir> --mode cv --strategy independent \
    --output_dir <scratch>/<name>_cv \
    --account <allocation> --environment <env> --dry_run
```

CV is `n_folds × n_targets` model fits for independent, `n_folds` for joint.
State the number before submitting. Under ~50 samples and ~3 targets local is
fine; above that recommend a cluster.

**`--account`**: per-project, no default. Ask the user; never copy one from an
example. `sacctmgr show associations user=$USER format=Account,Partition,QOS`.

**`--environment`**: no default, and **use the full path** unless you have
confirmed the environment is named. Environments built outside a default envs
directory — e.g. cloned onto scratch to dodge a home quota — show a blank name
column in `conda env list` and **cannot be activated by name**. Getting this
wrong kills every job in ~2 seconds.

If the run is on a cluster, transfer the prepared directory there first and
point `--prepared_dir` at the remote copy — the path is baked into the SLURM
scripts. The prepared directory is self-contained, so one `rsync` does it.

### Choose a strategy

`independent` (one model per target) is the default for classification. **Use
`joint` for regression** — fitness targets are many and correlated, joint shares
strength, and it is `n_folds` jobs instead of `n_folds × n_targets`. With 73
targets that is 10 jobs versus 730. `--target_mode` becomes `multitarget`
automatically under `--task_type regression`.

Aggregate metrics are **not comparable across strategies** (`n_complete_samples`
differs). Compare per-target on equal coverage, or use `genophi benchmark`.

### Choose a fold scheme — offer both

Random k-fold is the optimistic number: a model can score well by recognising a
held-out sample's **lineage** rather than its mechanism, because close relatives
sit in training. Leave-one-clade-out removes that shortcut. Run both where
possible and report them as an optimistic/honest pair; the gap is the part of
the random score that was lineage recognition.

```bash
python build_groups_from_tree.py --tree <tree.newick> --samples <prepared> --scan
python build_groups_from_tree.py --tree <tree.newick> --samples <prepared> \
    --n_groups <K> --out <groups.csv>
```

Show the user the scan and justify your K: no clade holding most of the data,
none tiny. Then add `--group_metadata <groups.csv>`; `--n_folds` is ignored and
the fold count becomes the number of groups.

**Samples missing from a groups file are dropped from CV entirely** — neither
held out nor modeled. `build_groups_from_tree.py` refuses to write an incomplete
file; check a hand-built one against `phenotype.csv`.

At small n, prefer more folds: leave-one-out (`--n_folds <n>`) trains on n−1 per
fold and holds out exactly one, which is worth more than fold-level variance
when n is under ~40.

### While it runs

Stage dependencies are **all-or-nothing twice over**: SLURM `afterok` on the
array needs *every* task to exit 0, and the aggregation code separately requires
every fold's `fold_predictions.csv`. One crashed task means no metrics at all.

Distinguish two failures:

| | Exit | Effect |
|---|---|---|
| A target yields 0 stable features in a fold | 0 | dropped from that fold; `n_samples_<target>` shrinks. Expected. |
| OOM / walltime / crash | non-zero | `afterok` broken, aggregate cancelled |

Recovery is always: resubmit the same command into the **same** `--output_dir`.
Completed cells skip. Never start a fresh directory.

## Step 3 — final model training (what you deploy)

**Only after CV shows real signal.** If CV was at chance, say so and recommend
against deploying; proceed only if the user still wants the model.

```bash
python submit_run.py --prepared_dir <prepared dir> --mode final \
    --strategy independent --output_dir <scratch>/<name>_final \
    --account <allocation> --environment <env>

# or locally -- one fit per target, far cheaper than CV, often practical
# even when CV was not
python submit_run.py --prepared_dir <prepared dir> --mode final \
    --strategy independent --executor local --output_dir <dir>_final
```

Trains on **all** samples; models land in
`<output_dir>/<target>/modeling_results/cutoff_<n>/run_*/` with
`independent_summary.csv`.

**Its metrics are in-sample — never report them.** They will look excellent even
when CV showed chance.

**Clustering must match between step 2 and step 3**, or the deployed model is not
the one you measured. `submit_run.py` passes `--no-clustering` in both modes;
`genophi kmer-workflow` called by hand defaults it ON. If the user enables
`--use_clustering`, enable it in both.

## Two kinds of numbers

A CV run writes seductive in-sample metrics inside every fold:

```
fold_3/modeling/<target>/modeling_results/model_performance/roc_curve.png   ← NOT a result
cv_performance/model_performance_metrics.csv                               ← the result
```

The per-fold files come from bootstrap splits **within** the fold's training set,
whose samples were all present during feature selection. They appear in the log
while the run is in progress, so they are easy to mistake for output. Only
`cv_predictions.csv` and `cv_performance/` describe held-out performance.

## Step 4 — interpret and plot

```bash
python plot_cv_results.py --run <label>=<run dir> [--run ...] --out <figdir>
```

### Classification

- Read `n_samples_<target>` **first**. Below the sample count means folds dropped
  that target; say so.
- Judge by **MCC and AUPR**, never accuracy — an all-negative prediction on a
  10%-positive target scores 90% accuracy. Compare AUPR to that target's base
  rate, and accuracy to the majority-class rate; a model can be *worse* than
  predicting the majority.
- AUC ≈ 0.5 with MCC ≤ 0 is chance. Say so plainly.
- **Confidences are poorly calibrated across folds.** Pooled predictions come
  from a different model per fold, each with its own scale, so an absolute
  threshold mixes scales while the ranking still holds. For shortlists,
  **choose by count (top-K), not by threshold** — on one real run precision was
  flat at 0.62–0.69 across every threshold but 0.90 at top-10.

### Regression

- **Do not headline R² or Spearman.** Zero-inflated heavy-tailed targets break
  both: Pearson rides the extremes, and the unrankable near-zero bulk drags
  Spearman below it. Report rank-AUROC, AUPR and precision@K.
- Never propose a signed-log or similar transform; it destroys the outliers that
  carry the signal.
- **Ask the user for their hit cutoff and pass it as `--hit_threshold`.** The
  built-in `detect_*` metrics define "strong" *relatively* — the top
  `strong_top_frac` (default 0.2) by true value, the **same count for every
  target** regardless of how many hits it has. Against a real cutoff this is
  wrong in both directions and materially understates the model: on two real
  datasets the mean AUROC rose from 0.799 → 0.866 and 0.841 → 0.914 once
  recomputed on the lab's actual cutoff. `plot_cv_results.py --hit_threshold 4`
  recomputes from `cv_predictions.csv` — no re-run, no package change — and
  prints both numbers.
- Targets with 0–1 genuine hits are **unmeasurable, not failures**, and they
  drag any mean that includes them. `--min_responders` excludes them; report the
  scorable mean and how many targets it covers.
- **Show `<label>_heatmap.png`** — measured vs predicted matrices, clustered on
  the measured one and that order applied to both. This is how TnSeq data is
  normally read and it exposes systematic error the per-target metrics cannot:
  e.g. samples with a flat measured profile being predicted as a faint version of
  the commonest pattern (regression toward the training mean). Never cluster the
  two panels independently — that flatters the model.
- **Read `<label>_hit_pr.png` before quoting precision or recall**, and pick the
  operating point from `<label>_operating_points.csv`. Ensemble averaging shrinks
  predictions toward zero, so the predicted threshold that recovers hits is NOT
  the biological cutoff that defined them — on one dataset real hits at true ~7.8
  were predicted ~4.8, so calling `predicted > 4` discarded them by construction
  and recall only reached 0.59; at `> 2.5` it was 0.75. Always report recall with
  its precision and threshold.
- **Look at `<label>_pooled.png`** (all predictions in one panel) for failure
  *shape* before quoting anything. Its r mixes between- and within-target
  variation, so it reads lower than the per-profile numbers and is not the
  headline — but a horizontal band of hits predicted near zero is a systematic
  miss that no summary metric names.
- **Also report the per-sample profile view.** Every other metric is per-target
  across samples; the profile correlation is per-sample across targets, and that
  is the question being asked when the goal is predicting profiles for new
  genomes. Split it by whether a sample has any hits — a sample with a flat true
  profile has nothing to correlate against, and its low value is not a failure.
  Look at `<label>_profile_examples.png` for individual failures: a sample with
  real hits and a poor correlation is a genuine miss worth naming.
- Check how many *independent* phenotypes the targets represent (a quick PCA).
  If two PCs explain >90% of variance, per-target metrics are not independent
  results and you must say so — "32 targets above 0.95" may be one phenotype
  measured 32 times. Check whether top targets share an operon.

## Failure signatures

| Signature | Meaning | Action |
|---|---|---|
| `invalid choice: 'multioutput-cv'` | wrong branch or env | re-check the environment |
| `EnvironmentNameNotFound` then `No module named 'genophi'` | env not activatable by name | use the full path |
| `Invalid account` / `Invalid qos` | wrong allocation | ask the user; never guess |
| `No feature tables to model` | `min_features` too high | `--min_features 3` |
| `All train targets are equal` | target single-class in a fold | expected; drops from that fold |
| `FileNotFoundError: filtered_feature_tables` | 0 features for a (fold, target) | expected on small n; cell skipped |
| `Missing required features` at predict | model predates the sibling-strip fix | retrain |
| Aggregate stuck in `DependencyNeverSatisfied` | a fold task failed | `sacct`, then resubmit to the same `--output_dir` |
| Metrics look perfect | reading in-fold or final-training output | use `cv_performance/` |

## Prediction on new genomes — not wrapped

`submit_run.py` has no `predict` mode. `genophi kmer-assign-predict` additionally
needs `--mmseqs_db`, `--clusters_tsv`, `--feature_map`, `--filtered_kmers` and
`--aa_sequence_file` from the training run: new genomes must be mapped into the
**same** feature space, so a freshly built feature table will not line up. The
reference implementation is `_predict_heldout_independent` in
`genophi/workflows/multioutput_cv_parallel.py`. If asked, say the artifact paths
need resolving rather than guessing a command.

## Reporting

Include: strategy, fold scheme and count, per-target metrics **with
`n_samples`**, every target dropped from any fold, every sample dropped at
step 1, and `n_complete_samples` on any aggregate. For regression, state the hit
definition used. If a result is chance, say it is chance — at small n that is a
finding about sample size, not something to tune away.
