# fMRI Motion Survey

## Environment

[pixi](https://pixi.sh) installs what the pipeline and the manuscript need: R and its packages, Quarto, and the Python that R calls through reticulate. There is no renv. Install the default environment, then run R through it:

```bash
pixi install
pixi run Rscript -e 'targets::tar_make()'
```

- The environment has R 4.5 because conda-forge doesn't build all of the packages for R 4.6 yet.
- `pixi install` builds four R packages that conda-forge lacks (agree, fpeek, gslnls, rprime) from the recipes in `recipes/`. On macOS it also builds base64url, because conda-forge's osx-arm64 build is broken.
- `pixi run` and `pixi shell` set `RETICULATE_PYTHON` to the environment's Python and `RETICULATE_CONDA` to its micromamba, which reticulate needs to start a Python from a pixi environment. They also set `LC_ALL=en_US.UTF-8`: without `LANG`, conda-forge's R falls back to the C locale, which changes how `sort()` and `factor()` order strings, mangles non-ASCII text, and makes targets that use such text look outdated. An R session started another way, such as an editor running `.pixi/envs/default/bin/R`, doesn't get these settings, and reticulate may then use a different Python.
- TeX is not included. The figures (tikzDevice) and the PDF need a TeX installation, such as TinyTeX, on the `PATH`.

## Reproducing Results

### Gather Motion and Events
The motion, spectra and events of HCPA, HCPD, HCPYA, SpaceTop and ABCC, and those datasets' tables of participant information (demographics, ABCC's phenotypes and quality control, the order of the HCP Lifespan runs), come from a second targets project, run on JHPCE, which writes `data/derived/` (see jhpce/README.md). That project also downloads SpaceTop's participants table from OpenNeuro (ds005256, version 1.1.0). It replaced the scripts that made the earlier files for those datasets, which were removed once its outputs matched them. UKB's motion and spectra remain the files in `data/motion/derivatives`, made by the scripts in data/motion (see data/motion/README.md).

### Model performance (HCPYA)

`fig-performance` and the phenotype-spread analysis use prediction models fit on the cluster with `tools/lrr.py`: fractional ridge regression from resting-state connectivity, following Ooi et al. (2025). The script's docstring lists the procedure and where it departs from theirs. Connectivity comes from `tools/make_hcp_fc.py`, which follows Ooi et al.'s computation without censoring. Its docstring also lists the errors in the earlier version that made `data/corr`, so don't reuse those files.

1. Locally, export the participants and motion groups:

   ```r
   targets::tar_make(model_pool_parquet)
   ```

   This writes `data/model_pool.parquet`: the 859 participants with all four resting-state runs and complete phenotypes, with age, sex, family, mean framewise displacement, and the 18 phenotypes. `in_low` and `in_high` flag the 700 participants with the lowest and highest motion. The file holds restricted HCP data, so keep it out of version control. Copy it to `data/` in the cluster checkout of this repository.

2. On a cluster login node, install the environment and check the implementation against `fracridge`:

   ```bash
   pixi install -e models
   pixi run -e models python tools/lrr.py --check
   ```

   Jobs call the environment's Python (`.pixi/envs/models/bin/python`) directly. `pixi run` in each array task would check, and could reinstall, the shared environment while other tasks are importing from it. For the same reason, don't change the environment while jobs are running. If jobs fail with errors like `module 'nibabel' has no attribute 'cifti2'`, a package was left half-installed: delete `.pixi/envs/models` and run `pixi install -e models --frozen` again.

3. Compute connectivity, one array task per participant folder. Participants without all four resting-state runs are skipped. First copy `Schaefer2018_400Parcels_7Networks_order.dlabel.nii` from the CBIG repository (`stable_projects/brain_parcellation/Schaefer2018_LocalGlobal/Parcellations/HCP/fslr32k/cifti`) to `data/`. Each task reads four runs (1.75 GB) and peaks at about 1 GB of memory. Output goes to `data/fc`. If you pass `--out` to put it elsewhere, pass the same path to `tools/lrr.py --fc`. `--constraint=intel` is for JHPCE, where jobs on the other nodes fail with `Illegal instruction`.

   ```bash
   mkdir -p data/logs
   HCP=/dcs07/smart/data/human-connectome-project-openaccess/HCP1200
   N=$(find "$HCP" -mindepth 1 -maxdepth 1 -type d -name '[0-9]*' | wc -l)
   sbatch --array=0-$((N - 1)) --constraint=intel --mem=4G --time=00:30:00 --output=data/logs/fc_%A_%a.log \
     --wrap '.pixi/envs/models/bin/python tools/make_hcp_fc.py $SLURM_ARRAY_TASK_ID'
   ```

   Each file should have 87,571 edges (419 regions):

   ```bash
   .pixi/envs/models/bin/python -c "import polars as pl; print(pl.read_parquet('data/fc/sub=100206/length=3480/data.parquet').height)"
   ```

4. Pilot one scan length (58 min) with two splits, then read the log in `data/logs`. Training-set sizes should equal N. Few phenotypes should have their fraction at the edge of the grid (0.001 or 1). Accuracy should be near Ooi et al.'s for HCP. The script refuses to add to results written with other settings, including those from before the inner loop re-estimated the adjustments for age, sex, and motion (files without an `adjust_within` column). Move any such `data/performance` and `data/predictions` aside first.

   ```bash
   sbatch --array=28 tools/run_lrr.sbatch --iters 0 1
   ```

5. Run all 29 scan lengths. Finished splits, including the pilot's, are skipped.

   ```bash
   sbatch tools/run_lrr.sbatch
   ```

6. Locally, move the previous results aside. For results from before the inner loop re-estimated the adjustments, use `mkdir -p data/archive/outer-adjust && mv data/performance data/predictions data/archive/outer-adjust/`. Copy back `data/performance` and `data/predictions/*/length=3480`, then run `targets::tar_make()`.

### Permutation test (HCPYA)

The motion groups' accuracies are compared with a permutation test that refits the models: `tools/permute_lrr.py`, run on the cluster. Its docstring describes the test and explains why a binomial test or t-test across phenotypes does not control false positives here. Each permutation shuffles mean framewise displacement, keeping families together and twins with twins. It then re-forms the two groups and refits both groups' models (N = 600, 58 min, 10 splits). Permutation 0 is the observed grouping. Each permutation took about 1 min on one laptop core, so 2,000 permutations take about 30 core-hours, and more on slower cluster nodes.

1. Locally, re-export `data/model_pool.parquet` if it predates the `sibtype` column. That column marks each participant MZ, DZ (a twin whose co-twin is in the pool), or S (anyone else), and it sets how motion is shuffled. Copy the file to the cluster.

   ```r
   targets::tar_make(model_pool_parquet)
   ```

2. Pilot the observed grouping and one permutation, one per task, then read the logs in `data/logs`. Permutation 0's mean z difference should equal that of the first 10 splits of the main analysis (high minus low motion, Fisher z averaged over folds and splits, then over phenotypes). The tasks also save the Gram matrix of the connectivity to `data/permutations/gram_length=3480.npz`, which later tasks read instead of `data/fc`. Permutations from before the inner loop re-estimated the adjustments cannot be mixed with new ones: move `data/permutations/scheme=twin` aside first (for example, to `data/archive/outer-adjust/permutations`), but keep the Gram matrix.

   ```bash
   sbatch --array=0-1 tools/run_permutations.sbatch --n-perm 1
   ```

3. Run 2,000 permutations. Finished ones, including the pilot's, are skipped. Afterward, `--status` counts the finished permutations and lists the array tasks to resubmit (`sbatch --array=<tasks> tools/run_permutations.sbatch`).

   ```bash
   sbatch tools/run_permutations.sbatch
   .pixi/envs/models/bin/python tools/permute_lrr.py --status
   ```

   For a sensitivity analysis, pass `--scheme family` (families of the same size swap values) or `--scheme free` to both commands. Each scheme writes to its own folder.

4. Locally, copy back `data/permutations/scheme=twin`, then run `targets::tar_make()`. The `permutation_tests` target summarises the permutations, and `motion_comparison` takes its p-values and intervals from them.


### Motion-adjusted models (HCPYA)

Section A.9 refits both groups' models (N = 600, 58 min) with mean framewise displacement adjusted in one of two ways, each estimated within every training set and applied to its test set. `--covariates age sex fd` regresses it from the phenotypes along with age and sex. `--feature-covariates fd` removes its slope from each connectivity feature and keeps each feature's mean, because the models have no intercept and their features are not centered. Both scripts write these settings as columns. They refuse to write adjusted results into the main analysis's folders, and they refuse to add results with other settings to a folder. These runs are small enough to do locally; they read `data/fc` and the Gram matrix that the permutation pilot saved.

1. Fit the 50 splits for each adjustment (a few minutes), then read the logs. In the `fdconn` logs, `max_dropped` should be 1: removing the slope leaves the Gram matrix one direction short of full rank, and the fit drops that direction. Results from before the inner loop re-estimated the adjustments are in `data/archive/outer-adjust`; the scripts refuse to add new results to folders that hold them.

   ```bash
   PY=.pixi/envs/models/bin/python
   export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 POLARS_MAX_THREADS=4
   for g in low high; do
     $PY tools/lrr.py 0 --lengths 3480 --nsubs 600 --groups $g --covariates age sex fd \
       --dst data/performance-fd --predictions data/predictions-fd > data/logs/lrr-fd-$g.log 2>&1 &
     $PY tools/lrr.py 0 --lengths 3480 --nsubs 600 --groups $g --feature-covariates fd \
       --dst data/performance-fdconn --predictions data/predictions-fdconn > data/logs/lrr-fdconn-$g.log 2>&1 &
   done
   wait
   ```

2. Copy the Gram matrix into each adjustment's permutation folder, then pilot permutation 0. It should report a mean z difference of 0.0143 with the phenotypes adjusted and 0.0172 with the connectivity adjusted (the same as the first 10 splits of step 1), with 15 of 18 phenotypes favoring high motion in both.

   ```bash
   export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 POLARS_MAX_THREADS=1
   for v in fd fdconn; do
     mkdir -p data/permutations-$v && cp data/permutations/gram_length=3480.npz data/permutations-$v/
   done
   $PY tools/permute_lrr.py 0 --n-tasks 2001 --dst data/permutations-fd --covariates age sex fd
   $PY tools/permute_lrr.py 0 --n-tasks 2001 --dst data/permutations-fdconn --feature-covariates fd
   ```

3. Run 2,000 permutations of each adjustment, 16 at a time. Each permutation takes about 100 s when 16 share the machine, so each adjustment takes about 3.5 h. Keep the Mac plugged in: `caffeinate -i` prevents idle sleep, not sleep when the battery runs low. Finished permutations are skipped. Afterward, `--status` should count 2,001 of 2,001 for each.

   ```bash
   { for t in $(seq 0 199); do echo "$t --n-tasks 200 --dst data/permutations-fd --covariates age sex fd"; done
     for t in $(seq 0 199); do echo "$t --n-tasks 200 --dst data/permutations-fdconn --feature-covariates fd"; done; } |
     caffeinate -i xargs -P 16 -L 1 $PY tools/permute_lrr.py 2>> data/logs/perm-variants.log
   for v in fd fdconn; do $PY tools/permute_lrr.py --status --n-tasks 200 --dst data/permutations-$v; done
   ```

   Or run them on the cluster, like the main permutations. Copy the Gram matrix into each folder as in step 2, submit the jobs below, then copy each `scheme=twin` folder back. Permutation p draws from a generator seeded with (`--seed`, p), so permutations from the two machines can be combined, for example to finish an interrupted local run.

   ```bash
   sbatch tools/run_permutations.sbatch --dst data/permutations-fd --covariates age sex fd
   sbatch tools/run_permutations.sbatch --dst data/permutations-fdconn --feature-covariates fd
   ```

4. Run `targets::tar_make()`. The `_fd` and `_fdconn` copies of the targets from `performance` to `random_exclusion` are defined by a `tar_map()` in `_targets.R`, and `motion_adjustment` gathers them for Figure A21.
