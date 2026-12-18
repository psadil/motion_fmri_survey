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
- conda-forge has no TinyTeX, so the environment has no TeX for the PDF. `pixi run install-tinytex` installs TinyTeX into your home folder (`~/.TinyTeX` on Linux, `~/Library/TinyTeX` on macOS), where Quarto finds it. During a render, Quarto installs the LaTeX packages the PDF needs, which requires internet access.

## Reproducing Results

### Gather Motion and Events
The motion, spectra and events of HCPA, HCPD, HCPYA, SpaceTop and ABCC, and those datasets' tables of participant information (demographics, ABCC's phenotypes and quality control, the order of the HCP Lifespan runs), come from a second targets project, run on JHPCE, which writes `data/derived/` (see jhpce/README.md). That project also downloads SpaceTop's participants table from OpenNeuro (ds005256, version 1.1.0). It replaced the scripts that made the earlier files for those datasets, which were removed once its outputs matched them. UKB's motion and spectra remain the files in `data/motion/derivatives`, made by the scripts in data/motion (see data/motion/README.md).

### Running on JHPCE

The whole project, prediction models and manuscript included, runs on JHPCE. One SLURM job (`run.sbatch`) runs targets' main process, which builds most targets itself. crew.cluster submits workers as further SLURM jobs (`R/cluster.R`) for three kinds of targets: the MAC chain (`mac_prep`, `mac0`); the prediction models (`fc`, `gram`, `lrr`, `permutation_runs` and their motion-adjusted copies); and two targets too large or too slow for the main process (`abcd_spectrum`, which takes about 50 GB, with the four figures made from it, and `icc`).

1. Use the checkout of the JHPCE ingest project (jhpce/README.md), on project storage. That project writes `data/derived/`. This one adds about 20 GB of connectivity in `data/fc` and a targets store of about 50 GB. On a login node, update the checkout, then install the environment exactly as locked (with pixi 0.87.0, as in jhpce/README.md) and TinyTeX:

   ```bash
   git pull
   pixi install --frozen
   pixi run install-tinytex
   ```

2. From the Mac's checkout, copy the inputs that exist only on the Mac: UKB's files, the MAC timeseries, MRIQC, the HCP Lifespan radiology reads, and the Schaefer parcellation (about 10 GB). `-L` copies the file behind the `data/dvars/ukb.parquet` link. Replace `<jhpce>:<checkout>` with the JHPCE host and the checkout's folder.

   ```bash
   rsync -avRL data/ukb677207_bulk.parquet data/25748_2_0.txt \
     data/Schaefer2018_400Parcels_7Networks_order.dlabel.nii data/motion/derivatives \
     data/timeseries data/bold data/exclusion data/dvars <jhpce>:<checkout>/
   ```

3. Pilot the data targets, the connectivity of the 858 participants and the Gram matrices. The MAC chain, the fits and the manuscript wait for the full run.

   ```bash
   mkdir -p logs
   SURVEY_TARGETS=models_check,gram_main,ukb_events sbatch run.sbatch
   ```

   `ukb_events` downloads UKB's task design from git.fmrib.ox.ac.uk, so it fails early if the main job's node has no internet access. The render needs internet access too, to install LaTeX packages. When the pilot ends, compare the memory that each job requested with what it used:

   ```bash
   sacct -u $USER -S <day the pilot started> --format=JobID,JobName%40,ReqMem,MaxRSS,Elapsed,State
   ```

   Worker jobs are named `crew-worker-mac-…`, `crew-worker-models-…` and `crew-worker-large-…`; the pilot runs only model workers. A job whose MaxRSS is far below its request asks for too much: lower the workers' requests with `SURVEY_MAC_MEMORY`, `SURVEY_MODELS_MEMORY` and `SURVEY_LARGE_MEMORY` (below). Jobs named `…_backup-…` reran a task whose worker was stopped, for instance for exceeding its memory. If there are many of them, raise the request instead.

   The pilot also builds `datasets`, where the main job's memory peaks, so set `#SBATCH --mem` in `run.sbatch` to about 1.3 times the main job's MaxRSS (`survey-manuscript`). Its 128G comes from the Mac, where macOS's memory compression leaves the need on Linux uncertain: building `datasets` peaked at a memory footprint of 80 to 101 GB, with 40 to 48 GB resident.

4. Run everything:

   ```bash
   sbatch run.sbatch
   ```

   Follow the run with `squeue -u $USER`, with the logs in `logs/` (`main-<job>` for the main job, `mac-…`, `models-…` and `large-…` for the workers), or with

   ```bash
   pixi run Rscript -e 'targets::tar_progress_summary()'
   ```

   If the job ends before the pipeline does, submit it again: finished targets are skipped. The MAC chain took about 57 worker-hours on the Mac. The permutations take about 120 worker-hours: three sets of 2,001 at about 70 s each on one laptop core. With 25 MAC workers and 50 model workers, expect several hours, depending on the queue.

5. Copy `_manuscript/` back to the Mac for the rendered manuscript. To work with the results on the Mac, move its store aside and copy JHPCE's:

   ```bash
   mv _targets _targets.mac
   rsync -av <jhpce>:<checkout>/_targets/ _targets/
   ```

   `targets::tar_outdated()` should then list nothing, or only `report` if it did not render on JHPCE. The store holds the Gram matrices, the fits, the permutations, and the connectivity files' checksums rather than the files themselves, so the Mac needs neither `data/fc` nor HCP1200.

Settings are environment variables, read when the pipeline starts (`R/cluster.R`, `R/models.R`):

| Variable | Default | |
|---|---|---|
| `SURVEY_TARGETS` | | `run.sbatch`: comma-separated targets to run, with what they need |
| `SURVEY_CONTROLLER` | `slurm` where `sbatch` exists, `local` elsewhere | `local` runs the workers on the current machine |
| `SURVEY_MAC_WORKERS`, `SURVEY_MAC_MEMORY` | 25, 0.8 | MAC workers, and the memory each requests (GB) |
| `SURVEY_MODELS_WORKERS`, `SURVEY_MODELS_MEMORY` | 50, 1.6 | model workers, and the memory each requests (GB) |
| `SURVEY_LARGE_WORKERS`, `SURVEY_LARGE_MEMORY` | 1, 64 | the worker for ABCD's spectra and `icc`, and its memory (GB) |
| `SURVEY_WORKER_MINUTES`, `SURVEY_WORKER_WALL_MINUTES` | 240, 180 | SLURM's time limit for a worker, and the time after which it takes no new task |
| `SURVEY_PARTITION`, `SURVEY_SLURM_CONSTRAINT` | `shared`, `intel` | SLURM partition, and the node feature workers need (`none` for any node) |
| `SURVEY_LOGS` | `logs` | the workers' logs |
| `SURVEY_LOCAL_WORKERS` | 4 | local MAC and model workers (one large worker) |
| `SURVEY_ROOT_HCPYA` | `/dcs07/smart/data/human-connectome-project-openaccess` | the folder with HCPYA's `HCP1200`, as in the ingest project |

The memory defaults are about 1.3 times the largest peak measured on the Mac for a task of each kind: 0.59 GB for `mac0`, 1.22 GB for a Gram matrix, and 49 GB for `abcd_spectrum` (`icc`, on the same worker, needs about 3 GB but takes 15 min or more). A task whose worker stops before it finishes reruns once on a backup worker with twice the memory, so a few tasks over the request do not stop the run. The main job's request is explained in `run.sbatch`.

### Model performance (HCPYA)

`fig-performance` and the phenotype-spread analysis use prediction models fit with `tools/lrr.py`: fractional ridge regression from resting-state connectivity, following Ooi et al. (2025). The script's docstring lists the procedure and where it departs from theirs. Connectivity comes from `tools/make_hcp_fc.py`, which follows Ooi et al.'s computation without censoring. Its docstring also lists the errors in the earlier version that made `data/corr`, so don't reuse those files. The pipeline calls both through reticulate (`R/models.R`), on JHPCE (above):

- `model_pool_table`: the 858 participants with all four resting-state runs and complete phenotypes, with age, sex, family, mean framewise displacement, and the 18 phenotypes. `in_low` and `in_high` flag the 700 participants with the lowest and highest motion. It holds restricted HCP data; the Python code reads it from a temporary file.
- `fc`: each participant's connectivity at 2 to 58 min of data, from HCPYA's `HCP1200` folder, written to `data/fc`. It needs `Schaefer2018_400Parcels_7Networks_order.dlabel.nii` from the CBIG repository (`stable_projects/brain_parcellation/Schaefer2018_LocalGlobal/Parcellations/HCP/fslr32k/cifti`) in `data/`. Each task reads four runs (1.75 GB).
- `gram`: the Gram matrix of the connectivity at each scan length, which is all the fits need. It checks the files against the checksums that `fc` recorded. If `data/fc` has changed outside the pipeline, rerun `fc` with `targets::tar_invalidate(fc)`.
- `models_check`: compares `tools/lrr.py`'s predictions with `fracridge`'s on simulated data. The fits wait for it.
- `lrr`: both groups' fits at every scan length and training-set size, 50 splits in chunks of 10. `lrr_scores` holds their scores, and `lrr_predictions` the test-set predictions at 58 min.

Each split's summary is in the `models-…` worker logs. Training-set sizes should equal N, and few phenotypes should have their fraction at the edge of the grid (0.001 or 1). Accuracy should be near Ooi et al.'s for HCP.

### Permutation test (HCPYA)

The motion groups' accuracies are compared with a permutation test that refits the models: `tools/permute_lrr.py`. Its docstring describes the test and explains why a binomial test or t-test across phenotypes does not control false positives here. Each permutation shuffles mean framewise displacement, keeping families together and twins with twins. The pool's `sibtype` column marks each participant MZ, DZ (a twin whose co-twin is in the pool), or S (anyone else). The test then re-forms the two groups and refits both groups' models (N = 600, 58 min, 10 splits). Permutation 0 is the observed grouping.

`permutation_runs` runs permutation 0 and 2,000 permutations in 200 tasks. Permutation p draws from a generator seeded with (2026, p), so its result does not depend on the task that runs it. `permutations` checks that all share their settings, `permutation_tests` summarises them, and `motion_comparison` takes its p-values and intervals from them. In the logs, permutation 0's mean z difference should equal that of the first 10 splits of the main analysis (high minus low motion, Fisher z averaged over folds and splits, then over phenotypes). For a sensitivity analysis, set `scheme` in `PERMUTATIONS` (`R/models.R`) to `family` (families of the same size swap values) or `free`.

### Motion-adjusted models (HCPYA)

Section A.9 refits both groups' models (N = 600, 58 min) with mean framewise displacement adjusted in one of two ways, each estimated within every training set and applied to its test set. `fd` regresses it from the phenotypes along with age and sex. `fdconn` removes its slope from each connectivity feature and keeps each feature's mean, because the models have no intercept and their features are not centered. The outputs record these settings as columns.

A `tar_map()` in `_targets.R` defines `_fd` and `_fdconn` copies of the targets from `lrr` to `random_exclusion`, with 50 splits and 2,000 permutations each, and `motion_adjustment` gathers them for Figure A21. In the `fdconn` logs, `max_dropped` should be 1: removing the slope leaves the Gram matrix one direction short of full rank, and the fit drops that direction.
