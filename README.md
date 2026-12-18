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

### The ingest

The first targets in `_targets.R`, the ingest, read the motion and event files of HCPA, HCPD, HCPYA, SpaceTop and ABCC where they are stored on JHPCE, along with the tables of participant information that the pipeline reads. They replaced the hand-run scripts in `data/motion` and `data/events`. The numerical steps run in Python (`python/survey_ingest`), through reticulate: reading the motion files, the respiratory peak and notch filter (pymrimisc), framewise displacement and the multitaper spectra (nitime). Reading event files and tables, file lists and batching are in R (`R/ingest_*.R`). UKB's motion and spectra remain the files in `data/motion/derivatives`, made by the scripts in data/motion (see data/motion/README.md).

Each dataset's runs are read in batches, one worker task per batch. The batches' outputs and the tables made from them are files kept in the targets store, like any other target's value (`stored_file`, `R/ingest_config.R`). The targets that read them get their paths in `_targets/objects/`, so they read only the columns and rows they need:

| Target | Contents |
|---|---|
| `motion_<ds>` (hcpa, hcpd, hcpya, spacetop) | motion parameters, rmsd, notch-filtered parameters, framewise displacement (raw and filtered), one row per frame |
| `motion_abcc` | XCP-D's motion files, which already include framewise displacement and filtered parameters |
| `notch_<ds>` | the notch filter's band for each task, as applied |
| `runs_<ds>` (and abcc) | one row per run in the file list: rows read, status `ok` or `missing` |
| `spectrum_<ds>` (and abcc) | multitaper spectrum of each motion parameter of each run |
| `events_hcpa`, `events_hcpd`, `events_hcpya` | HCP EV files, one row per line |
| `events_abcc` | ABCC task events (`rawdata/.../*_events.tsv`) |
| `hcpya_scans` | each HCPYA run's session and its order among the participant's runs of the task, from the session summary CSVs |
| `hcpa_scans`, `hcpd_scans` | each HCPA and HCPD run's order among the participant's runs of the task, from the session reports |
| `spacetop_participants` | SpaceTop's `participants.tsv`, downloaded from OpenNeuro (ds005256, version 1.1.0) |

The other tables are read where they are on JHPCE, tracked as files: `abcc_phenotype` (the 21 ABCC phenotype tables that the pipeline reads, of the many in `rawdata/phenotype/`), `hcpa_ndar_subject`, `hcpa_vitals`, `hcpd_ndar_subject` and `hcpd_vitals` (NDA's demographics and vitals tables), and `hcpya_unrestricted` and `hcpya_restricted` (HCPYA's ConnectomeDB downloads). SpaceTop's table is downloaded once, by the main job, so that job's node needs internet access. If the download fails, the rest of the pipeline carries on, and the next run tries again.

`tar_read()` of a stored file returns its path. It first asks whether to trust the store, because targets runs the format's own code to read it; `TAR_ASK=false` skips the question. The store and the logs hold restricted data and participant IDs; git ignores both.

Where none of the datasets' folders exists, as on the Mac, the ingest's targets keep their stored values instead of running again (`ingest_cue()`, `R/ingest_config.R`). With a copy of JHPCE's store, the Mac can rerun the targets that read the stored files, but not those that read the tables tracked on JHPCE.

The slow parts are listing ABCC (11,458 subject folders, in 100 parallel tasks) and reading files on DCS storage, where each file open costs about 30 ms.

The first full run's outputs (December 2026) were compared with the legacy files they replace and matched them to within 1e-12, except where HCPA and HCPD now use their acquired TR (0.8 s rather than 0.72 s), which moves their notch cutoffs and rescales their spectra. ABCC's motion, which had no legacy file, matched the XCP-D files. The legacy scripts named in the ingest's comments (data/events/, and data/motion/'s scripts for the HCP datasets and ABCC), the comparison script and the script that linked the legacy files into the ingest's outputs were then removed; see `git log -- data/events data/motion jhpce/compare_derived.py jhpce/bootstrap_legacy.R`. The ingest ran as a separate targets project in `jhpce/` until it was merged into `_targets.R`, with its outputs moved from `data/derived/` into the store (`git log -- jhpce`).

The legacy files processed HCPA and HCPD with HCPYA's TR (0.72 s), but both were acquired at 0.8 s. At 0.8 s their spectra's frequencies are 0.9 times the legacy ones, which changes their rows of the frequency table, and the 0.1-0.6 Hz band searched for each run's respiratory peak covers slightly different frequencies. `SURVEY_TR_HCP_LIFESPAN=0.72` reproduces the legacy files.

#### File lists

Listing folders on DCS storage takes minutes to hours, so the file lists come from files that ship with each dataset: NDA's `package_file_metadata.txt.gz` (HCPA, HCPD, which also lists their session reports), the session summary CSVs (HCPYA) and the datalad index (SpaceTop, rebuilt whenever its commit changes). ABCC ships none and is listed once. The lists are not checked against the disk again; a listed file that is missing is skipped and marked `missing` in the runs table. After a dataset changes, rebuild its list, for example:

```r
targets::tar_invalidate(c(abcc_subject_list, hcpya_sessions))
```

#### Testing the ingest locally

The ingest runs on any copy of the folders laid out as on JHPCE, with local workers and a store of its own:

```bash
SURVEY_CONTROLLER=local SURVEY_ROOT_HCPA=... SURVEY_ROOT_HCPD=... SURVEY_ROOT_HCPYA=... \
  SURVEY_ROOT_SPACETOP=... SURVEY_ROOT_ABCC=... \
  pixi run Rscript -e 'targets::tar_make(names = c(motion_hcpa, spectrum_hcpa), store = "/tmp/store")'
```

### Running on JHPCE

The whole pipeline, from the datasets to the manuscript, runs on JHPCE. One SLURM job (`run.sbatch`) runs targets' main process, which builds most targets itself. crew.cluster submits workers as further SLURM jobs (`R/cluster.R`) for four kinds of targets: the ingest's batches and the listing of ABCC; the MAC chain (`mac_prep`, `mac0`); the prediction models (`fc`, `gram`, `lrr`, `permutation_runs` and their motion-adjusted copies); and two targets too large or too slow for the main process (`abcd_spectrum`, which takes about 50 GB, with the four figures made from it, and `icc`).

1. Clone this repository on JHPCE, or update a clone with `git pull`, on project storage rather than in your home folder. The targets store takes about 80 GB: about 14 GB of the ingest's outputs, somewhat more of its batch files, and about 50 GB for the rest. The connectivity adds about 20 GB in `data/fc`. On a login node, from the repository root, update pixi to the version that wrote `pixi.lock` (0.87.0), then install the environment exactly as locked, and TinyTeX:

   ```bash
   pixi self-update --version 0.87.0
   pixi install --frozen
   pixi run install-tinytex
   ```

   An older pixi may not read the lock file, and without `--frozen` pixi may solve the environment again rather than install the locked versions. The first install also builds the R packages in `recipes/`, which conda-forge lacks.

2. From the Mac's checkout, copy the inputs that exist only on the Mac: UKB's files, the MAC timeseries, MRIQC, the HCP Lifespan radiology reads, and the Schaefer parcellation (about 10 GB). `-L` copies the file behind the `data/dvars/ukb.parquet` link. Replace `<jhpce>:<checkout>` with the JHPCE host and the checkout's folder.

   ```bash
   rsync -avRL data/ukb677207_bulk.parquet data/25748_2_0.txt \
     data/Schaefer2018_400Parcels_7Networks_order.dlabel.nii data/motion/derivatives \
     data/timeseries data/bold data/exclusion data/dvars <jhpce>:<checkout>/
   ```

3. Pilot the ingest, the data targets, the connectivity of the 858 participants, the Gram matrices and ABCD's spectra. The MAC chain, the fits and the manuscript wait for the full run.

   ```bash
   mkdir -p logs
   SURVEY_TARGETS=models_check,gram_main,abcd_spectrum,ukb_events sbatch run.sbatch
   ```

   `ukb_events` downloads UKB's task design from git.fmrib.ox.ac.uk, so it fails early if the main job's node has no internet access. The render needs internet access too, to install LaTeX packages. When the pilot ends, compare the memory that each job requested with what it used:

   ```bash
   sacct -u $USER -S <day the pilot started> --format=JobID,JobName%40,ReqMem,MaxRSS,TotalCPU,Elapsed,State
   ```

   Worker jobs are named `crew-worker-ingest-…`, `crew-worker-mac-…`, `crew-worker-models-…` and `crew-worker-large-…`; the pilot runs all but the MAC workers. Judge each kind by its workers with minutes of CPU time (`TotalCPU`): a worker that gets no task stops after 5 idle minutes, having used only its baseline of about 0.4 GB. A job whose MaxRSS is far below its request asks for too much: lower the workers' requests with `SURVEY_INGEST_MEMORY`, `SURVEY_MAC_MEMORY`, `SURVEY_MODELS_MEMORY` and `SURVEY_LARGE_MEMORY` (below). Jobs named `…_backup-…` reran a task whose worker was stopped, for instance for exceeding its memory. If there are many of them, raise the request instead.

   The pilot also builds `datasets`, where the main job's memory peaks. The main job asks for 166G, 1.3 times the 128G with which the first pilot (December 2026) built `datasets`: it used 127 GB of the 128G without being stopped. A MaxRSS (`survey-manuscript`) equal to the request means the job ran at its limit. If it is well below 128 GB, set `#SBATCH --mem` in `run.sbatch` to about 1.3 times it.

4. Run everything:

   ```bash
   sbatch run.sbatch
   ```

   Follow the run with `squeue -u $USER`, with the logs in `logs/` (`main-<job>` for the main job, `ingest-…`, `mac-…`, `models-…` and `large-…` for the workers), or with

   ```bash
   pixi run Rscript -e 'targets::tar_progress_summary()'
   ```

   If the job ends before the pipeline does, submit it again: finished targets are skipped. The ingest took 1 h 42 min with 50 workers on JHPCE (December 2026). The MAC chain took about 57 worker-hours on the Mac. The permutations take about 120 worker-hours: three sets of 2,001 at about 70 s each on one laptop core. With 25 MAC workers and 50 model workers, expect several hours, depending on the queue.

5. Copy `_manuscript/` back to the Mac for the rendered manuscript. To work with the results on the Mac, move its store aside and copy JHPCE's, without the ingest's batch files, which nothing on the Mac reads:

   ```bash
   mv _targets _targets.mac
   rsync -av --exclude='/objects/raw_*' --exclude='/objects/peaks_*' \
     --exclude='/objects/notched_*' --exclude='/objects/spectrum_part_*' \
     --exclude='/objects/events_part_*' <jhpce>:<checkout>/_targets/ _targets/
   ```

   `targets::tar_outdated()` should then list nothing, or only `report` if it did not render on JHPCE: on the Mac, the ingest's targets keep their stored values (The ingest). The store holds the ingest's outputs, the Gram matrices, the fits, the permutations, and the connectivity files' checksums rather than the files themselves, so the Mac needs neither `data/fc` nor HCP1200. Targets that read the tables tracked on JHPCE cannot run again on the Mac.

Settings are environment variables, read when the pipeline starts (`R/cluster.R`, `R/ingest_config.R`), except `SURVEY_ROOT_HCPYA` for `fc`, read when it runs (`R/models.R`):

| Variable | Default | |
|---|---|---|
| `SURVEY_TARGETS` | | `run.sbatch`: comma-separated targets to run, with what they need |
| `SURVEY_CONTROLLER` | `slurm` where `sbatch` exists, `local` elsewhere | `local` runs the workers on the current machine |
| `SURVEY_INGEST_WORKERS`, `SURVEY_INGEST_MEMORY` | 50, 1.1 | ingest workers, and the memory each requests (GB) |
| `SURVEY_MAC_WORKERS`, `SURVEY_MAC_MEMORY` | 25, 0.8 | MAC workers, and the memory each requests (GB) |
| `SURVEY_MODELS_WORKERS`, `SURVEY_MODELS_MEMORY` | 50, 1.6 | model workers, and the memory each requests (GB) |
| `SURVEY_LARGE_WORKERS`, `SURVEY_LARGE_MEMORY` | 1, 64 | the worker for ABCD's spectra and `icc`, and its memory (GB) |
| `SURVEY_WORKER_MINUTES`, `SURVEY_WORKER_WALL_MINUTES` | 240, 150 | SLURM's time limit for a worker, and the time after which it takes no new task |
| `SURVEY_PARTITION`, `SURVEY_SLURM_CONSTRAINT` | `shared`, `intel` | SLURM partition, and the node feature workers need (`none` for any node) |
| `SURVEY_LOGS` | `logs` | the workers' logs |
| `SURVEY_LOCAL_WORKERS` | 4 | local ingest, MAC and model workers (one large worker) |
| `SURVEY_ROOT_HCPA`, `_HCPD`, `_HCPYA`, `_SPACETOP`, `_ABCC` | the JHPCE folders | where each dataset is; `fc` reads `HCP1200` in `SURVEY_ROOT_HCPYA` |
| `SURVEY_ROOT_HCPYA_TABLES` | `/dcs07/smart/data/human-connectome-project-restricted` | the folder with HCPYA's open-access and restricted tables |
| `SURVEY_TR_HCP_LIFESPAN` | `0.8` | TR of HCPA and HCPD; `0.72` reproduces the legacy files |

The memory defaults are about 1.3 times the largest peak measured on the Mac for a task of each kind: 0.80 GB for the ingest (the spectra of a batch of 1,000 ABCC runs), 0.59 GB for `mac0`, 1.22 GB for a Gram matrix, and 49 GB for `abcd_spectrum` (`icc`, on the same worker, needs about 3 GB but takes 15 min or more). A task whose worker stops before it finishes reruns once on a backup worker with twice the memory, so a few tasks over the request do not stop the run. The main job's request is explained in `run.sbatch`.

Workers connect to the main job without TLS, because crew's TLS turns away workers that start together (`R/cluster.R`). Tasks and what they return cross JHPCE's internal network unencrypted: R commands, the paths of the files they read and write, and the values that some get from the main process, which include participant IDs and the slices of UKB's motion that the MAC chain's branches get.

### Model performance (HCPYA)

`fig-performance` and the phenotype-spread analysis use prediction models fit with `python/lrr.py`: fractional ridge regression from resting-state connectivity, following Ooi et al. (2025). The script's docstring lists the procedure and where it departs from theirs. Connectivity comes from `python/make_hcp_fc.py`, which follows Ooi et al.'s computation without censoring. Its docstring also lists the errors in the earlier version that made `data/corr`, so don't reuse those files. The pipeline calls both through reticulate (`R/models.R`), on JHPCE (above):

- `model_pool_table`: the 858 participants with all four resting-state runs and complete phenotypes, with age, sex, family, mean framewise displacement, and the 18 phenotypes. `in_low` and `in_high` flag the 700 participants with the lowest and highest motion. It holds restricted HCP data; the Python code reads it from a temporary file.
- `fc`: each participant's connectivity at 2 to 58 min of data, from HCPYA's `HCP1200` folder, written to `data/fc`. It needs `Schaefer2018_400Parcels_7Networks_order.dlabel.nii` from the CBIG repository (`stable_projects/brain_parcellation/Schaefer2018_LocalGlobal/Parcellations/HCP/fslr32k/cifti`) in `data/`. Each task reads four runs (1.75 GB).
- `gram`: the Gram matrix of the connectivity at each scan length, which is all the fits need. It checks the files against the checksums that `fc` recorded. If `data/fc` has changed outside the pipeline, rerun `fc` with `targets::tar_invalidate(fc)`.
- `models_check`: compares `python/lrr.py`'s predictions with `fracridge`'s on simulated data. The fits wait for it.
- `lrr`: both groups' fits at every scan length and training-set size, 50 splits in chunks of 10. `lrr_scores` holds their scores, and `lrr_predictions` the test-set predictions at 58 min.

Each split's summary is in the `models-…` worker logs. Training-set sizes should equal N, and few phenotypes should have their fraction at the edge of the grid (0.001 or 1). Accuracy should be near Ooi et al.'s for HCP.

### Permutation test (HCPYA)

The motion groups' accuracies are compared with a permutation test that refits the models: `python/permute_lrr.py`. Its docstring describes the test and explains why a binomial test or t-test across phenotypes does not control false positives here. Each permutation shuffles mean framewise displacement, keeping families together and twins with twins. The pool's `sibtype` column marks each participant MZ, DZ (a twin whose co-twin is in the pool), or S (anyone else). The test then re-forms the two groups and refits both groups' models (N = 600, 58 min, 10 splits). Permutation 0 is the observed grouping.

`permutation_runs` runs permutation 0 and 2,000 permutations in 200 tasks. Permutation p draws from a generator seeded with (2026, p), so its result does not depend on the task that runs it. `permutations` checks that all share their settings, `permutation_tests` summarises them, and `motion_comparison` takes its p-values and intervals from them. In the logs, permutation 0's mean z difference should equal that of the first 10 splits of the main analysis (high minus low motion, Fisher z averaged over folds and splits, then over phenotypes). For a sensitivity analysis, set `scheme` in `PERMUTATIONS` (`R/models.R`) to `family` (families of the same size swap values) or `free`.

### Motion-adjusted models (HCPYA)

Section A.9 refits both groups' models (N = 600, 58 min) with mean framewise displacement adjusted in one of two ways, each estimated within every training set and applied to its test set. `fd` regresses it from the phenotypes along with age and sex. `fdconn` removes its slope from each connectivity feature and keeps each feature's mean, because the models have no intercept and their features are not centered. The outputs record these settings as columns.

A `tar_map()` in `_targets.R` defines `_fd` and `_fdconn` copies of the targets from `lrr` to `random_exclusion`, with 50 splits and 2,000 permutations each, and `motion_adjustment` gathers them for Figure A21. In the `fdconn` logs, `max_dropped` should be 1: removing the slope leaves the Gram matrix one direction short of full rank, and the fit drops that direction.
