# fMRI Motion Survey

## Environment

The environment is managed with [pixi](https://pixi.sh):

- The environment has R 4.5 because conda-forge doesn't build all of the packages for R 4.6 yet.
- `pixi install` builds four R packages that conda-forge lacks (`agree`, `fpeek`, `gslnls`, `rprime`) from `recipes/`. On macOS it also builds `base64url`, because conda-forge's osx-arm64 build is broken.
- `pixi run` and `pixi shell` set `RETICULATE_PYTHON` to the environment's Python and `RETICULATE_CONDA` to its [micromamba](https://github.com/rstudio/reticulate/issues/1650). They also set `LC_ALL=en_US.UTF-8`: without `LANG`, conda-forge's R falls back to the C locale, which changes how `sort()` and `factor()` order strings, mangles non-ASCII text, and makes targets that use such text look outdated.

## Reproducing Results

```bash
pixi run Rscript -e 'targets::tar_make()'
```

### The ingest

The first targets in `_targets.R`, the ingest, read the motion and event files of HCPA, HCPD, HCPYA, SpaceTop and ABCC where they are stored on JHPCE, along with the tables of participant information that the pipeline reads. Several steps run in Python. The UKB data were stored on JHPCE when the manuscript was initially submitted, but those needed to be removed, and so the UKB results are not reproducible from scratch.

Each dataset's runs are read in batches. The batches' outputs and the tables made from them are files kept in the targets store, like any other target's value (`stored_file`, `R/ingest_config.R`). The targets that read them get their paths in `_targets/objects/`, so they read only the columns and rows they need:

| Target | Contents |
| --- | --- |
| `motion_<ds>` (and abcc) | motion parameters, rmsd, notch-filtered parameters, framewise displacement (raw and filtered), one row per frame |
| `notch_<ds>` (and abcc) | the notch filter's band for each task (ABCC: for each session), as applied |
| `runs_<ds>` (and abcc) | one row per run in the file list: rows read, status `ok` or `missing` |
| `spectrum_<ds>` (and abcc) | multitaper spectrum of each motion parameter of each run |
| `events_hcpa`, `events_hcpd`, `events_hcpya` | HCP EV files, one row per line |
| `events_abcc` | ABCC task events (`rawdata/.../*_events.tsv`) |
| `hcpya_scans` | each HCPYA run's session and its order among the participant's runs of the task, from the session summary CSVs |
| `hcpa_scans`, `hcpd_scans` | each HCPA and HCPD run's order among the participant's runs of the task, from the session reports |
| `spacetop_participants` | SpaceTop's `participants.tsv`, downloaded from OpenNeuro ([ds005256, version 1.1.0](https://openneuro.org/datasets/ds005256/versions/1.1.0)) |

SpaceTop's and ABCD's motion comes from fMRIPrep's head-motion transforms: each run's `*_desc-hmc_xfm.txt`, and the `*_desc-hmc_boldref.nii.gz` that they are relative to (`python/survey_ingest/transforms.py`). The parameters are MCFLIRT's, as fMRIPrep computes them from version 25.2.7. Both datasets were processed with version 25.1.4, which computes them from the transposed rotations. The files with that version's parameters are used only to check the transforms:

- SpaceTop's confounds.
- The motion files of the ABCC's XCP-D, which also leave out the runs with the most motion: XCP-D writes nothing for a run with less than 240 s of low motion. ABCD's parameters are filtered with this XCP-D's bands and padding.

Two steps guard against runs dropping out, or being misread, without notice:

- `manifest_spacetop` and `manifest_abcc` stop if the dataset's folder looks incomplete: if more than 0.1% of the transforms in a session and task have no boldref, or more than 0.1% of the runs with confounds (SpaceTop) or XCP-D motion files (ABCC) have no transforms.
- `spacetop_motion_check` and `abcc_motion_check` recompute the motion of 25 runs per session and task as fMRIPrep 25.1.4 did, and stop unless it matches those files to 0.001 mm. Their messages, or for instance `targets::tar_read(spacetop_motion_check)`, show the largest differences. None of a dataset's motion is read for the survey until its check passes. To run a check alone, for instance after copying or downloading the transforms:

  ```bash
  SURVEY_TARGETS=spacetop_motion_check sbatch --mem=2200M run.sbatch
  ```

The other tables are read where they are on JHPCE, tracked as files: `abcc_phenotype` (the 21 ABCC phenotype tables that the pipeline reads, of the many in `rawdata/phenotype/`), `hcpa_ndar_subject`, `hcpa_vitals`, `hcpd_ndar_subject` and `hcpd_vitals` (NDA's demographics and vitals tables), and `hcpya_unrestricted` and `hcpya_restricted` (HCPYA's ConnectomeDB downloads).

Where none of the datasets' folders exists, the ingest's targets keep their stored values instead of running again (`ingest_cue()`, `R/ingest_config.R`).

#### File lists

Listing folders on DCS storage takes minutes to hours, so the file lists come from files that ship with each dataset: NDA's `package_file_metadata.txt.gz` (HCPA, HCPD, which also lists their session reports), the session summary CSVs (HCPYA) and the datalad index (SpaceTop, rebuilt whenever its commit changes). ABCC ships none, so its fMRIPrep and XCP-D folders are each listed once. The lists are not checked against the disk again; a listed file that is missing is skipped and marked `missing` in the runs table. After a dataset changes, rebuild its list, for example HCPYA's, or that of the ABCC's fMRIPrep folder (its participants and each participant's files):

```r
targets::tar_invalidate(hcpya_sessions)
targets::tar_invalidate(c(abcc_subject_list_fmriprep, abcc_files_fmriprep))
```

SpaceTop's index also lists the files that were not downloaded. To download its transforms and boldrefs:

```bash
git -C <SpaceTop's folder> annex get --include='*_desc-hmc_*'
```

#### Testing the ingest locally

The ingest runs on any copy of the folders laid out as on JHPCE, with local workers and a store of its own:

```bash
SURVEY_CONTROLLER=local SURVEY_ROOT_HCPA=... SURVEY_ROOT_HCPD=... SURVEY_ROOT_HCPYA=... \
  SURVEY_ROOT_SPACETOP=... SURVEY_ROOT_ABCC=... SURVEY_ROOT_ABCC_FMRIPREP=... \
  pixi run Rscript -e 'targets::tar_make(names = c(motion_hcpa, spectrum_hcpa), store = "/tmp/store")'
```

### Running on JHPCE

One SLURM job (`run.sbatch`) runs targets' main process, which builds most targets itself. crew.cluster submits workers as further SLURM jobs (`R/cluster.R`) for five kinds of targets: the ingest's batches and the listing of ABCC; the MAC chain (`mac_prep`, `mac0`); the prediction models (`fc`, `gram`, `lrr`, `permutation_runs`, `cross_runs` and their motion-adjusted copies, and `cross_sim_perms_hcpya`); the ABCD motion-groups experiment (`R/abcc_models.R`) and the other fits of `R/generalization.R`; and targets too large or too slow for the main process (`abcd_spectrum`, which takes about 60 GB, with the four figures made from it, and `icc`).

1. Clone this repository on JHPCE. The targets store takes about 100 GB. The connectivity adds about 20 GB in `data/fc`, and the ABCD's about 16 GB in `data/abcc_fc`, `data/abcc` and `data/abcc_year2`. Install the environment exactly as locked, and TinyTeX:

   ```bash
   pixi self-update --version 0.87.0
   pixi install --frozen
   pixi run install-tinytex
   ```

2. Pilot the ingest, the data targets, the connectivity, the Gram matrices, and ABCD's spectra. The MAC chain, the fits and the manuscript wait for the full run.

   ```bash
   mkdir -p logs
   SURVEY_TARGETS=models_check,gram_main,abcd_spectrum,ukb_events sbatch run.sbatch
   ```

   `ukb_events` downloads UKB's task design from git.fmrib.ox.ac.uk, so it fails early if the main job's node has no internet access. The render needs internet access too, to install LaTeX packages. When the pilot ends, compare the memory that each job requested with what it used:

   ```bash
   sacct -u $USER -S <day the pilot started> --format=JobID,JobName%40,ReqMem,MaxRSS,TotalCPU,Elapsed,State
   ```

   Worker jobs are named `crew-worker-ingest-…`, `crew-worker-mac-…`, `crew-worker-models-…`, `crew-worker-abcc-…` and `crew-worker-large-…`; the pilot runs all but the MAC and ABCC workers. Judge each kind by its workers with minutes of CPU time (`TotalCPU`): a worker that gets no task stops after 5 idle minutes, having used only its baseline of about 0.4 GB. A job whose MaxRSS is far below its request asks for too much: lower the workers' requests with `SURVEY_INGEST_MEMORY`, `SURVEY_MAC_MEMORY`, `SURVEY_MODELS_MEMORY` and `SURVEY_LARGE_MEMORY` (below). Jobs named `…_backup-…` reran a task whose worker was stopped, for instance for exceeding its memory.

   The pilot also builds `datasets`, where the main job's memory peaks. The main job asks for 194G, 1.3 times an estimated 149 GB: the first pilot (December 2026) built `datasets` within 128 GB, and the ABCD runs without XCP-D files add 16% to its rows. A MaxRSS (`survey-manuscript`) equal to the request means the job ran at its limit. If it is well below 149 GB, set `#SBATCH --mem` in `run.sbatch` to about 1.3 times it.

3. Run everything:

   ```bash
   sbatch run.sbatch
   ```

   Follow the run with

   ```bash
   pixi run Rscript -e 'targets::tar_progress_summary()'
   ```

   Expect the job to take several hours (not days).

   To render only the manuscript again, for instance after editing `index.qmd`, use the smaller render job once `run.sbatch` has built everything else. It builds `report` alone, without checking the targets upstream of it:

   ```bash
   sbatch render.sbatch
   ```

   To build only some results, name their targets. The Year 2 replication of the ABCD motion-groups experiment, for instance, which the manuscript does not use, runs the baseline's functions with Year 2's settings (`abcc_year2()` in `R/abcc_models.R`). Its targets end in `_Year2`, and `abcc_sessions` compares the two sessions over the measures that both have:

   ```bash
   SURVEY_TARGETS=abcc_design_Year2,abcc_fits_Year2,fig_abcc_Year2,abcc_sessions \
     SURVEY_ABCC_MEMORY=3 SURVEY_LARGE_MEMORY=12 sbatch --mem=5G run.sbatch
   ```

   Year 2 uses the measures that at least 75% of its children have. The job stops within minutes if between 5% and 75% of them have a measure, because using it would cost children and leaving it out would cost a measure; `targets::tar_read(abcc_measure_shares_Year2)` lists the shares. If a message from a Year 2 target says to invalidate one of the experiment's targets, add `_Year2` to the name: without it, the baseline's would rerun.

   Whether models trained on one motion group work for the other (`R/generalization.R`, `python/cross_lrr.py`) is in `generalization`. It has a permutation test of each comparison and, as a check, a split-half test. `cross_error_rates` has the tests' false positives in simulated data. With the ABCD's own fits, the manuscript needs:

   ```bash
   SURVEY_TARGETS=generalization,fig_generalization,abcc_design,abcc_fits,abcc_tests \
     SURVEY_ABCC_WORKERS=100 SURVEY_LARGE_MEMORY=14 sbatch --mem=5G run.sbatch
   ```

   From scratch, this takes about 850 CPU-hours: about 7.5 hours if all of the workers run at the same time.

4. Copy `_manuscript/` back to the Mac for the rendered manuscript. To work with the results locally, copy JHPCE's, without the ingest's batch files:

   ```bash
   mv _targets _targets.mac
   rsync -av --exclude='/objects/raw_*' --exclude='/objects/peaks_*' \
     --exclude='/objects/notched_*' --exclude='/objects/spectrum_part_*' \
     --exclude='/objects/events_part_*' <jhpce>:<checkout>/_targets/ _targets/
   ```

   `targets::tar_outdated()` should then list nothing, or only `report` if it did not render on JHPCE. The store holds the ingest's outputs, the Gram matrices, the fits, the permutations, and the connectivity files' checksums rather than the files themselves, so the Mac needs neither `data/fc` nor HCP1200.

Settings are environment variables, read when the pipeline starts (`R/cluster.R`, `R/ingest_config.R`), except `SURVEY_ROOT_HCPYA` for `fc`, read when it runs (`R/models.R`), and `SURVEY_ABCC_PILOT` and `SURVEY_ABCC_PERMUTATIONS`, read when the ABCD motion-groups experiment's targets run (`R/abcc_models.R`):

| Variable | Default | |
| --- | --- | --- |
| `SURVEY_TARGETS` | | `run.sbatch`: comma-separated targets to run, with what they need |
| `SURVEY_CONTROLLER` | `slurm` where `sbatch` exists, `local` elsewhere | `local` runs the workers on the current machine |
| `SURVEY_INGEST_WORKERS`, `SURVEY_INGEST_MEMORY` | 50, 1.1 | ingest workers, and the memory each requests (GB) |
| `SURVEY_MAC_WORKERS`, `SURVEY_MAC_MEMORY` | 25, 0.8 | MAC workers, and the memory each requests (GB) |
| `SURVEY_MODELS_WORKERS`, `SURVEY_MODELS_MEMORY` | 50, 1.6 | model workers, and the memory each requests (GB) |
| `SURVEY_LARGE_WORKERS`, `SURVEY_LARGE_MEMORY` | 1, 75 | the worker for ABCD's spectra and `icc`, and its memory (GB) |
| `SURVEY_ABCC_PILOT`, `SURVEY_ABCC_PERMUTATIONS` | 0, 1000 | the ABCD motion-groups experiment's number of children, drawn at random (0 for all of them; a pilot needs about 1,000, or too few are left to train the models on), and of permutations |
| `SURVEY_ABCC_WORKERS`, `SURVEY_ABCC_MEMORY` | 50, 3.3 | the experiment's workers, and the memory each requests (GB) |
| `SURVEY_WORKER_MINUTES`, `SURVEY_WORKER_WALL_MINUTES` | 240, 110 | SLURM's time limit for a worker, and the time after which it takes only one more task |
| `SURVEY_PARTITION`, `SURVEY_SLURM_CONSTRAINT` | `shared`, `intel` | SLURM partition, and the node feature workers need (`none` for any node) |
| `SURVEY_LOGS` | `logs` | the workers' logs |
| `SURVEY_LOCAL_WORKERS` | 4 | local ingest, MAC and model workers (one large worker) |
| `SURVEY_ROOT_HCPA`, `_HCPD`, `_HCPYA`, `_SPACETOP`, `_ABCC` | the JHPCE folders | where each dataset is; `fc` reads `HCP1200` in `SURVEY_ROOT_HCPYA` |
| `SURVEY_ROOT_ABCC_FMRIPREP` | `/dcs04/smart/data/abcd/derivatives/abcc-fmriprep_v25.1.4` | the ABCC's fMRIPrep derivatives, which are not in `SURVEY_ROOT_ABCC` |
| `SURVEY_ROOT_HCPYA_TABLES` | `/dcs07/smart/data/human-connectome-project-restricted` | the folder with HCPYA's open-access and restricted tables |
| `SURVEY_TR_HCP_LIFESPAN` | `0.8` | TR of HCPA and HCPD; `0.72` reproduces the legacy files |

The memory defaults are about 1.3 times the largest peak measured locally for a task of each kind. A task whose worker stops before it finishes reruns once on a backup worker with twice the memory, so a few tasks over the request do not stop the run.

Workers connect to the main job without TLS, because crew's TLS turns away workers that start together (`R/cluster.R`).
