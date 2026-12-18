# JHPCE ingest project

A second targets project (`jhpce/_targets.R`, store `jhpce/_targets`) that
reads the motion and event files of HCPA, HCPD, HCPYA, SpaceTop and ABCC where
they are stored on JHPCE, along with those datasets' tables of participant
information (SpaceTop's from OpenNeuro), and writes the files that the
manuscript project (`_targets.R`) reads to `data/derived/`. It replaces the
hand-run scripts in `data/motion` and `data/events`, and the copies of the
tables that the manuscript project read from `data/`. The manuscript
project's other inputs come from the Mac: UKB, the MAC timeseries and MRIQC,
whose raw data are not on JHPCE, and the radiology reads in
`data/exclusion/`. The manuscript project itself, the prediction models
included, can run on JHPCE in the same checkout once those are copied there
(README.md, "Running on JHPCE").

The numerical steps run in Python (`jhpce/python/survey_ingest`), through
reticulate: reading the motion files, the respiratory peak and notch filter
(pymrimisc), framewise displacement and the multitaper spectra (nitime).
Reading event files and tables, file lists and batching are in R
(`jhpce/R`). R, Python and every package come from the repository's pixi
environment.

## Outputs (`data/derived/`)

| File | Contents |
|---|---|
| `<ds>.parquet` (hcpa, hcpd, hcpya, spacetop) | motion parameters, rmsd, notch-filtered parameters, framewise displacement (raw and filtered), one row per frame |
| `<ds>_notch.parquet` | the notch filter's band for each task, as applied |
| `<ds>_runs.parquet` (and abcc) | one row per run in the file list: rows read, status `ok` or `missing` |
| `<ds>_spectrum.parquet` (and abcc) | multitaper spectrum of each motion parameter of each run |
| `hcpya_scans.parquet` | each HCPYA run's session and its order among the participant's runs of the task, from the session summary CSVs |
| `abcc.parquet` | XCP-D's motion files, which already include framewise displacement and filtered parameters |
| `hcpa_evs`, `hcpd_evs`, `hcpya_evs` | HCP EV files, one row per line |
| `abcc_events.parquet` | ABCC task events (`rawdata/.../*_events.tsv`) |
| `abcc_phenotype/` | the ABCC phenotype tables that the manuscript reads (21 of `rawdata/phenotype/`), copied as they are |
| `hcpa_scans.parquet`, `hcpd_scans.parquet` | each HCPA and HCPD run's order among the participant's runs of the task, from the session reports |
| `hcpa_ndar_subject01.txt`, `hcpa_vitals01.txt` (and hcpd) | NDA's demographics and vitals tables, copied as they are |
| `hcpya_unrestricted.csv`, `hcpya_restricted.csv` | HCPYA's open-access and restricted tables (ConnectomeDB downloads), copied as they are |
| `spacetop_participants.tsv` | SpaceTop's `participants.tsv`, downloaded from OpenNeuro (ds005256, version 1.1.0) |

The copies keep their sources' modification times, so copying the outputs
again with rsync skips tables that have not changed. SpaceTop's table is
downloaded once, by the main job, so that job's node needs internet access;
if the download fails, the rest of the pipeline carries on, and the next run
tries again. `data/derived/` holds restricted data (HCPYA's restricted table,
NDA's and ABCC's tables); the repository ignores everything in `data/` that
it does not list.

## Running on JHPCE

1. Clone this repository on JHPCE, on project storage rather than in your
   home folder: the outputs in `data/derived/` take about 14 GB, and the
   batch files in `jhpce/work/` somewhat more. The project needs nothing
   else from `data/`.
2. From the repository root, update pixi to the version that wrote
   `pixi.lock` (0.87.0), then install the environment exactly as locked:

   ```bash
   pixi self-update --version 0.87.0
   pixi install --frozen
   ```

   An older pixi may not read the lock file, and without `--frozen` pixi
   may solve the environment again rather than install the locked versions.
   The first install also builds the R packages in `recipes/`, which
   conda-forge lacks.
3. Submit the pipeline from the repository root:

   ```bash
   mkdir -p jhpce/logs && sbatch jhpce/run.sbatch
   ```

   That job runs targets' main process for up to three days; crew submits up
   to 50 workers as further SLURM jobs (8 GB, 4 hours each). All of them run
   on Intel nodes. If the job ends before the pipeline does, submit it again:
   finished targets are skipped. Workers connect to the main job without
   TLS, because crew's TLS turns away workers that start together (see
   `jhpce/R/controllers.R`); the tasks, which name the files to read and
   write, cross JHPCE's internal network unencrypted.
4. Follow it with `squeue -u $USER`, the logs in `jhpce/logs/`
   (`ingest-<job>` for the main job, `worker-<array job>_<index>` for each
   worker), or

   ```bash
   pixi run Rscript -e 'Sys.setenv(TAR_PROJECT = "jhpce"); targets::tar_progress_summary()'
   ```

The slow parts are listing ABCC (11,458 subject folders, in 100 parallel
jobs) and reading files on DCS storage, where each file open costs about 30
ms.

## Using the outputs on the Mac

The manuscript project reads `data/derived/`. Copy the outputs there from
JHPCE's `data/derived/`, for instance with rsync, then run the manuscript
pipeline as usual. Or run the manuscript project on JHPCE, where it reads
them in place, and copy its store back (README.md, "Running on JHPCE").

The first full run's outputs (December 2026) were compared with the legacy
files they replace and matched them to within 1e-12, except where HCPA and
HCPD now use their acquired TR (0.8 s rather than 0.72 s), which moves their
notch cutoffs and rescales their spectra. ABCC's motion, which had no legacy
file, matched the XCP-D files. The legacy scripts named in this project's
comments (data/events/, and data/motion/'s scripts for the HCP datasets and
ABCC), the comparison script and the script that linked the legacy files
into `data/derived/` were then removed; see
`git log -- data/events data/motion jhpce/compare_derived.py jhpce/bootstrap_legacy.R`.

## Settings

Environment variables, read when the pipeline starts (`jhpce/R/config.R`):

| Variable | Default | |
|---|---|---|
| `SURVEY_ROOT_HCPA`, `_HCPD`, `_HCPYA`, `_SPACETOP`, `_ABCC` | the JHPCE folders | where each dataset is |
| `SURVEY_ROOT_HCPYA_TABLES` | `/dcs07/smart/data/human-connectome-project-restricted` | the folder with HCPYA's open-access and restricted tables |
| `SURVEY_DERIVED` | `data/derived` | outputs |
| `SURVEY_WORK` | `jhpce/work` | intermediate files, one per batch |
| `SURVEY_TR_HCP_LIFESPAN` | `0.8` | TR of HCPA and HCPD; `0.72` reproduces the legacy files |
| `SURVEY_CONTROLLER` | `slurm` | `local` runs workers on the current machine |
| `SURVEY_PARTITION`, `SURVEY_WORKERS`, `SURVEY_WORKER_MEMORY`, `SURVEY_WORKER_MINUTES` | `shared`, 50, 8, 240 | SLURM workers |
| `SURVEY_SLURM_CONSTRAINT` | `intel` | node feature the workers need, `none` for any node; Intel because code can fail with `Illegal instruction` on other nodes (as `tools/make_hcp_fc.py` did). The main job asks for Intel nodes in `jhpce/run.sbatch` |

The legacy files processed HCPA and HCPD with HCPYA's TR (0.72 s), but both
were acquired at 0.8 s. At 0.8 s their spectra's frequencies are 0.9 times
the legacy ones, which changes their rows of the frequency table, and the
0.1-0.6 Hz band searched for each run's respiratory peak covers slightly
different frequencies.

## File lists

Listing folders on DCS storage takes minutes to hours, so the file lists come
from files that ship with each dataset: NDA's `package_file_metadata.txt.gz`
(HCPA, HCPD, which also lists their session reports), the session summary
CSVs (HCPYA) and the datalad index (SpaceTop, rebuilt whenever its commit
changes). ABCC ships none and is listed once. The lists are not checked
against the disk again; a listed file that is missing is skipped and marked
`missing` in the runs table. After a dataset changes, rebuild its list, for
example:

```r
Sys.setenv(TAR_PROJECT = "jhpce")
targets::tar_invalidate(c(abcc_subject_list, hcpya_sessions))
```

## Testing locally

The pipeline runs on any copy of the folders laid out as on JHPCE:

```bash
SURVEY_CONTROLLER=local SURVEY_ROOT_HCPA=... SURVEY_DERIVED=/tmp/derived SURVEY_WORK=/tmp/work \
  pixi run Rscript -e 'targets::tar_make(script = "jhpce/_targets.R", store = "/tmp/store")'
```
