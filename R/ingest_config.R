# Settings for the ingest, the targets that read the datasets on JHPCE
# (_targets.R). Each one can be changed with an environment variable, for
# instance to run on a copy of the sources (README.md, "Testing the ingest
# locally"). survey_setting() is in R/cluster.R.

# Where each dataset is on JHPCE.
ROOTS <- list(
  hcpa = survey_setting("SURVEY_ROOT_HCPA", "/dcs07/smart/data/HCPAgingRec"),
  hcpd = survey_setting(
    "SURVEY_ROOT_HCPD",
    "/dcs07/smart/data/HCPDevelopmentRec"
  ),
  hcpya = survey_setting(
    "SURVEY_ROOT_HCPYA",
    "/dcs07/smart/data/human-connectome-project-openaccess"
  ),
  spacetop = survey_setting(
    "SURVEY_ROOT_SPACETOP",
    "/dcs07/smart/data/SpatialTopology/ds005256-fmriprep"
  ),
  abcc = survey_setting("SURVEY_ROOT_ABCC", "/dcs04/smart/data/abcc-4-0-0")
)

# Where the tables of participant information that the pipeline reads
# (R/ingest_participants.R) are, when they are not in a dataset's folder above.
# HCPYA's open-access and restricted tables, both downloaded from ConnectomeDB,
# are kept with the restricted data.
TABLE_ROOTS <- list(
  hcpya = survey_setting(
    "SURVEY_ROOT_HCPYA_TABLES",
    "/dcs07/smart/data/human-connectome-project-restricted"
  )
)

# Repetition times (s). The legacy files processed HCPA and HCPD with the
# HCPYA TR (0.72 s), but both were acquired with 0.8 s. The TR sets the
# frequency axis of the spectra and which frequencies fall in the 0.1-0.6 Hz
# band searched for each run's respiratory peak. Given the same peaks, the
# notch filter is unchanged, since its centre and width come from those peaks.
# Run with SURVEY_TR_HCP_LIFESPAN=0.72 to reproduce the legacy files.
TR <- list(
  hcpa = as.numeric(survey_setting("SURVEY_TR_HCP_LIFESPAN", "0.8")),
  hcpd = as.numeric(survey_setting("SURVEY_TR_HCP_LIFESPAN", "0.8")),
  hcpya = 0.72,
  spacetop = 0.46,
  abcc = 0.8
)

# Entities that identify a run in each dataset's outputs, as in the legacy
# files.
INDEX <- list(
  hcp = c("sub", "ses", "task", "ped"),
  bids = c("sub", "ses", "task", "run")
)

# Where none of the datasets is (the Mac, with a copy of JHPCE's targets
# store), the ingest's targets keep their stored values instead of failing to
# run again: ingest_cue() gives them cue mode "never", which still runs a
# target that has no stored value or whose last run failed. Where any dataset
# is, a missing one fails loudly.
HAS_DATASETS <- any(dir.exists(unlist(ROOTS)))

ingest_cue <- function(mode = "thorough") {
  targets::tar_cue(mode = if (HAS_DATASETS) mode else "never")
}

# The ingest's outputs are files kept in the targets store, like any other
# target's value: parquet files, and SpaceTop's participants table as TSV.
# Each command writes its file with stored_path() and returns that path, and
# stored_file moves the file into the store's objects/ folder. The targets
# downstream get the file's path there, so they read only the columns and rows
# that they need (arrow, duckdb) instead of loading whole tables (ABCC's
# motion alone is 83 million rows). Reading one of these targets outside
# tar_make() (tar_read()) asks whether to trust the store, because targets
# then runs stored_file's read function; TAR_ASK=false skips the question.
stored_file <- targets::tar_format(
  read = function(path) path,
  write = function(object, path) {
    if (!file.rename(object, path)) {
      if (!file.copy(object, path, overwrite = TRUE)) {
        stop("Could not move ", object, " to ", path, call. = FALSE)
      }
      unlink(object)
    }
  }
)

# Where a command writes its target's file: the store's scratch folder, where
# targets stages every value before moving it into objects/. That is on the
# same file system as objects/, so the move is a rename, and tar_prune()
# deletes whatever a failed command leaves there. The file is named after the
# running target or branch, which no other task shares.
stored_path <- function() {
  dir <- file.path(targets::tar_path_store(), "scratch")
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  file.path(dir, paste0(targets::tar_name(default = "output"), ".part"))
}
