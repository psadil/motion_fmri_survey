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
  abcc = survey_setting("SURVEY_ROOT_ABCC", "/dcs04/smart/data/abcc-4-0-0"),
  abcc_fmriprep = survey_setting(
    "SURVEY_ROOT_ABCC_FMRIPREP",
    "/dcs04/smart/data/abcd/derivatives/abcc-fmriprep_v25.1.4"
  )
)

# HCPYA's open-access table is kept with the restricted one.
TABLE_ROOTS <- list(
  hcpya = survey_setting(
    "SURVEY_ROOT_HCPYA_TABLES",
    "/dcs07/smart/data/human-connectome-project-restricted"
  )
)

# Repetition times (s).
TR <- list(
  hcpa = as.numeric(survey_setting("SURVEY_TR_HCP_LIFESPAN", "0.8")),
  hcpd = as.numeric(survey_setting("SURVEY_TR_HCP_LIFESPAN", "0.8")),
  hcpya = 0.72,
  spacetop = 0.46,
  abcc = 0.8
)

# Entities that identify a run.
INDEX <- list(
  hcp = c("sub", "ses", "task", "ped"),
  bids = c("sub", "ses", "task", "run")
)

# Cue "never" still runs a target with no stored value or whose last run
# failed. any(), so that a missing dataset fails where the others are.
HAS_DATASETS <- any(dir.exists(unlist(ROOTS)))

ingest_cue <- function(mode = "thorough") {
  targets::tar_cue(mode = if (HAS_DATASETS) mode else "never")
}

# A command writes its file at stored_path() and returns that path. tar_read()
# returns the path in the store, after asking whether to trust the store,
# because it runs this format's read function; TAR_ASK=false skips the
# question.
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

# The store's scratch folder is on the same file system as objects/, so the
# move is a rename, and tar_prune() deletes what a failed command leaves.
stored_path <- function() {
  dir <- file.path(targets::tar_path_store(), "scratch")
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  file.path(dir, paste0(targets::tar_name(default = "output"), ".part"))
}
