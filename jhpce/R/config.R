# Settings for the JHPCE ingest project (jhpce/_targets.R). Each one can be
# changed with an environment variable, for instance to run on a copy of the
# sources (see jhpce/README.md).

survey_env <- function(name, default) {
  value <- Sys.getenv(name, unset = "")
  if (nzchar(value)) value else default
}

# Where each dataset is on JHPCE.
ROOTS <- list(
  hcpa = survey_env("SURVEY_ROOT_HCPA", "/dcs07/smart/data/HCPAgingRec"),
  hcpd = survey_env("SURVEY_ROOT_HCPD", "/dcs07/smart/data/HCPDevelopmentRec"),
  hcpya = survey_env(
    "SURVEY_ROOT_HCPYA",
    "/dcs07/smart/data/human-connectome-project-openaccess"
  ),
  spacetop = survey_env(
    "SURVEY_ROOT_SPACETOP",
    "/dcs07/smart/data/SpatialTopology/ds005256-fmriprep"
  ),
  abcc = survey_env("SURVEY_ROOT_ABCC", "/dcs04/smart/data/abcc-4-0-0")
)

# Where the tables that are copied to data/derived/ (jhpce/R/participants.R)
# are, when they are not in a dataset's folder above. HCPYA's open-access and
# restricted tables, both downloaded from ConnectomeDB, are kept with the
# restricted data.
TABLE_ROOTS <- list(
  hcpya = survey_env(
    "SURVEY_ROOT_HCPYA_TABLES",
    "/dcs07/smart/data/human-connectome-project-restricted"
  )
)

# The files that the manuscript project reads.
DERIVED <- survey_env("SURVEY_DERIVED", "data/derived")
# Intermediate files, one per batch of runs.
WORK <- survey_env("SURVEY_WORK", "jhpce/work")

# Repetition times (s). The legacy files processed HCPA and HCPD with the
# HCPYA TR (0.72 s), but both were acquired with 0.8 s. The TR sets the
# frequency axis of the spectra and which frequencies fall in the 0.1-0.6 Hz
# band searched for each run's respiratory peak. Given the same peaks, the
# notch filter is unchanged, since its centre and width come from those peaks.
# Run with SURVEY_TR_HCP_LIFESPAN=0.72 to reproduce the legacy files.
TR <- list(
  hcpa = as.numeric(survey_env("SURVEY_TR_HCP_LIFESPAN", "0.8")),
  hcpd = as.numeric(survey_env("SURVEY_TR_HCP_LIFESPAN", "0.8")),
  hcpya = 0.72,
  spacetop = 0.46,
  abcc = 0.8
)

# SLURM settings for the workers (jhpce/R/controllers.R).
SLURM <- list(
  partition = survey_env("SURVEY_PARTITION", "shared"),
  workers = as.integer(survey_env("SURVEY_WORKERS", "50")),
  memory_gigabytes = as.numeric(survey_env("SURVEY_WORKER_MEMORY", "8")),
  time_minutes = as.integer(survey_env("SURVEY_WORKER_MINUTES", "240")),
  # The node feature workers need: Intel by default, like the main job
  # (jhpce/run.sbatch), since code can fail with "Illegal instruction" on
  # other nodes (as tools/make_hcp_fc.py did). "none" allows any node.
  constraint = sub(
    "^none$",
    "",
    survey_env("SURVEY_SLURM_CONSTRAINT", "intel")
  ),
  log_dir = survey_env("SURVEY_LOGS", "jhpce/logs")
)
# "slurm" on JHPCE; "local" runs the workers on this machine (for tests).
CONTROLLER <- survey_env("SURVEY_CONTROLLER", "slurm")

# Entities that identify a run in each dataset's outputs, as in the legacy
# files.
INDEX <- list(
  hcp = c("sub", "ses", "task", "ped"),
  bids = c("sub", "ses", "task", "run")
)
