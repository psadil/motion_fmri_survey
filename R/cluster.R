# Workers for the targets that set deployment = "worker" in _targets.R: the
# ingest's batches, the MAC chain, the prediction models, ABCD's spectra, and
# icc. On JHPCE (where sbatch is found), each worker is a SLURM job that
# crew.cluster submits as part of a job array; elsewhere, workers are processes
# on this machine. SURVEY_CONTROLLER (slurm or local) overrides the choice. The
# main process runs in the job that run.sbatch submits.
#
# Workers come in four kinds, each with its own controller, so that each asks
# SLURM for about the memory its tasks use (JHPCE flags jobs that request
# much more than they use):
# - ingest: reading the motion and event files of HCPA, HCPD, HCPYA, SpaceTop
#   and ABCC in batches, their peaks, notch filter and spectra, and listing
#   ABCC's files, 1,292 tasks of seconds to 41 min (ABCC's raw batches, which
#   took 12 min at the median on JHPCE, 2026-12-17);
# - mac: the MAC chain (mac_prep and mac0), 25,560 tasks of seconds each;
# - models: the connectivity, the Gram matrices, the fits, and the
#   permutations, tasks of seconds (connectivity) to about 13 min on the Mac
#   (permutations);
# - large: abcd_spectrum (6 min on the Mac), the four figures made from it,
#   and icc (15 min or more), on one worker. icc needs about 3 GB, but it
#   becomes ready with abcd_spectrum, so the two run in the same job.
# The memory defaults are about 1.3 times the largest peak measured for a task
# of each kind, in a fresh R process loaded as a worker is (on the Mac,
# 2026-12-17 and 2026-12-18; the largest of the process's maximum resident set
# size, its peak memory footprint and R's peak heap): ingest 0.80 GB (the
# spectra of a batch of 1,000 ABCC runs of 400 frames; ABCC's runs have up to
# 445), mac 0.59 GB (mac0), models 1.22 GB (gram, at 859 participants), large
# 49 GB (abcd_spectrum: R's heap peaked at 47.8 GB, the process's footprint at
# 49.1 GB). A task whose worker stops before it finishes, for instance when
# SLURM stops a job for exceeding its memory, runs again on its kind's backup
# controller, whose workers have twice the memory and start only when a task
# needs one.

survey_setting <- function(name, default) {
  value <- Sys.getenv(name, unset = "")
  if (nzchar(value)) value else default
}

CLUSTER <- list(
  controller = survey_setting(
    "SURVEY_CONTROLLER",
    if (nzchar(Sys.which("sbatch"))) "slurm" else "local"
  ),
  partition = survey_setting("SURVEY_PARTITION", "shared"),
  # Intel nodes, as for the main job (run.sbatch): code can fail with "Illegal
  # instruction" on other nodes (as python/make_hcp_fc.py did). "none" allows
  # any node.
  constraint = sub(
    "^none$",
    "",
    survey_setting("SURVEY_SLURM_CONSTRAINT", "intel")
  ),
  # SLURM's time limit for each worker, and how long a worker keeps taking
  # tasks: less than the limit by more than twice the longest task (one of
  # ABCC's raw batches, up to 41 min on JHPCE), so that no task runs into the
  # limit.
  minutes = as.integer(survey_setting("SURVEY_WORKER_MINUTES", "240")),
  wall_minutes = as.integer(survey_setting(
    "SURVEY_WORKER_WALL_MINUTES",
    "150"
  )),
  log_dir = survey_setting("SURVEY_LOGS", "logs"),
  local_workers = as.integer(survey_setting("SURVEY_LOCAL_WORKERS", "4")),
  # Workers and memory (GB) of each kind
  kinds = list(
    ingest = list(
      workers = as.integer(survey_setting("SURVEY_INGEST_WORKERS", "50")),
      memory = as.numeric(survey_setting("SURVEY_INGEST_MEMORY", "1.1"))
    ),
    mac = list(
      workers = as.integer(survey_setting("SURVEY_MAC_WORKERS", "25")),
      memory = as.numeric(survey_setting("SURVEY_MAC_MEMORY", "0.8"))
    ),
    models = list(
      workers = as.integer(survey_setting("SURVEY_MODELS_WORKERS", "50")),
      memory = as.numeric(survey_setting("SURVEY_MODELS_MEMORY", "1.6"))
    ),
    large = list(
      workers = as.integer(survey_setting("SURVEY_LARGE_WORKERS", "1")),
      memory = as.numeric(survey_setting("SURVEY_LARGE_MEMORY", "64"))
    )
  )
)

# Shell lines that start a SLURM worker in this repository's pixi
# environment, which run.sbatch's `pixi run --frozen` has installed. Without
# its activation, R would miss RETICULATE_PYTHON, RETICULATE_CONDA and LC_ALL
# (see pixi.toml). --as-is activates the environment as it is: workers that
# start together must not install into it or update pixi.lock. `pixi run`
# sets PIXI_EXE and PIXI_PROJECT_MANIFEST.
pixi_activation <- function() {
  pixi <- Sys.getenv("PIXI_EXE", unset = "pixi")
  manifest <- Sys.getenv(
    "PIXI_PROJECT_MANIFEST",
    unset = file.path(getwd(), "pixi.toml")
  )
  c(
    paste("cd", shQuote(getwd())),
    sprintf(
      'eval "$(%s shell-hook --as-is --shell bash --manifest-path %s)"',
      shQuote(pixi),
      shQuote(manifest)
    )
  )
}

# One thread per library: each worker has one CPU.
worker_threads <- function() {
  paste(
    "export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1",
    "POLARS_MAX_THREADS=1"
  )
}

slurm_controller <- function(
  name,
  workers,
  memory,
  crashes_max,
  backup = NULL
) {
  crew.cluster::crew_controller_slurm(
    name = name,
    workers = workers,
    seconds_idle = 300,
    seconds_wall = 60 * CLUSTER$wall_minutes,
    garbage_collection = TRUE,
    crashes_max = crashes_max,
    backup = backup,
    # No TLS. With crew's automatic TLS (crew 1.3.3, mirai 2.7.4, nanonext
    # 1.10.4), most workers that connect at the same time, as those of a job
    # array do, fail with "Peer could not be authenticated", and later ones
    # can fail too: on JHPCE, 50 of 51 of the ingest's workers failed and the
    # run stalled. Tasks and what they return cross JHPCE's internal network
    # unencrypted: R commands, the paths of the files they read and write,
    # and the values that some get from the main process, which include
    # participant IDs (fc's branches) and the slices of UKB's motion that
    # mac_prep's branches get. Other data stay on JHPCE's storage, which the
    # workers read and write themselves.
    tls = crew::crew_tls(mode = "none"),
    options_cluster = crew.cluster::crew_options_slurm(
      # crew.cluster puts these lines right after its #SBATCH lines.
      script_lines = c(
        if (nzchar(CLUSTER$constraint)) {
          paste0("#SBATCH --constraint=", CLUSTER$constraint)
        },
        pixi_activation(),
        worker_threads()
      ),
      # %A is the job array's ID and %a the worker's index in it.
      log_output = file.path(CLUSTER$log_dir, paste0(name, "-%A_%a.out")),
      log_error = file.path(CLUSTER$log_dir, paste0(name, "-%A_%a.err")),
      memory_gigabytes_required = memory,
      cpus_per_task = 1,
      time_minutes = CLUSTER$minutes,
      partition = CLUSTER$partition
    )
  )
}

manuscript_controller <- function() {
  kinds <- names(CLUSTER$kinds)
  if (identical(CLUSTER$controller, "local")) {
    controllers <- lapply(kinds, \(kind) {
      crew::crew_controller_local(
        name = kind,
        # One large worker: its tasks take about 50 GB each.
        workers = if (kind == "large") 1L else CLUSTER$local_workers,
        seconds_idle = 60,
        garbage_collection = TRUE
      )
    })
    return(do.call(crew::crew_controller_group, controllers))
  }
  if (!identical(CLUSTER$controller, "slurm")) {
    stop("SURVEY_CONTROLLER must be slurm or local", call. = FALSE)
  }
  controllers <- lapply(kinds, \(kind) {
    settings <- CLUSTER$kinds[[kind]]
    backup <- slurm_controller(
      paste0(kind, "_backup"),
      workers = max(1L, settings$workers %/% 5L),
      memory = 2 * settings$memory,
      crashes_max = 1L
    )
    list(
      slurm_controller(
        kind,
        workers = settings$workers,
        memory = settings$memory,
        crashes_max = 1L,
        backup = backup
      ),
      backup
    )
  })
  do.call(crew::crew_controller_group, unlist(controllers, recursive = FALSE))
}

# The resources of a target that runs on a worker of `kind` (CLUSTER$kinds).
worker_resources <- function(kind) {
  stopifnot(kind %in% names(CLUSTER$kinds))
  targets::tar_resources(crew = targets::tar_resources_crew(controller = kind))
}
