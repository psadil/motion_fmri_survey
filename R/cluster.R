# Each kind of worker has its own controller, so that it asks SLURM for about
# the memory its tasks use: JHPCE flags jobs that request much more.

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
  # Code can fail with "Illegal instruction" on non-Intel nodes.
  constraint = sub(
    "^none$",
    "",
    survey_setting("SURVEY_SLURM_CONSTRAINT", "intel")
  ),
  # After wall_minutes, a worker takes one more task, so this leaves time for two
  # of the longest tasks (about 65 min on a slow node) before SLURM's limit.
  minutes = as.integer(survey_setting("SURVEY_WORKER_MINUTES", "240")),
  wall_minutes = as.integer(survey_setting(
    "SURVEY_WORKER_WALL_MINUTES",
    "110"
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
    abcc = list(
      workers = as.integer(survey_setting("SURVEY_ABCC_WORKERS", "50")),
      memory = as.numeric(survey_setting("SURVEY_ABCC_MEMORY", "3.3"))
    ),
    large = list(
      workers = as.integer(survey_setting("SURVEY_LARGE_WORKERS", "1")),
      memory = as.numeric(survey_setting("SURVEY_LARGE_MEMORY", "75"))
    )
  )
)

# --as-is, because workers that start together must not install into the
# environment or update pixi.lock.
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
    # No TLS: with crew's automatic TLS (crew 1.3.3), most workers that
    # connect at the same time, as a job array's do, fail with "Peer could not
    # be authenticated". Tasks, including the participant IDs and UKB motion
    # that some get from the main process, cross JHPCE's internal network
    # unencrypted.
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
        # One large worker: its tasks take about 60 GB each.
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

worker_resources <- function(kind) {
  stopifnot(kind %in% names(CLUSTER$kinds))
  targets::tar_resources(crew = targets::tar_resources_crew(controller = kind))
}
