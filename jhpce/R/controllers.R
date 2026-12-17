# Workers. On JHPCE each worker is a SLURM job that crew submits; locally
# (SURVEY_CONTROLLER=local, for tests) workers are processes on this machine.

# Shell lines that start a SLURM worker in this repository's pixi
# environment. Without its activation, R would miss RETICULATE_PYTHON,
# RETICULATE_CONDA and LC_ALL (see pixi.toml). jhpce/run.sbatch runs
# tar_make() through `pixi run`, which sets PIXI_EXE and
# PIXI_PROJECT_MANIFEST.
pixi_activation <- function() {
  pixi <- Sys.getenv("PIXI_EXE", unset = "pixi")
  manifest <- Sys.getenv(
    "PIXI_PROJECT_MANIFEST",
    unset = file.path(getwd(), "pixi.toml")
  )
  c(
    paste("cd", shQuote(getwd())),
    sprintf(
      'eval "$(%s shell-hook --shell bash --manifest-path %s)"',
      shQuote(pixi),
      shQuote(manifest)
    )
  )
}

survey_controller <- function() {
  if (identical(CONTROLLER, "local")) {
    return(crew::crew_controller_local(
      name = "workers",
      workers = as.integer(survey_env("SURVEY_LOCAL_WORKERS", "2")),
      seconds_idle = 60
    ))
  }
  if (!identical(CONTROLLER, "slurm")) {
    stop("SURVEY_CONTROLLER must be slurm or local", call. = FALSE)
  }
  crew.cluster::crew_controller_slurm(
    name = "workers",
    workers = SLURM$workers,
    seconds_idle = 300,
    garbage_collection = TRUE,
    # No TLS. With crew's automatic TLS (crew 1.3.3, mirai 2.7.4, nanonext
    # 1.10.4), most workers that connect at the same time, as those of a job
    # array do, fail with "Peer could not be authenticated", and later ones
    # can fail too: on JHPCE, 50 of 51 failed and the run stalled. Tasks (R
    # commands and the paths of the files they read and write) and their
    # results now cross JHPCE's internal network unencrypted; the data stay
    # on its storage, which the workers read and write themselves.
    tls = crew::crew_tls(mode = "none"),
    options_cluster = crew.cluster::crew_options_slurm(
      # crew.cluster puts these lines right after its #SBATCH lines.
      script_lines = c(
        if (nzchar(SLURM$constraint)) {
          paste0("#SBATCH --constraint=", SLURM$constraint)
        },
        pixi_activation()
      ),
      # crew.cluster submits workers as job arrays: %A is the array's job ID
      # and %a the worker's index in it, so each worker has its own logs.
      log_output = file.path(SLURM$log_dir, "worker-%A_%a.out"),
      log_error = file.path(SLURM$log_dir, "worker-%A_%a.err"),
      memory_gigabytes_required = SLURM$memory_gigabytes,
      cpus_per_task = 1,
      time_minutes = SLURM$time_minutes,
      partition = SLURM$partition
    )
  )
}
