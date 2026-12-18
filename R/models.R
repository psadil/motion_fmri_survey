# Every target that calls Python takes the script it runs (a file target) and
# py_env, so that a change to either reruns the target.

MODELS_PACKAGES <- c(
  "numpy",
  "scipy",
  "polars",
  "scikit-learn",
  "nibabel",
  "fracridge"
)

FC_DIR <- "data/fc"
# Must match python/lrr.py (check_models() compares them).
FC_LENGTHS <- seq(120L, 3480L, by = 120L)
LRR_NSUBS <- c(200L, 300L, 400L, 500L, 600L)
LRR_SPLITS <- 0:49
LRR_CHUNK <- 10L
MAIN_LENGTH <- 3480L
MAIN_NSUB <- 600L
PERMUTATIONS <- list(
  n_perm = 2000L,
  n_tasks = 200L,
  scheme = "twin",
  seed = 2026L,
  splits = 10L
)

# Read when a target runs, so that the setting is not part of what targets
# tracks.
hcp1200 <- function() {
  root <- Sys.getenv("SURVEY_ROOT_HCPYA", unset = "")
  if (!nzchar(root)) {
    root <- "/dcs07/smart/data/human-connectome-project-openaccess"
  }
  file.path(root, "HCP1200")
}

models_module <- function(name) {
  reticulate::import_from_path(name, path = SURVEY_PY)
}

# lock (pixi.lock) is passed only so that a change to the environment
# recomputes the versions.
models_python_env <- function(lock) {
  force(lock)
  metadata <- reticulate::import("importlib.metadata")
  list(
    python = reticulate::py_config()$version,
    packages = vapply(MODELS_PACKAGES, metadata$version, character(1))
  )
}

covariate_names <- function(label) {
  if (identical(label, "none")) {
    return(character())
  }
  strsplit(label, "+", fixed = TRUE)[[1]]
}

check_models <- function(lrr_py, fc_py, py_env) {
  force(lrr_py)
  force(fc_py)
  force(py_env)
  lrr <- models_module("lrr")
  fc <- models_module("make_hcp_fc")
  stopifnot(
    identical(as.integer(unlist(lrr$LENGTHS)), FC_LENGTHS),
    identical(as.integer(unlist(fc$LENGTHS)), FC_LENGTHS),
    identical(as.integer(unlist(lrr$NSUBS)), LRR_NSUBS),
    identical(as.integer(lrr$N_ITER), length(LRR_SPLITS))
  )
  lrr$check()
  TRUE
}

# In the order of load_pool() in python/lrr.py.
pool_subs <- function(model_pool) {
  sort(model_pool$sub[model_pool$in_low | model_pool$in_high])
}

# Returns the files' MD5 checksums, which gram_matrix() checks, so that
# targets tracks the files without storing them.
participant_fc <- function(sub, dlabel, fc_py, py_env) {
  force(fc_py)
  force(py_env)
  hcp <- hcp1200()
  if (!dir.exists(hcp)) {
    stop(
      "HCPYA's HCP1200 folder is not at ",
      hcp,
      " (set SURVEY_ROOT_HCPYA).",
      call. = FALSE
    )
  }
  paths <- models_module("make_hcp_fc")$participant_fc(
    as.character(sub),
    hcp,
    FC_DIR,
    dlabel,
    as.list(FC_LENGTHS)
  )
  paths <- unlist(paths)
  tibble::tibble(
    sub = as.integer(sub),
    length = FC_LENGTHS,
    path = paths,
    md5 = unname(tools::md5sum(paths))
  )
}

gram_matrix <- function(fc, subs, seconds, lrr_py, py_env) {
  force(lrr_py)
  force(py_env)
  files <- fc[fc$length == seconds, ]
  files <- files[match(subs, files$sub), ]
  if (anyNA(files$path)) {
    stop(
      "No connectivity at ",
      seconds,
      " s for some participants.",
      call. = FALSE
    )
  }
  changed <- unname(tools::md5sum(files$path)) != files$md5
  if (anyNA(changed) || any(changed)) {
    stop(
      sum(is.na(changed) | changed),
      " connectivity files at ",
      seconds,
      " s are missing or changed since target fc wrote them; rerun it with ",
      "targets::tar_invalidate(fc).",
      call. = FALSE
    )
  }
  list(
    length = as.integer(seconds),
    subs = as.integer(subs),
    K = models_module("lrr")$gram_from_files(as.list(files$path))
  )
}

with_pool_file <- function(pool, f) {
  work <- tempfile("models_")
  dir.create(work)
  on.exit(unlink(work, recursive = TRUE), add = TRUE)
  pool_src <- file.path(work, "pool.parquet")
  arrow::write_parquet(pool, pool_src)
  f(pool_src, work)
}

read_output <- function(path) {
  tibble::as_tibble(arrow::read_parquet(path))
}

fit_lrr <- function(
  gram,
  pool,
  low,
  iters,
  lrr_py,
  py_env,
  checked,
  nsubs = LRR_NSUBS,
  covariates = "age+sex",
  feature_covariates = "none",
  predictions = gram$length == MAIN_LENGTH
) {
  force(lrr_py)
  force(py_env)
  stopifnot(isTRUE(checked))
  with_pool_file(pool, \(pool_src, work) {
    scores_dst <- file.path(work, "scores.parquet")
    predictions_dst <- if (predictions) file.path(work, "predictions.parquet")
    models_module("lrr")$fit_group(
      K = gram$K,
      subs = as.list(gram$subs),
      pool_src = pool_src,
      length = gram$length,
      low = isTRUE(unname(low)),
      iters = as.list(as.integer(iters)),
      scores_dst = scores_dst,
      predictions_dst = predictions_dst,
      nsubs = as.list(as.integer(nsubs)),
      covariates = as.list(covariate_names(covariates)),
      feature_covariates = as.list(covariate_names(feature_covariates))
    )
    list(
      scores = read_output(scores_dst),
      predictions = if (predictions) read_output(predictions_dst)
    )
  })
}

bind_lrr <- function(fits, part) {
  dplyr::bind_rows(purrr::map(fits, part))
}

run_permutations <- function(
  gram,
  pool,
  task,
  lrr_py,
  permute_py,
  py_env,
  checked,
  covariates = "age+sex",
  feature_covariates = "none",
  settings = PERMUTATIONS,
  nsub = MAIN_NSUB
) {
  force(lrr_py)
  force(permute_py)
  force(py_env)
  stopifnot(isTRUE(checked))
  with_pool_file(pool, \(pool_src, work) {
    dst <- file.path(work, "permutations.parquet")
    models_module("permute_lrr")$run_task(
      task = as.integer(task),
      n_tasks = settings$n_tasks,
      n_perm = settings$n_perm,
      K = gram$K,
      subs = as.list(gram$subs),
      pool_src = pool_src,
      dst = dst,
      scheme = settings$scheme,
      seed = settings$seed,
      splits = settings$splits,
      nsub = as.integer(nsub),
      length = gram$length,
      covariates = as.list(covariate_names(covariates)),
      feature_covariates = as.list(covariate_names(feature_covariates))
    )
    read_output(dst)
  })
}
