# The HCPYA prediction models, run by the pipeline through reticulate:
# connectivity (python/make_hcp_fc.py), the fractional ridge fits
# (python/lrr.py), and the permutation test of the motion groups
# (python/permute_lrr.py). The numerical work stays in Python. These functions
# pass it paths and settings, and read its outputs (parquet files in a
# temporary folder) back into the targets store, so that a copy of the store
# holds the results without data/fc or HCP1200.
#
# targets cannot see inside Python, so every target that calls it takes the
# script it runs (a file target) and py_env, the versions of the Python
# packages that do the work. Changing either reruns the target.

MODELS_PACKAGES <- c(
  "numpy",
  "scipy",
  "polars",
  "scikit-learn",
  "nibabel",
  "fracridge"
)

# Where the connectivity files go: one per participant and amount of data.
FC_DIR <- "data/fc"
# The design of the main analysis, as in python/lrr.py (check_models()
# compares them): seconds of data (2 to 58 min), training-set sizes, and outer
# splits, fit in chunks of LRR_CHUNK splits per branch.
FC_LENGTHS <- seq(120L, 3480L, by = 120L)
LRR_NSUBS <- c(200L, 300L, 400L, 500L, 600L)
LRR_SPLITS <- 0:49
LRR_CHUNK <- 10L
# The scan length whose test-set predictions are kept (rescore_predictions()),
# at which the motion adjustments and the permutations are fit.
MAIN_LENGTH <- 3480L
MAIN_NSUB <- 600L
# The permutation test (python/permute_lrr.py): n_perm permutations besides
# the observed one (0), dealt across n_tasks branches.
PERMUTATIONS <- list(
  n_perm = 2000L,
  n_tasks = 200L,
  scheme = "twin",
  seed = 2026L,
  splits = 10L
)

# HCPYA's HCP1200 folder, in the folder that the ingest reads (ROOTS$hcpya,
# R/ingest_config.R). Read when a target runs, so that the setting is not part
# of what targets tracks.
hcp1200 <- function() {
  root <- Sys.getenv("SURVEY_ROOT_HCPYA", unset = "")
  if (!nzchar(root)) {
    root <- "/dcs07/smart/data/human-connectome-project-openaccess"
  }
  file.path(root, "HCP1200")
}

# The scripts are in python/ (SURVEY_PY, R/ingest_python.R), beside the
# ingest's package.
models_module <- function(name) {
  reticulate::import_from_path(name, path = SURVEY_PY)
}

# The versions of Python and of MODELS_PACKAGES. lock is pixi.lock, passed
# only so that a change to the environment recomputes them.
models_python_env <- function(lock) {
  force(lock)
  metadata <- reticulate::import("importlib.metadata")
  list(
    python = reticulate::py_config()$version,
    packages = vapply(MODELS_PACKAGES, metadata$version, character(1))
  )
}

# Covariates as python/lrr.py takes them, from labels such as "age+sex+fd";
# "none" for none.
covariate_names <- function(label) {
  if (identical(label, "none")) {
    return(character())
  }
  strsplit(label, "+", fixed = TRUE)[[1]]
}

# python/lrr.py's check() (its predictions against fracridge's on simulated
# data), and that the design above matches python/lrr.py's. The fits wait for
# it.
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

# The participants whose connectivity the models read: the model pool's, in
# the order of load_pool() in python/lrr.py.
pool_subs <- function(model_pool) {
  sort(model_pool$sub[model_pool$in_low | model_pool$in_high])
}

# One participant's connectivity at each of FC_LENGTHS, written to FC_DIR.
# Returns the files with their MD5 checksums, which gram_matrix() checks, so
# that targets tracks the files without storing them.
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

# The Gram matrix (participants x participants) of the connectivity at
# `seconds` of data, with rows and columns in the order of `subs`.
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

# Runs `f` with the pool in a temporary parquet file, which it receives with
# the temporary folder.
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

# One motion group's fits (`low`: the low-motion group) for the outer splits
# `iters`, from a Gram matrix of gram_matrix(). Returns the scores and, if
# `predictions`, the test-set predictions.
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

# Rows of the fits' scores or predictions (`part`), over branches of fit_lrr().
bind_lrr <- function(fits, part) {
  dplyr::bind_rows(purrr::map(fits, part))
}

# Branch `task` of the permutation test: permutations task, task + n_tasks,
# ..., from the Gram matrix of gram_matrix() at MAIN_LENGTH.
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
