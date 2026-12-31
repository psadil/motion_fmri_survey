# Motion groups in the ABCD: three contrasts of the baseline session's rest
# runs (python/abcc_lrr.py), fit with the HCPYA models (python/lrr.py) to the
# runs' connectivity (python/abcc_fc.py), and the same contrasts in Year 2
# (abcc_year2()). Only runs that XCP-D processed have connectivity
# (abcc_xcpd_rest_runs()).
#
# - c1: children in the bottom and top thirds of mean FD over rest runs 1 and
#   2, within each site;
# - c2: each child's cleanest and noisiest rest run, among children with at
#   least ABCC_C2_RUNS rest runs, with as many noisiest runs after the cleanest
#   as before for each distance between them;
# - c3: children in the bottom and top thirds of mean FD over the session's
#   task runs, within each site, matched one to one on one rest run's FD
#   (within ABCC_CALIPER mm) and position, and on site.
#
# Every function that calls Python takes the scripts it runs (file targets)
# and py_env, so that a change to either reruns the target.

ABCC_SESSION <- "Baseline"
ABCC_SEED <- 2026L

# Tables read besides the survey's (ABCC_PHENOTYPE)
ABCC_MODEL_TABLES <- c(
  "ab_g_dyn",
  "mh_p_cbcl",
  "mh_p_gbi",
  "nc_y_lmt",
  "nc_y_nihtb",
  "nc_y_ravlt",
  "nc_y_wisc"
)

ABCC_DESIGN_COLUMNS <- tibble::tribble(
  ~name    , ~table     , ~column                    ,
  "site"   , "ab_g_dyn" , "ab_g_dyn__design_site"    ,
  "family" , "ab_g_stc" , "ab_g_stc__design_id__fam"
)

# NIH Toolbox uncorrected scores, RAVLT, WISC-V matrix reasoning, Little Man
# Task efficiency and accuracy, CBCL raw scores, and the mania score of the
# parents' General Behavior Inventory.
ABCC_MEASURES <- tibble::tribble(
  ~measure          , ~domain     , ~table       , ~column                                ,
  "picvocab"        , "cognition" , "nc_y_nihtb" , "nc_y_nihtb__picvcb__uncor_score"      ,
  "flanker"         , "cognition" , "nc_y_nihtb" , "nc_y_nihtb__flnkr__uncor_score"       ,
  "list"            , "cognition" , "nc_y_nihtb" , "nc_y_nihtb__lswmt__uncor_score"       ,
  "cardsort"        , "cognition" , "nc_y_nihtb" , "nc_y_nihtb__crdst__uncor_score"       ,
  "pattern"         , "cognition" , "nc_y_nihtb" , "nc_y_nihtb__pttcp__uncor_score"       ,
  "picture"         , "cognition" , "nc_y_nihtb" , "nc_y_nihtb__picsq__uncor_score"       ,
  "reading"         , "cognition" , "nc_y_nihtb" , "nc_y_nihtb__readr__uncor_score"       ,
  "cryst"           , "cognition" , "nc_y_nihtb" , "nc_y_nihtb__comp__cryst__uncor_score" ,
  "fluid"           , "cognition" , "nc_y_nihtb" , "nc_y_nihtb__comp__fluid__uncor_score" ,
  "total"           , "cognition" , "nc_y_nihtb" , "nc_y_nihtb__comp__tot__uncor_score"   ,
  "ravlt_short"     , "cognition" , "nc_y_ravlt" , "nc_y_ravlt__trial6__sd__crct_count"   ,
  "ravlt_long"      , "cognition" , "nc_y_ravlt" , "nc_y_ravlt__trial7__ld__crct_count"   ,
  "matrix"          , "cognition" , "nc_y_wisc"  , "nc_y_wisc__raw_score"                 ,
  "lmt_efficiency"  , "cognition" , "nc_y_lmt"   , "nc_y_lmt_effncy"                      ,
  "lmt_accuracy"    , "cognition" , "nc_y_lmt"   , "nc_y_lmt__crct_acc"                   ,
  "cbcl_anxdep"     , "cbcl"      , "mh_p_cbcl"  , "mh_p_cbcl__synd__anxdep_sum"          ,
  "cbcl_withdep"    , "cbcl"      , "mh_p_cbcl"  , "mh_p_cbcl__synd__wthdep_sum"          ,
  "cbcl_somatic"    , "cbcl"      , "mh_p_cbcl"  , "mh_p_cbcl__synd__som_sum"             ,
  "cbcl_social"     , "cbcl"      , "mh_p_cbcl"  , "mh_p_cbcl__synd__soc_sum"             ,
  "cbcl_thought"    , "cbcl"      , "mh_p_cbcl"  , "mh_p_cbcl__synd__tho_sum"             ,
  "cbcl_attention"  , "cbcl"      , "mh_p_cbcl"  , "mh_p_cbcl__synd__attn_sum"            ,
  "cbcl_rulebreak"  , "cbcl"      , "mh_p_cbcl"  , "mh_p_cbcl__synd__rule_sum"            ,
  "cbcl_aggressive" , "cbcl"      , "mh_p_cbcl"  , "mh_p_cbcl__synd__aggr_sum"            ,
  "cbcl_internal"   , "cbcl"      , "mh_p_cbcl"  , "mh_p_cbcl__synd__int_sum"             ,
  "cbcl_external"   , "cbcl"      , "mh_p_cbcl"  , "mh_p_cbcl__synd__ext_sum"             ,
  "cbcl_total"      , "cbcl"      , "mh_p_cbcl"  , "mh_p_cbcl_sum"                        ,
  "mania"           , "gbi"       , "mh_p_gbi"   , "mh_p_gbi_sum"
)

# The positive control: motion in the session's task runs, fit only in c2 (must
# match CONTROL_MEASURES in python/abcc_lrr.py).
ABCC_CONTROL <- "fd_task"

# The phenotypes that the results average over, those that Ooi et al. (2025)
# kept for the ABCD. get_key_measures() (R/cost.R) has their HCP phenotypes.
ABCC_OUTCOMES <- c(
  "picvocab",
  "list",
  "cardsort",
  "picture",
  "reading",
  "cryst",
  "fluid",
  "total",
  "ravlt_short",
  "ravlt_long",
  "matrix",
  "lmt_accuracy",
  "cbcl_social",
  "cbcl_attention",
  "cbcl_rulebreak",
  "mania"
)

# Connectivity: each run's parcel time series from XCP-D, Gordon's 333
# cortical parcels and the HCP atlas's 19 subcortical structures side by
# side. The series hold every volume, with XCP-D's interpolated values at the
# volumes it censored (filtered FD above 0.3 mm); connectivity uses all of
# them ("all") or only the uncensored ones ("uncensored", optionally the first
# ABCC_N_KEEP of them). Runs that miss a parcel are left out, and parcels
# missing from more than ABCC_PARCEL_MISSING of runs are left out instead.
ABCC_ATLASES <- c("Gordon", "HCP")
ABCC_TIMESERIES <- paste0(
  "_space-fsLR_seg-",
  ABCC_ATLASES,
  "_stat-mean_timeseries.tsv"
)
ABCC_OUTLIERS <- "_outliers.tsv"
ABCC_VOLUMES <- "all"
ABCC_N_KEEP <- NULL
ABCC_PARCEL_MISSING <- 0.01
ABCC_FC_DIR <- "data/abcc_fc"
ABCC_FC_CHUNK <- 500L
ABCC_GRAM_RUNS <- "data/abcc/gram_runs.npy"

ABCC_C2_RUNS <- 2L
ABCC_CALIPER <- 0.005

# The smallest training set to fit. With fewer children, a training set can come
# from too few sites for the inner folds.
ABCC_MIN_TRAIN <- 50L

# Fits: outer splits, in chunks of ABCC_CHUNK per task; permutations refit
# splits 0 to ABCC_PERM_SPLITS - 1, ABCC_PERM_BLOCK permutations per task.
# Must match N_OUTER and N_INNER in python/abcc_lrr.py.
ABCC_SPLITS <- 0:19
ABCC_CHUNK <- 5L
ABCC_N_OUTER <- 5L
ABCC_N_INNER <- 5L
ABCC_PERM_SEED <- 2026L
ABCC_PERM_SPLITS <- 5L
ABCC_PERM_BLOCK <- 5L

ABCC_ADJUSTMENTS <- tibble::tibble(
  adjustment = c("none", "fd", "fdconn", "control"),
  covariates = c("age+sex", "age+sex+fd", "age+sex", "age+sex"),
  feature_covariates = c("none", "none", "fd", "none"),
  measures = c("phenotypes", "phenotypes", "phenotypes", ABCC_CONTROL)
)

ABCC_CONTRASTS <- tibble::tibble(
  contrast = c("c1", "c2", "c3"),
  adjustments = c("none+fd+fdconn", "none+fd+fdconn+control", "none")
)

# Year 2: the same functions, run with its session, its output folder and, for
# its children, the measures given in Year 2 (choose_abcc_measures()) in place
# of the constants above.
ABCC_YEAR2_DIR <- "data/abcc_year2"

abcc_year2 <- function(code, ...) {
  rlang::with_bindings(
    code,
    ABCC_SESSION = "Year2",
    ABCC_FC_DIR = file.path(ABCC_YEAR2_DIR, "fc"),
    ABCC_GRAM_RUNS = file.path(ABCC_YEAR2_DIR, "gram_runs.npy"),
    ...,
    .env = globalenv()
  )
}

# A measure was not given at a session if at most the first of these shares of
# the session's children have it, and was given if at least the second do.
ABCC_GIVEN <- c(0.05, 0.75)

# Read when a target runs, so that the settings are not part of what targets
# tracks: SURVEY_ABCC_PILOT children at random (0, all of them), and
# SURVEY_ABCC_PERMUTATIONS permutations.
abcc_pilot_size <- function() {
  as.integer(survey_setting("SURVEY_ABCC_PILOT", "0"))
}

abcc_n_perm <- function() {
  as.integer(survey_setting("SURVEY_ABCC_PERMUTATIONS", "1000"))
}

# Blocks of permutations 0 to n_perm, so that more permutations add blocks
# and leave the earlier ones as they are.
make_abcc_perm_blocks <- function(n_perm, size = ABCC_PERM_BLOCK) {
  perms <- 0:n_perm
  unname(split(perms, perms %/% size))
}

abcc_adjustment_rows <- function(adjustments) {
  wanted <- strsplit(adjustments, "+", fixed = TRUE)[[1]]
  stopifnot(all(wanted %in% ABCC_ADJUSTMENTS$adjustment))
  dplyr::filter(ABCC_ADJUSTMENTS, adjustment %in% wanted)
}

abcc_measure_list <- function(label) {
  if (identical(label, "phenotypes")) {
    return(NULL)
  }
  as.list(strsplit(label, "+", fixed = TRUE)[[1]])
}

abcc_key <- function(sub, runs) {
  paste0(sub, ":", runs)
}

# Children and runs ---------------------------------------------------------

abcc_model_table_files <- function(root) {
  file.path(root, "rawdata", "phenotype", paste0(ABCC_MODEL_TABLES, ".parquet"))
}

abcc_table_file <- function(tables, table) {
  file_named(tables, paste0(table, ".parquet"))
}

# One row per child: the session's row of a per-session table.
read_abcc_columns <- function(path, columns) {
  d <- read_abcd_phenotype(path)
  missing <- setdiff(columns, colnames(d))
  if (length(missing) > 0) {
    stop(
      basename(path),
      " lacks columns ",
      paste(missing, collapse = ", "),
      call. = FALSE
    )
  }
  per_session <- "ses" %in% colnames(d)
  d <- dplyr::select(
    d,
    dplyr::all_of(c("sub", if (per_session) "ses", columns))
  )
  if (per_session) {
    d <- dplyr::filter(d, ses == ABCC_SESSION)
  }
  d <- dplyr::collect(d) |> dplyr::select(-tidyselect::any_of("ses"))
  if (anyDuplicated(d$sub)) {
    stop(basename(path), " has several rows per child", call. = FALSE)
  }
  d
}

get_abcc_design <- function(tables) {
  purrr::map(split(ABCC_DESIGN_COLUMNS, ABCC_DESIGN_COLUMNS$table), \(cols) {
    read_abcc_columns(abcc_table_file(tables, cols$table[[1]]), cols$column) |>
      dplyr::rename_with(\(x) cols$name[match(x, cols$column)], cols$column)
  }) |>
    purrr::reduce(dplyr::full_join, by = "sub") |>
    dplyr::mutate(dplyr::across(c(site, family), as.character))
}

get_abcc_measures <- function(tables) {
  purrr::map(split(ABCC_MEASURES, ABCC_MEASURES$table), \(cols) {
    read_abcc_columns(abcc_table_file(tables, cols$table[[1]]), cols$column) |>
      dplyr::rename_with(
        \(x) paste0("y_", cols$measure[match(x, cols$column)]),
        cols$column
      )
  }) |>
    purrr::reduce(dplyr::full_join, by = "sub") |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("y_"), as.numeric)) |>
    dplyr::select(sub, dplyr::all_of(paste0("y_", ABCC_MEASURES$measure)))
}

abcc_session_runs <- function(by_run) {
  by_run |>
    dplyr::filter(dataset == "abcd", !filtered, ses == ABCC_SESSION) |>
    dplyr::transmute(sub, task, run = as.integer(as.character(scan)), fd = loc)
}

# The session's rest runs that can have connectivity: by_run has every run that
# fMRIPrep processed, but XCP-D wrote no time series for those with too little
# low-motion data (R/ingest_manifests.R). manifest lists the runs XCP-D
# processed.
abcc_xcpd_rest_runs <- function(by_run, manifest) {
  processed <- dplyr::filter(manifest, task == "rest", ses == ABCC_SESSION)
  abcc_session_runs(by_run) |>
    dplyr::filter(task == "rest") |>
    dplyr::semi_join(processed, by = c("sub", "run"))
}

# The share of the session's children with a processed rest run who have each
# measure.
get_abcc_measure_shares <- function(by_run, manifest, tables) {
  abcc_xcpd_rest_runs(by_run, manifest) |>
    dplyr::distinct(sub) |>
    dplyr::left_join(get_abcc_measures(tables), by = "sub") |>
    dplyr::summarise(
      n_children = dplyr::n(),
      dplyr::across(dplyr::starts_with("y_"), \(x) mean(!is.na(x)))
    ) |>
    tidyr::pivot_longer(
      dplyr::starts_with("y_"),
      names_to = "measure",
      names_prefix = "y_",
      values_to = "share"
    )
}

# The measures given at the session. Children need every one of them
# (get_abcc_children()), so this stops at a measure that many children have
# and many lack: using it costs children, and leaving it out costs a measure.
choose_abcc_measures <- function(shares, limits = ABCC_GIVEN) {
  unclear <- dplyr::filter(shares, share > limits[[1]], share < limits[[2]])
  if (nrow(unclear) > 0) {
    stop(
      "Some measures are missing for too many children to use without a ",
      "decision (share of children who have each): ",
      paste0(unclear$measure, " ", round(unclear$share, 2), collapse = ", "),
      call. = FALSE
    )
  }
  dplyr::filter(
    ABCC_MEASURES,
    measure %in% shares$measure[shares$share >= limits[[2]]]
  )
}

# Children of the session with a rest run that XCP-D processed, whose rest runs
# pass ABCD's recommended rest QC (get_abcd_excl_rest()), with every measure,
# age, sex, site and family; one per family, at random; with SURVEY_ABCC_PILOT,
# that many of them at random. fd_rest is the mean of the rest runs' mean FD,
# fd_task that of the task runs (missing without task runs), over every run,
# so that the runs XCP-D skipped count toward how much a child moves.
get_abcc_children <- function(
  by_run,
  manifest,
  abcd_demographics,
  tables,
  phenotypes,
  pilot = 0L
) {
  runs <- abcc_session_runs(by_run)
  failed <- get_abcd_excl_rest(phenotypes) |>
    dplyr::filter(ses == ABCC_SESSION) |>
    dplyr::distinct(sub)
  rest <- runs |>
    dplyr::filter(task == "rest") |>
    dplyr::semi_join(abcc_xcpd_rest_runs(by_run, manifest), by = "sub") |>
    dplyr::anti_join(failed, by = "sub") |>
    dplyr::summarise(fd_rest = mean(fd), n_rest = dplyr::n(), .by = sub)
  task_fd <- runs |>
    dplyr::filter(task != "rest") |>
    dplyr::summarise(fd_task = mean(fd), n_task = dplyr::n(), .by = sub)
  demographics <- abcd_demographics |>
    dplyr::filter(ses == ABCC_SESSION) |>
    dplyr::transmute(
      sub,
      age,
      sex = dplyr::recode_values(
        sex,
        "Female" ~ "F",
        "Male" ~ "M",
        default = NA_character_
      )
    )
  children <- rest |>
    dplyr::inner_join(demographics, by = "sub") |>
    dplyr::inner_join(get_abcc_design(tables), by = "sub") |>
    dplyr::inner_join(get_abcc_measures(tables), by = "sub") |>
    dplyr::left_join(task_fd, by = "sub") |>
    dplyr::filter(dplyr::if_all(
      c(age, sex, site, family, dplyr::starts_with("y_")),
      \(x) !is.na(x)
    )) |>
    dplyr::arrange(sub)
  set.seed(ABCC_SEED)
  children <- dplyr::slice_sample(children, n = 1, by = family)
  if (pilot > 0L) {
    children <- dplyr::slice_sample(children, n = min(pilot, nrow(children)))
  }
  dplyr::arrange(children, sub)
}

get_abcc_rest_runs <- function(by_run, manifest, children) {
  abcc_xcpd_rest_runs(by_run, manifest) |>
    dplyr::semi_join(children, by = "sub") |>
    dplyr::transmute(key = abcc_key(sub, run), sub, run, fd) |>
    dplyr::arrange(key)
}

# Connectivity --------------------------------------------------------------

# The XCP-D files of each rest run, next to its motion file: timeseries
# lists one file per atlas.
make_abcc_fc_runs <- function(manifest, rest_runs) {
  runs <- manifest |> dplyr::filter(task == "rest", ses == ABCC_SESSION)
  stopifnot(all(grepl("_motion\\.tsv$", runs$path)))
  # The manifest's paths have names, and a named list reaches Python as a dict.
  runs <- runs |>
    dplyr::mutate(stem = sub("_motion\\.tsv$", "", unname(path))) |>
    dplyr::transmute(
      key = abcc_key(sub, run),
      sub,
      run,
      timeseries = lapply(stem, paste0, ABCC_TIMESERIES),
      outliers = paste0(stem, ABCC_OUTLIERS)
    ) |>
    dplyr::semi_join(rest_runs, by = "key") |>
    dplyr::arrange(key)
  if (nrow(runs) != nrow(rest_runs)) {
    stop(
      nrow(rest_runs) - nrow(runs),
      " rest runs are not in the ABCC manifest.",
      call. = FALSE
    )
  }
  runs
}

split_abcc_fc_runs <- function(fc_runs, size = ABCC_FC_CHUNK) {
  unname(split(fc_runs, (seq_len(nrow(fc_runs)) - 1L) %/% size))
}

# Writes one chunk file of connectivity (outside the store, like
# participant_fc() in R/models.R) and returns its MD5 checksum with each
# run's row in it.
abcc_chunk_fc <- function(chunk, fc_py, py_env) {
  force(fc_py)
  force(py_env)
  missing <- !file.exists(unlist(chunk$timeseries))
  if (any(missing)) {
    stop(
      sum(missing),
      " of ",
      length(missing),
      " time series files (",
      paste0("*", ABCC_TIMESERIES, collapse = ", "),
      ") are missing.",
      call. = FALSE
    )
  }
  dst <- file.path(
    ABCC_FC_DIR,
    paste0("chunk-", rlang::hash(chunk$key), ".npy")
  )
  meta <- models_module("abcc_fc")$chunk_connectivity(
    lapply(chunk$timeseries, as.list),
    as.list(chunk$outliers),
    dst,
    ABCC_VOLUMES,
    ABCC_N_KEEP
  )
  tmp <- tempfile(fileext = ".parquet")
  on.exit(unlink(tmp), add = TRUE)
  meta$write_parquet(tmp)
  meta <- read_output(tmp)
  tibble::tibble(
    key = chunk$key,
    sub = chunk$sub,
    run = chunk$run,
    chunk = dst,
    row = meta$row,
    n_volumes = meta$n_volumes,
    n_used = meta$n_used,
    bad_parcels = meta$bad_parcels,
    n_parcels = meta$n_parcels,
    md5 = unname(tools::md5sum(dst))
  )
}

choose_abcc_parcels <- function(fc, max_missing = ABCC_PARCEL_MISSING) {
  ok <- dplyr::filter(fc, !is.na(n_used))
  n_parcels <- unique(ok$n_parcels)
  if (length(n_parcels) != 1L) {
    stop("The runs differ in their number of parcels.", call. = FALSE)
  }
  bad <- lapply(strsplit(ok$bad_parcels, ";", fixed = TRUE), as.integer)
  missing <- tabulate(unlist(bad) + 1L, nbins = n_parcels) / nrow(ok)
  keep <- which(missing <= max_missing) - 1L
  usable <- vapply(bad, \(b) !any(b %in% keep), logical(1))
  list(
    n_parcels = n_parcels,
    keep = keep,
    missing = missing,
    runs = ok$key[usable],
    n_runs = nrow(fc),
    n_too_short = sum(is.na(fc$n_used)),
    n_missing_parcels = sum(!usable)
  )
}

abcc_usable_runs <- function(rest_runs, parcels) {
  dplyr::filter(rest_runs, key %in% parcels$runs)
}

abcc_check_files <- function(paths, md5, what, target) {
  changed <- unname(tools::md5sum(paths)) != md5
  if (anyNA(changed) || any(changed)) {
    stop(
      sum(is.na(changed) | changed),
      " ",
      what,
      " are missing or changed since target ",
      target,
      " wrote them; rerun it with targets::tar_invalidate(",
      target,
      ").",
      call. = FALSE
    )
  }
}

# The Gram matrix of the usable runs' connectivity, rows in the order of
# their keys, written outside the store; returns the keys and its checksum.
abcc_run_gram <- function(fc, parcels, fc_py, py_env) {
  force(fc_py)
  force(py_env)
  runs <- fc |> dplyr::filter(key %in% parcels$runs) |> dplyr::arrange(key)
  chunks <- dplyr::distinct(runs, chunk, md5)
  abcc_check_files(chunks$chunk, chunks$md5, "connectivity files", "abcc_fc")
  models_module("abcc_fc")$run_gram(
    as.list(runs$chunk),
    as.list(runs$row),
    as.list(parcels$keep),
    as.integer(parcels$n_parcels),
    ABCC_GRAM_RUNS
  )
  list(
    keys = runs$key,
    path = ABCC_GRAM_RUNS,
    md5 = unname(tools::md5sum(ABCC_GRAM_RUNS))
  )
}

# Each unit's connectivity is its runs' average, weighted by the volumes
# each contributes. The Gram matrix of the units is written outside the
# store, next to the runs'; returns the keys of its rows and its checksum.
abcc_unit_gram <- function(units, fc, gram_runs, fc_py, py_env) {
  force(fc_py)
  force(py_env)
  abcc_check_files(
    gram_runs$path,
    gram_runs$md5,
    "run Gram matrix",
    "abcc_gram_runs"
  )
  weights <- units |>
    dplyr::select(unit, sub, runs) |>
    tidyr::separate_longer_delim(runs, ";") |>
    dplyr::mutate(key = abcc_key(sub, as.integer(runs))) |>
    dplyr::left_join(dplyr::select(fc, key, n_used), by = "key") |>
    dplyr::mutate(
      weight = n_used / sum(n_used),
      row = match(key, gram_runs$keys) - 1L,
      .by = unit
    )
  if (anyNA(weights$row) || anyNA(weights$weight)) {
    stop("Some units' runs are not in the run Gram matrix.", call. = FALSE)
  }
  contrast <- units$contrast[[1]]
  dst <- file.path(dirname(gram_runs$path), paste0("gram_", contrast, ".npy"))
  models_module("abcc_fc")$write_unit_gram(
    gram_runs$path,
    weights$unit,
    weights$row,
    weights$weight,
    nrow(units),
    dst
  )
  list(
    contrast = contrast,
    keys = units$key,
    path = dst,
    md5 = unname(tools::md5sum(dst))
  )
}

abcc_gram_file <- function(gram) {
  abcc_check_files(
    gram$path,
    gram$md5,
    "unit Gram matrix",
    paste0("abcc_gram_", gram$contrast)
  )
  gram$path
}

# Contrasts -----------------------------------------------------------------

# Same rule as site_thirds() in python/abcc_lrr.py: ranks by fd within each
# site, ties broken by ID in C-locale order; a site of n children contributes
# n %/% 3 to each third.
abcc_site_thirds <- function(fd, sub, site) {
  low <- high <- logical(length(fd))
  for (s in unique(site)) {
    idx <- which(site == s)
    ord <- idx[order(fd[idx], sub[idx], method = "radix")]
    n <- length(idx) %/% 3L
    low[utils::head(ord, n)] <- TRUE
    high[utils::tail(ord, n)] <- TRUE
  }
  list(low = low, high = high)
}

abcc_c1_units <- function(children, runs) {
  first_two <- runs |>
    dplyr::filter(run %in% c(1L, 2L)) |>
    dplyr::summarise(n = dplyr::n(), fd = mean(fd), .by = sub) |>
    dplyr::filter(n == 2L)
  units <- children |>
    dplyr::select(sub, site) |>
    dplyr::inner_join(first_two, by = "sub")
  thirds <- abcc_site_thirds(units$fd, units$sub, units$site)
  units |>
    dplyr::transmute(
      sub,
      site,
      block = sub,
      runs = "1;2",
      fd,
      group_fd = fd,
      in_low = thirds$low,
      in_high = thirds$high
    )
}

# For each distance between the cleanest and noisiest runs, as many children
# whose noisiest run comes later as earlier, drawn at random.
abcc_balance_positions <- function(ends, seed = ABCC_SEED) {
  set.seed(seed)
  ends |>
    dplyr::arrange(sub) |>
    dplyr::mutate(distance = abs(noisy - clean), later = noisy > clean) |>
    dplyr::group_by(distance) |>
    dplyr::group_modify(\(d, key) {
      n <- min(sum(d$later), sum(!d$later))
      dplyr::bind_rows(
        dplyr::slice_sample(dplyr::filter(d, later), n = n),
        dplyr::slice_sample(dplyr::filter(d, !later), n = n)
      )
    }) |>
    dplyr::ungroup() |>
    dplyr::select(-distance, -later)
}

abcc_c2_units <- function(children, runs, n_runs = ABCC_C2_RUNS) {
  eligible <- runs |>
    dplyr::semi_join(children, by = "sub") |>
    dplyr::filter(dplyr::n() >= n_runs, .by = sub)
  ends <- eligible |>
    dplyr::summarise(
      clean = run[which.min(fd)],
      noisy = run[which.max(fd)],
      .by = sub
    ) |>
    dplyr::filter(clean != noisy) |>
    abcc_balance_positions()
  dplyr::bind_rows(
    dplyr::transmute(ends, sub, run = clean, in_low = TRUE, in_high = FALSE),
    dplyr::transmute(ends, sub, run = noisy, in_low = FALSE, in_high = TRUE)
  ) |>
    dplyr::inner_join(
      dplyr::select(eligible, sub, run, fd),
      by = c("sub", "run")
    ) |>
    dplyr::inner_join(dplyr::select(children, sub, site), by = "sub") |>
    dplyr::transmute(
      sub,
      site,
      block = sub,
      runs = as.character(run),
      fd,
      group_fd = fd,
      in_low,
      in_high
    )
}

abcc_c3_units <- function(children, runs, caliper = ABCC_CALIPER) {
  kids <- dplyr::filter(children, !is.na(fd_task))
  thirds <- abcc_site_thirds(kids$fd_task, kids$sub, kids$site)
  kids <- kids |>
    dplyr::mutate(
      high = dplyr::case_when(thirds$high ~ TRUE, thirds$low ~ FALSE)
    ) |>
    dplyr::filter(!is.na(high))
  candidates <- runs |>
    dplyr::inner_join(dplyr::select(kids, sub, site, high, fd_task), by = "sub")
  matched <- models_module("abcc_lrr")$match_runs(
    candidates$site,
    candidates$sub,
    candidates$high,
    candidates$run,
    candidates$fd,
    caliper
  )
  low <- candidates[as.integer(matched[[1]]) + 1L, ]
  high <- candidates[as.integer(matched[[2]]) + 1L, ]
  pair <- sprintf("pair%05d", seq_len(nrow(low)))
  dplyr::bind_rows(
    dplyr::mutate(low, block = pair, in_low = TRUE, in_high = FALSE),
    dplyr::mutate(high, block = pair, in_low = FALSE, in_high = TRUE)
  ) |>
    dplyr::transmute(
      sub,
      site,
      block,
      runs = as.character(run),
      fd,
      group_fd = fd_task,
      in_low,
      in_high
    )
}

# The contrast's units, numbered in the order of the rows of its Gram matrix,
# with the covariates and measures (y_*). The control, y_fd_task, is the log of
# fd_task, because a few children move far more than the rest.
make_abcc_units <- function(contrast, children, runs, abcc_py, py_env) {
  force(abcc_py)
  force(py_env)
  units <- switch(
    contrast,
    c1 = abcc_c1_units(children, runs),
    c2 = abcc_c2_units(children, runs),
    c3 = abcc_c3_units(children, runs),
    stop("Unknown contrast ", contrast, call. = FALSE)
  )
  units |>
    dplyr::arrange(block, in_high) |>
    dplyr::mutate(
      contrast = contrast,
      unit = dplyr::row_number() - 1L,
      key = abcc_key(sub, runs)
    ) |>
    dplyr::left_join(
      children |>
        dplyr::transmute(
          sub,
          age,
          sex,
          dplyr::across(dplyr::starts_with("y_")),
          y_fd_task = log(fd_task)
        ),
      by = "sub"
    ) |>
    dplyr::select(
      contrast,
      unit,
      key,
      sub,
      site,
      block,
      runs,
      fd,
      group_fd,
      in_low,
      in_high,
      age,
      sex,
      dplyr::starts_with("y_")
    )
}

# One training size for every contrast and set of measures: the largest that
# all of their outer folds allow, rounded down. Stops below ABCC_MIN_TRAIN.
choose_abcc_n_train <- function(units, abcc_py, py_env) {
  force(abcc_py)
  force(py_env)
  abcc <- models_module("abcc_lrr")
  limits <- purrr::imap(units, \(u, contrast) {
    sets <- unique(
      abcc_adjustment_rows(ABCC_CONTRASTS$adjustments[
        ABCC_CONTRASTS$contrast == contrast
      ])$measures
    )
    with_pool_file(u, \(src, work) {
      vapply(
        sets,
        \(m) {
          as.integer(abcc$max_n_train(
            src,
            contrast,
            length(ABCC_SPLITS),
            ABCC_N_OUTER,
            abcc_measure_list(m)
          ))
        },
        integer(1)
      )
    })
  })
  smallest <- min(unlist(limits))
  if (smallest < ABCC_MIN_TRAIN) {
    stop(
      "The smallest contrast leaves ",
      smallest,
      " children to train on, fewer than ",
      ABCC_MIN_TRAIN,
      ": too few children. A pilot needs about 1,000 (SURVEY_ABCC_PILOT).",
      call. = FALSE
    )
  }
  step <- if (smallest >= 500L) 50L else 10L
  list(n_train = as.integer(smallest %/% step * step), limits = limits)
}

# Fits ----------------------------------------------------------------------

check_abcc_models <- function(abcc_py, fc_py, lrr_py, py_env) {
  force(abcc_py)
  force(fc_py)
  force(lrr_py)
  force(py_env)
  abcc <- models_module("abcc_lrr")
  stopifnot(
    identical(as.integer(abcc$N_OUTER), ABCC_N_OUTER),
    identical(as.integer(abcc$N_INNER), ABCC_N_INNER),
    identical(unlist(abcc$CONTROL_MEASURES), ABCC_CONTROL)
  )
  abcc$check()
  models_module("abcc_fc")$check()
  TRUE
}

fit_abcc <- function(
  gram,
  units,
  adjust,
  iters,
  n_train,
  abcc_py,
  lrr_py,
  py_env,
  checked
) {
  force(abcc_py)
  force(lrr_py)
  force(py_env)
  stopifnot(isTRUE(checked), nrow(adjust) == 1L)
  with_pool_file(units, \(units_src, work) {
    scores_dst <- file.path(work, "scores.parquet")
    pooled_dst <- file.path(work, "pooled.parquet")
    models_module("abcc_lrr")$fit_contrast(
      K = abcc_gram_file(gram),
      keys = as.list(gram$keys),
      units_src = units_src,
      contrast = gram$contrast,
      iters = as.list(as.integer(iters)),
      n_train = n_train$n_train,
      scores_dst = scores_dst,
      pooled_dst = pooled_dst,
      n_outer = ABCC_N_OUTER,
      n_inner = ABCC_N_INNER,
      covariates = as.list(covariate_names(adjust$covariates)),
      feature_covariates = as.list(covariate_names(adjust$feature_covariates)),
      measures = abcc_measure_list(adjust$measures)
    )
    list(
      scores = dplyr::mutate(
        read_output(scores_dst),
        adjustment = adjust$adjustment
      ),
      pooled = dplyr::mutate(
        read_output(pooled_dst),
        adjustment = adjust$adjustment
      )
    )
  })
}

run_abcc_permutations <- function(
  gram,
  units,
  adjust,
  perms,
  n_train,
  abcc_py,
  lrr_py,
  py_env,
  checked
) {
  force(abcc_py)
  force(lrr_py)
  force(py_env)
  stopifnot(
    isTRUE(checked),
    nrow(adjust) == 1L,
    adjust$measures == "phenotypes"
  )
  with_pool_file(units, \(units_src, work) {
    dst <- file.path(work, "permutations.parquet")
    models_module("abcc_lrr")$run_perms(
      perms = as.list(as.integer(perms)),
      K = abcc_gram_file(gram),
      keys = as.list(gram$keys),
      units_src = units_src,
      contrast = gram$contrast,
      dst = dst,
      n_train = n_train$n_train,
      seed = ABCC_PERM_SEED,
      splits = ABCC_PERM_SPLITS,
      n_outer = ABCC_N_OUTER,
      n_inner = ABCC_N_INNER,
      covariates = as.list(covariate_names(adjust$covariates)),
      feature_covariates = as.list(covariate_names(adjust$feature_covariates))
    )
    dplyr::mutate(read_output(dst), adjustment = adjust$adjustment)
  })
}

bind_abcc <- function(fits, part) {
  dplyr::bind_rows(purrr::map(purrr::list_flatten(fits), part))
}

# Summaries -----------------------------------------------------------------

# A table's rows for the outcomes and the control.
abcc_outcomes <- function(d) {
  dplyr::filter(d, measure %in% c(ABCC_OUTCOMES, ABCC_CONTROL))
}

# From each phenotype's accuracy in the four cells (training group x test
# group, Fisher z): the gap between the groups' own accuracies, and its two
# halves, the difference between the models on the same test units (model)
# and between the test units for the same model (test).
abcc_cell_effects <- function(d, prefix) {
  z <- function(cell) d[[paste0(prefix, "_", cell)]]
  ll <- z("low_low")
  lh <- z("low_high")
  hl <- z("high_low")
  hh <- z("high_high")
  tibble::tibble(
    gap = hh - ll,
    model = ((hl - ll) + (hh - lh)) / 2,
    test = ((lh - ll) + (hh - hl)) / 2
  )
}

summarise_abcc_fits <- function(scores, pooled) {
  by_measure <- scores |>
    dplyr::summarise(
      z = mean(atanh(r)),
      z_fd = mean(atanh(r_fd)),
      frac_at_edge = mean(frac %in% range(frac)),
      n_train = min(n_train),
      n_test = mean(n_test),
      .by = c(contrast, adjustment, measure, train, test)
    )
  cells <- by_measure |>
    dplyr::summarise(
      z = mean(z),
      z_fd = mean(z_fd),
      .by = c(contrast, adjustment, train, test)
    )
  wide <- by_measure |>
    dplyr::mutate(cell = paste(train, test, sep = "_")) |>
    tidyr::pivot_wider(
      id_cols = c(contrast, adjustment, measure),
      names_from = cell,
      values_from = z,
      names_prefix = "z_"
    )
  effects_by_measure <- dplyr::bind_cols(
    dplyr::select(wide, contrast, adjustment, measure),
    abcc_cell_effects(wide, "z")
  ) |>
    tidyr::pivot_longer(
      c(gap, model, test),
      names_to = "statistic",
      values_to = "difference"
    )
  effects <- effects_by_measure |>
    dplyr::summarise(
      estimate = mean(difference),
      n_above = sum(difference > 0),
      n_measures = dplyr::n(),
      .by = c(contrast, adjustment, statistic)
    )
  pooled <- pooled |>
    dplyr::summarise(
      z_pool = mean(atanh(r_pool)),
      sd_true = mean(sd_true),
      .by = c(contrast, adjustment, measure, train, test)
    )
  list(
    by_measure = by_measure,
    cells = cells,
    effects = effects,
    effects_by_measure = effects_by_measure,
    pooled = pooled
  )
}

# Each phenotype's partial correlation with the log of the children's mean rest
# FD, given age and sex.
abcc_motion_correlations <- function(children) {
  design <- stats::model.matrix(~ age + sex, children)
  resid <- function(v) stats::lm.fit(design, v)$residuals
  fd <- resid(log(children$fd_rest))
  children |>
    tidyr::pivot_longer(
      dplyr::starts_with("y_"),
      names_to = "measure",
      names_prefix = "y_",
      values_to = "y"
    ) |>
    dplyr::summarise(r = stats::cor(fd, resid(y)), .by = measure) |>
    dplyr::mutate(abs_r = abs(r))
}

# Permutation tests of the mean over phenotypes: estimate (permutation 0),
# the null's quantiles, an interval by shifting the null, and a two-sided p.
abcc_test <- function(null, by, alpha = 0.05) {
  q <- function(x, p) {
    if (length(x) == 0) NA_real_ else stats::quantile(x, p, names = FALSE)
  }
  null |>
    dplyr::summarise(
      estimate = value[perm == 0],
      null_mean = mean(value[perm > 0]),
      null_sd = stats::sd(value[perm > 0]),
      null_low = q(value[perm > 0], alpha / 2),
      null_high = q(value[perm > 0], 1 - alpha / 2),
      conf.low = estimate - null_high,
      conf.high = estimate - null_low,
      n_exceed = sum(abs(value[perm > 0]) >= abs(estimate)),
      n_perm = sum(perm > 0),
      p.value = (1 + n_exceed) / (1 + n_perm),
      .by = dplyr::all_of(by)
    )
}

# The accuracy of random thirds (c1's permutations) against the observed
# groups'.
abcc_random_groups <- function(permutations, alpha = 0.05) {
  permutations |>
    dplyr::filter(scheme == "site") |>
    dplyr::summarise(
      low = mean(z_fold_low_low),
      high = mean(z_fold_high_high),
      .by = c(contrast, adjustment, perm)
    ) |>
    dplyr::summarise(
      observed_low = low[perm == 0],
      observed_high = high[perm == 0],
      random_mean = mean(c(low[perm > 0], high[perm > 0])),
      random_low = stats::quantile(
        c(low[perm > 0], high[perm > 0]),
        alpha / 2,
        names = FALSE
      ),
      random_high = stats::quantile(
        c(low[perm > 0], high[perm > 0]),
        1 - alpha / 2,
        names = FALSE
      ),
      low_vs_random = observed_low - random_mean,
      high_vs_random = observed_high - random_mean,
      p_low = (1 +
        sum(
          abs(c(low[perm > 0], high[perm > 0]) - random_mean) >=
            abs(low_vs_random)
        )) /
        (1 + 2 * sum(perm > 0)),
      p_high = (1 +
        sum(
          abs(c(low[perm > 0], high[perm > 0]) - random_mean) >=
            abs(high_vs_random)
        )) /
        (1 + 2 * sum(perm > 0)),
      .by = c(contrast, adjustment)
    )
}

# Tests of the gap and its halves (fold accuracies), of the gap in pooled
# accuracy with and without the high group's spread corrected to the low
# group's (correct_range_restriction(), as in summarise_permutations()), of
# each adjustment's reduction of them (the permutations are the same for
# every adjustment, so the reductions are paired), per phenotype, and of the
# signature: the correlation over phenotypes between an effect and the
# phenotype's correlation with motion.
summarise_abcc_permutations <- function(permutations, children, alpha = 0.05) {
  stats <- dplyr::bind_cols(
    dplyr::select(permutations, contrast, adjustment, perm, measure),
    abcc_cell_effects(permutations, "z_fold"),
    dplyr::transmute(
      permutations,
      gap_pool = tanh(z_pool_high_high) - tanh(z_pool_low_low),
      gap_spread = correct_range_restriction(tanh(z_pool_high_high), 1 / u) -
        tanh(z_pool_low_low)
    )
  ) |>
    tidyr::pivot_longer(
      c(gap, model, test, gap_pool, gap_spread),
      names_to = "statistic",
      values_to = "difference"
    )
  by <- c("contrast", "adjustment", "statistic")
  null <- stats |>
    dplyr::summarise(
      value = mean(difference),
      n_above = sum(difference > 0),
      .by = dplyr::all_of(c(by, "perm"))
    )
  reductions <- null |>
    dplyr::filter(adjustment != "none") |>
    dplyr::inner_join(
      null |>
        dplyr::filter(adjustment == "none") |>
        dplyr::select(contrast, statistic, perm, none = value),
      by = c("contrast", "statistic", "perm")
    ) |>
    dplyr::mutate(value = none - value)
  p_two_sided <- function(null, obs) {
    (1 + sum(abs(null) >= abs(obs))) / (1 + length(null))
  }
  by_measure <- stats |>
    dplyr::summarise(
      estimate = difference[perm == 0],
      null_sd = stats::sd(difference[perm > 0]),
      p.value = p_two_sided(difference[perm > 0], difference[perm == 0]),
      .by = dplyr::all_of(c(by, "measure"))
    )
  motion <- abcc_motion_correlations(children)
  signature <- stats |>
    dplyr::inner_join(dplyr::select(motion, measure, abs_r), by = "measure") |>
    dplyr::summarise(
      value = stats::cor(difference, abs_r),
      .by = dplyr::all_of(c(by, "perm"))
    ) |>
    abcc_test(by, alpha)
  list(
    tests = dplyr::left_join(
      abcc_test(null, by, alpha),
      null |>
        dplyr::filter(perm == 0) |>
        dplyr::select(dplyr::all_of(by), n_above),
      by = by
    ),
    reductions = abcc_test(reductions, by, alpha),
    by_measure = by_measure,
    signature = signature,
    random = abcc_random_groups(permutations, alpha),
    motion = motion,
    null = null
  )
}

# The baseline and Year 2 on equal terms: the tests of each session over the
# measures given in Year 2 (measures), and over those of each domain. The
# replication's main test is Year 2's c2 gap over the cognitive measures, in
# which the baseline's loss was concentrated.
#
# For c2, also the tests of the two sessions' average. c2's permutations swap a
# child's two runs within a session, so those of the two sessions can be
# combined. Both sessions draw them from the same seeds, so Year 2's are shifted
# by one to pair independent draws. c1 and c3 have no such average, because
# their permutations regroup the children, many of whom are in both sessions.
compare_abcc_sessions <- function(baseline, year2, measures, alpha = 0.05) {
  by <- c("contrast", "adjustment", "domain", "statistic")
  permutations <- dplyr::bind_rows(
    Baseline = baseline,
    Year2 = year2,
    .id = "session"
  ) |>
    dplyr::inner_join(dplyr::select(measures, measure, domain), by = "measure")
  permutations <- dplyr::bind_rows(
    dplyr::mutate(permutations, domain = "all"),
    permutations
  )
  null <- dplyr::bind_cols(
    dplyr::select(permutations, session, contrast, adjustment, domain, perm),
    abcc_cell_effects(permutations, "z_fold")
  ) |>
    tidyr::pivot_longer(
      c(gap, model, test),
      names_to = "statistic",
      values_to = "difference"
    ) |>
    dplyr::summarise(
      value = mean(difference),
      n_above = sum(difference > 0),
      n_measures = dplyr::n(),
      .by = dplyr::all_of(c("session", by, "perm"))
    )
  average <- null |>
    dplyr::filter(contrast == "c2") |>
    dplyr::mutate(
      perm = dplyr::if_else(
        session == "Year2" & perm > 0,
        perm %% max(perm) + 1,
        perm
      )
    ) |>
    dplyr::filter(dplyr::n() == 2L, .by = dplyr::all_of(c(by, "perm"))) |>
    dplyr::summarise(value = mean(value), .by = dplyr::all_of(c(by, "perm"))) |>
    dplyr::mutate(session = "Average")
  dplyr::bind_rows(null, average) |>
    abcc_test(c("session", by), alpha) |>
    dplyr::left_join(
      null |>
        dplyr::filter(perm == 0) |>
        dplyr::select(dplyr::all_of(c("session", by)), n_above, n_measures),
      by = c("session", by)
    )
}

summarise_abcc_design <- function(units, n_train, parcels) {
  grouped <- units |>
    purrr::map(\(u) {
      u |>
        dplyr::mutate(
          group = dplyr::case_when(in_low ~ "low", in_high ~ "high")
        ) |>
        dplyr::filter(!is.na(group))
    }) |>
    dplyr::bind_rows()
  groups <- grouped |>
    dplyr::summarise(
      n_units = dplyr::n(),
      n_children = dplyr::n_distinct(sub),
      n_sites = dplyr::n_distinct(site),
      fd = mean(fd),
      group_fd = mean(group_fd),
      age = mean(age),
      male = mean(sex == "M"),
      .by = c(contrast, group)
    )
  eligible <- units |>
    purrr::map(\(u) {
      tibble::tibble(
        contrast = u$contrast[[1]],
        n_units = nrow(u),
        n_blocks = dplyr::n_distinct(u$block)
      )
    }) |>
    dplyr::bind_rows()
  pairs <- grouped |>
    dplyr::filter(contrast %in% c("c2", "c3")) |>
    dplyr::select(contrast, block, group, runs, fd) |>
    tidyr::pivot_wider(names_from = group, values_from = c(runs, fd)) |>
    dplyr::mutate(
      distance = as.integer(runs_high) - as.integer(runs_low),
      fd_difference = fd_high - fd_low
    )
  positions <- dplyr::count(pairs, contrast, distance)
  matching <- pairs |>
    dplyr::summarise(
      n_pairs = dplyr::n(),
      mean_abs_fd_difference = mean(abs(fd_difference)),
      max_abs_fd_difference = max(abs(fd_difference)),
      same_position = mean(distance == 0),
      .by = contrast
    )
  list(
    groups = groups,
    eligible = eligible,
    positions = positions,
    matching = matching,
    n_train = n_train$n_train,
    n_train_limits = n_train$limits,
    parcels = parcels[setdiff(names(parcels), c("runs", "missing"))]
  )
}

make_fig_abcc <- function(abcc_tests) {
  rule <- "#c3c2b7"
  adjustments <- c(
    none = "No Adjustment",
    fd = "FD Regressed From Phenotypes",
    fdconn = "FD Regressed From Connectivity"
  )
  colors <- rlang::set_names(c("#2a78d6", "#eb6834", "#1baf7a"), adjustments)
  shapes <- rlang::set_names(c(16, 17, 15), adjustments)
  contrasts <- c(
    c1 = "Children Low vs High in FD",
    c2 = "Cleanest vs Noisiest Run",
    c3 = "Children Low vs High in Task FD, Matched Runs"
  )
  statistics <- c(
    gap = "High - Low",
    model = "Models (Same Test Units)",
    test = "Test Units (Same Model)"
  )
  dodge <- ggplot2::position_dodge(
    width = 0.7,
    orientation = "y",
    reverse = TRUE
  )
  abcc_tests$tests |>
    dplyr::filter(statistic %in% names(statistics)) |>
    dplyr::mutate(
      adjustment = factor(adjustments[adjustment], levels = adjustments),
      contrast = factor(contrasts[contrast], levels = contrasts),
      row = factor(statistics[statistic], levels = rev(statistics))
    ) |>
    ggplot2::ggplot(ggplot2::aes(
      x = estimate,
      y = row,
      color = adjustment,
      shape = adjustment
    )) +
    ggplot2::geom_vline(xintercept = 0, color = rule, linewidth = 0.4) +
    ggplot2::geom_linerange(
      ggplot2::aes(xmin = conf.low, xmax = conf.high),
      linewidth = 0.5,
      position = dodge
    ) +
    ggplot2::geom_point(size = 1.6, position = dodge) +
    ggplot2::facet_wrap(ggplot2::vars(contrast), ncol = 1) +
    ggplot2::scale_color_manual(NULL, values = colors) +
    ggplot2::scale_shape_manual(NULL, values = shapes) +
    ggplot2::scale_x_continuous("Difference in Accuracy (Fisher z)") +
    theme_panel_base() +
    ggplot2::theme(
      axis.title.y = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_blank(),
      legend.position = "bottom"
    )
}
