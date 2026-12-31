# Do prediction models carry over between motion groups? For the same test
# participants, compares models trained on the other group with models trained on
# their own (python/cross_lrr.py). Both accuracies are geometric means over the
# two groups of test participants, so a group's difficulty cancels in their ratio,
# the share of accuracy kept. The tests are of their difference, whose spread
# depends less on how predictable each group is.
#
# The comparisons are the ABCD's contrasts (R/abcc_models.R), over ABCC_OUTCOMES,
# and "hcpya": the halves of the HCPYA's model pool with the lower and the higher
# mean FD, over all of its phenotypes.

CROSS_COMPARISONS <- c("hcpya", "c1", "c2", "c3")

# Other sets of the ABCD's phenotypes to average over: its cognitive scores, with
# only the efficiency score of the Little Man Task, and every phenotype.
CROSS_PHENOTYPE_SETS <- list(
  cognitive = with(
    ABCC_MEASURES,
    measure[domain == "cognition" & measure != "lmt_accuracy"]
  ),
  all = ABCC_MEASURES$measure
)

# Every comparison has a permutation test, which shuffles people between the
# groups, and a split-half test, which does not assume that the groups are
# interchangeable.

# The HCPYA's permutations. Every one of them leaves at least 364 participants of
# each half to train on. The ABCD's are abcc_perm.
CROSS_PERMUTATIONS <- list(
  n_perm = PERMUTATIONS$n_perm,
  n_tasks = PERMUTATIONS$n_tasks,
  seed = PERMUTATIONS$seed,
  splits = 25L,
  n_train = 350L,
  n_outer = 10L,
  n_inner = 10L
)

# The split-half test. Every repeat leaves at least 141 participants of each of
# the HCPYA's groups to train on. In the ABCD, with 7,150 children, it leaves at
# least 688, 1,553 and 608, so n_train allows for about 300 fewer children.
SPLIT_HALF <- list(
  repeats = 240L,
  n_tasks = 60L,
  n_train = c(hcpya = 140L, c1 = 650L, c2 = 1450L, c3 = 550L),
  n_outer = 5L,
  n_inner = 5L
)

# Simulations without a difference between the groups' models: datasets per
# chunk, whose fits share their folds and shuffles, and each test's chunks. The
# n_perm shuffles of a permutation test are divided among n_tasks tasks per chunk,
# and average over the ABCD's number of splits: at five, the splits make up only
# about 5% of the variance of the test's statistic. With 39 shuffles, a permutation
# test has a size of exactly 5%.
CROSS_SIMULATIONS <- list(
  n_datasets = 45L,
  chunks = c(permutation = 20L, split_half = 7L),
  n_perm = 39L,
  n_tasks = 20L,
  splits = ABCC_PERM_SPLITS
)

# What the permutation tests are simulated for. The connectivity explains the
# shares `low` and `high` of the phenotypes' variance in the group with less and
# in the group with more motion. In the scenario "real", they make the models
# about as accurate as the real ones; in "uneven", one group is predicted much
# better than the other. The split-half tests are simulated for the unadjusted
# models in "real".
CROSS_SCENARIOS <- tibble::tribble(
  ~contrast , ~adjustment , ~scenario , ~low , ~high ,
  "hcpya"   , "none"      , "real"    , 0.18 , 0.22  ,
  "hcpya"   , "fd"        , "real"    , 0.18 , 0.22  ,
  "hcpya"   , "fdconn"    , "real"    , 0.18 , 0.22  ,
  "hcpya"   , "none"      , "uneven"  , 0.15 , 0.30  ,
  "c1"      , "none"      , "real"    , 0.21 , 0.25  ,
  "c1"      , "none"      , "uneven"  , 0.15 , 0.30  ,
  "c2"      , "none"      , "real"    , 0.43 , 0.43  ,
  "c3"      , "none"      , "real"    , 0.19 , 0.20
)

# Fits ----------------------------------------------------------------------

check_cross_models <- function(cross_py, abcc_py, permute_py, lrr_py, py_env) {
  force(cross_py)
  force(abcc_py)
  force(permute_py)
  force(lrr_py)
  force(py_env)
  cross <- models_module("cross_lrr")
  stopifnot(identical(cross$HCPYA, CROSS_COMPARISONS[[1]]))
  cross$check()
  TRUE
}

# Either dataset's Gram matrix (gram_main or abcc_gram), as python/cross_lrr.py
# takes it.
cross_gram <- function(gram) {
  if (is.null(gram$path)) {
    list(contrast = "hcpya", K = gram$K, keys = as.list(gram$subs))
  } else {
    list(
      contrast = gram$contrast,
      K = abcc_gram_file(gram),
      keys = as.list(gram$keys)
    )
  }
}

# NULL selects every phenotype.
cross_measures <- function(contrast) {
  if (contrast == "hcpya") NULL else as.list(ABCC_OUTCOMES)
}

# The training size, folds and splits of a comparison's permutations.
cross_model <- function(contrast, abcc_n_train) {
  if (contrast == "hcpya") {
    CROSS_PERMUTATIONS[c("n_train", "n_outer", "n_inner", "splits")]
  } else {
    list(
      n_train = abcc_n_train$n_train,
      n_outer = ABCC_N_OUTER,
      n_inner = ABCC_N_INNER,
      splits = ABCC_PERM_SPLITS
    )
  }
}

# Some permutations (task, task + n_tasks, ...) of a comparison, with one
# adjustment for motion (a row of ABCC_ADJUSTMENTS). Permutation 0 is the observed
# grouping, and the only one with n_perm = 0.
run_cross_permutations <- function(
  gram,
  units,
  adjust,
  task,
  cross_py,
  abcc_py,
  permute_py,
  lrr_py,
  py_env,
  checked,
  n_perm = CROSS_PERMUTATIONS$n_perm,
  n_tasks = CROSS_PERMUTATIONS$n_tasks,
  abcc_n_train = NULL
) {
  force(cross_py)
  force(abcc_py)
  force(permute_py)
  force(lrr_py)
  force(py_env)
  stopifnot(isTRUE(checked), nrow(adjust) == 1L)
  gram <- cross_gram(gram)
  model <- cross_model(gram$contrast, abcc_n_train)
  with_pool_file(units, \(units_src, work) {
    dst <- file.path(work, "permutations.parquet")
    models_module("cross_lrr")$run_task(
      task = as.integer(task),
      n_tasks = as.integer(n_tasks),
      n_perm = as.integer(n_perm),
      K = gram$K,
      keys = gram$keys,
      units_src = units_src,
      contrast = gram$contrast,
      dst = dst,
      n_train = model$n_train,
      n_outer = model$n_outer,
      n_inner = model$n_inner,
      splits = model$splits,
      seed = CROSS_PERMUTATIONS$seed,
      covariates = as.list(covariate_names(adjust$covariates)),
      feature_covariates = as.list(covariate_names(adjust$feature_covariates)),
      measures = cross_measures(gram$contrast)
    )
    dplyr::mutate(read_output(dst), adjustment = adjust$adjustment)
  })
}

cross_scenario_rows <- function(contrast) {
  dplyr::filter(CROSS_SCENARIOS, .data$contrast == .env$contrast)
}

# Some repeats (task, task + n_tasks, ...) of the split-half test: of the real
# phenotypes, with one adjustment for motion (a row of ABCC_ADJUSTMENTS), or,
# given a chunk, of simulated ones, in the scenario "real" of `scenarios`
# (cross_scenario_rows()).
run_cross_halves <- function(
  gram,
  units,
  adjust,
  task,
  cross_py,
  abcc_py,
  permute_py,
  lrr_py,
  py_env,
  checked,
  chunk = NULL,
  scenarios = NULL
) {
  force(cross_py)
  force(abcc_py)
  force(permute_py)
  force(lrr_py)
  force(py_env)
  stopifnot(isTRUE(checked), nrow(adjust) == 1L)
  gram <- cross_gram(gram)
  repeats <- seq(task, SPLIT_HALF$repeats - 1L, by = SPLIT_HALF$n_tasks)
  simulated <- if (!is.null(chunk)) {
    scenario <- dplyr::filter(
      scenarios,
      contrast == gram$contrast,
      adjustment == adjust$adjustment,
      scenario == "real"
    )
    stopifnot(nrow(scenario) == 1L)
    list(
      chunk = as.integer(chunk),
      n_datasets = CROSS_SIMULATIONS$n_datasets,
      explained = list(scenario$low, scenario$high)
    )
  }
  with_pool_file(units, \(units_src, work) {
    dst <- file.path(work, "halves.parquet")
    rlang::exec(
      models_module("cross_lrr")$run_halves,
      repeats = as.list(as.integer(repeats)),
      K = gram$K,
      keys = gram$keys,
      units_src = units_src,
      contrast = gram$contrast,
      dst = dst,
      n_train = SPLIT_HALF$n_train[[gram$contrast]],
      n_outer = SPLIT_HALF$n_outer,
      n_inner = SPLIT_HALF$n_inner,
      covariates = as.list(covariate_names(adjust$covariates)),
      feature_covariates = as.list(covariate_names(adjust$feature_covariates)),
      measures = cross_measures(gram$contrast),
      !!!simulated
    )
    dplyr::mutate(read_output(dst), adjustment = adjust$adjustment)
  })
}

# One test for each comparison, adjustment and dataset in run_cross_halves()'s
# rows.
test_cross_halves <- function(
  halves,
  cross_py,
  abcc_py,
  permute_py,
  lrr_py,
  py_env
) {
  force(cross_py)
  force(abcc_py)
  force(permute_py)
  force(lrr_py)
  force(py_env)
  tests <- with_pool_file(halves, \(src, work) {
    dst <- file.path(work, "tests.parquet")
    models_module("cross_lrr")$test_halves(src, dst)
    read_output(dst)
  })
  stopifnot(tests$n_repeats == SPLIT_HALF$repeats)
  dplyr::rename(
    tests,
    conf.low = conf_low,
    conf.high = conf_high,
    p.value = p_value
  )
}

# Some permutations (task, task + n_tasks, ...) of a chunk of simulated datasets,
# in one of the scenarios of CROSS_SCENARIOS (a row), with the real test's
# training size and folds.
simulate_cross_permutations <- function(
  gram,
  units,
  scenario,
  chunk,
  task,
  abcc_n_train,
  cross_py,
  abcc_py,
  permute_py,
  lrr_py,
  py_env,
  checked
) {
  force(cross_py)
  force(abcc_py)
  force(permute_py)
  force(lrr_py)
  force(py_env)
  gram <- cross_gram(gram)
  stopifnot(
    isTRUE(checked),
    nrow(scenario) == 1L,
    scenario$contrast == gram$contrast
  )
  model <- cross_model(gram$contrast, abcc_n_train)
  adjust <- abcc_adjustment_rows(scenario$adjustment)
  with_pool_file(units, \(units_src, work) {
    dst <- file.path(work, "simulations.parquet")
    models_module("cross_lrr")$run_simulations(
      task = as.integer(task),
      n_tasks = CROSS_SIMULATIONS$n_tasks,
      n_perm = CROSS_SIMULATIONS$n_perm,
      chunk = as.integer(chunk),
      n_datasets = CROSS_SIMULATIONS$n_datasets,
      explained = list(scenario$low, scenario$high),
      K = gram$K,
      keys = gram$keys,
      units_src = units_src,
      contrast = gram$contrast,
      dst = dst,
      n_train = model$n_train,
      n_outer = model$n_outer,
      n_inner = model$n_inner,
      splits = CROSS_SIMULATIONS$splits,
      covariates = as.list(covariate_names(adjust$covariates)),
      feature_covariates = as.list(covariate_names(adjust$feature_covariates)),
      measures = cross_measures(gram$contrast)
    )
    dplyr::mutate(
      read_output(dst),
      adjustment = scenario$adjustment,
      scenario = scenario$scenario
    )
  })
}

# Summaries -----------------------------------------------------------------

# Per permutation, averages over phenotypes: the accuracy in each cell (training
# group, test group), the products of the own group's two cells and of the other
# group's two, and the square roots of these products (an accuracy below 0 counts
# as 0). `scoring` is one of SCORINGS in python/cross_lrr.py, whose
# run_simulations() returns these averages for simulated phenotypes.
average_cells <- function(permutations, scoring = "z_fold") {
  permutations |>
    dplyr::rename_with(
      \(x) sub(scoring, "z", x, fixed = TRUE),
      dplyr::starts_with(paste0(scoring, "_"))
    ) |>
    dplyr::summarise(
      own_product = mean(z_low_low * z_high_high),
      other_product = mean(z_low_high * z_high_low),
      own_root = mean(sqrt(pmax(z_low_low, 0) * pmax(z_high_high, 0))),
      other_root = mean(sqrt(pmax(z_low_high, 0) * pmax(z_high_low, 0))),
      dplyr::across(c(z_low_low, z_low_high, z_high_low, z_high_high), mean),
      n_measures = dplyr::n(),
      n_splits = unique(n_splits),
      .by = c(contrast, adjustment, perm)
    )
}

# The accuracy of the test participants' own group's models and of the other
# group's, each a geometric mean over the two groups of test participants, from
# average_cells(). An accuracy below 0 counts as 0. The geometric mean is taken
# "after" averaging over phenotypes, or "before" it, for each phenotype. With
# "products", each phenotype's two accuracies are multiplied, averaged, and the
# square root is taken last, which gives more weight to phenotypes that are
# predicted well.
group_accuracies <- function(averages, compare = "after") {
  stopifnot(compare %in% c("after", "before", "products"))
  switch(
    compare,
    after = dplyr::mutate(
      averages,
      own = sqrt(pmax(z_low_low, 0) * pmax(z_high_high, 0)),
      other = sqrt(pmax(z_low_high, 0) * pmax(z_high_low, 0))
    ),
    before = dplyr::mutate(averages, own = own_root, other = other_root),
    products = dplyr::mutate(
      averages,
      own = sqrt(pmax(own_product, 0)),
      other = sqrt(pmax(other_product, 0))
    )
  )
}

# Differences between the other and the own group's models as shares of the own
# group's accuracy.
add_shares <- function(tests) {
  dplyr::mutate(
    tests,
    share = 1 + estimate / own,
    share.low = 1 + conf.low / own,
    share.high = 1 + conf.high / own
  )
}

# Permutation tests of the difference between the other and the own group's
# models (group_accuracies()), with the smallest loss, as a share of the own
# group's accuracy, that they detect with 80% power. If phenotypes are compared
# before averaging, the shuffles are not centered on 0, because the two
# accuracies of a phenotype are correlated. The share is then relative to the
# shuffles' mean, as its interval is, and the p-value is twice the smaller tail.
test_carry_over <- function(
  averages,
  by,
  compare = "after",
  alpha = 0.05,
  power = 0.8
) {
  accuracies <- averages |>
    group_accuracies(compare) |>
    dplyr::mutate(value = other - own)
  tails <- dplyr::summarise(
    accuracies,
    smaller_tail = min(
      sum(value[perm > 0] <= value[perm == 0]),
      sum(value[perm > 0] >= value[perm == 0])
    ),
    .by = dplyr::all_of(by)
  )
  tests <- accuracies |>
    abcc_test(by, alpha) |>
    dplyr::left_join(tails, by = by, relationship = "one-to-one") |>
    dplyr::left_join(
      accuracies |>
        dplyr::filter(perm == 0) |>
        dplyr::select(
          dplyr::all_of(by),
          own,
          other,
          z_low_low,
          z_high_high,
          n_measures
        ),
      by = by,
      relationship = "one-to-one"
    ) |>
    add_shares() |>
    dplyr::mutate(
      detectable = (stats::qnorm(1 - alpha / 2) + stats::qnorm(power)) *
        null_sd /
        own
    )
  if (compare != "after") {
    tests <- dplyr::mutate(
      tests,
      share = 1 + (estimate - null_mean) / own,
      p.value = pmin(1, 2 * (1 + smaller_tail) / (1 + n_perm))
    )
  }
  dplyr::select(tests, -smaller_tail)
}

# Permutation tests of the logarithm of the share kept, to compare with those of
# the difference.
test_log_share <- function(averages, by, alpha = 0.05) {
  averages |>
    group_accuracies() |>
    dplyr::mutate(value = log(other / own)) |>
    abcc_test(by, alpha)
}

# test_carry_over() without one phenotype at a time, and without the most
# influential one, that is, the one without which the difference is closest to 0.
# Because it is chosen for its influence, every permutation leaves out its own.
test_left_out <- function(permutations, by, alpha = 0.05) {
  averages <- unique(permutations$measure) |>
    rlang::set_names() |>
    lapply(\(x) average_cells(dplyr::filter(permutations, measure != x))) |>
    dplyr::bind_rows(.id = "measure")
  most_influential <- averages |>
    group_accuracies() |>
    dplyr::mutate(value = other - own) |>
    dplyr::slice_min(
      abs(value),
      n = 1,
      with_ties = FALSE,
      by = dplyr::all_of(c(by, "perm"))
    )
  list(
    each = test_carry_over(averages, c("measure", by), alpha = alpha),
    most_influential = most_influential |>
      abcc_test(by, alpha) |>
      dplyr::left_join(
        most_influential |>
          dplyr::filter(perm == 0) |>
          dplyr::select(dplyr::all_of(by), measure),
        by = by,
        relationship = "one-to-one"
      )
  )
}

# test_carry_over() for one phenotype at a time, with its accuracy in each cell.
# As in the main analysis (R/cost.R), the single-step maximum statistic controls
# familywise error over the phenotypes of a comparison.
test_measures <- function(permutations, alpha = 0.05) {
  comparison <- c("contrast", "adjustment")
  by <- c(comparison, "measure")
  accuracies <- permutations |>
    dplyr::rename_with(
      \(x) sub("z_fold", "z", x, fixed = TRUE),
      dplyr::starts_with("z_fold_")
    ) |>
    group_accuracies() |>
    dplyr::mutate(value = other - own) |>
    dplyr::mutate(
      t = abs(value) / stats::sd(value[perm > 0]),
      .by = dplyr::all_of(by)
    )
  null_max_t <- accuracies |>
    dplyr::filter(perm > 0) |>
    dplyr::summarise(max_t = max(t), .by = dplyr::all_of(c(comparison, "perm")))
  observed <- accuracies |>
    dplyr::filter(perm == 0) |>
    dplyr::select(
      dplyr::all_of(by),
      z_low_low,
      z_low_high,
      z_high_low,
      z_high_high,
      own,
      other,
      t
    )
  accuracies |>
    abcc_test(by, alpha) |>
    dplyr::left_join(observed, by = by, relationship = "one-to-one") |>
    add_shares() |>
    dplyr::mutate(
      p_fwer = {
        null_max <- dplyr::semi_join(
          null_max_t,
          dplyr::cur_group(),
          by = comparison
        )$max_t
        purrr::map_dbl(t, \(x) {
          (1 + sum(null_max >= x)) / (1 + length(null_max))
        })
      },
      .by = dplyr::all_of(comparison)
    )
}

# Do the groups differ in which phenotypes are easy to predict? That would bias
# test_carry_over(), which averages over phenotypes first. The statistic is the SD
# over phenotypes of the difference between the two groups' own models, after
# dividing each group's accuracies by their mean. Shuffled groups differ by
# chance, so the p-value is one-sided.
test_profiles <- function(permutations) {
  permutations |>
    dplyr::summarise(
      value = stats::sd(
        z_fold_high_high /
          mean(z_fold_high_high) -
          z_fold_low_low / mean(z_fold_low_low)
      ),
      .by = c(contrast, adjustment, perm)
    ) |>
    dplyr::summarise(
      estimate = value[perm == 0],
      null_mean = mean(value[perm > 0]),
      n_perm = sum(perm > 0),
      p.value = (1 + sum(value[perm > 0] >= estimate)) / (1 + n_perm),
      .by = c(contrast, adjustment)
    )
}

# Each test's false positives in the simulations (with Wilson's interval,
# continuity-corrected), its mean estimate, the mean accuracy of each group's
# own models, and the spread of the estimates next to that of their shuffles.
summarise_cross_simulations <- function(
  permutations,
  split_halves,
  alpha = 0.05
) {
  wilson <- function(x, n) stats::prop.test(x, n)$conf.int
  settings <- c(
    "contrast",
    "adjustment",
    "scenario",
    "n_train_requested",
    "n_outer",
    "n_inner",
    "n_splits"
  )
  by <- c(settings, "dataset")
  tests <- dplyr::bind_rows(
    permutation = test_carry_over(permutations, by, alpha = alpha),
    before = test_carry_over(permutations, by, "before", alpha),
    products = test_carry_over(permutations, by, "products", alpha),
    log_share = test_log_share(permutations, by, alpha),
    split_half = split_halves |>
      add_shares() |>
      dplyr::mutate(scenario = "real"),
    .id = "test"
  )
  stopifnot(tests$n_perm %in% c(CROSS_SIMULATIONS$n_perm, NA))
  dplyr::summarise(
    tests,
    share_se = stats::sd(share) / sqrt(dplyr::n()),
    share = mean(share),
    sd = stats::sd(estimate),
    null_sd = sqrt(mean(null_sd^2)),
    z_low = mean(z_low_low),
    z_high = mean(z_high_high),
    n_datasets = dplyr::n(),
    n_perm = unique(n_perm),
    n_rejected = sum(p.value <= alpha),
    rate = n_rejected / n_datasets,
    conf.low = wilson(n_rejected, n_datasets)[[1]],
    conf.high = wilson(n_rejected, n_datasets)[[2]],
    .by = dplyr::all_of(c("test", settings))
  )
}

# The HCPYA's permutations (cross_runs), and the ABCD's (abcc_permutations), of
# which the tests average over ABCC_OUTCOMES. Both groups' models are scored on
# the same values in cross_runs, and each on phenotypes adjusted as in its own
# training set in abcc_permutations. `phenotype_sets` has the ABCD's permutation
# tests averaged over the sets of CROSS_PHENOTYPE_SETS. `other_scoring` has what
# the other scoring gives: for the HCPYA, a permutation test; for the ABCD, the
# observed shares (cross_rescored). `log_shares` tests the logarithm of the share
# kept instead of the difference, for the HCPYA with either scoring.
# `by_phenotype` has the permutation tests that compare the groups' models before
# averaging over phenotypes. `by_measure` tests single phenotypes with
# permutations, and `by_measure_split_half` by split halves. `left_out` tests the
# HCPYA without one of its phenotypes. `datasets` tests the difference between the
# shares that the HCPYA's models and those of the ABCD's thirds (c1) keep. Their
# shuffles are independent, so pairing them gives its null distribution.
summarise_generalization <- function(
  hcpya,
  abcd,
  rescored,
  split_halves,
  rates,
  pool,
  alpha = 0.05
) {
  by <- c("contrast", "adjustment")
  phenotype_sets <- CROSS_PHENOTYPE_SETS |>
    lapply(\(x) average_cells(dplyr::filter(abcd, measure %in% x))) |>
    dplyr::bind_rows(.id = "set") |>
    test_carry_over(c("set", by), alpha = alpha)
  abcd <- dplyr::filter(abcd, measure %in% ABCC_OUTCOMES)
  permutations <- dplyr::bind_rows(hcpya, abcd)
  settings <- c("contrast", "n_train_requested", "n_outer", "n_inner")
  simulated <- dplyr::filter(rates, test == "permutation")
  fitted <- dplyr::distinct(permutations, dplyr::pick(dplyr::all_of(settings)))
  if (
    nrow(fitted) != length(CROSS_COMPARISONS) ||
      nrow(dplyr::semi_join(fitted, simulated, by = settings)) != nrow(fitted)
  ) {
    stop(
      "The simulations and the permutations differ in training size or folds.",
      call. = FALSE
    )
  }

  cells <- c("z_low_low", "z_low_high", "z_high_low", "z_high_high")
  averages <- average_cells(permutations)
  observed <- dplyr::filter(averages, perm == 0)
  if (min(observed[cells]) <= 0) {
    stop("The share of accuracy kept needs positive accuracies.", call. = FALSE)
  }
  split_halves <- split_halves |>
    dplyr::select(
      dplyr::all_of(by),
      measure,
      estimate,
      conf.low,
      conf.high,
      p.value,
      n_repeats,
      own,
      other
    ) |>
    add_shares()
  tests <- dplyr::bind_rows(
    permutation = test_carry_over(averages, by, alpha = alpha),
    split_half = split_halves |>
      dplyr::filter(is.na(measure)) |>
      dplyr::select(-measure),
    .id = "test"
  )
  other_scoring <- dplyr::bind_rows(
    test_carry_over(average_cells(hcpya, "z_model"), by, alpha = alpha),
    dplyr::transmute(
      group_accuracies(average_cells(rescored)),
      contrast,
      adjustment,
      share = other / own
    )
  )
  # The ABCD's rescored models are those of its permutations
  rescored <- dplyr::inner_join(
    observed,
    average_cells(rescored, "z_model"),
    by = c(by, "perm", "n_measures", "n_splits"),
    suffix = c("", "_rescored")
  )
  stopifnot(
    nrow(rescored) == sum(observed$contrast != "hcpya"),
    all.equal(
      unname(as.matrix(rescored[cells])),
      unname(as.matrix(rescored[paste0(cells, "_rescored")])),
      tolerance = 1e-6
    )
  )
  shares <- averages |>
    group_accuracies() |>
    dplyr::mutate(
      value = (other - own) / own[perm == 0],
      .by = dplyr::all_of(by)
    )
  datasets <- dplyr::inner_join(
    dplyr::filter(shares, contrast == "hcpya"),
    dplyr::filter(shares, contrast == "c1"),
    by = c("adjustment", "perm"),
    suffix = c("_hcpya", "_abcd")
  ) |>
    dplyr::mutate(value = value_hcpya - value_abcd) |>
    abcc_test("adjustment", alpha)
  gaps <- dplyr::bind_cols(
    dplyr::select(hcpya, contrast, adjustment, perm),
    abcc_cell_effects(hcpya, "z_fold")
  ) |>
    tidyr::pivot_longer(
      c(gap, model, test),
      names_to = "statistic",
      values_to = "difference"
    ) |>
    dplyr::summarise(
      value = mean(difference),
      .by = c(contrast, adjustment, statistic, perm)
    )
  halves <- dplyr::bind_cols(
    dplyr::select(pool, sub, age, sex, fd),
    flag_motion_groups(pool$fd, pool$sub, ntot = nrow(pool) %/% 2L)
  )

  list(
    tests = tests,
    by_phenotype = c("before", "products") |>
      rlang::set_names() |>
      lapply(\(x) test_carry_over(averages, by, x, alpha)) |>
      dplyr::bind_rows(.id = "compare"),
    by_measure = test_measures(permutations, alpha),
    by_measure_split_half = dplyr::filter(split_halves, !is.na(measure)),
    profiles = test_profiles(permutations),
    left_out = hcpya |>
      dplyr::filter(adjustment == "none") |>
      test_left_out(by, alpha),
    phenotype_sets = phenotype_sets,
    datasets = datasets,
    log_shares = dplyr::bind_rows(
      z_fold = test_log_share(averages, by, alpha),
      z_model = test_log_share(average_cells(hcpya, "z_model"), by, alpha),
      .id = "scoring"
    ),
    simulations = rates,
    other_scoring = other_scoring,
    splits = dplyr::distinct(observed, contrast, n_splits),
    cells = observed |>
      dplyr::select(dplyr::all_of(c(by, cells))) |>
      tidyr::pivot_longer(
        dplyr::all_of(cells),
        names_to = c("train", "test"),
        names_pattern = "z_(.*)_(.*)",
        values_to = "z"
      ),
    gaps = abcc_test(gaps, c(by, "statistic"), alpha),
    halves = halves |>
      dplyr::mutate(
        group = dplyr::case_when(in_low ~ "low", in_high ~ "high")
      ) |>
      dplyr::filter(!is.na(group)) |>
      dplyr::summarise(
        n = dplyr::n(),
        fd = mean(fd),
        age = mean(age),
        male = mean(sex == "M"),
        .by = group
      )
  )
}

make_fig_generalization <- function(generalization) {
  ink <- "#0b0b0b"
  rule <- "#c3c2b7"
  comparisons <- c(
    hcpya = "HCPYA: Adults Low vs High in FD",
    c1 = "ABCD: Children Low vs High in FD",
    c2 = "ABCD: Same Children, Cleanest vs Noisiest Run",
    c3 = "ABCD: Children Low vs High in Task FD, Matched Runs"
  )
  groups <- c(low = "Tested on Low Motion", high = "Tested on High Motion")
  trained <- c("Trained on Own Group", "Trained on Other Group")
  adjustments <- c(
    none = "No Adjustment",
    fd = "FD Regressed\nFrom Phenotypes",
    fdconn = "FD Regressed\nFrom Connectivity"
  )
  tests <- c(permutation = "Permutation Test", split_half = "Split-Half Test")
  label <- \(d) {
    dplyr::mutate(
      d,
      comparison = factor(comparisons[contrast], levels = comparisons)
    )
  }
  facets <- ggplot2::facet_wrap(
    ggplot2::vars(comparison),
    ncol = 1,
    scales = "free_y"
  )
  theme_panel <- theme_panel_base() +
    ggplot2::theme(
      axis.title.y = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(hjust = 0),
      strip.clip = "off"
    )

  cells <- generalization$cells |>
    dplyr::filter(adjustment == "none") |>
    label() |>
    dplyr::mutate(
      row = factor(groups[test], levels = rev(groups)),
      models = factor(
        dplyr::if_else(train == test, trained[[1]], trained[[2]]),
        levels = trained
      )
    )
  a <- ggplot2::ggplot(cells, ggplot2::aes(x = z, y = row)) +
    facets +
    ggplot2::geom_line(
      ggplot2::aes(group = row),
      color = rule,
      linewidth = 0.6
    ) +
    ggplot2::geom_point(
      ggplot2::aes(fill = models),
      shape = 21,
      color = ink,
      size = 2,
      stroke = 0.5
    ) +
    ggplot2::scale_fill_manual(
      NULL,
      values = rlang::set_names(c(ink, "white"), trained)
    ) +
    ggplot2::scale_x_continuous("Accuracy (Fisher z)") +
    ggplot2::ggtitle("a) Accuracy") +
    theme_panel

  shares <- generalization$tests |>
    label() |>
    dplyr::mutate(
      row = factor(adjustments[adjustment], levels = rev(adjustments)),
      test = factor(tests[test], levels = tests)
    )
  # Reversed, so that the permutation test is the upper of each pair
  dodge <- ggplot2::position_dodge2(width = 0.6, reverse = TRUE)
  b <- ggplot2::ggplot(
    shares,
    ggplot2::aes(x = 100 * share, y = row, shape = test)
  ) +
    facets +
    ggplot2::geom_vline(xintercept = 100, color = rule, linewidth = 0.4) +
    ggplot2::geom_linerange(
      ggplot2::aes(xmin = 100 * share.low, xmax = 100 * share.high),
      color = ink,
      linewidth = 0.5,
      position = dodge
    ) +
    ggplot2::geom_point(
      color = ink,
      fill = "white",
      size = 1.8,
      position = dodge
    ) +
    ggplot2::scale_shape_manual(
      NULL,
      values = rlang::set_names(c(15, 22), tests)
    ) +
    ggplot2::scale_x_continuous(
      "Accuracy of the Other Group's Models\n(% of the Own Group's)"
    ) +
    ggplot2::ggtitle("b) Share of Accuracy Kept") +
    theme_panel +
    ggplot2::theme(strip.text = ggplot2::element_text(color = "transparent"))

  a +
    b +
    patchwork::plot_layout(widths = c(1, 1.1), guides = "collect") &
    ggplot2::theme(legend.position = "bottom")
}
