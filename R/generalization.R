# Do prediction models carry over between motion groups? For the same test
# participants, compares models trained on the other group with models trained on
# their own (python/cross_lrr.py). The share of accuracy kept is tested on the
# log scale, where a group's difficulty cancels between the two directions.
#
# The comparisons are the ABCD's contrasts (R/abcc_models.R), over its cognitive
# phenotypes, and "hcpya": the halves of the HCPYA's model pool with the lower
# and the higher mean FD, over all of its phenotypes.

CROSS_COMPARISONS <- c("hcpya", "c1", "c2", "c3")

# Every comparison has a permutation test, which shuffles people between the
# groups, and a split-half test. Where simulations show that the permutation test
# rejects too often, it is also widened by how much more the simulated estimates
# vary than their shuffles do. These are the tests that decide a comparison in
# each dataset, in order of preference (summarise_cross_simulations()).
CROSS_TESTS <- list(
  hcpya = c("permutation", "split_half"),
  abcd = c("permutation", "widened")
)

# The HCPYA's permutations. Every one of them leaves at least 366 participants of
# each half to train on. The ABCD's are abcc_perm.
CROSS_PERMUTATIONS <- list(
  n_perm = PERMUTATIONS$n_perm,
  n_tasks = PERMUTATIONS$n_tasks,
  seed = PERMUTATIONS$seed,
  splits = 5L,
  n_train = 350L,
  n_outer = 10L,
  n_inner = 10L
)

# The split-half test. Every repeat leaves at least 141, 688, 1,553 and 608
# participants of each group to train on.
SPLIT_HALF <- list(
  repeats = 240L,
  n_tasks = 20L,
  n_train = c(hcpya = 140L, c1 = 680L, c2 = 1550L, c3 = 600L),
  n_outer = 5L,
  n_inner = 5L
)

# Simulations without a difference between the groups' models: datasets per
# chunk, whose fits share their folds and shuffles, and each test's chunks. With
# 39 shuffles, a permutation test has a size of exactly 5%.
CROSS_SIMULATIONS <- list(
  n_datasets = 45L,
  chunks = c(permutation = 20L, split_half = 7L),
  n_perm = 39L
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

run_cross_permutations <- function(
  gram,
  pool,
  task,
  adjustment,
  cross_py,
  abcc_py,
  permute_py,
  lrr_py,
  py_env,
  checked,
  covariates = "age+sex",
  feature_covariates = "none",
  settings = CROSS_PERMUTATIONS
) {
  force(cross_py)
  force(abcc_py)
  force(permute_py)
  force(lrr_py)
  force(py_env)
  stopifnot(isTRUE(checked))
  with_pool_file(pool, \(pool_src, work) {
    dst <- file.path(work, "permutations.parquet")
    models_module("cross_lrr")$run_task(
      task = as.integer(task),
      n_tasks = settings$n_tasks,
      n_perm = settings$n_perm,
      K = gram$K,
      subs = as.list(gram$subs),
      pool_src = pool_src,
      dst = dst,
      n_train = settings$n_train,
      seed = settings$seed,
      splits = settings$splits,
      n_outer = settings$n_outer,
      n_inner = settings$n_inner,
      covariates = as.list(covariate_names(covariates)),
      feature_covariates = as.list(covariate_names(feature_covariates))
    )
    dplyr::mutate(read_output(dst), adjustment = adjustment)
  })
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

# Some repeats (task, task + n_tasks, ...) of the split-half test: of the real
# phenotypes, with one adjustment for motion (a row of ABCC_ADJUSTMENTS), or,
# given a chunk, of simulated ones.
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
  chunk = NULL
) {
  force(cross_py)
  force(abcc_py)
  force(permute_py)
  force(lrr_py)
  force(py_env)
  stopifnot(isTRUE(checked), nrow(adjust) == 1L)
  gram <- cross_gram(gram)
  repeats <- seq(task, SPLIT_HALF$repeats - 1L, by = SPLIT_HALF$n_tasks)
  with_pool_file(units, \(units_src, work) {
    dst <- file.path(work, "halves.parquet")
    models_module("cross_lrr")$run_halves(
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
      chunk = chunk,
      n_datasets = CROSS_SIMULATIONS$n_datasets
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

# The permutation test of a chunk of simulated datasets, with the real one's
# training size and folds, and one of the outer splits that abcc_n_train allows
# (ABCC_SPLITS).
simulate_cross_permutations <- function(
  gram,
  units,
  chunk,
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
  stopifnot(isTRUE(checked), chunk < length(ABCC_SPLITS))
  gram <- cross_gram(gram)
  model <- if (gram$contrast == "hcpya") {
    CROSS_PERMUTATIONS[c("n_train", "n_outer", "n_inner")]
  } else {
    list(
      n_train = abcc_n_train$n_train,
      n_outer = ABCC_N_OUTER,
      n_inner = ABCC_N_INNER
    )
  }
  with_pool_file(units, \(units_src, work) {
    dst <- file.path(work, "simulations.parquet")
    models_module("cross_lrr")$simulate_permutations(
      chunk = as.integer(chunk),
      n_datasets = CROSS_SIMULATIONS$n_datasets,
      K = gram$K,
      keys = gram$keys,
      units_src = units_src,
      contrast = gram$contrast,
      dst = dst,
      split = as.integer(chunk),
      n_perm = CROSS_SIMULATIONS$n_perm,
      n_train = model$n_train,
      n_outer = model$n_outer,
      n_inner = model$n_inner,
      measures = cross_measures(gram$contrast)
    )
    dplyr::rename(read_output(dst), p.value = p_value)
  })
}

# Summaries -----------------------------------------------------------------

# The simulated permutation tests, widened by the variance of the estimates
# beyond that of their shuffles. It comes from the other chunks, so that a
# dataset does not widen its own test.
widen_simulated <- function(permutations, alpha) {
  extra <- \(estimate, null_sd) {
    max(stats::var(estimate) - mean(null_sd^2), 0)
  }
  permutations |>
    dplyr::mutate(chunk = dataset %/% CROSS_SIMULATIONS$n_datasets) |>
    dplyr::mutate(
      null_sd = sqrt(
        null_sd^2 +
          vapply(
            chunk,
            \(i) extra(estimate[chunk != i], null_sd[chunk != i]),
            numeric(1)
          )
      ),
      rejected = abs(estimate) > stats::qnorm(1 - alpha / 2) * null_sd,
      .by = contrast
    )
}

# Each test's false positives in the simulations (with Wilson's interval,
# continuity-corrected), its mean estimate, and the spread of its estimates next
# to that of their shuffles. A test is valid unless its interval lies entirely
# above alpha, and the first valid one of the dataset's CROSS_TESTS decides.
summarise_cross_simulations <- function(
  permutations,
  split_halves,
  alpha = 0.05
) {
  wilson <- function(x, n) stats::prop.test(x, n)$conf.int
  first_valid <- function(contrast, test, valid) {
    dataset <- if (contrast[[1]] == "hcpya") "hcpya" else "abcd"
    utils::head(intersect(CROSS_TESTS[[dataset]], test[valid]), 1)
  }
  dplyr::bind_rows(
    permutation = dplyr::mutate(permutations, rejected = p.value <= alpha),
    split_half = dplyr::mutate(split_halves, rejected = p.value <= alpha),
    widened = widen_simulated(permutations, alpha),
    .id = "test"
  ) |>
    dplyr::summarise(
      share = exp(mean(estimate)),
      share_se = share * stats::sd(estimate) / sqrt(dplyr::n()),
      sd = stats::sd(estimate),
      null_sd = sqrt(mean(null_sd^2)),
      gap = mean(z_high_high - z_low_low),
      n_datasets = dplyr::n(),
      n_rejected = sum(rejected),
      rate = n_rejected / n_datasets,
      conf.low = wilson(n_rejected, n_datasets)[[1]],
      conf.high = wilson(n_rejected, n_datasets)[[2]],
      valid = conf.low <= alpha,
      .by = c(contrast, test, n_train_requested, n_outer, n_inner)
    ) |>
    dplyr::mutate(
      decides = test %in% first_valid(contrast, test, valid),
      .by = contrast
    )
}

# The shuffles of the comparisons whose permutation test is not valid, scaled so
# that their variance grows by what the simulated estimates' has beyond that of
# their shuffles.
widen_shuffles <- function(shares, rates) {
  extra <- rates |>
    dplyr::filter(test == "permutation", !valid) |>
    dplyr::transmute(contrast, extra = pmax(sd^2 - null_sd^2, 0))
  shares |>
    dplyr::inner_join(extra, by = "contrast", relationship = "many-to-one") |>
    dplyr::mutate(
      widening = sqrt(1 + extra / stats::var(log_share[perm > 0])),
      log_share = dplyr::if_else(perm == 0, log_share, log_share * widening),
      .by = c(contrast, adjustment)
    )
}

# Per permutation, each cell's accuracy (training group, test group) averaged
# over phenotypes, and the logs of the share kept and of its two directions: the
# other group's models relative to the test group's own.
cross_shares <- function(permutations) {
  shares <- permutations |>
    dplyr::summarise(
      dplyr::across(dplyr::starts_with("z_fold_"), mean),
      n_measures = dplyr::n(),
      .by = c(contrast, adjustment, perm)
    ) |>
    dplyr::rename_with(\(x) sub("^z_fold_", "z_", x))
  lowest <- min(dplyr::select(shares, dplyr::starts_with("z_")))
  if (lowest <= 0) {
    stop(
      "The share of accuracy kept needs positive accuracies; the lowest is ",
      signif(lowest, 2),
      ".",
      call. = FALSE
    )
  }
  dplyr::mutate(
    shares,
    low_to_high = log(z_low_high / z_high_high),
    high_to_low = log(z_high_low / z_low_low),
    log_share = (low_to_high + high_to_low) / 2
  )
}

# From the log scale to shares, with the smallest loss that a permutation test
# detects with 80% power.
add_shares <- function(d, alpha = 0.05, power = 0.8) {
  z <- stats::qnorm(1 - alpha / 2) + stats::qnorm(power)
  dplyr::mutate(
    d,
    share = exp(estimate),
    share.low = exp(conf.low),
    share.high = exp(conf.high),
    detectable = 1 - exp(-z * null_sd)
  )
}

# Permutations: the HCPYA's (cross_runs) and the ABCD's (abcc_permutations), over
# the phenotypes to average. A reduction is how much of the loss, on the log
# scale, an adjustment for motion removes; the permutations are the same for
# every adjustment, so it is paired.
summarise_generalization <- function(
  permutations,
  split_halves,
  rates,
  pool,
  alpha = 0.05
) {
  by <- c("contrast", "adjustment")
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

  shares <- cross_shares(permutations)
  observed <- dplyr::filter(shares, perm == 0)
  reductions <- shares |>
    dplyr::filter(adjustment != "none") |>
    dplyr::inner_join(
      shares |>
        dplyr::filter(adjustment == "none") |>
        dplyr::select(contrast, perm, none = log_share),
      by = c("contrast", "perm")
    ) |>
    dplyr::mutate(value = log_share - none)
  gaps <- dplyr::filter(permutations, contrast == "hcpya")
  gaps <- dplyr::bind_cols(
    dplyr::select(gaps, contrast, adjustment, perm),
    abcc_cell_effects(gaps, "z_fold")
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
  tests <- dplyr::bind_rows(
    permutation = shares |>
      dplyr::rename(value = log_share) |>
      abcc_test(by, alpha),
    widened = widen_shuffles(shares, rates) |>
      dplyr::rename(value = log_share) |>
      abcc_test(by, alpha),
    split_half = dplyr::select(
      split_halves,
      dplyr::all_of(by),
      estimate,
      conf.low,
      conf.high,
      p.value,
      n_repeats
    ),
    .id = "test"
  ) |>
    add_shares(alpha) |>
    dplyr::left_join(
      dplyr::select(rates, contrast, test, valid, decides),
      by = c("contrast", "test"),
      relationship = "many-to-one"
    ) |>
    dplyr::left_join(
      dplyr::select(observed, dplyr::all_of(by), n_measures),
      by = by,
      relationship = "many-to-one"
    )

  list(
    tests = tests,
    reductions = abcc_test(reductions, by, alpha),
    simulations = rates,
    directions = observed |>
      dplyr::select(dplyr::all_of(by), low_to_high, high_to_low) |>
      tidyr::pivot_longer(
        c(low_to_high, high_to_low),
        names_to = "direction",
        values_to = "estimate"
      ) |>
      dplyr::mutate(share = exp(estimate)),
    cells = observed |>
      dplyr::select(dplyr::all_of(by), dplyr::starts_with("z_")) |>
      tidyr::pivot_longer(
        dplyr::starts_with("z_"),
        names_to = c("train", "test"),
        names_pattern = "z_(.*)_(.*)",
        values_to = "z"
      ),
    by_measure = permutations |>
      dplyr::filter(perm == 0) |>
      dplyr::transmute(
        contrast,
        adjustment,
        measure,
        own = (z_fold_low_low + z_fold_high_high) / 2,
        other = (z_fold_low_high + z_fold_high_low) / 2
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
      ),
    shares = dplyr::select(shares, dplyr::all_of(by), perm, log_share)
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
  tests <- c(
    permutation = "Permutation Test",
    widened = "Permutation Test",
    split_half = "Split-Half Test"
  )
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
    dplyr::filter(valid) |>
    label() |>
    dplyr::mutate(
      row = factor(adjustments[adjustment], levels = rev(adjustments)),
      test = factor(tests[test], levels = unique(tests))
    )
  # Reversed, so that the permutation test is the upper of each pair
  dodge <- ggplot2::position_dodge2(width = 0.6, reverse = TRUE)
  b <- ggplot2::ggplot(
    shares,
    ggplot2::aes(x = 100 * share, y = row, shape = test, color = decides)
  ) +
    facets +
    ggplot2::geom_vline(xintercept = 100, color = rule, linewidth = 0.4) +
    ggplot2::geom_linerange(
      ggplot2::aes(xmin = 100 * share.low, xmax = 100 * share.high),
      linewidth = 0.5,
      position = dodge
    ) +
    ggplot2::geom_point(fill = "white", size = 1.8, position = dodge) +
    ggplot2::scale_shape_manual(
      NULL,
      values = rlang::set_names(c(15, 22), unique(tests))
    ) +
    ggplot2::scale_color_manual(
      values = c(`TRUE` = ink, `FALSE` = "#9a998f"),
      guide = "none"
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
