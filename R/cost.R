get_params <- function(
  src = "https://thomasyeolab.github.io/OptimalScanTimeCalculator/budgetcalc.html"
) {
  html <- rvest::read_html_live(src) |>
    rvest::html_element("#phenotype-table") |>
    rvest::html_table() |>
    dplyr::rename_all(
      ~ stringr::str_remove_all(
        .x,
        "[[:space:]]*\\\n[[:space:]]*▼*\\.*[[:print:]]*"
      )
    ) |>
    dplyr::filter(stringr::str_detect(Dataset, "ABCD.*rest")) |>
    dplyr::summarise(K0 = mean(K0), K1 = mean(K1), K2 = mean(K2)) |>
    as.list()
  if (is.nan(html$K0)) {
    stop("Missing parameters")
  }
  html
}

accuracy <- function(n, t, k0, k1, k2) {
  k0 * sqrt(1 / (1 + k1 / n + k2 / (n * t)))
}

n_from_acc <- function(a, t = 30, k0, k1, k2) {
  (a^2 * (-k2) - a^2 * (k1) * t) / (t * (a^2 - k0^2))
}

cost <- function(
  n,
  t = 30,
  prop_lost = 0,
  cost_per_minute = 500 / 60,
  cost_per_participant = 500
) {
  # geometric series assumes we keep losing proportion
  (n / (1 - prop_lost)) * (cost_per_participant + cost_per_minute * t)
}

plot_cost <- function(by_run) {
  by_run |>
    dplyr::filter(
      task == "rest",
      ses == "Baseline" | stringr::str_detect(dataset, "abcd", TRUE),
      ses == "2" | stringr::str_detect(dataset, "ukb", TRUE),
      !filtered,
      scan == "1"
    ) |>
    dplyr::mutate(N = dplyr::n(), .by = c(dataset, scan, ses, task)) |>
    dplyr::collect() |>
    tidyr::crossing(threshold = seq(0.1, 0.5, by = 0.01)) |>
    dplyr::mutate(kept = loc < threshold) |>
    dplyr::summarise(
      n = sum(kept),
      .by = c(dataset, task, scan, ses, threshold, N)
    ) |>
    dplyr::mutate(
      n_total = N / (n / N),
      t = dplyr::recode_values(
        dataset,
        c("abcd") ~ .8 * 382 / 60,
        c("hcpya") ~ .72 * 1200 / 60,
        "ukb" ~ .735 * 490 / 60,
        c("hcpa", "hcpd") ~ .8 * 478 / 60
      ),
      price = purrr::map2_dbl(n_total, t, cost) / cost(N, t),
      ideal = purrr::map_dbl(n_total, cost) / cost(N)
    ) |>
    ggplot2::ggplot(ggplot2::aes(x = threshold, y = price, color = dataset)) +
    ggplot2::geom_line() +
    ggplot2::scale_y_continuous(
      "Cost Factor Due\nto Exclusions",
      limits = c(1, NA),
      transform = "log2"
    ) +
    ggplot2::xlab("Threshold for\nAvg. Framewise Disp.") +
    ggplot2::scale_color_viridis_d(name = "Dataset", option = "turbo")
}

plot_cost_lost <- function(by_run) {
  by_run |>
    dplyr::filter(
      task == "rest",
      ses == "Baseline" | stringr::str_detect(dataset, "abcd", TRUE),
      ses == "2" | stringr::str_detect(dataset, "ukb", TRUE),
      !filtered,
      scan == "1"
    ) |>
    dplyr::collect() |>
    dplyr::mutate(N = dplyr::n(), .by = c(dataset, scan, ses, task)) |>
    tidyr::crossing(threshold = seq(0.1, 0.5, by = 0.01)) |>
    dplyr::mutate(kept = loc < threshold) |>
    dplyr::summarise(
      n = sum(kept),
      .by = c(dataset, task, scan, ses, threshold, N)
    ) |>
    dplyr::mutate(
      t = dplyr::recode_values(
        dataset,
        c("abcd") ~ .8 * 382 / 60,
        c("hcpya") ~ .72 * 1200 / 60,
        "ukb" ~ .735 * 490 / 60,
        c("hcpa", "hcpd") ~ .8 * 478 / 60
      ),
      cost_prop = purrr::map2_dbl(n, t, cost) / purrr::map2_dbl(N, t, cost)
    ) |>
    ggplot2::ggplot(ggplot2::aes(
      x = threshold,
      y = cost_prop,
      color = dataset
    )) +
    ggplot2::geom_line() +
    ggplot2::scale_y_continuous(
      "Proportion of Budget\nProviding Usable Data",
      limits = c(0, 1)
    ) +
    ggplot2::xlab("Threshold for\nAvg. Framewise Disp.") +
    ggplot2::scale_color_viridis_d(name = "Dataset", option = "turbo")
}

plot_acc_decrease <- function(by_run, params) {
  by_run |>
    dplyr::filter(
      task == "rest",
      ses == "Baseline" | stringr::str_detect(dataset, "abcd", TRUE),
      ses == "2" | stringr::str_detect(dataset, "ukb", TRUE),
      !filtered,
      scan == "1"
    ) |>
    dplyr::collect() |>
    dplyr::mutate(N = dplyr::n(), .by = c(dataset, scan, ses, task)) |>
    tidyr::crossing(threshold = seq(0.1, 0.5, by = 0.01)) |>
    dplyr::mutate(kept = loc < threshold) |>
    dplyr::summarise(
      n = sum(kept),
      .by = c(dataset, task, scan, ses, threshold, N)
    ) |>
    dplyr::mutate(
      n_total = N / (n / N),
      t = dplyr::recode_values(
        dataset,
        c("abcd") ~ .8 * 382 / 60,
        c("hcpya") ~ .72 * 1200 / 60,
        "ukb" ~ .735 * 490 / 60,
        c("hcpa", "hcpd") ~ .8 * 478 / 60
      ),
      acc = purrr::map2_dbl(
        n,
        t,
        accuracy,
        k0 = params$k0,
        k1 = params$k1,
        k2 = params$k2
      ) /
        accuracy(N, t, k0 = params$k0, k1 = params$k1, k2 = params$k2)
    ) |>
    ggplot2::ggplot(ggplot2::aes(x = threshold, y = acc, color = dataset)) +
    ggplot2::geom_line() +
    ggplot2::scale_y_continuous(
      "Model Performance\n(Scaled Correlation)",
      limits = c(0, 1)
    ) +
    ggplot2::xlab("Threshold for Avg\nFramewise Disp.") +
    ggplot2::scale_color_viridis_d(name = "Dataset", option = "turbo")
}

model <- function(k0, k1, k2, nsub, length) {
  k0 * sqrt(1 / (1 + k1 / nsub + k2 / (nsub * length)))
}

get_performance <- function(scores) {
  scores |>
    dplyr::summarise(
      r = mean(atanh(r)),
      .by = c(nsub, length, measure, iter, low)
    ) |>
    dplyr::summarise(r = tanh(mean(r)), .by = c(nsub, length, measure, low)) |>
    dplyr::mutate(
      length = length / 60,
      total = nsub * length,
      low = dplyr::if_else(low, "Low Motion", "High Motion")
    )
}

test_performance <- function(performance) {
  d <- performance |>
    dplyr::filter(length == 58) |>
    dplyr::filter(total == max(total))

  lme4::lmer(atanh(r) ~ low + (1 | measure), data = d) |>
    emmeans::emmeans(~low) |>
    emmeans::contrast(method = "pairwise") |>
    broom::tidy(conf.int = TRUE)
}


get_key_measures <- function() {
  c(
    # these are the 18 that showed a good fit with their model
    "CardSort_Unadj",
    "Flanker_Unadj",
    "PMAT24_A_CR",
    "ReadEng_Unadj",
    "PicVocab_Unadj",
    "ProcSpeed_Unadj",
    "DDisc_AUC_40K",
    "VSPLOT_TC",
    "SCPT_SPEC",
    "PSQI_Score",
    "Emotion_Task_Face_Acc",
    "Language_Task_Story_Avg_Difficulty_Level",
    "Relational_Task_Acc",
    "WM_Task_Acc",
    "NEOFAC_O",
    "NEOFAC_C",
    "NEOFAC_E",
    "LifeSatisf_Unadj"
  )
}

# Prediction models: groups, design, and phenotypic spread ---------------------

fit_performance_curves <- function(performance) {
  d <- stats::na.omit(performance)
  params <- d |>
    dplyr::group_nest(measure, low) |>
    dplyr::mutate(
      fit = purrr::map(
        data,
        \(x) {
          gslnls::gsl_nls(
            r ~ k0 * sqrt(1 / (1 + k1 / nsub + k2 / (nsub * length))),
            data = x,
            start = list(k0 = 0.5, k1 = 0.5, k2 = 0.5),
            lower = c(k0 = 0, k1 = 0, k2 = 0),
            algorithm = "subspace2D"
          ) |>
            broom::tidy()
        }
      )
    ) |>
    dplyr::select(-data) |>
    tidyr::unnest(fit) |>
    dplyr::select(measure, low, term, estimate) |>
    tidyr::pivot_wider(names_from = term, values_from = estimate)

  max_nsub <- max(d$nsub)
  max_length <- max(d$length)
  at_max <- d |>
    dplyr::filter(nsub == max_nsub, length == max_length) |>
    dplyr::distinct(measure, low) |>
    dplyr::left_join(params, by = dplyr::join_by(measure, low)) |>
    dplyr::mutate(y_hat = model(k0, k1, k2, max_nsub, length = max_length)) |>
    dplyr::select(measure, low, y_hat) |>
    tidyr::pivot_wider(names_from = low, values_from = y_hat) |>
    dplyr::mutate(x = `High Motion` > `Low Motion`)

  list(
    params = params,
    at_max = at_max,
    binom = broom::tidy(stats::binom.test(sum(at_max$x), nrow(at_max))),
    max_nsub = max_nsub,
    max_length = max_length
  )
}

# Cheapest design that reaches `frac` of a phenotype's maximum accuracy. For a
# fixed accuracy, cost is minimized at
# t = sqrt(k2 * cost_per_participant / (k1 * cost_per_minute)); t is rounded
# to `round_to` minutes, then n solves accuracy = frac * k0. k0 cancels.
optimal_design <- function(
  k1,
  k2,
  frac = 0.8,
  cost_per_participant = 500,
  cost_per_minute = 500 / 60,
  round_to = 5
) {
  t_opt <- sqrt(k2 * cost_per_participant / (k1 * cost_per_minute))
  t <- round(t_opt / round_to) * round_to
  tibble::tibble(t_opt = t_opt, t = t, n = (k1 + k2 / t) / (1 / frac^2 - 1))
}

# Ties are broken by participant ID.
flag_motion_groups <- function(fd, sub, ntot = 700) {
  n <- length(fd)
  stopifnot(length(sub) == n, ntot <= n)
  rank <- integer(n)
  rank[order(fd, sub)] <- seq_len(n)
  tibble::tibble(in_low = rank <= ntot, in_high = rank > n - ntot)
}

# Holds restricted data.
get_model_pool <- function(
  by_run,
  hcpya_unrestricted,
  hcpya_restricted,
  key_measures,
  ntot = 700
) {
  fd <- by_run |>
    dplyr::filter(dataset == "hcpya", task == "rest", !filtered) |>
    dplyr::collect() |>
    dplyr::summarise(fd = mean(loc), n_runs = dplyr::n(), .by = sub) |>
    dplyr::mutate(sub = as.integer(sub))

  phenotypes <- readr::read_csv(hcpya_unrestricted, show_col_types = FALSE) |>
    dplyr::select(sub = Subject, sex = Gender, dplyr::all_of(key_measures)) |>
    dplyr::mutate(sub = as.integer(sub))

  restricted <- readr::read_csv(hcpya_restricted, show_col_types = FALSE) |>
    dplyr::select(sub = Subject, age = Age_in_Yrs, family = Family_ID) |>
    dplyr::mutate(sub = as.integer(sub), family = as.character(family))

  fd |>
    dplyr::filter(n_runs == 4) |>
    dplyr::inner_join(phenotypes, by = dplyr::join_by(sub)) |>
    dplyr::inner_join(restricted, by = dplyr::join_by(sub)) |>
    dplyr::filter(
      dplyr::if_all(
        c(dplyr::all_of(key_measures), age, sex, family),
        \(x) !is.na(x)
      )
    ) |>
    dplyr::arrange(sub) |>
    dplyr::mutate(flag_motion_groups(fd, sub, ntot = ntot)) |>
    dplyr::select(
      sub,
      family,
      age,
      sex,
      fd,
      n_runs,
      in_low,
      in_high,
      dplyr::all_of(key_measures)
    )
}

# sibtype: MZ or DZ for a twin whose co-twin is in the pool (genotyped zygosity
# where available, otherwise self-reported), S for anyone else. Holds
# restricted data.
make_model_pool_table <- function(model_pool, key_measures, hcpya_restricted) {
  zygosity <- readr::read_csv(hcpya_restricted, show_col_types = FALSE) |>
    dplyr::select(sub = Subject, ZygositySR, ZygosityGT) |>
    dplyr::mutate(sub = as.integer(sub))

  model_pool |>
    dplyr::left_join(zygosity, by = dplyr::join_by(sub)) |>
    dplyr::mutate(
      sibtype = dplyr::case_when(
        ZygosityGT %in% c("MZ", "DZ") ~ ZygosityGT,
        ZygositySR == "MZ" ~ "MZ",
        ZygositySR == "NotMZ" ~ "DZ",
        .default = "S"
      )
    ) |>
    dplyr::mutate(
      sibtype = dplyr::if_else(sibtype != "S" & dplyr::n() < 2, "S", sibtype),
      .by = c(family, sibtype)
    ) |>
    dplyr::select(
      sub,
      family,
      sibtype,
      age,
      sex,
      fd,
      in_low,
      in_high,
      dplyr::all_of(key_measures)
    ) |>
    dplyr::rename_with(\(x) paste0("y_", x), dplyr::all_of(key_measures))
}

# As covariate_matrix() in python/lrr.py.
covariate_matrix <- function(model_pool, covariates = "age+sex") {
  order <- c("age", "sex", "fd")
  names <- strsplit(covariates, "+", fixed = TRUE)[[1]]
  stopifnot(all(names %in% order))
  columns <- list(
    age = model_pool$age,
    sex = as.numeric(model_pool$sex == "M"),
    fd = model_pool$fd
  )
  unname(do.call(cbind, c(list(1), columns[intersect(order, names)])))
}

# Bootstrap draws are kept to propagate the uncertainty in the ratios.
summarise_phenotype_spread <- function(
  model_pool,
  key_measures,
  ntot = 700,
  n_boot = 2000,
  n_perm = 2000,
  seed = 1,
  covariates = "age+sex"
) {
  n <- nrow(model_pool)
  y <- as.matrix(model_pool[key_measures])
  x <- covariate_matrix(model_pool, covariates)
  scales <- c("raw", "residual")

  col_sd <- function(m) {
    sqrt(colSums(sweep(m, 2, colMeans(m))^2) / (nrow(m) - 1))
  }
  group_sds <- function(rows) {
    yy <- y[rows, , drop = FALSE]
    rbind(
      raw = col_sd(yy),
      residual = col_sd(.lm.fit(x[rows, , drop = FALSE], yy)$residuals)
    )
  }
  # 2 (scales) x phenotypes matrix of log(SD high / SD low)
  log_ratios <- function(idx, fd) {
    g <- flag_motion_groups(fd, model_pool$sub[idx], ntot = ntot)
    log(group_sds(idx[g$in_high]) / group_sds(idx[g$in_low]))
  }

  groups <- flag_motion_groups(model_pool$fd, model_pool$sub, ntot = ntot)
  sd_low <- group_sds(which(groups$in_low))
  sd_high <- group_sds(which(groups$in_high))
  observed <- log(sd_high / sd_low)

  set.seed(seed)
  boot <- replicate(
    n_boot,
    {
      idx <- sample.int(n, n, replace = TRUE)
      log_ratios(idx, model_pool$fd[idx])
    },
    simplify = "array"
  )
  perm <- replicate(
    n_perm,
    log_ratios(seq_len(n), sample(model_pool$fd)),
    simplify = "array"
  )
  p_two_sided <- function(null, obs) {
    (1 + sum(abs(null) >= abs(obs))) / (length(null) + 1)
  }

  by_measure <- tidyr::expand_grid(scale = scales, measure = key_measures) |>
    dplyr::mutate(
      sd_low = sd_low[cbind(scale, measure)],
      sd_high = sd_high[cbind(scale, measure)],
      ratio = exp(observed[cbind(scale, measure)]),
      conf.low = purrr::map2_dbl(
        scale,
        measure,
        \(s, m) exp(stats::quantile(boot[s, m, ], 0.025, names = FALSE))
      ),
      conf.high = purrr::map2_dbl(
        scale,
        measure,
        \(s, m) exp(stats::quantile(boot[s, m, ], 0.975, names = FALSE))
      ),
      p.value = purrr::map2_dbl(
        scale,
        measure,
        \(s, m) p_two_sided(perm[s, m, ], observed[s, m])
      )
    )

  omnibus <- tibble::tibble(scale = scales) |>
    dplyr::mutate(
      n_measures = length(key_measures),
      n_above = purrr::map_int(scale, \(s) sum(observed[s, ] > 0)),
      n_above_p = purrr::map_dbl(
        scale,
        \(s) {
          p_two_sided(
            colSums(perm[s, , ] > 0) - length(key_measures) / 2,
            sum(observed[s, ] > 0) - length(key_measures) / 2
          )
        }
      ),
      geomean_ratio = purrr::map_dbl(scale, \(s) exp(mean(observed[s, ]))),
      conf.low = purrr::map_dbl(
        scale,
        \(s) exp(stats::quantile(colMeans(boot[s, , ]), 0.025, names = FALSE))
      ),
      conf.high = purrr::map_dbl(
        scale,
        \(s) exp(stats::quantile(colMeans(boot[s, , ]), 0.975, names = FALSE))
      ),
      p.value = purrr::map_dbl(
        scale,
        \(s) p_two_sided(colMeans(perm[s, , ]), mean(observed[s, ]))
      ),
      min_ratio = purrr::map_dbl(scale, \(s) exp(min(observed[s, ]))),
      max_ratio = purrr::map_dbl(scale, \(s) exp(max(observed[s, ])))
    )

  group_summary <- tibble::tibble(
    low = c("Low Motion", "High Motion"),
    n = c(sum(groups$in_low), sum(groups$in_high)),
    fd = c(
      mean(model_pool$fd[groups$in_low]),
      mean(model_pool$fd[groups$in_high])
    ),
    n_shared = sum(groups$in_low & groups$in_high),
    n_pool = nrow(model_pool)
  )

  draws <- tidyr::expand_grid(
    draw = seq_len(n_boot),
    scale = scales,
    measure = key_measures
  ) |>
    dplyr::mutate(
      log_ratio = boot[cbind(
        match(scale, scales),
        match(measure, key_measures),
        draw
      )]
    )

  list(
    groups = group_summary,
    by_measure = by_measure,
    omnibus = omnibus,
    draws = draws,
    settings = list(ntot = ntot, n_boot = n_boot, n_perm = n_perm, seed = seed)
  )
}

# Thorndike's Case II correction (Hunter et al., 2006).
correct_range_restriction <- function(r, u) {
  r * u / sqrt(1 + r^2 * (u^2 - 1))
}

# Predictions are pooled over the test folds of each split, which allows
# scoring subsets of the test participants (shared, exclusive). r_fd is the
# motion-only baseline's accuracy.
rescore_predictions <- function(
  predictions,
  model_pool,
  nsub = 600,
  length = 3480
) {
  groups <- dplyr::transmute(model_pool, sub, in_both = in_low & in_high)

  d <- predictions |>
    dplyr::filter(.data$nsub == .env$nsub, .data$length == .env$length) |>
    dplyr::left_join(groups, by = dplyr::join_by(sub))
  stopifnot(nrow(d) > 0, !anyNA(d$in_both))

  d |>
    dplyr::summarise(
      r_all = stats::cor(y_true, y_pred),
      r_shared = stats::cor(y_true[in_both], y_pred[in_both]),
      r_exclusive = stats::cor(y_true[!in_both], y_pred[!in_both]),
      r_fd = stats::cor(y_true, y_pred_fd),
      n_test = dplyr::n(),
      n_shared = sum(in_both),
      .by = c(low, iter, measure)
    ) |>
    dplyr::summarise(
      dplyr::across(
        c(r_all, r_shared, r_exclusive, r_fd),
        \(r) tanh(mean(atanh(r)))
      ),
      n_test = unique(n_test),
      n_shared = unique(n_shared),
      n_splits = dplyr::n(),
      .by = c(low, measure)
    ) |>
    dplyr::mutate(
      low = dplyr::if_else(low, "Low Motion", "High Motion"),
      nsub = nsub,
      length = length / 60
    )
}

# Estimates average over all splits; p-values and intervals come from
# summarise_permutations(), whose permutations refit fewer splits.
# refit = FALSE skips refitting the curves of Ooi et al. (2025) to the
# spread-corrected accuracies, for models fit at one training-set size and
# scan length.
compare_motion_groups <- function(
  rescoring,
  phenotype_spread,
  performance,
  permutation_tests,
  refit = TRUE
) {
  u <- phenotype_spread$by_measure |>
    dplyr::filter(scale == "residual") |>
    dplyr::select(measure, u = ratio)

  by_measure <- rescoring |>
    dplyr::mutate(group = dplyr::if_else(low == "High Motion", "high", "low")) |>
    tidyr::pivot_wider(
      id_cols = measure,
      names_from = group,
      values_from = c(r_all, r_shared, r_exclusive, r_fd)
    ) |>
    dplyr::left_join(u, by = dplyr::join_by(measure)) |>
    dplyr::mutate(
      r_adjusted_high = correct_range_restriction(r_all_high, 1 / u),
      observed = r_all_high - r_all_low,
      adjusted = r_adjusted_high - r_all_low,
      shared = r_shared_high - r_shared_low,
      exclusive = r_exclusive_high - r_exclusive_low,
      spread_effect = observed - adjusted,
      beyond_spread = adjusted - shared,
      fd = r_fd_high - r_fd_low
    )

  fold <- performance |>
    dplyr::filter(nsub == max(nsub)) |>
    dplyr::filter(length == max(length)) |>
    dplyr::summarise(
      difference = atanh(r[low == "High Motion"]) - atanh(r[low == "Low Motion"]),
      .by = measure
    )
  stopifnot(setequal(fold$measure, by_measure$measure))
  comparisons <- c(
    "observed",
    "adjusted",
    "shared",
    "exclusive",
    "spread_effect",
    "beyond_spread",
    "fd"
  )
  differences <- by_measure |>
    dplyr::select(measure, dplyr::all_of(comparisons)) |>
    tidyr::pivot_longer(
      -measure,
      names_to = "comparison",
      values_to = "difference"
    ) |>
    dplyr::bind_rows(dplyr::mutate(fold, comparison = "fold")) |>
    dplyr::summarise(
      estimate = mean(difference),
      n_above = sum(difference > 0),
      n = dplyr::n(),
      .by = comparison
    ) |>
    dplyr::left_join(
      dplyr::select(
        permutation_tests$tests,
        comparison,
        null_low,
        null_high,
        p.value
      ),
      by = dplyr::join_by(comparison)
    ) |>
    dplyr::mutate(
      conf.low = estimate - null_high,
      conf.high = estimate - null_low,
      .after = estimate
    ) |>
    dplyr::select(-null_low, -null_high)
  stopifnot(
    !anyNA(dplyr::filter(differences, comparison != "fd")),
    nrow(differences) == length(comparisons) + 1
  )

  observed <- mean(by_measure$observed)
  adjusted_draws <- phenotype_spread$draws |>
    dplyr::filter(scale == "residual") |>
    dplyr::left_join(by_measure, by = dplyr::join_by(measure)) |>
    dplyr::summarise(
      adjusted = mean(
        correct_range_restriction(r_all_high, exp(-log_ratio)) - r_all_low
      ),
      .by = draw
    )
  explained <- tibble::tibble(
    estimate = 1 - mean(by_measure$adjusted) / observed,
    conf.low = stats::quantile(
      1 - adjusted_draws$adjusted / observed,
      0.025,
      names = FALSE
    ),
    conf.high = stats::quantile(
      1 - adjusted_draws$adjusted / observed,
      0.975,
      names = FALSE
    ),
    beyond_spread = mean(by_measure$beyond_spread) / observed,
    models = mean(by_measure$shared) / observed
  )
  stopifnot(isTRUE(all.equal(
    explained$estimate + explained$beyond_spread + explained$models,
    1
  )))

  fits_adjusted <- if (refit) {
    performance |>
      dplyr::left_join(u, by = dplyr::join_by(measure)) |>
      dplyr::mutate(
        r = dplyr::if_else(
          low == "High Motion",
          correct_range_restriction(r, 1 / u),
          r
        )
      ) |>
      dplyr::select(-u) |>
      fit_performance_curves()
  }

  list(
    by_measure = by_measure,
    differences = differences,
    explained = explained,
    fits_adjusted = fits_adjusted,
    nsub = unique(rescoring$nsub),
    length = unique(rescoring$length),
    n_shared = unique(rescoring$n_shared)
  )
}

# Inverse-odds weighting (Westreich et al., 2017), a check on the Case II
# correction. Participants in both groups enter the logistic regression once
# for each. `ess` is the weights' effective sample size as a share of the
# group.
reweight_spread <- function(
  predictions,
  model_pool,
  key_measures,
  rescoring,
  nsub = 600,
  length = 3480
) {
  x <- covariate_matrix(model_pool)
  residualize <- function(rows) {
    y <- as.matrix(model_pool[rows, key_measures])
    r <- .lm.fit(x[rows, , drop = FALSE], y)$residuals
    colnames(r) <- key_measures
    r
  }
  low <- which(model_pool$in_low)
  high <- which(model_pool$in_high)
  y_low <- residualize(low)
  y_high <- residualize(high)

  forms <- list(
    quadratic = to_low ~ y + I(y^2),
    spline = to_low ~ splines::ns(y, df = 4)
  )
  inverse_odds <- function(form, measure) {
    d <- tibble::tibble(
      y = c(y_low[, measure], y_high[, measure]),
      to_low = rep(c(1, 0), c(length(low), length(high)))
    )
    fit <- stats::glm(form, family = stats::binomial, data = d)
    p <- stats::predict(
      fit,
      newdata = tibble::tibble(y = y_high[, measure]),
      type = "response"
    )
    w <- p / (1 - p)
    tibble::tibble(sub = model_pool$sub[high], w = w / mean(w))
  }
  weights <- tidyr::expand_grid(
    weighting = c("none", names(forms)),
    measure = key_measures
  ) |>
    dplyr::mutate(
      w = purrr::map2(weighting, measure, \(f, m) {
        if (f == "none") {
          tibble::tibble(sub = model_pool$sub[high], w = 1)
        } else {
          inverse_odds(forms[[f]], m)
        }
      })
    ) |>
    tidyr::unnest(w)

  predictions <- predictions |>
    dplyr::filter(!low, .data$nsub == .env$nsub, .data$length == .env$length)
  stopifnot(
    nrow(predictions) > 0,
    all(predictions$sub %in% model_pool$sub[high])
  )

  weighted_cor <- function(a, b, w) {
    w <- w / sum(w)
    a <- a - sum(w * a)
    b <- b - sum(w * b)
    sum(w * a * b) / sqrt(sum(w * a^2) * sum(w * b^2))
  }
  r_all <- rescoring |>
    dplyr::mutate(group = dplyr::if_else(low == "High Motion", "high", "low")) |>
    dplyr::select(measure, group, r_all) |>
    tidyr::pivot_wider(
      names_from = group,
      values_from = r_all,
      names_prefix = "r_all_"
    )
  by_measure <- predictions |>
    dplyr::inner_join(
      weights,
      by = dplyr::join_by(sub, measure),
      relationship = "many-to-many"
    ) |>
    dplyr::summarise(
      r = weighted_cor(y_true, y_pred, w),
      .by = c(weighting, measure, iter)
    ) |>
    dplyr::summarise(r = tanh(mean(atanh(r))), .by = c(weighting, measure)) |>
    tidyr::pivot_wider(
      names_from = weighting,
      values_from = r,
      names_prefix = "r_"
    ) |>
    dplyr::left_join(r_all, by = dplyr::join_by(measure))
  # Unweighted, the recomputation must reproduce rescore_predictions()
  stopifnot(isTRUE(all.equal(by_measure$r_none, by_measure$r_all_high)))

  observed <- mean(by_measure$r_all_high - by_measure$r_all_low)
  summary <- weights |>
    dplyr::filter(weighting != "none") |>
    dplyr::summarise(
      ess = sum(w)^2 / sum(w^2) / dplyr::n(),
      w_min = min(w),
      w_max = max(w),
      .by = c(weighting, measure)
    ) |>
    dplyr::summarise(
      ess_mean = mean(ess),
      ess_min = min(ess),
      w_min = min(w_min),
      w_max = max(w_max),
      .by = weighting
    ) |>
    dplyr::mutate(
      estimate = purrr::map_dbl(
        weighting,
        \(f) mean(by_measure[[paste0("r_", f)]] - by_measure$r_all_low)
      ),
      explained = 1 - estimate / observed,
      n_above = purrr::map_int(
        weighting,
        \(f) sum(by_measure[[paste0("r_", f)]] > by_measure$r_all_low)
      ),
      .after = weighting
    )

  list(by_measure = dplyr::select(by_measure, -r_none), summary = summary)
}

# The branches of run_permutations() must share their settings.
read_permutations <- function(runs) {
  d <- runs |>
    dplyr::mutate(perm = as.integer(perm)) |>
    dplyr::arrange(perm, measure)
  settings <- c(
    "scheme",
    "seed",
    "n_splits",
    "nsub",
    "length",
    "covariates",
    "feature_covariates",
    "fracs",
    "adjust_within"
  )
  stopifnot(
    nrow(dplyr::distinct(d, dplyr::across(dplyr::all_of(settings)))) == 1,
    0 %in% d$perm,
    all(dplyr::count(d, perm)$n == dplyr::n_distinct(d$measure)),
    !anyNA(d)
  )
  d
}

# Intervals subtract the null's 97.5th and 2.5th percentiles (null_high,
# null_low) from the observed statistic. binom_fpr and t_fpr are the rejection
# rates of the binomial and t-tests across phenotypes in the permutations,
# where the null holds.
summarise_permutations <- function(permutations, alpha = 0.05) {
  d <- permutations |>
    dplyr::transmute(
      perm,
      measure,
      fold = z_fold_high - z_fold_low,
      observed = tanh(z_pool_high) - tanh(z_pool_low),
      adjusted = correct_range_restriction(tanh(z_pool_high), 1 / u) -
        tanh(z_pool_low),
      shared = tanh(z_shared_high) - tanh(z_shared_low),
      exclusive = tanh(z_exclusive_high) - tanh(z_exclusive_low),
      spread_effect = observed - adjusted,
      beyond_spread = adjusted - shared,
      spread = log(u)
    ) |>
    tidyr::pivot_longer(
      -c(perm, measure),
      names_to = "comparison",
      values_to = "difference"
    )
  n_measures <- dplyr::n_distinct(d$measure)
  p_two_sided <- function(null, obs) {
    (1 + sum(abs(null) >= abs(obs))) / (1 + length(null))
  }

  null <- d |>
    dplyr::summarise(
      statistic = mean(difference),
      n_pos = sum(difference > 0),
      binom = stats::binom.test(n_pos, n_measures)$p.value,
      t = stats::t.test(difference)$p.value,
      .by = c(comparison, perm)
    )

  tests <- null |>
    dplyr::summarise(
      estimate = statistic[perm == 0],
      null_mean = mean(statistic[perm > 0]),
      null_sd = stats::sd(statistic[perm > 0]),
      null_low = stats::quantile(statistic[perm > 0], alpha / 2, names = FALSE),
      null_high = stats::quantile(
        statistic[perm > 0],
        1 - alpha / 2,
        names = FALSE
      ),
      conf.low = estimate - null_high,
      conf.high = estimate - null_low,
      n_exceed = sum(abs(statistic[perm > 0]) >= abs(estimate)),
      n_perm = sum(perm > 0),
      p.value = (1 + n_exceed) / (1 + n_perm),
      n_above = n_pos[perm == 0],
      n_above_p = p_two_sided(
        n_pos[perm > 0] - n_measures / 2,
        n_pos[perm == 0] - n_measures / 2
      ),
      n_above_var = stats::var(n_pos[perm > 0]),
      binom_p = binom[perm == 0],
      binom_fpr = mean(binom[perm > 0] < alpha),
      t_p = t[perm == 0],
      t_fpr = mean(t[perm > 0] < alpha),
      .by = comparison
    ) |>
    dplyr::mutate(
      p_mc = purrr::map2(n_exceed, n_perm, \(k, n) stats::binom.test(k, n)$conf.int),
      p_mc_low = purrr::map_dbl(p_mc, 1),
      p_mc_high = purrr::map_dbl(p_mc, 2),
      .after = p.value
    ) |>
    dplyr::select(-p_mc)

  standardized <- d |>
    dplyr::mutate(
      t = difference / stats::sd(difference[perm > 0]),
      .by = c(comparison, measure)
    )
  max_t <- standardized |>
    dplyr::filter(perm > 0) |>
    dplyr::summarise(max_t = max(abs(t)), .by = c(comparison, perm))
  by_measure <- standardized |>
    dplyr::summarise(
      estimate = difference[perm == 0],
      null_low = stats::quantile(difference[perm > 0], alpha / 2, names = FALSE),
      null_high = stats::quantile(
        difference[perm > 0],
        1 - alpha / 2,
        names = FALSE
      ),
      p.value = p_two_sided(difference[perm > 0], difference[perm == 0]),
      t_obs = t[perm == 0],
      .by = c(comparison, measure)
    ) |>
    dplyr::mutate(
      p_fwer = {
        null_max <- max_t$max_t[max_t$comparison == dplyr::cur_group()$comparison]
        purrr::map_dbl(abs(t_obs), \(x) (1 + sum(null_max >= x)) / (1 + length(null_max)))
      },
      .by = comparison
    )

  null_correlation <- d |>
    dplyr::filter(perm > 0) |>
    tidyr::pivot_wider(names_from = measure, values_from = difference) |>
    dplyr::group_by(comparison) |>
    dplyr::group_modify(\(x, ...) {
      r <- stats::cor(dplyr::select(x, -perm))
      ev <- eigen(r, symmetric = TRUE, only.values = TRUE)$values
      tibble::tibble(
        mean_r = mean(r[upper.tri(r)]),
        min_r = min(r[upper.tri(r)]),
        max_r = max(r[upper.tri(r)]),
        n_effective = sum(ev)^2 / sum(ev^2)
      )
    }) |>
    dplyr::ungroup()

  list(
    tests = tests,
    by_measure = by_measure,
    null_correlation = null_correlation,
    null = null,
    settings = permutations |>
      dplyr::distinct(
        scheme,
        seed,
        n_splits,
        nsub,
        length,
        dplyr::across(dplyr::any_of(c(
          "covariates",
          "feature_covariates",
          "fracs",
          "adjust_within"
        )))
      ) |>
      dplyr::mutate(n_perm = dplyr::n_distinct(permutations$perm) - 1L)
  )
}

# Each group is compared with its own pseudo-groups, because the twin scheme
# makes the two sets differ slightly. `z` averages over all splits of the main
# analysis, `z_perm0` over the permutations' splits, which the null
# distributions match.
compare_with_random <- function(
  performance,
  permutations,
  model_pool,
  key_measures,
  covariates = "age+sex",
  alpha = 0.05
) {
  settings <- dplyr::distinct(permutations, nsub, length, n_splits)
  stopifnot(nrow(settings) == 1)
  observed <- performance |>
    dplyr::filter(nsub == settings$nsub, length == settings$length / 60) |>
    dplyr::transmute(
      group = dplyr::if_else(low == "Low Motion", "low", "high"),
      measure,
      z = atanh(r)
    )
  stopifnot(
    nrow(observed) == 2 * length(key_measures),
    setequal(observed$measure, key_measures),
    setequal(permutations$measure, key_measures)
  )
  q <- function(x, p) stats::quantile(x, p, names = FALSE)
  p_two_sided <- function(null, obs) {
    (1 + sum(abs(null) >= abs(obs))) / (1 + length(null))
  }
  p_upper <- function(null, obs) (1 + sum(null >= obs)) / (1 + length(null))

  d <- permutations |>
    dplyr::select(perm, measure, low = z_fold_low, high = z_fold_high) |>
    tidyr::pivot_longer(c(low, high), names_to = "group", values_to = "z") |>
    dplyr::mutate(
      null_mean = mean(z[perm > 0]),
      null_sd = stats::sd(z[perm > 0]),
      null_low = q(z[perm > 0], alpha / 2),
      null_mid = q(z[perm > 0], 0.5),
      null_high = q(z[perm > 0], 1 - alpha / 2),
      t = (z - null_mean) / null_sd,
      .by = c(group, measure)
    )
  null_max_t <- d |>
    dplyr::filter(perm > 0) |>
    dplyr::summarise(max_t = max(abs(t)), .by = c(group, perm))

  by_measure <- d |>
    dplyr::summarise(
      z_perm0 = z[perm == 0],
      dplyr::across(
        c(null_mean, null_sd, null_low, null_mid, null_high),
        dplyr::first
      ),
      p.value = p_two_sided(
        z[perm > 0] - null_mean[1],
        z[perm == 0] - null_mean[1]
      ),
      t_perm0 = t[perm == 0],
      .by = c(group, measure)
    ) |>
    dplyr::mutate(
      p_fwer = {
        null_max <- null_max_t$max_t[
          null_max_t$group == dplyr::cur_group()$group
        ]
        purrr::map_dbl(
          abs(t_perm0),
          \(x) (1 + sum(null_max >= x)) / (1 + length(null_max))
        )
      },
      .by = group
    ) |>
    dplyr::left_join(observed, by = dplyr::join_by(group, measure)) |>
    dplyr::mutate(
      below = z < null_low,
      above = z > null_high,
      below_perm0 = z_perm0 < null_low,
      above_perm0 = z_perm0 > null_high,
      r = tanh(z),
      band_low = tanh(null_low),
      band_mid = tanh(null_mid),
      band_high = tanh(null_high)
    ) |>
    dplyr::relocate(group, measure, z, r)

  null <- d |>
    dplyr::summarise(
      mean_z = mean(z),
      n_below = sum(z < null_low),
      n_above = sum(z > null_high),
      .by = c(group, perm)
    )
  tests <- null |>
    dplyr::summarise(
      null_mean = mean(mean_z[perm > 0]),
      null_low = q(mean_z[perm > 0], alpha / 2),
      null_high = q(mean_z[perm > 0], 1 - alpha / 2),
      estimate_perm0 = mean_z[perm == 0] - null_mean,
      p.value = p_two_sided(mean_z[perm > 0] - null_mean, estimate_perm0),
      n_below_perm0 = n_below[perm == 0],
      n_below_p = p_upper(n_below[perm > 0], n_below_perm0),
      n_above_perm0 = n_above[perm == 0],
      n_above_p = p_upper(n_above[perm > 0], n_above_perm0),
      n_perm = sum(perm > 0),
      .by = group
    ) |>
    dplyr::left_join(
      dplyr::summarise(
        by_measure,
        z = mean(z),
        n_below = sum(below),
        n_above = sum(above),
        n = dplyr::n(),
        min_p_fwer = min(p_fwer),
        .by = group
      ),
      by = dplyr::join_by(group)
    ) |>
    dplyr::mutate(
      estimate = z - null_mean,
      conf.low = estimate - (null_high - null_mean),
      conf.high = estimate - (null_low - null_mean),
      r = tanh(z),
      band_low = tanh(null_low),
      band_high = tanh(null_high)
    ) |>
    dplyr::relocate(group, estimate, conf.low, conf.high, p.value)

  x <- covariate_matrix(model_pool, covariates)
  residual_sd <- function(rows) {
    y <- as.matrix(model_pool[rows, key_measures])
    residuals <- .lm.fit(x[rows, , drop = FALSE], y)$residuals
    stats::setNames(apply(residuals, 2, stats::sd), key_measures)
  }
  sd_pool <- residual_sd(seq_len(nrow(model_pool)))
  sd_group <- list(
    low = residual_sd(which(model_pool$in_low)),
    high = residual_sd(which(model_pool$in_high))
  )
  spread_by_measure <- observed |>
    dplyr::mutate(
      u = sd_pool[measure] /
        purrr::map2_dbl(group, measure, \(g, m) sd_group[[g]][[m]]),
      z_corrected = atanh(correct_range_restriction(tanh(z), u))
    )
  spread <- spread_by_measure |>
    dplyr::left_join(
      dplyr::select(tests, group, null_mean),
      by = dplyr::join_by(group)
    ) |>
    dplyr::summarise(
      difference = mean(z) - null_mean[1],
      corrected = mean(z_corrected) - null_mean[1],
      explained = 1 - corrected / difference,
      geomean_u = exp(mean(log(u))),
      .by = group
    )

  list(
    by_measure = by_measure,
    tests = tests,
    spread = spread,
    spread_by_measure = spread_by_measure,
    null = null,
    settings = dplyr::mutate(
      settings,
      length = length / 60,
      n_perm = dplyr::n_distinct(permutations$perm) - 1L,
      covariates = covariates
    )
  )
}

# `comparisons` and `random` are lists of compare_motion_groups() and
# compare_with_random() results, named by adjustment.
summarise_motion_adjustment <- function(comparisons, random) {
  adjustments <- c("none", "fd", "fdconn")
  stopifnot(
    setequal(names(comparisons), adjustments),
    setequal(names(random), adjustments)
  )
  differences <- purrr::imap(comparisons, \(x, adjustment) {
    x$differences |>
      dplyr::filter(comparison != "fd") |>
      dplyr::transmute(
        adjustment,
        comparison,
        scale = dplyr::if_else(comparison == "fold", "z", "r"),
        estimate,
        conf.low,
        conf.high,
        p.value,
        n_positive = n_above,
        n
      )
  }) |>
    purrr::list_rbind()
  vs_random <- purrr::imap(random, \(x, adjustment) {
    x$tests |>
      dplyr::transmute(
        adjustment,
        comparison = paste0(group, "_vs_random"),
        scale = "z",
        estimate,
        conf.low,
        conf.high,
        p.value,
        n_below,
        n_above,
        n
      )
  }) |>
    purrr::list_rbind()
  table <- dplyr::bind_rows(differences, vs_random) |>
    dplyr::mutate(adjustment = factor(adjustment, levels = adjustments)) |>
    dplyr::arrange(adjustment)
  stopifnot(!anyNA(dplyr::select(table, estimate, conf.low, conf.high)))

  accuracy <- purrr::imap(random, \(x, adjustment) {
    dplyr::transmute(x$tests, adjustment, group, z, null_mean)
  }) |>
    purrr::list_rbind() |>
    dplyr::mutate(adjustment = factor(adjustment, levels = adjustments))
  explained <- purrr::imap(comparisons, \(x, adjustment) {
    dplyr::mutate(x$explained, adjustment = adjustment, .before = 1)
  }) |>
    purrr::list_rbind() |>
    dplyr::mutate(adjustment = factor(adjustment, levels = adjustments))

  list(table = table, accuracy = accuracy, explained = explained)
}

make_spread_table <- function(phenotype_spread) {
  fmt_p <- function(p) {
    dplyr::if_else(p < 0.001, "< .001", sub("^0", "", sprintf("%.3f", p)))
  }
  fmt_ratio <- function(est, lo, hi) sprintf("%.2f [%.2f, %.2f]", est, lo, hi)
  wide <- phenotype_spread$by_measure |>
    dplyr::mutate(
      Phenotype = label_measure(measure, " ", "full"),
      sd_low = formatC(sd_low, digits = 3, format = "fg", flag = "#"),
      sd_high = formatC(sd_high, digits = 3, format = "fg", flag = "#"),
      ratio = fmt_ratio(ratio, conf.low, conf.high),
      p = fmt_p(p.value)
    ) |>
    dplyr::select(Phenotype, scale, sd_low, sd_high, ratio, p) |>
    tidyr::pivot_wider(
      names_from = scale,
      values_from = c(sd_low, sd_high, ratio, p)
    )
  disp <- wide |>
    dplyr::select(
      Phenotype,
      sd_low_residual,
      sd_high_residual,
      ratio_residual,
      p_residual,
      ratio_raw,
      p_raw
    )
  names(disp) <- c(
    "Phenotype",
    "Low",
    "High",
    "Ratio [95% CI]",
    "p",
    "Ratio [95% CI]",
    "p"
  )
  disp |>
    tinytable::tt() |>
    tinytable::format_tt(escape = TRUE) |>
    tinytable::group_tt(
      j = list("Age and Sex Regressed" = 2:5, "Raw Scores" = 6:7)
    )
}
