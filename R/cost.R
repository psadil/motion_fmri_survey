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
  # gemoetric series assumes we keep losing proportion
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

get_performance <- function(src = "data/performance") {
  d <- duckplyr::read_parquet_duckdb(
    fs::dir_ls(src, glob = "*parquet", recurse = TRUE),
    prudence = "lavish"
  ) |>
    dplyr::summarise(
      r = mean(atanh(r)),
      .by = c(nsub, length, measure, iter, low)
    ) |>
    dplyr::summarise(r = tanh(mean(r)), .by = c(nsub, length, measure, low)) |>
    dplyr::mutate(
      length = length / 60,
      total = nsub * length,
      low = dplyr::replace_values(
        low,
        "False" ~ "High Motion",
        "True" ~ "Low Motion"
      )
    ) |>
    dplyr::collect()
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

# Fits of the model of Ooi et al. (2025) to each phenotype and motion group, the
# accuracy each fit predicts at the largest training-set size and scan length
# in `performance`, and a binomial test of how often that accuracy is higher
# for the high-motion group.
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

# Cheapest design that reaches `frac` of a phenotype's maximum accuracy under
# accuracy = k0 * sqrt(1 / (1 + k1 / n + k2 / (n * t))), with cost
# n * (cost_per_participant + cost_per_minute * t). For a fixed accuracy, cost
# is minimized at t = sqrt(k2 * cost_per_participant / (k1 * cost_per_minute))
# minutes. t is rounded to `round_to` minutes, then n solves accuracy =
# frac * k0 (as n_from_acc() does). k0 cancels, so the design does not depend
# on it.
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

# The `ntot` participants with the lowest and with the highest mean framewise
# displacement (ties broken by participant ID). This is the only definition of
# the motion groups: it builds the pool exported to tools/lrr.py, and the
# bootstrap and permutation tests in summarise_phenotype_spread() reapply it.
flag_motion_groups <- function(fd, sub, ntot = 700) {
  n <- length(fd)
  stopifnot(length(sub) == n, ntot <= n)
  rank <- integer(n)
  rank[order(fd, sub)] <- seq_len(n)
  tibble::tibble(in_low = rank <= ntot, in_high = rank > n - ntot)
}

# HCPYA participants with all four resting-state runs and complete phenotypes,
# age, sex, and family, with their mean framewise displacement (unfiltered
# motion parameters) and motion group. Contains restricted data.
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

# Input to tools/lrr.py and tools/permute_lrr.py. Phenotypes are prefixed with
# "y_". `sibtype` sets the permutation blocks in tools/permute_lrr.py: MZ or DZ
# for a twin (genotyped zygosity where available, otherwise self-reported), S
# for any other participant, including a twin whose co-twin is not in the
# pool. The file holds restricted data; data/ is not under version control.
write_model_pool <- function(
  model_pool,
  key_measures,
  hcpya_restricted,
  dst = "data/model_pool.parquet"
) {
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
    dplyr::rename_with(\(x) paste0("y_", x), dplyr::all_of(key_measures)) |>
    arrow::write_parquet(dst)
  dst
}

# Design matrix for regressing covariates from the phenotypes, as in
# tools/lrr.py: an intercept, then age, sex (1 for M), and mean framewise
# displacement, in that order, for those named in `covariates` (as the models'
# outputs record them, e.g. "age+sex" or "age+sex+fd").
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

# Spread (SD) of each phenotype in the high- vs. low-motion group, as raw
# scores and as residuals after regressing age and sex within each group (the
# models see residualized phenotypes). `covariates` sets what is regressed, as
# in covariate_matrix(). Ratios are high / low. Confidence
# intervals come from resampling participants and re-forming the groups.
# p-values come from shuffling mean FD across participants and re-forming the
# groups, which keeps the overlap between the groups in the null. The
# omnibus rows summarise all phenotypes by the geometric mean ratio and by
# the number of ratios above 1. Bootstrap draws are kept for propagating the
# uncertainty in the ratios.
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

# Correction for range restriction (Thorndike's Case II; Hunter et al., 2006): a
# correlation `r` observed where a variable's SD is s corresponds to
# r * u / sqrt(1 + r^2 * (u^2 - 1)) where its SD is u * s.
correct_range_restriction <- function(r, u) {
  r * u / sqrt(1 + r^2 * (u^2 - 1))
}

# Accuracy of each motion group's models (tools/lrr.py) for one training-set
# size and scan length, from their test-set predictions. Each participant is
# predicted once per split, so predictions are pooled over the 10 test folds of
# a split and then correlated with the (age- and sex-residualized) phenotypes.
# Pooling allows scoring subsets of the test participants: those in both
# motion groups (shared) and those in only one (exclusive). `r_fd` is the
# accuracy of the baseline that uses mean framewise displacement alone.
# Correlations are averaged over splits on Fisher's z scale.
rescore_predictions <- function(src, model_pool, nsub = 600, length = 3480) {
  files <- fs::dir_ls(
    src,
    recurse = TRUE,
    regexp = paste0("length=", length, "/iter=[0-9]+/data[.]parquet$")
  )
  groups <- dplyr::transmute(model_pool, sub, in_both = in_low & in_high)

  d <- purrr::map(files, \(file) {
    arrow::read_parquet(file) |>
      dplyr::filter(.data$nsub == .env$nsub) |>
      dplyr::mutate(
        low = stringr::str_detect(file, "low=True"),
        iter = as.integer(stringr::str_extract(file, "(?<=iter=)[0-9]+"))
      )
  }) |>
    purrr::list_rbind() |>
    dplyr::left_join(groups, by = dplyr::join_by(sub))
  stopifnot(!anyNA(d$in_both))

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

# Differences in accuracy between the motion groups' models (high minus low),
# from `rescoring`:
# - observed: all test participants;
# - adjusted: the high-motion accuracy corrected to the low-motion spread of
#   each phenotype (residualized SDs from summarise_phenotype_spread());
# - shared: both groups' models scored on the participants in both groups,
#   which holds the test participants fixed, so it compares the models;
# - exclusive: each group's models scored on the participants in only that
#   group;
# - spread_effect (observed minus adjusted) and beyond_spread (adjusted minus
#   shared): with shared, these split the observed difference into the parts
#   due to spread, to which participants each group contained beyond their
#   spread, and to the models;
# - fd: the motion-only baseline.
# `differences` averages each over phenotypes. It adds `fold`, the difference
# in Fisher-z accuracy in `performance` (fig-performance) at the largest
# training-set size and scan length. Estimates average over all splits;
# p-values and intervals come from summarise_permutations(), whose
# permutations refit fewer splits, and are missing for the baseline, which
# was not permuted. `explained` gives each part's share of the observed
# difference; the share due to spread (`estimate`) has an interval over the
# bootstrap draws of the SD ratios. `fits_adjusted` refits the model of Ooi
# et al. (2025) after correcting every high-motion accuracy in `performance`
# for spread; `refit = FALSE` skips it, for models fit at only one training-set
# size and scan length.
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

# Spread adjustment by inverse-odds weighting (Westreich et al., 2017), a check
# on the Case II correction in compare_motion_groups(). The high-motion
# group's test participants are weighted so that the distribution of each
# phenotype (age and sex regressed within each group, as for the SD ratios)
# matches its distribution in the low-motion group. The weights are the odds
# of belonging to the low- rather than the high-motion group given the
# phenotype, from a logistic regression on both groups' participants (those in
# both groups enter once for each), normalized to a mean of 1. The logit is
# quadratic in the phenotype, which matches the means and SDs of two normal
# distributions, as Case II assumes, or a natural spline with 4 df, which also
# matches their shapes. Accuracy is the weighted correlation of the
# predictions pooled over the test folds of each split, averaged over splits
# on Fisher's z scale, as in rescore_predictions(). In `summary`, `explained`
# is the share of the observed difference that the weighting removes, and
# `ess` is the effective sample size of the weights as a share of the group.
reweight_spread <- function(
  src,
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

  files <- fs::dir_ls(
    fs::path(src, "low=False"),
    recurse = TRUE,
    regexp = paste0("length=", length, "/iter=[0-9]+/data[.]parquet$")
  )
  predictions <- purrr::map(files, \(file) {
    arrow::read_parquet(file) |>
      dplyr::filter(.data$nsub == .env$nsub) |>
      dplyr::mutate(
        iter = as.integer(stringr::str_extract(file, "(?<=iter=)[0-9]+"))
      )
  }) |>
    purrr::list_rbind()
  stopifnot(all(predictions$sub %in% model_pool$sub[high]))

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

# Accuracy of the motion groups' models in permutations of mean framewise
# displacement (tools/permute_lrr.py): one row per permutation and phenotype,
# with permutation 0 the observed grouping. All files must come from one run
# (scheme, seed, splits, training-set size, and scan length).
read_permutations <- function(src) {
  files <- fs::dir_ls(src, regexp = "perm=[0-9]+[.]parquet$")
  d <- arrow::open_dataset(as.character(files)) |>
    dplyr::collect() |>
    dplyr::mutate(perm = as.integer(perm)) |>
    dplyr::arrange(perm, measure)
  # Files from before the motion adjustments lack the covariates columns, and
  # files from before the inner loop re-estimated the adjustments (and the
  # grid of fractions was extended) lack adjust_within and fracs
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
    nrow(dplyr::distinct(d, dplyr::across(dplyr::any_of(settings)))) == 1,
    0 %in% d$perm,
    all(dplyr::count(d, perm)$n == dplyr::n_distinct(d$measure)),
    !anyNA(d)
  )
  d
}

# Permutation tests of the differences between the motion groups (high minus
# low motion), from read_permutations(). Each statistic is the mean over
# phenotypes of a per-phenotype difference:
# - fold: Fisher-z accuracy computed within test folds and averaged over
#   folds and splits, as get_performance() computes it (fig-performance);
# - observed, adjusted, shared, exclusive, spread_effect, beyond_spread: the
#   comparisons of compare_motion_groups(), on the r scale, from predictions
#   pooled over the test folds of each split. The spread correction uses each
#   permutation's own SD ratios;
# - spread: the log ratio of the residualized SDs (high / low), as in
#   summarise_phenotype_spread().
# p-values are two-sided, (1 + #{|T_perm| >= |T_obs|}) / (1 + P), with a
# Clopper-Pearson interval for their Monte Carlo error. Intervals invert the
# test, assuming that a difference shifts the null distribution: T_obs minus
# the null's 97.5th and 2.5th percentiles (`null_high` and `null_low`), which
# compare_motion_groups() also subtracts from its estimates. `n_above_p` tests
# the number of phenotypes with a positive difference against its permutation
# distribution. `binom_p` and `t_p` are the binomial and one-sample t-tests
# across phenotypes, and `binom_fpr` and `t_fpr` their rejection rates in the
# permutations, where the null holds. `by_measure` tests each phenotype, with
# single-step max-|t| (Westfall-Young) familywise adjustment.
# `null_correlation` summarises the correlations between phenotypes'
# differences across permutations. `null` keeps each permutation's statistics.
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

# Accuracy of each motion group's models against excluding the same number of
# participants at random. In each permutation of mean framewise displacement
# (tools/permute_lrr.py), the participants with the lowest (or the highest)
# permuted FD are a random subset of the pool, of the motion groups' size,
# drawn so that families stay together. So for each group, the permutations
# give the accuracy expected had the participants it excludes been excluded at
# random. Each group is compared with its own pseudo-groups, because the twin
# scheme makes the two sets differ slightly. Accuracy is on Fisher's z scale,
# averaged over folds and splits as in get_performance(): `z` over all splits
# of the main analysis (`performance`), `z_perm0` over the permutations'
# splits (permutation 0, which the null distributions match).
# - by_measure: each phenotype's accuracy against the central 1 - alpha of its
#   null distribution (`null_low`, `null_mid`, `null_high`; `band_*` on the r
#   scale). p-values are centered on the null mean, with single-step max-|t|
#   familywise adjustment within each group.
# - tests: the mean over phenotypes, as the difference from its null mean,
#   with an interval that inverts the test (as in summarise_permutations()).
#   `n_below` and `n_above` count phenotypes outside their bands; their
#   one-sided p-values compare permutation 0's counts with each permutation's.
# - spread: each group's accuracies corrected (Case II) from its residual SDs
#   to the pool's, which a random subset has on average, and the share of the
#   group's difference from random exclusion that the correction removes.
# `covariates` are those regressed from the phenotypes, as in
# covariate_matrix().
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

# The comparisons of the motion groups under each adjustment of the models for
# motion (tools/lrr.py): "none"; "fd", mean FD regressed from the phenotypes;
# and "fdconn", FD's slope removed from the connectivity features. Takes lists
# of compare_motion_groups() and compare_with_random() results named by
# adjustment. `table` has one row per adjustment and comparison:
# - fold: high minus low motion, fold-averaged Fisher z (fig-performance);
# - low_vs_random and high_vs_random: each group minus random exclusion,
#   fold-averaged Fisher z (compare_with_random());
# - observed, adjusted, shared, exclusive, spread_effect, beyond_spread: the
#   decomposition of compare_motion_groups(), on the r scale of pooled
#   predictions.
# Estimates average over all splits; intervals and p-values come from each
# adjustment's own permutations. `n_positive` counts phenotypes with a positive
# difference, and `n_below` and `n_above` those outside their random-exclusion
# band. `accuracy` gives each group's mean accuracy (Fisher z) and its
# random-exclusion mean under each adjustment, and `explained` the shares of
# the decomposition (as in compare_motion_groups()).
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

# Supplementary table of phenotype SDs in the two motion groups after
# regressing age and sex within each group (what the models see), with the
# SD ratios for raw scores alongside.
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
