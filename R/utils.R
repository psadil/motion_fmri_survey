deg_2_rad <- function(rad) {
  rad * pi / 180
}

get_demographics <- function(datasets, by_run) {
  dplyr::bind_rows(datasets, .id = "dataset") |>
    dplyr::select(
      dataset,
      sub,
      sex,
      age,
      ses,
      bmi,
      deviceserialnumber,
      manufacturer
    ) |>
    dplyr::mutate(dataset = factor(dataset), sex = factor(sex)) |>
    dplyr::mutate(ses = dplyr::if_else(is.na(ses), "1", ses)) |>
    dplyr::distinct() |> # ABCD has some duplicates
    dplyr::mutate(
      sex = dplyr::replace_values(sex, "Male" ~ "M", "Female" ~ "F"),
      sub = stringr::str_remove(sub, "sub-"),
      ses = dplyr::if_else(is.na(ses), "1", ses)
    ) |>
    factorize_ses() |>
    dplyr::semi_join(
      dplyr::distinct(by_run, dataset, sub, ses),
      by = dplyr::join_by(dataset, sub, ses)
    )
}

factorize_ses <- function(.d) {
  .d |>
    dplyr::mutate(
      ses = factor(
        ses,
        levels = c("1", "2", "3", "4", "Baseline", "Year2", "Year4", "Year6"),
        ordered = TRUE
      )
    )
}

read_nda <- function(src) {
  header <- readr::read_tsv(here::here(src), n_max = 1, show_col_types = FALSE)

  readr::read_tsv(here::here(src), skip = 2, col_names = colnames(header))
}

write_demographics <- function(demographics, dst) {
  dir.create(dirname(dst), recursive = TRUE, showWarnings = FALSE)
  readr::write_tsv(demographics, dst)
  dst
}

summarise_by_time <- function(.data) {
  .data |>
    dplyr::summarise(
      sem = mad(framewise_displacement) / sqrt(dplyr::n()),
      median = median(framewise_displacement),
      .by = c(t, task, ses, scan, time, dataset, filtered)
    )
}


add_run <- function(.data) {
  if (!"run" %in% names(.data)) {
    .data <- .data |> dplyr::mutate(run = 1L)
  }
  .data
}

add_ped <- function(.data) {
  if (!"ped" %in% names(.data)) {
    .data <- .data |> dplyr::mutate(ped = NA_character_)
  }
  .data
}

do_casting <- function(.data) {
  .data |>
    dplyr::mutate(
      dplyr::across(tidyselect::any_of(c("sub", "ses")), as.character),
      dplyr::across(tidyselect::any_of(c("run", "scan")), as.integer)
    )
}


summarise_by <- function(.data, .cols) {
  .data |>
    dplyr::filter(t > 0) |>
    dplyr::summarise(
      sem = sd(framewise_displacement) / sqrt(dplyr::n()),
      loc = mean(framewise_displacement),
      .by = {{ .cols }}
    )
}

set_pedrun <- function(.data) {
  .data |>
    dplyr::mutate(
      ped2 = dplyr::replace_values(
        ped,
        "AP" ~ "2",
        "PA" ~ "1",
        "RL" ~ "1",
        "LR" ~ "2"
      ),
      ped.run = interaction(ped2, run)
    ) |>
    dplyr::select(-ped2)
}

.summarize_by_prop <- function(.data, threshold) {
  .data |>
    dplyr::summarise(
      lost = mean(framewise_displacement > threshold),
      .by = c(task, ses, sub, scan, dataset, filtered)
    )
}


.summarize_by_max <- function(.data, threshold) {
  .data |>
    dplyr::summarise(
      max_fd = max(framewise_displacement),
      .by = c(task, ses, sub, scan, dataset, filtered)
    )
}

get_lost_strict <- function(
  dataset,
  by_run,
  prop_thresh = 0.2,
  mfd_thresh = 0.25,
  max_fd_thresh = 5
) {
  n_subs <- by_run |>
    dplyr::semi_join(
      dplyr::distinct(dataset, dataset),
      by = dplyr::join_by(dataset)
    ) |>
    dplyr::count(dataset, task, ses, scan, filtered, name = "n_sub")

  by_prop <- .summarize_by_prop(dataset, threshold = 0.2) |>
    dplyr::filter(lost > prop_thresh) |>
    dplyr::distinct(dataset, task, ses, sub, scan, filtered)
  by_prop2 <- by_prop |>
    dplyr::count(dataset, task, ses, scan, filtered) |>
    dplyr::right_join(n_subs) |>
    dplyr::mutate(n = dplyr::if_else(is.na(n), 0, n)) |>
    dplyr::mutate(prop = n / n_sub) |>
    dplyr::select(-n, -n_sub)

  by_max <- .summarize_by_max(dataset) |>
    dplyr::filter(max_fd > max_fd_thresh) |>
    dplyr::distinct(dataset, task, ses, sub, scan, filtered)
  by_max2 <- by_max |>
    dplyr::count(dataset, task, ses, scan, filtered) |>
    dplyr::right_join(n_subs) |>
    dplyr::mutate(n = dplyr::if_else(is.na(n), 0, n)) |>
    dplyr::mutate(max = n / n_sub) |>
    dplyr::select(-n, -n_sub)

  by_avg <- by_run |>
    dplyr::semi_join(
      dplyr::distinct(dataset, dataset),
      by = dplyr::join_by(dataset)
    ) |>
    dplyr::filter(loc > mfd_thresh) |>
    dplyr::distinct(dataset, task, ses, sub, scan, filtered)
  by_avg2 <- by_avg |>
    dplyr::count(dataset, task, ses, scan, filtered) |>
    dplyr::right_join(n_subs) |>
    dplyr::mutate(n = dplyr::if_else(is.na(n), 0, n)) |>
    dplyr::mutate(avg = n / n_sub) |>
    dplyr::select(-n, -n_sub)

  dplyr::bind_rows(by_max, by_avg, by_prop) |>
    dplyr::distinct() |>
    dplyr::count(dataset, task, ses, scan, filtered) |>
    dplyr::right_join(
      n_subs,
      by = dplyr::join_by(dataset, task, ses, scan, filtered)
    ) |>
    dplyr::mutate(n = dplyr::if_else(is.na(n), 0, n)) |>
    dplyr::mutate(
      lost = n / n_sub,
      lower = qbeta(0.025, 1 / 2 + n, n_sub - n + 1 / 2),
      upper = qbeta(0.975, 1 / 2 + n, n_sub - n + 1 / 2)
    ) |>
    dplyr::left_join(
      by_prop2,
      by = dplyr::join_by(dataset, task, ses, scan, filtered)
    ) |>
    dplyr::left_join(
      by_max2,
      by = dplyr::join_by(dataset, task, ses, scan, filtered)
    ) |>
    dplyr::left_join(
      by_avg2,
      by = dplyr::join_by(dataset, task, ses, scan, filtered)
    )
}


get_lost_lenient <- function(by_run, mfd_thresh = 0.55) {
  n_subs <- by_run |>
    dplyr::count(dataset, task, ses, scan, filtered, name = "n_sub")

  by_run |>
    dplyr::filter(loc > mfd_thresh) |>
    dplyr::distinct(dataset, task, ses, sub, scan, filtered) |>
    dplyr::count(dataset, task, ses, scan, filtered) |>
    dplyr::right_join(n_subs) |>
    dplyr::mutate(n = dplyr::if_else(is.na(n), 0, n)) |>
    dplyr::mutate(
      lost = n / n_sub,
      lower = qbeta(0.025, 1 / 2 + n, n_sub - n + 1 / 2),
      upper = qbeta(0.975, 1 / 2 + n, n_sub - n + 1 / 2)
    )
}


bind_datasets <- function(datasets) {
  dplyr::bind_rows(datasets, .id = "dataset") |>
    factorize_ses() |>
    dplyr::mutate(scan = factor(scan, ordered = TRUE)) |>
    dplyr::select(
      dataset,
      sub,
      ses,
      task,
      scan,
      t,
      time,
      tidyselect::contains("frame")
    ) |>
    tidyr::pivot_longer(
      tidyselect::contains("frame"),
      names_to = "filtered",
      values_to = "framewise_displacement"
    ) |>
    dplyr::mutate(filtered = stringr::str_detect(filtered, "filtered")) |>
    dplyr::group_by(dataset)
}

# Rows of the cohort-level figures (make_fig_by_run, make_fig_lost_by_cohort):
# datasets in the order of the demographics table, then session (for HCPD, age
# cohort). Single-session datasets get a blank row label. Needs dataset, ses,
# age, and task columns.
add_cohort <- function(.data) {
  ds_levels <- c(
    hcpya = "HCPYA",
    ukb = "UKB",
    hcpd = "HCPD",
    hcpa = "HCPA",
    abcd = "ABCD",
    spacetop = "SpaceTop"
  )
  .data |>
    dplyr::mutate(
      Dataset = factor(ds_levels[dataset], levels = ds_levels),
      group = dplyr::case_when(
        dataset == "hcpd" ~ dplyr::if_else(age < 8, "Age 5-7", "Age 8+"),
        dataset %in% c("ukb", "spacetop") ~ paste("Session", ses),
        dataset == "abcd" ~ as.character(ses),
        .default = ""
      ),
      type = dplyr::if_else(stringr::str_detect(task, "rest"), "Rest", "Task")
    )
}

# Proportion of runs each regime would exclude, pooled over the runs of each
# scan type (rest or task) within the cohorts of add_cohort(). Strict flags come
# from lost_strict2; lenient matches get_lost_lenient (mean FD > mfd_thresh).
summarise_lost_by_cohort <- function(
  by_run,
  lost_strict2,
  demographics,
  mfd_thresh = 0.55
) {
  by_run |>
    dplyr::inner_join(
      lost_strict2,
      by = dplyr::join_by(dataset, task, ses, sub, scan, filtered)
    ) |>
    dplyr::left_join(
      dplyr::distinct(demographics, dataset, sub, ses, age),
      by = dplyr::join_by(dataset, sub, ses)
    ) |>
    add_cohort() |>
    dplyr::summarise(
      n = dplyr::n(),
      strict = mean(exclude),
      lenient = mean(loc > mfd_thresh),
      .by = c(dataset, Dataset, group, type, filtered)
    )
}

# Strict-regime exclusion (raw FD) per participant and cohort: k of n runs
# excluded, with demographics. Cohorts are those of add_cohort(), except that
# HCPD's age cohorts are pooled (the 5-7 cohort is too small to split by
# demographics) and so are SpaceTop's sessions (its demographics are recorded
# once, for session 1, and do not change across sessions).
summarise_lost_by_person <- function(lost_strict2, demographics) {
  lost_strict2 |>
    dplyr::filter(!filtered) |>
    dplyr::mutate(
      ses_demo = dplyr::if_else(dataset == "spacetop", "1", as.character(ses))
    ) |>
    dplyr::left_join(
      dplyr::distinct(demographics, dataset, sub, ses, age, sex, bmi) |>
        dplyr::mutate(ses_demo = as.character(ses), .keep = "unused"),
      by = dplyr::join_by(dataset, sub, ses_demo)
    ) |>
    add_cohort() |>
    dplyr::mutate(
      group = dplyr::if_else(dataset %in% c("hcpd", "spacetop"), "", group)
    ) |>
    dplyr::summarise(
      k = sum(exclude),
      n = dplyr::n(),
      .by = c(dataset, Dataset, group, sub, age, sex, bmi)
    ) |>
    dplyr::filter(!is.na(age), sex %in% c("F", "M")) |>
    dplyr::mutate(p = k / n, sex = factor(sex, levels = c("F", "M")))
}

# Three views of how strict exclusion depends on age, BMI, and sex within each
# cohort of summarise_lost_by_person(), in long form (analysis, Dataset, group,
# variable, level, est, lo, hi):
# - rate: mean share of runs excluded within cohort quartiles of age and BMI
#   and within each sex (participants as units, normal 95% interval)
# - or: odds ratios from one quasibinomial model with age, BMI, and sex
#   together (age and BMI per SD within the cohort; male vs. female)
# - shift: change in the run-weighted mean age and BMI and the percentage of
#   female participants when excluded runs are dropped, with a 95% interval
#   from resampling participants
summarise_lost_demographics <- function(lost_by_person, n_boot = 500) {
  interval <- function(.d) {
    dplyr::mutate(.d, lo = pmax(est - 1.96 * se, 0), hi = pmin(est + 1.96 * se, 1))
  }
  by_quartile <- function(var) {
    lost_by_person |>
      dplyr::filter(!is.na(.data[[var]])) |>
      dplyr::mutate(
        level = paste0("Q", dplyr::ntile(.data[[var]], 4)),
        .by = c(Dataset, group)
      ) |>
      dplyr::summarise(
        est = mean(p),
        se = sd(p) / sqrt(dplyr::n()),
        .by = c(Dataset, group, level)
      ) |>
      dplyr::mutate(variable = var)
  }
  rate <- dplyr::bind_rows(
    by_quartile("age"),
    by_quartile("bmi"),
    lost_by_person |>
      dplyr::summarise(
        est = mean(p),
        se = sd(p) / sqrt(dplyr::n()),
        .by = c(Dataset, group, sex)
      ) |>
      dplyr::mutate(variable = "sex", level = as.character(sex), .keep = "unused")
  ) |>
    interval()

  # SpaceTop has no BMI, so its model and shift omit it
  fit_or <- function(.d, key) {
    has_bmi <- any(!is.na(.d$bmi))
    if (has_bmi) {
      .d <- dplyr::filter(.d, !is.na(bmi))
    }
    f <- if (has_bmi) {
      cbind(k, n - k) ~ scale(age) + scale(bmi) + sex
    } else {
      cbind(k, n - k) ~ scale(age) + sex
    }
    s <- summary(glm(f, family = quasibinomial(), data = .d))$coefficients
    tibble::tibble(term = rownames(s), b = s[, 1], se = s[, 2]) |>
      dplyr::filter(term != "(Intercept)") |>
      dplyr::mutate(
        variable = dplyr::case_when(
          term == "scale(age)" ~ "age",
          term == "scale(bmi)" ~ "bmi",
          .default = "sex"
        ),
        est = exp(b),
        lo = exp(b - 1.96 * se),
        hi = exp(b + 1.96 * se),
        .keep = "none"
      )
  }
  or <- lost_by_person |>
    dplyr::group_by(Dataset, group) |>
    dplyr::group_modify(fit_or) |>
    dplyr::ungroup()

  shift_once <- function(.d) {
    wm <- function(x, w) sum(w * x, na.rm = TRUE) / sum(w[!is.na(x)])
    retained <- .d$n - .d$k
    c(
      age = wm(.d$age, retained) - wm(.d$age, .d$n),
      bmi = if (all(is.na(.d$bmi))) {
        NA_real_
      } else {
        wm(.d$bmi, retained) - wm(.d$bmi, .d$n)
      },
      sex = 100 * (wm(.d$sex == "F", retained) - wm(.d$sex == "F", .d$n))
    )
  }
  shift <- lost_by_person |>
    dplyr::group_by(Dataset, group) |>
    dplyr::group_modify(function(.d, key) {
      boots <- replicate(
        n_boot,
        shift_once(.d[sample.int(nrow(.d), replace = TRUE), ])
      )
      tibble::tibble(
        variable = rownames(boots),
        est = shift_once(.d),
        lo = apply(boots, 1, quantile, 0.025, na.rm = TRUE),
        hi = apply(boots, 1, quantile, 0.975, na.rm = TRUE)
      )
    }) |>
    dplyr::ungroup() |>
    dplyr::filter(!is.na(est))

  dplyr::bind_rows(rate = rate, or = or, shift = shift, .id = "analysis") |>
    dplyr::select(analysis, Dataset, group, variable, level, est, lo, hi)
}

bind_lost <- function(strict, lenient) {
  dplyr::bind_rows(list(lenient = lenient, strict = strict), .id = "type") |>
    dplyr::select(-n, -n_sub)
}


GeomSplitViolin <- ggplot2::ggproto(
  "GeomSplitViolin",
  ggplot2::GeomViolin,
  draw_group = function(self, data, ..., draw_quantiles = NULL) {
    data <- transform(
      data,
      xminv = x - violinwidth * (x - xmin),
      xmaxv = x + violinwidth * (xmax - x)
    )
    grp <- data[1, "group"]
    newdata <- plyr::arrange(
      transform(data, x = if (grp %% 2 == 1) xminv else xmaxv),
      if (grp %% 2 == 1) y else -y
    )
    newdata <- rbind(
      newdata[1, ],
      newdata,
      newdata[nrow(newdata), ],
      newdata[1, ]
    )
    newdata[c(1, nrow(newdata) - 1, nrow(newdata)), "x"] <- round(newdata[
      1,
      "x"
    ])
    if (length(draw_quantiles) > 0 & !scales::zero_range(range(data$y))) {
      stopifnot(all(draw_quantiles >= 0), all(draw_quantiles <= 1))
      quantiles <- ggplot2:::create_quantile_segment_frame(data, draw_quantiles)
      aesthetics <- data[
        rep(1, nrow(quantiles)),
        setdiff(names(data), c("x", "y")),
        drop = FALSE
      ]
      aesthetics$alpha <- rep(1, nrow(quantiles))
      both <- cbind(quantiles, aesthetics)
      quantile_grob <- GeomPath$draw_panel(both, ...)
      ggplot2:::ggname(
        "geom_split_violin",
        grid::grobTree(
          ggplot2::GeomPolygon$draw_panel(newdata, ...),
          quantile_grob
        )
      )
    } else {
      ggplot2:::ggname(
        "geom_split_violin",
        ggplot2::GeomPolygon$draw_panel(newdata, ...)
      )
    }
  }
)

geom_split_violin <- function(
  mapping = NULL,
  data = NULL,
  stat = "ydensity",
  position = "identity",
  ...,
  draw_quantiles = NULL,
  trim = TRUE,
  scale = "area",
  na.rm = FALSE,
  show.legend = NA,
  inherit.aes = TRUE
) {
  ggplot2::layer(
    data = data,
    mapping = mapping,
    stat = stat,
    geom = GeomSplitViolin,
    position = position,
    show.legend = show.legend,
    inherit.aes = inherit.aes,
    params = list(
      trim = trim,
      scale = scale,
      draw_quantiles = draw_quantiles,
      na.rm = na.rm,
      ...
    )
  )
}

write_png <- function(p, file, width, height) {
  ggplot2::ggsave(
    file,
    p,
    device = ragg::agg_png,
    width = width,
    height = height,
    create.dir = TRUE
  )
  file
}

write_tikz <- function(p, file, width, height) {
  ggplot2::ggsave(
    file,
    p,
    device = tikzDevice::tikz,
    width = width,
    height = height,
    standAlone = TRUE
  )
  file
}


get_lost_strict_for_modeling <- function(
  dataset,
  by_run,
  prop_thresh = 0.2,
  mfd_thresh = 0.25,
  max_fd_thresh = 5
) {
  by_prop <- .summarize_by_prop(dataset, threshold = 0.2) |>
    dplyr::mutate(exclude = lost > prop_thresh) |>
    dplyr::distinct(dataset, task, ses, sub, scan, filtered, exclude)

  by_max <- .summarize_by_max(dataset) |>
    dplyr::mutate(exclude = max_fd > max_fd_thresh) |>
    dplyr::distinct(dataset, task, ses, sub, scan, filtered, exclude)

  by_avg <- by_run |>
    dplyr::semi_join(
      dplyr::distinct(dataset, dataset),
      by = dplyr::join_by(dataset)
    ) |>
    dplyr::mutate(exclude = loc > mfd_thresh) |>
    dplyr::distinct(dataset, task, ses, sub, scan, filtered, exclude)

  dplyr::bind_rows(
    list(max = by_max, avg = by_avg, prop = by_prop),
    .id = "how"
  ) |>
    tidyr::pivot_wider(names_from = how, values_from = exclude) |>
    dplyr::mutate(exclude = max | avg | prop) |>
    dplyr::select(dataset, task, ses, sub, scan, filtered, exclude)
}

truncate_to_modal_lengths <- function(d) {
  expected <- d |>
    dplyr::summarise(n_tr = max(t), .by = c(sub, task, ses, scan)) |>
    dplyr::count(n_tr, task, ses, scan) |>
    dplyr::slice_max(
      order_by = n,
      n = 1,
      with_ties = FALSE,
      by = c(task, ses, scan)
    ) |>
    dplyr::select(-n)

  d |>
    dplyr::left_join(expected, by = dplyr::join_by(task, ses, scan)) |>
    dplyr::filter(t <= n_tr) |>
    dplyr::select(-n_tr)
}


# One combined demographics table across all datasets/sessions.
# Returns a tinytable, which renders natively to LaTeX/HTML/Typst/Word so the
# manuscript is not tied to any one output format. `format_tt(escape = TRUE)`
# is essential: the "%" in the Female column is a LaTeX comment character and
# will silently swallow row terminators if left unescaped.
make_demographics_table <- function(by_run, demographics) {
  fmt_mi <- function(x, digits = 0) {
    x <- x[!is.na(x)]
    if (!length(x)) {
      return(NA_character_)
    }
    # Fixed decimals, so e.g. 19.0 is not shortened to 19 within a column.
    q <- formatC(
      stats::quantile(x, c(0.5, 0.25, 0.75)),
      format = "f",
      digits = digits
    )
    glue::glue("{q[1]} ({q[2]}, {q[3]})")
  }
  # Participant-level motion: average of run-wise mean FD within each session,
  # before and after notch filtering (filtered = TRUE).
  fd <- by_run |>
    dplyr::summarise(
      fd = mean(loc[!filtered]),
      fd_filtered = mean(loc[filtered]),
      .by = c(dataset, sub, ses)
    )
  ds_levels <- c(
    hcpya = "HCPYA",
    ukb = "UKB",
    hcpd = "HCPD",
    hcpa = "HCPA",
    abcd = "ABCD",
    spacetop = "SpaceTop"
  )
  demo <- fd |>
    dplyr::left_join(demographics, by = c("dataset", "sub", "ses")) |>
    dplyr::summarise(
      N = dplyr::n_distinct(sub),
      Age = fmt_mi(age, 1),
      BMI = fmt_mi(bmi, 1),
      Female = {
        f <- sum(sex == "F", na.rm = TRUE)
        sprintf("%s (%.0f%%)", format(f, big.mark = ","), 100 * f / dplyr::n())
      },
      FD = fmt_mi(fd, 2),
      FD_filtered = fmt_mi(fd_filtered, 2),
      .by = c(dataset, ses)
    ) |>
    dplyr::filter(!is.na(Age)) |>
    dplyr::mutate(Dataset = factor(ds_levels[dataset], levels = ds_levels)) |>
    dplyr::arrange(Dataset, ses) |>
    dplyr::mutate(
      N = format(N, big.mark = ","),
      BMI = tidyr::replace_na(BMI, "—"),
      Session = dplyr::if_else(ses == "1", "", as.character(ses)),
      Dataset = dplyr::if_else(duplicated(Dataset), "", as.character(Dataset))
    )

  demo |>
    dplyr::select(
      Dataset,
      Session,
      N,
      Age,
      BMI,
      Female,
      `FD (mm)` = FD,
      `Filtered FD (mm)` = FD_filtered
    ) |>
    tinytable::tt() |>
    tinytable::format_tt(escape = TRUE) |>
    tinytable::style_tt(j = 1, bold = TRUE) |>
    # The two FD columns push the table past the text width; shrink it to fit.
    tinytable::theme_latex(resize_direction = "down")
}

# High- vs low-mover demographics, one narrow tinytable. High/low are columns
# under per-dataset spanners so the two groups sit side by side; the group N is
# moved to its own row so the column headers can stay short ("Low"/"High") and
# the table fits the page width. See make_demographics_table for the escape note.
make_highlow_table <- function(group_highlow, demographics) {
  fmt_mi <- function(x, digits = 1) {
    x <- x[!is.na(x)]
    if (!length(x)) {
      return(NA_character_)
    }
    q <- round(stats::quantile(x, c(.5, .25, .75)), digits)
    sprintf("%s (%s, %s)", q[1], q[2], q[3])
  }
  pct <- function(sex, lvl) {
    n <- sum(sex == lvl, na.rm = TRUE)
    sprintf("%s (%.0f%%)", format(n, big.mark = ","), 100 * n / length(sex))
  }
  summ <- group_highlow |>
    dplyr::left_join(demographics, by = c("dataset", "sub")) |>
    dplyr::filter(
      (dataset == "abcd" & ses == "Baseline") | dataset == "hcpya"
    ) |>
    dplyr::summarise(
      N = format(dplyr::n_distinct(sub), big.mark = ","),
      Female = pct(sex, "F"),
      Male = pct(sex, "M"),
      Age = fmt_mi(age),
      BMI = fmt_mi(bmi),
      .by = c(dataset, split)
    ) |>
    dplyr::mutate(
      split = factor(split, levels = c("Low Movers", "High Movers")),
      dataset = factor(dataset, levels = c("abcd", "hcpya"))
    ) |>
    dplyr::arrange(dataset, split)

  wide <- summ |>
    dplyr::mutate(col = paste(dataset, split, sep = "|")) |>
    dplyr::select(col, N, Female, Male, Age, BMI) |>
    tidyr::pivot_longer(-col, names_to = "Characteristic") |>
    tidyr::pivot_wider(names_from = col, values_from = value)

  disp <- data.frame(
    Characteristic = wide$Characteristic,
    wide[["abcd|Low Movers"]],
    wide[["abcd|High Movers"]],
    wide[["hcpya|Low Movers"]],
    wide[["hcpya|High Movers"]],
    check.names = FALSE
  )
  names(disp) <- c("Characteristic", "Low", "High", "Low", "High")

  disp |>
    tinytable::tt() |>
    tinytable::format_tt(escape = TRUE) |>
    tinytable::group_tt(j = list("ABCD (Baseline)" = 2:3, "HCPYA" = 4:5))
}

read_distinct_collect <- function(source) {
  duckplyr::read_parquet_duckdb(source) |>
    dplyr::distinct(sub) |>
    dplyr::collect()
}

get_orig_counts <- function(
  ukb_source,
  spacetop_source,
  hcpya_source,
  hcpa_source,
  hcpd_source,
  abcd_source
) {
  abcd_entities <- get_abcd_entities(abcd_source) |>
    dplyr::distinct(sub) |>
    dplyr::mutate(dataset = "abcd")
  purrr::map(
    list(
      ukb = ukb_source,
      spacetop = spacetop_source,
      hcpya = hcpya_source,
      hcpa = hcpa_source,
      hcpd = hcpd_source
    ),
    read_distinct_collect
  ) |>
    dplyr::bind_rows(.id = "dataset") |>
    dplyr::bind_rows(abcd_entities) |>
    dplyr::count(dataset)
}

# Each raster row is a participant, ordered by average framewise displacement.
# One row per participant encodes far more vertical resolution than can ever be
# drawn, and the resulting embedded images dominated the size of the rendered
# PDF (one ABCD panel set alone was 72 MB). Averaging participants into
# `n_bins` rows along the same ordering discards only resolution that was
# never displayable.
#
# Choosing n_bins: the tightest panels are HCPYA (8 task rows in 7 in) and ABCD
# (4 task rows in a 3.5 in half of a stacked pair), both roughly 0.6 in tall.
# That resolves ~180 rows at 300 dpi and ~360 at 600 dpi, so 256 is fully
# resolved even at 600 dpi while still being oversampled for a 300 dpi print.
# Raising it buys detail no printer or screen will show; lowering it below ~180
# would start to be visible in a 300 dpi figure.
#
# Datasets with fewer than `n_bins` participants are left untouched (SpaceTop,
# at 117 participants, is the only one).
plot_spectrum <- function(spectrums, n_bins = 256) {
  d <- spectrums |> dplyr::select(-ses, -scan, -dataset, -sub)

  binned <- dplyr::n_distinct(d$avg) > n_bins
  if (binned) {
    d <- d |>
      dplyr::mutate(
        avg = as.integer(cut(
          dplyr::dense_rank(avg),
          breaks = n_bins,
          labels = FALSE
        )),
        .by = c(task)
      ) |>
      dplyr::summarise(pxx = mean(pxx), .by = c(param, task, freq, avg))
  } else {
    d <- dplyr::mutate(d, avg = dplyr::dense_rank(avg))
  }

  ylabel <- paste0(
    if (binned) "binned participants" else "participant",
    "\n(<- lower avg fd, higher avg fd ->)"
  )

  d |>
    dplyr::mutate(avg = factor(avg)) |>
    ggplot2::ggplot(ggplot2::aes(y = avg, x = freq)) +
    ggplot2::facet_grid(task ~ param, scales = "free_y") +
    ggplot2::geom_raster(ggplot2::aes(fill = pxx)) +
    ggplot2::scale_fill_viridis_c(option = "turbo") +
    ggplot2::ylab(ylabel) +
    ggplot2::theme(
      axis.ticks.y = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_blank()
    )
}

# Single-measure, two-way consistency ICC, ICC(C,1) (McGraw & Wong, 1996),
# which is psych's "ICC3" (Shrout & Fleiss ICC(3,1)). It removes systematic
# differences between runs or sessions (e.g., motion rising across runs, or
# falling as ABCD participants age). Only participants with every run or
# session are included, so the two-way ANOVA (lmer = FALSE) gives exact F
# tests and confidence intervals.
get_icc <- function(by_run) {
  ukb_abcd <- by_run |>
    dplyr::select(-sem) |>
    dplyr::filter(
      stringr::str_detect(task, "rest"),
      scan == 1,
      dataset %in% c("ukb", "abcd")
    ) |>
    dplyr::group_nest(dataset, filtered) |>
    dplyr::mutate(
      fit = purrr::map(
        data,
        ~ .x |>
          tidyr::pivot_wider(names_from = ses, values_from = loc) |>
          na.omit() |>
          dplyr::select(-task, -scan, -sub) |>
          as.matrix() |>
          psych::ICC(lmer = FALSE) |>
          purrr::pluck("results") |>
          tibble::as_tibble()
      )
    ) |>
    dplyr::select(-data) |>
    tidyr::unnest(fit)

  dd <- by_run |>
    dplyr::select(-sem) |>
    dplyr::filter(!(dataset %in% c("ukb", "spacetop"))) |>
    dplyr::filter(task == "rest") |>
    dplyr::group_nest(dataset, filtered, ses) |>
    dplyr::mutate(
      fit = purrr::map(
        data,
        ~ .x |>
          tidyr::pivot_wider(names_from = scan, values_from = loc) |>
          na.omit() |>
          dplyr::select(`1`:`4`) |>
          as.matrix() |>
          psych::ICC(lmer = FALSE) |>
          purrr::pluck("results") |>
          tibble::as_tibble()
      )
    ) |>
    dplyr::select(-data) |>
    tidyr::unnest(fit) |>
    dplyr::bind_rows(ukb_abcd) |>
    dplyr::filter(type == "ICC3", !filtered) |>
    dplyr::rename(lower = `lower bound`, upper = `upper bound`)
}


# Stops the render when a statement typed into index.qmd no longer matches the
# data. `ok` holds the checks, `claim` quotes the statement and says where it
# appears, and `value` gives the current value(s) for the message.
check_claim <- function(ok, claim, value) {
  if (length(ok) == 0 || !isTRUE(all(ok))) {
    if (is.numeric(value)) {
      value <- signif(value, 3)
    }
    if (!is.null(names(value))) {
      value <- paste(names(value), value, sep = " = ")
    }
    stop(
      "index.qmd: \"",
      claim,
      "\" no longer matches the data (now ",
      paste(value, collapse = ", "),
      "). Update the text and this check.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

format_icc <- function(row) {
  p <- if (row$p < 0.001) "p < 0.001" else sprintf("p = %.3f", row$p)
  glue::glue(
    "$_{[round(row$lower, 2)]}{[round(row$ICC, 2)]}_{[round(row$upper, 2)]}$ ($F([row$df1],[row$df2]) = [round(row$F, 2)], [p]$)",
    .open = "[",
    .close = "]"
  ) |>
    knitr::asis_output()
}


get_compare_datasets_fit <- function(by_run, demographics, bpm_src) {
  bpm <- duckplyr::read_parquet_duckdb(bpm_src) |>
    dplyr::select(
      sub = participant_id,
      ses = session_id,
      mh_t_bpm__ext_tscore,
      mh_t_bpm__int_tscore,
      mh_t_bpm__attn_tscore
    ) |>
    dplyr::filter(ses %in% c("ses-00A", "ses-02A", "ses-04A", "ses-06A")) |>
    dplyr::mutate(sub = stringr::str_remove(sub, "sub-")) |>
    convert_abcd_ses() |>
    tidyr::pivot_longer(mh_t_bpm__ext_tscore:mh_t_bpm__attn_tscore) |>
    na.omit() |>
    dplyr::summarise(value = mean(value), .by = c(sub, name)) |>
    tidyr::pivot_wider()

  d <- by_run |>
    dplyr::filter(
      dataset %in% c("hcpd", "abcd"),
      !filtered,
      stringr::str_detect(task, "rest")
    ) |>
    dplyr::left_join(dplyr::distinct(
      demographics,
      dataset,
      sub,
      age,
      ses,
      bmi,
      sex,
      deviceserialnumber,
      manufacturer
    )) |>
    dplyr::left_join(bpm) |>
    dplyr::mutate(dplyr::across(
      tidyselect::contains("mh_t_bpm"),
      ~ dplyr::if_else(is.na(.x), 0, .x)
    )) |>
    dplyr::mutate(
      external = mh_t_bpm__ext_tscore > 65,
      internal = mh_t_bpm__int_tscore > 65,
      attention = mh_t_bpm__attn_tscore > 65,
      deviceserialnumber = dplyr::if_else(
        is.na(deviceserialnumber),
        "hcpd",
        deviceserialnumber
      ),
      manufacturer = dplyr::if_else(
        is.na(manufacturer),
        "SIEMENS_HCD",
        manufacturer
      ),
      ses = factor(ses, ordered = FALSE)
    )

  glmmTMB::glmmTMB(
    loc ~ external +
      internal +
      attention +
      age * bmi * sex +
      manufacturer +
      manufacturer:age +
      (1 | sub),
    data = d
  )
}

format_tidy_contrast <- function(row, digits = 3) {
  if (row$p.value < 0.001) {
    p <- "p < 0.001"
  } else if (row$p.value < 0.01) {
    p <- "p < 0.01"
  } else if (row$p.value < 0.05) {
    p <- "p < 0.05"
  } else {
    p <- "p > 0.05"
  }
  str <- glue::glue(
    "$_{[round(row$conf.low, digits)]}{[round(row$estimate, digits)]}_{[round(row$conf.high, digits)]}$, $[p]$",
    .open = "[",
    .close = "]"
  )
  glue::glue("`[str]`{=latex}", .open = "[", .close = "]")
}


get_rest_fit <- function(by_run, demographics) {
  d <- by_run |>
    dplyr::filter(!filtered, stringr::str_detect(task, "rest")) |>
    dplyr::left_join(dplyr::distinct(
      demographics,
      dataset,
      sub,
      age,
      ses,
      bmi,
      sex,
    )) |>
    dplyr::mutate(ses = factor(ses, ordered = FALSE))

  glmmTMB::glmmTMB(
    loc ~ age * bmi * sex + dataset + dataset:age + (1 | sub),
    data = d
  )
}

# For each ABCD participant and session, the resting-state mean framewise
# displacement from the ABCC motion files analysed here (abcc) and from the
# ABCD release's mr_y_qc__mot table (abcd), with their difference and average.
get_abcc_vs_abcd <- function(abcd, mr_y_qc__mot) {
  abcc <- abcd |>
    dplyr::filter(task == "rest") |>
    dplyr::summarise(
      framewise_displacement = mean(framewise_displacement),
      .by = c(sub, ses)
    )

  abcd0 <- duckplyr::read_parquet_duckdb(mr_y_qc__mot, prudence = "lavish") |>
    dplyr::rename(sub = participant_id, ses = session_id) |>
    dplyr::mutate(sub = stringr::str_remove(sub, "sub-")) |>
    dplyr::select(
      sub,
      framewise_displacement = mr_y_qc__mot__rsfmri__mot_mean,
      ses
    ) |>
    dplyr::collect() |>
    convert_abcd_ses()

  dplyr::bind_rows(list(abcc = abcc, abcd = abcd0), .id = "dataset") |>
    tidyr::pivot_wider(
      names_from = dataset,
      values_from = framewise_displacement
    ) |>
    dplyr::mutate(.diff = abcd - abcc, .avg = (abcd + abcc) / 2)
}

plot_abcc_abcd <- function(abcc_vs_abcd) {
  abcc_vs_abcd |>
    ggplot2::ggplot(ggplot2::aes(x = .avg, y = .diff)) +
    ggplot2::facet_wrap(~ses) +
    agree::geom_ba() +
    scattermore::geom_scattermore(pointsize = 2, alpha = 0.5) +
    ggplot2::ylab("Motion Difference: ABCD - ABCC (mm)") +
    ggplot2::xlab("Motion Average: (ABCD + ABCC)/2 (mm)")
}

# Among the sessions with both measures (get_abcc_vs_abcd), the number in which
# ABCD's motion exceeds ABCC's by more than `gap` mm and the mean difference
# (ABCD - ABCC), by session and over all sessions ("All"), next to the number
# of ABCD runs analysed (all tasks).
summarise_abcc_vs_abcd <- function(abcc_vs_abcd, by_run, gap = 0.5) {
  runs <- by_run |>
    dplyr::filter(dataset == "abcd", !filtered) |>
    dplyr::collect() |>
    dplyr::count(ses, name = "n_runs") |>
    dplyr::mutate(ses = as.character(ses))
  runs <- dplyr::bind_rows(
    runs,
    tibble::tibble(ses = "All", n_runs = sum(runs$n_runs))
  )

  both <- abcc_vs_abcd |>
    dplyr::filter(!is.na(.diff)) |>
    dplyr::mutate(ses = as.character(ses))

  dplyr::bind_rows(both, dplyr::mutate(both, ses = "All")) |>
    dplyr::summarise(
      n_compared = dplyr::n(),
      n_over = sum(.diff > gap),
      mean_diff = mean(.diff),
      .by = ses
    ) |>
    dplyr::left_join(runs, by = dplyr::join_by(ses))
}
