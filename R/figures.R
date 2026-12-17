make_fig_demographics <- function(
  by_run,
  demographics,
  mriqc_src,
  base_size = 11
) {
  mriqc <- duckplyr::read_parquet_duckdb(mriqc_src, prudence = "lavish") |>
    dplyr::filter(stringr::str_detect(task_id, "rest")) |>
    dplyr::select(id = `_id`, fd_mean) |>
    dplyr::collect() |>
    dplyr::mutate(dataset = "mriqc")

  all_by_run <- by_run |>
    dplyr::filter(!filtered, stringr::str_detect(task, "rest")) |>
    dplyr::left_join(dplyr::distinct(
      demographics,
      dataset,
      sub,
      ses,
      age,
      sex,
      bmi
    )) |>
    dplyr::mutate(
      dataset = dplyr::replace_values(
        dataset,
        "abcd" ~ "ABCD",
        "hcpa" ~ "HCPA",
        "hcpd" ~ "HCPD",
        "hcpya" ~ "HCPYA",
        "ukb" ~ "UKB",
        "spacetop" ~ "SpaceTop"
      ) |>
        as.factor()
    ) |>
    dplyr::rename(sex = sex)

  ranges <- all_by_run |>
    dplyr::summarise(
      xmin = quantile(age, 0.975, na.rm = TRUE),
      xmax = quantile(age, 0.025, na.rm = TRUE),
      .by = dataset
    ) |>
    dplyr::mutate(y = seq(-.08, 0, by = 0.02))

  a <- all_by_run |>
    ggplot2::ggplot(ggplot2::aes(x = age, color = dataset)) +
    scattermore::geom_scattermore(
      ggplot2::aes(y = loc),
      alpha = 0.5,
      pointsize = 1
    ) +
    ggplot2::geom_segment(
      ggplot2::aes(x = xmin, xend = xmax, y = y),
      data = ranges
    ) +
    ggplot2::geom_smooth(
      ggplot2::aes(y = loc, group = dataset),
      method = "lm",
      formula = y ~ x
    ) +
    ggplot2::coord_cartesian(ylim = c(-0.1, 1)) +
    ggplot2::scale_color_viridis_d(name = NULL, option = "turbo") +
    ggplot2::ylab("Framewise\nDisp. (mm)") +
    ggplot2::xlab("Age (years)") +
    ggplot2::theme_gray(base_size = base_size) +
    ggplot2::guides(color = ggplot2::guide_legend(nrow = 1))

  ranges_bmi <- all_by_run |>
    dplyr::filter(stringr::str_detect(dataset, "SpaceTop", TRUE)) |>
    dplyr::summarise(
      xmin = quantile(bmi, 0.975, na.rm = TRUE),
      xmax = quantile(bmi, 0.025, na.rm = TRUE),
      .by = dataset
    ) |>
    dplyr::left_join(
      dplyr::select(ranges, dataset, y),
      by = dplyr::join_by(dataset)
    )

  b <- all_by_run |>
    dplyr::filter(!is.na(bmi)) |>
    ggplot2::ggplot(ggplot2::aes(x = bmi, color = dataset)) +
    scattermore::geom_scattermore(
      ggplot2::aes(y = loc),
      alpha = 0.5,
      pointsize = 1
    ) +
    ggplot2::geom_segment(
      ggplot2::aes(x = xmin, xend = xmax, y = y),
      data = ranges_bmi
    ) +
    ggplot2::geom_smooth(
      ggplot2::aes(y = loc, group = dataset),
      method = "lm",
      formula = y ~ x
    ) +
    ggplot2::coord_cartesian(ylim = c(-0.1, 1)) +
    ggplot2::scale_color_viridis_d(
      option = "turbo",
      guide = "none",
      drop = FALSE
    ) +
    ggplot2::ylab("Framewise\nDisp. (mm)") +
    ggplot2::xlab("Body Mass Index") +
    ggplot2::theme_gray(base_size = base_size)

  summary_data <- all_by_run |>
    dplyr::filter(sex %in% c("F", "M")) |>
    dplyr::summarise(
      mean = median(loc),
      min = quantile(loc, 0.25),
      max = quantile(loc, 0.75),
      .by = c(sex, dataset)
    )

  c <- all_by_run |>
    dplyr::filter(sex %in% c("F", "M")) |>
    ggplot2::ggplot(ggplot2::aes(x = dataset, color = sex, y = loc)) +
    geom_split_violin(trim = FALSE, alpha = 0.5) +
    ggplot2::geom_pointrange(
      data = summary_data,
      ggplot2::aes(dataset, mean, ymin = min, ymax = max, color = sex),
      shape = 20, # 95,
      position = ggplot2::position_dodge(width = 0.25)
    ) +
    ggplot2::coord_cartesian(ylim = c(-0.1, 1)) +
    ggplot2::ylab("Framewise\nDisp. (mm)") +
    ggplot2::xlab(NULL) +
    ggplot2::theme_gray(base_size = base_size) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1)
    )

  d <- mriqc |>
    dplyr::filter(fd_mean < quantile(fd_mean, 0.99)) |>
    ggplot2::ggplot(ggplot2::aes(x = dataset, y = fd_mean)) +
    ggdist::stat_slab(
      ggplot2::aes(thickness = ggplot2::after_stat(pdf * n)),
      scale = 0.7,
      orientation = "vertical"
    ) +
    ggdist::stat_dotsinterval(
      side = "bottom",
      scale = 0.7,
      slab_linewidth = NA,
      orientation = "vertical",
      quantiles = 100
    ) +
    ggplot2::coord_cartesian(ylim = c(-0.1, 1)) +
    ggplot2::ylab("Framewise\nDisp. (mm)") +
    ggplot2::xlab(NULL) +
    ggplot2::theme_gray(base_size = base_size)

  a +
    b +
    c +
    d +
    patchwork::plot_annotation(tag_levels = "a", tag_suffix = ")") +
    patchwork::plot_layout(nrow = 2, guides = "collect") &
    ggplot2::theme(legend.position = "bottom", legend.box = "vertical")
}

plot_hcp_fd <- function(
  hcp_tmp,
  hcpya_events,
  task,
  fd_max_y = 0.5,
  base_size = 11
) {
  hcpya_events <- hcpya_events |>
    dplyr::mutate(scan = glue::glue("Scan: {scan}"))

  hcp_tmp <- hcp_tmp |> dplyr::mutate(scan = glue::glue("Scan: {scan}"))

  hcp_tmp |>
    dplyr::filter(stringr::str_detect(task, .env$task)) |>
    ggplot2::ggplot(ggplot2::aes(x = time, y = median)) +
    ggplot2::facet_grid(scan ~ task, scales = "free_x") +
    ggplot2::geom_rect(
      data = dplyr::filter(hcpya_events, stringr::str_detect(task, .env$task)),
      ggplot2::aes(
        xmin = onset,
        xmax = onset + duration,
        ymin = Inf,
        ymax = -Inf,
        fill = type
      ),
      alpha = 0.5,
      inherit.aes = FALSE
    ) +
    ggplot2::geom_line() +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = median - 2 * sem, ymax = median + 2 * sem),
      alpha = 0.5
    ) +
    ggplot2::ylab("Framewise Disp. (mm)") +
    ggplot2::xlab("Time (s)") +
    ggplot2::scale_fill_viridis_d(option = "turbo") +
    ggplot2::theme_gray(base_size = base_size) +
    ggplot2::theme(legend.position = "bottom") +
    ggplot2::coord_cartesian(ylim = c(0, fd_max_y))
}

make_fig_by_time_hcpd <- function(
  hcpd,
  hcpd_event_times,
  by_time,
  filtered = FALSE,
  base_size = 11
) {
  hcpd <- hcpd |>
    dplyr::count(task, run, ped, scan) |>
    dplyr::slice_max(order_by = n, n = 1, by = c(task, scan)) |>
    dplyr::select(task, ped, scan)

  hcpd_events <- hcpd_event_times |>
    dplyr::rename(ped = dir, type = trial_label) |>
    dplyr::mutate(task = stringr::str_to_lower(task)) |>
    dplyr::left_join(hcpd)

  a <- plot_hcp_fd(
    dplyr::filter(by_time, dataset == "hcpd", filtered == .env$filtered) |>
      dplyr::mutate(time = time / .72 * .8),
    hcpd_events,
    "carit",
    fd_max_y = .2,
    base_size = base_size
  )
  b <- plot_hcp_fd(
    dplyr::filter(by_time, dataset == "hcpd", filtered == .env$filtered) |>
      dplyr::mutate(time = time / .72 * .8),
    hcpd_events,
    "emotion",
    fd_max_y = .2,
    base_size = base_size
  )
  c <- plot_hcp_fd(
    dplyr::filter(by_time, dataset == "hcpd", filtered == .env$filtered) |>
      dplyr::mutate(time = time / .72 * .8),
    hcpd_events,
    "guessing",
    fd_max_y = .2,
    base_size = base_size
  ) +
    ggplot2::guides(fill = ggplot2::guide_legend(nrow = 1, byrow = TRUE))

  d <- dplyr::filter(by_time, dataset == "hcpd", filtered == .env$filtered) |>
    dplyr::mutate(time = time / .72 * .8) |>
    dplyr::filter(task == "rest") |>
    ggplot2::ggplot(ggplot2::aes(x = time, y = median, group = scan)) +
    ggplot2::facet_wrap(~task, scales = "free_x") +
    ggplot2::geom_line(ggplot2::aes(color = scan)) +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = median - 2 * sem, ymax = median + 2 * sem),
      alpha = 0.5
    ) +
    ggplot2::ylab("Framewise Disp. (mm)") +
    ggplot2::xlab("Time (s)") +
    ggplot2::guides(color = ggplot2::guide_legend(nrow = 1, byrow = TRUE)) +
    ggplot2::theme_gray(base_size = base_size) +
    ggplot2::theme(legend.position = "bottom") +
    ggplot2::coord_cartesian(ylim = c(0, 0.2))

  a +
    b +
    c +
    d +
    patchwork::plot_layout(nrow = 2) +
    patchwork::plot_annotation(title = "HCPD")
}

make_fig_by_time_hcpa <- function(
  hcpa,
  hcpa_event_times,
  by_time,
  filtered = FALSE,
  base_size = 11
) {
  hcpa <- hcpa |>
    dplyr::count(task, run, ped, scan) |>
    dplyr::slice_max(order_by = n, n = 1, by = c(task, scan)) |>
    dplyr::select(task, ped, scan)

  hcpa_events <- hcpa_event_times |>
    dplyr::rename(ped = dir, type = trial_label) |>
    dplyr::mutate(task = stringr::str_to_lower(task)) |>
    dplyr::left_join(hcpa)

  a <- plot_hcp_fd(
    dplyr::filter(by_time, dataset == "hcpa", filtered == .env$filtered) |>
      dplyr::mutate(time = time / .72 * .8),
    hcpa_events,
    "carit",
    fd_max_y = .2,
    base_size = base_size
  )
  b <- plot_hcp_fd(
    dplyr::filter(by_time, dataset == "hcpa", filtered == .env$filtered) |>
      dplyr::mutate(time = time / .72 * .8),
    hcpa_events,
    "facename",
    fd_max_y = .2,
    base_size = base_size
  )
  c <- plot_hcp_fd(
    dplyr::filter(by_time, dataset == "hcpa", filtered == .env$filtered) |>
      dplyr::mutate(time = time / .72 * .8),
    hcpa_events,
    "vismotor",
    fd_max_y = 0.2,
    base_size = base_size
  )

  d <- dplyr::filter(by_time, dataset == "hcpa", filtered == .env$filtered) |>
    dplyr::mutate(time = time / .72 * .8) |>
    dplyr::filter(task == "rest") |>
    ggplot2::ggplot(ggplot2::aes(x = time, y = median, group = scan)) +
    ggplot2::facet_wrap(~task, scales = "free_x") +
    ggplot2::geom_line(ggplot2::aes(color = scan)) +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = median - 2 * sem, ymax = median + 2 * sem),
      alpha = 0.5
    ) +
    ggplot2::ylab("Framewise Disp. (mm)") +
    ggplot2::xlab("Time (s)") +
    ggplot2::guides(color = ggplot2::guide_legend(nrow = 1, byrow = TRUE)) +
    ggplot2::theme_gray(base_size = base_size) +
    ggplot2::theme(legend.position = "bottom") +
    ggplot2::coord_cartesian(ylim = c(0, 0.2))

  p <- a +
    b +
    c +
    d +
    patchwork::plot_layout(nrow = 2) +
    patchwork::plot_annotation(title = "HCPA") &
    ggplot2::theme(legend.position = "bottom")
}

make_fig_by_time_hcpya <- function(
  by_time,
  hcpya_events,
  filtered = FALSE,
  base_size = 11
) {
  by_time <- by_time |> dplyr::filter(filtered == .env$filtered)

  hcp_tmp <- by_time |> dplyr::filter(dataset == "hcpya")

  a <- plot_hcp_fd(
    hcp_tmp,
    hcpya_events,
    "wm",
    fd_max_y = .2,
    base_size = base_size
  )
  b <- plot_hcp_fd(
    hcp_tmp,
    hcpya_events,
    "gambling",
    fd_max_y = .2,
    base_size = base_size
  )
  c <- plot_hcp_fd(
    hcp_tmp,
    hcpya_events,
    "motor",
    fd_max_y = .2,
    base_size = base_size
  )
  d0 <- dplyr::filter(by_time, dataset == "hcpya") |>
    dplyr::filter(task == "rest") |>
    ggplot2::ggplot(ggplot2::aes(x = time, y = median, group = scan)) +
    ggplot2::facet_wrap(~task, scales = "free_x") +
    ggplot2::geom_line(ggplot2::aes(color = scan)) +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = median - 2 * sem, ymax = median + 2 * sem),
      alpha = 0.5
    ) +
    ggplot2::ylab("Framewise Disp. (mm)") +
    ggplot2::xlab("Time (s)") +
    ggplot2::theme_gray(base_size = base_size) +
    ggplot2::theme(legend.position = "bottom") +
    ggplot2::coord_cartesian(ylim = c(0, 0.2))

  d <- plot_hcp_fd(hcp_tmp, hcpya_events, "language", fd_max_y = .2)
  e <- plot_hcp_fd(hcp_tmp, hcpya_events, "social", fd_max_y = .2)
  f <- plot_hcp_fd(hcp_tmp, hcpya_events, "relational", fd_max_y = .2)
  g <- plot_hcp_fd(hcp_tmp, hcpya_events, "emotion", fd_max_y = .2)

  p <- a +
    b +
    c +
    d0 +
    d +
    e +
    f +
    g +
    patchwork::plot_layout(
      design = "
  1234
  5678
  "
    ) +
    patchwork::plot_annotation("HCPYA") &
    ggplot2::theme(legend.position = "bottom")
}

make_fig_by_time_ukb <- function(
  by_time,
  ukb_responses,
  ukb_events,
  filtered = FALSE,
  base_size = 11
) {
  by_time |>
    dplyr::filter(dataset == "ukb", ses == "2", filtered == .env$filtered) |>
    ggplot2::ggplot() +
    ggplot2::facet_wrap(~task, scales = "free_x", nrow = 1) +
    ggplot2::geom_vline(
      ggplot2::aes(xintercept = onset),
      data = ukb_responses,
      alpha = 0.5
    ) +
    ggplot2::geom_rect(
      data = dplyr::mutate(
        ukb_events,
        type = stringr::str_to_lower(type),
        task = "faces/shapes"
      ),
      ggplot2::aes(xmin = onset, xmax = onset + duration, fill = type),
      ymax = Inf,
      ymin = -Inf,
      alpha = 0.2
    ) +
    ggplot2::geom_line(ggplot2::aes(x = time, y = median, color = scan)) +
    ggplot2::ylab("Framewise Disp. (mm)") +
    ggplot2::xlab("Time (s)") +
    ggplot2::coord_cartesian(ylim = c(0, 0.3)) +
    ggplot2::scale_colour_viridis_d(
      option = "turbo",
      drop = FALSE,
      guide = "none"
    ) +
    ggplot2::ggtitle("UKB") +
    ggplot2::theme_gray(base_size = base_size) +
    ggplot2::theme(legend.position = "bottom")
}

make_fig_by_time_abcd <- function(
  by_time,
  abcd_events,
  filtered = FALSE,
  base_size = 11
) {
  by_time |>
    dplyr::filter(dataset == "abcd", filtered == .env$filtered) |>
    ggplot2::ggplot() +
    ggplot2::facet_grid(ses ~ task, scales = "free_x") +
    ggplot2::geom_line(ggplot2::aes(x = time, y = median, color = scan)) +
    ggplot2::ylab("Framewise Displacement") +
    ggplot2::xlab("Time (sec)") +
    ggplot2::coord_cartesian(ylim = c(0, 0.3)) +
    ggplot2::scale_colour_viridis_d(
      option = "turbo",
      drop = FALSE,
      guide = "none"
    ) +
    ggplot2::ggtitle("ABCD") +
    ggplot2::geom_rect(
      ggplot2::aes(
        xmin = onset,
        xmax = onset + duration,
        ymin = Inf,
        ymax = -Inf,
        fill = type
      ),
      data = abcd_events,
      alpha = 0.5,
      inherit.aes = FALSE
    ) +
    ggplot2::theme_gray(base_size = base_size) +
    ggplot2::theme(legend.position = "bottom")
}


make_fig_by_time_spacetop <- function(
  by_time,
  filtered = FALSE,
  base_size = 11
) {
  by_time |>
    dplyr::filter(
      dataset == "spacetop",
      time < 400,
      time > 0,
      filtered == .env$filtered
    ) |>
    ggplot2::ggplot(ggplot2::aes(group = ses, color = scan)) +
    ggplot2::facet_wrap(~task, scales = "free") +
    ggplot2::geom_line(ggplot2::aes(x = time, y = median)) +
    ggplot2::ylab("Framewise Disp. (mm)") +
    ggplot2::xlab("Time (s)") +
    ggplot2::coord_cartesian(ylim = c(0, 0.2)) +
    ggplot2::ggtitle("SpaceTop") +
    ggplot2::scale_colour_viridis_d(option = "turbo", drop = FALSE) +
    ggplot2::guides(color = ggplot2::guide_legend(nrow = 1)) +
    ggplot2::theme_gray(base_size = base_size) +
    ggplot2::theme(legend.position = "bottom")
}

# Main-text summary of the make_fig_by_time_* figures (which move to the
# supplement): (a) resting-state FD over time in every dataset with rest scans,
# averaged over runs (and ABCD sessions), with panel widths proportional to run
# length so time has the same scale in every panel; (b, c) the two task examples
# discussed in the text. Event colors are categorical slots (aqua and yellow at
# their darker steps); (c) avoids the hues of (b) so no color means two things.
make_fig_by_time <- function(
  by_time,
  hcpya_events,
  ukb_events,
  ukb_responses,
  filtered = FALSE,
  base_size = 10
) {
  ds_levels <- c(
    hcpya = "HCPYA",
    ukb = "UKB",
    hcpd = "HCPD",
    hcpa = "HCPA",
    abcd = "ABCD"
  )
  by_time <- dplyr::filter(by_time, filtered == .env$filtered, t > 0)
  fd_ribbon <- ggplot2::geom_ribbon(
    ggplot2::aes(ymin = median - 2 * sem, ymax = median + 2 * sem),
    alpha = 0.5
  )
  fd_axes <- list(
    ggplot2::ylab("Framewise Disp. (mm)"),
    ggplot2::xlab("Time (s)"),
    ggplot2::coord_cartesian(ylim = c(0, 0.25))
  )

  # HCPD "rest" is the 8+ cohort (5-7 year-olds had resta/restb). UKB is
  # session 2, as in make_fig_by_time_ukb.
  a <- by_time |>
    dplyr::filter(
      task == "rest",
      dataset %in% names(ds_levels),
      !(dataset == "ukb" & ses != "2")
    ) |>
    # time assumes the HCPYA TR (0.72 s); HCPA and HCPD used 0.8 s
    dplyr::mutate(
      time = dplyr::if_else(
        dataset %in% c("hcpa", "hcpd"),
        time / .72 * .8,
        time
      )
    ) |>
    dplyr::summarise(
      median = mean(median),
      sem = mean(sem),
      time = mean(time),
      .by = c(dataset, t)
    ) |>
    dplyr::mutate(Dataset = factor(ds_levels[dataset], levels = ds_levels)) |>
    ggplot2::ggplot(ggplot2::aes(x = time, y = median)) +
    ggplot2::facet_grid(~Dataset, scales = "free_x", space = "free_x") +
    fd_ribbon +
    ggplot2::geom_line() +
    # No right-hand padding, so a panel's last tick never collides with the
    # first tick of the next panel
    ggplot2::scale_x_continuous(
      breaks = seq(0, 800, by = 200),
      expand = ggplot2::expansion(mult = c(0.02, 0))
    ) +
    fd_axes +
    ggplot2::ggtitle("Resting state")

  motor_types <- c(
    cue = "Cue",
    lh = "Hand",
    rh = "Hand",
    lf = "Foot",
    rf = "Foot",
    t = "Tongue"
  )
  b <- by_time |>
    dplyr::filter(dataset == "hcpya", task == "motor") |>
    dplyr::mutate(scan = paste("Scan", scan)) |>
    ggplot2::ggplot(ggplot2::aes(x = time, y = median)) +
    ggplot2::facet_grid(scan ~ .) +
    ggplot2::geom_rect(
      data = hcpya_events |>
        dplyr::filter(task == "motor") |>
        dplyr::mutate(
          scan = paste("Scan", scan),
          type = factor(motor_types[type], levels = unique(motor_types))
        ),
      ggplot2::aes(
        xmin = onset,
        xmax = onset + duration,
        ymin = -Inf,
        ymax = Inf,
        fill = type
      ),
      alpha = 0.4,
      inherit.aes = FALSE
    ) +
    fd_ribbon +
    ggplot2::geom_line() +
    ggplot2::scale_fill_manual(
      values = c(
        Cue = "grey60",
        Hand = "#2a78d6",
        Foot = "#d95926",
        Tongue = "#199e70"
      ),
      name = NULL
    ) +
    fd_axes +
    ggplot2::ggtitle("HCPYA motor task")

  # Every participant saw the same timing, so button presses (thin lines) are
  # at fixed times
  c <- by_time |>
    dplyr::filter(dataset == "ukb", ses == "2", task == "faces/shapes") |>
    ggplot2::ggplot(ggplot2::aes(x = time, y = median)) +
    ggplot2::geom_rect(
      data = ukb_events,
      ggplot2::aes(
        xmin = onset,
        xmax = onset + duration,
        ymin = -Inf,
        ymax = Inf,
        fill = type
      ),
      alpha = 0.4,
      inherit.aes = FALSE
    ) +
    ggplot2::geom_vline(
      ggplot2::aes(xintercept = onset),
      data = ukb_responses,
      color = "grey30",
      linewidth = 0.2
    ) +
    fd_ribbon +
    ggplot2::geom_line() +
    ggplot2::scale_fill_manual(
      values = c(Faces = "#4a3aa7", Shapes = "#c98500"),
      name = NULL
    ) +
    fd_axes +
    ggplot2::ggtitle("UKB faces/shapes task")

  a /
    (b | c) +
    patchwork::plot_layout(heights = c(1, 1.3)) +
    patchwork::plot_annotation(tag_levels = "a", tag_suffix = ")") &
    ggplot2::theme_gray(base_size = base_size) &
    ggplot2::theme(legend.position = "bottom")
}


# Supplementary version of make_fig_by_run: one box per task and scan, with
# separate panels for each dataset and session.
make_fig_by_run_detail <- function(
  by_run,
  demographics,
  filtered = FALSE,
  base_size = 10
) {
  a <- by_run |>
    dplyr::filter(dataset == "hcpya", filtered == .env$filtered) |>
    ggplot2::ggplot(ggplot2::aes(y = task, color = scan, x = loc)) +
    ggplot2::geom_boxplot(
      outliers = FALSE,
      position = ggplot2::position_dodge(preserve = "single")
    ) +
    ggplot2::xlab("Framewise Disp. (mm)") +
    ggplot2::ylab(NULL) +
    ggplot2::coord_cartesian(xlim = c(0, 1)) +
    ggplot2::scale_colour_viridis_d(
      option = "turbo",
      drop = FALSE,
      guide = "none"
    ) +
    ggplot2::ggtitle("HCPYA")

  b <- by_run |>
    dplyr::filter(!is.na(scan), filtered == .env$filtered) |>
    dplyr::filter(dataset == "hcpd") |>
    dplyr::left_join(demographics, by = dplyr::join_by(dataset, sub, ses)) |>
    dplyr::mutate(cohort = dplyr::if_else(age < 8, "5-7", "8+")) |>
    ggplot2::ggplot(ggplot2::aes(y = task, color = scan, x = loc)) +
    ggplot2::facet_wrap(
      ~cohort,
      nrow = 2,
      labeller = "label_both",
      drop = TRUE,
      scales = "free_y"
    ) +
    ggplot2::geom_boxplot(
      outliers = FALSE,
      position = ggplot2::position_dodge(preserve = "single")
    ) +
    ggplot2::xlab("Framewise Disp. (mm)") +
    ggplot2::ylab(NULL) +
    ggplot2::coord_cartesian(xlim = c(0, 1)) +
    ggplot2::scale_colour_viridis_d(
      option = "turbo",
      drop = FALSE,
      guide = "none"
    ) +
    ggplot2::ggtitle("HCPD")

  c <- by_run |>
    dplyr::filter(dataset == "hcpa", filtered == .env$filtered) |>
    ggplot2::ggplot(ggplot2::aes(y = task, color = scan, x = loc)) +
    ggplot2::geom_boxplot(
      outliers = FALSE,
      position = ggplot2::position_dodge(preserve = "single")
    ) +
    ggplot2::xlab("Framewise Disp. (mm)") +
    ggplot2::ylab(NULL) +
    ggplot2::coord_cartesian(xlim = c(0, 1)) +
    ggplot2::scale_colour_viridis_d(
      option = "turbo",
      drop = FALSE,
      guide = "none"
    ) +
    ggplot2::ggtitle("HCPA")

  d <- by_run |>
    dplyr::filter(dataset == "ukb", filtered == .env$filtered) |>
    ggplot2::ggplot(ggplot2::aes(y = task, color = scan, x = loc)) +
    ggplot2::facet_wrap(~ses, nrow = 2, labeller = "label_both") +
    ggplot2::geom_boxplot(
      outliers = FALSE,
      position = ggplot2::position_dodge(preserve = "single")
    ) +
    ggplot2::xlab("Framewise Disp. (mm)") +
    ggplot2::ylab(NULL) +
    ggplot2::coord_cartesian(xlim = c(0, 1)) +
    ggplot2::scale_colour_viridis_d(
      option = "turbo",
      drop = FALSE,
      guide = "none"
    ) +
    ggplot2::ggtitle("UKB")

  e <- by_run |>
    dplyr::filter(!is.na(scan), filtered == .env$filtered) |>
    dplyr::filter(dataset == "abcd") |>
    ggplot2::ggplot(ggplot2::aes(y = task, color = scan, x = loc)) +
    ggplot2::facet_wrap(~ses, nrow = 3, labeller = "label_both") +
    ggplot2::geom_boxplot(
      outliers = FALSE,
      position = ggplot2::position_dodge(preserve = "single")
    ) +
    ggplot2::xlab("Framewise Disp. (mm)") +
    ggplot2::ylab(NULL) +
    ggplot2::coord_cartesian(xlim = c(0, 1)) +
    ggplot2::scale_colour_viridis_d(
      option = "turbo",
      drop = FALSE,
      guide = "none"
    ) +
    ggplot2::ggtitle("ABCD")

  f <- by_run |>
    dplyr::filter(!is.na(scan), filtered == .env$filtered) |>
    dplyr::filter(dataset == "spacetop") |>
    ggplot2::ggplot(ggplot2::aes(y = task, color = scan, x = loc)) +
    ggplot2::facet_wrap(~ses, scales = "free_y", labeller = "label_both") +
    ggplot2::geom_boxplot(
      outliers = FALSE,
      position = ggplot2::position_dodge(preserve = "single")
    ) +
    ggplot2::xlab("Framewise Disp. (mm)") +
    ggplot2::ylab(NULL) +
    ggplot2::coord_cartesian(xlim = c(0, 1)) +
    ggplot2::scale_colour_viridis_d(option = "turbo") +
    ggplot2::ggtitle("SpaceTop") +
    ggplot2::guides(color = ggplot2::guide_legend(nrow = 1))

  a +
    b +
    c +
    d +
    e +
    f +
    patchwork::plot_layout(
      guides = "collect",
      design = "
    555544
    555544
    333111
    666622
    666622
    "
    ) +
    patchwork::plot_annotation() &
    ggplot2::theme_gray(base_size = base_size) &
    ggplot2::theme(legend.position = "bottom")
}

# Shared layout of the cohort-level figures: one row per cohort (add_cohort),
# grouped by dataset with the dataset name in a strip on the left, optionally
# with a column per variable.
cohort_rows <- function(base_size, facets = Dataset ~ ., scales = "free_y") {
  list(
    ggplot2::facet_grid(
      facets,
      scales = scales,
      space = "free_y",
      switch = "y"
    ),
    ggplot2::scale_y_discrete(limits = rev),
    ggplot2::ylab(NULL),
    ggplot2::theme_gray(base_size = base_size),
    ggplot2::theme(
      legend.position = "bottom",
      strip.placement = "outside",
      strip.text.y.left = ggplot2::element_text(angle = 0, hjust = 0),
      # Single-session datasets have a blank row label; a tick there looks stray
      axis.ticks.y = ggplot2::element_blank(),
      panel.spacing.y = ggplot2::unit(3, "pt")
    )
  )
}

# Rest and task as categorical slots 1-2 (orange at its darker step, which keeps
# 3:1 contrast on the theme_gray panel)
scale_colour_rest_task <- function() {
  ggplot2::scale_colour_manual(
    values = c(Rest = "#2a78d6", Task = "#d95926"),
    name = NULL
  )
}

# All datasets share one FD axis so cohorts can be compared directly. Each box
# pools every run of one scan type (rest or task) within a cohort (for HCPD, age
# cohort, split as in make_fig_by_run_detail, which shows each task and scan).
make_fig_by_run <- function(
  by_run,
  demographics,
  filtered = FALSE,
  base_size = 10
) {
  by_run |>
    dplyr::filter(filtered == .env$filtered) |>
    dplyr::left_join(
      dplyr::distinct(demographics, dataset, sub, ses, age),
      by = dplyr::join_by(dataset, sub, ses)
    ) |>
    add_cohort() |>
    ggplot2::ggplot(ggplot2::aes(x = loc, y = group, color = type)) +
    ggplot2::geom_boxplot(
      outliers = FALSE,
      # reverse puts Rest above Task, matching the legend order
      position = ggplot2::position_dodge2(preserve = "single", reverse = TRUE)
    ) +
    ggplot2::scale_x_continuous(breaks = seq(0, 0.5, by = 0.1)) +
    # Whiskers end below 0.49 mm in every group, so nothing is cut off.
    ggplot2::coord_cartesian(xlim = c(0, 0.5)) +
    ggplot2::xlab("Framewise Disp. (mm)") +
    scale_colour_rest_task() +
    cohort_rows(base_size)
}

# Strict-regime exclusion for the cohorts of make_fig_by_run, from raw (filled)
# and notch-filtered (open) FD, so the effect of filtering reads as the length
# of each segment. The lenient regime excludes almost no runs (reported in the
# caption); make_fig_all_motion_exclusion shows both regimes for each task and
# scan.
make_fig_lost_by_cohort <- function(lost_by_cohort, base_size = 10) {
  # reverse puts Rest above Task, as in make_fig_by_run
  dodge <- ggplot2::position_dodge(
    width = 0.7,
    orientation = "y",
    reverse = TRUE
  )
  lost_by_cohort |>
    dplyr::select(Dataset, group, type, filtered, strict) |>
    tidyr::pivot_wider(
      names_from = filtered,
      values_from = strict,
      names_prefix = "filtered_"
    ) |>
    ggplot2::ggplot(ggplot2::aes(y = group, color = type, group = type)) +
    ggplot2::geom_linerange(
      ggplot2::aes(xmin = filtered_TRUE, xmax = filtered_FALSE),
      position = dodge,
      linewidth = 0.8
    ) +
    ggplot2::geom_point(
      ggplot2::aes(x = filtered_FALSE, shape = "Raw FD"),
      position = dodge,
      size = 2.2
    ) +
    ggplot2::geom_point(
      ggplot2::aes(x = filtered_TRUE, shape = "Filtered FD"),
      position = dodge,
      size = 2.2,
      fill = "white"
    ) +
    ggplot2::scale_shape_manual(
      values = c("Raw FD" = 16, "Filtered FD" = 21),
      breaks = c("Raw FD", "Filtered FD"),
      name = NULL
    ) +
    ggplot2::scale_x_continuous(
      labels = scales::label_percent(),
      limits = c(0, 1)
    ) +
    ggplot2::xlab("Runs Excluded (Strict Regime)") +
    scale_colour_rest_task() +
    cohort_rows(base_size)
}

# Combined view of summarise_lost_demographics(): (a) share of runs excluded
# within cohort quartiles of age and BMI and within each sex, (b) adjusted odds
# ratios, and (c) the shift in the retained sample. (b) and (c) sit side by
# side with the same rows, so (c) does not repeat the row labels. Quartiles use
# an ordinal blue ramp starting at step 300 (step 250 is below 2:1 on the
# theme_gray panel); sexes use categorical slots 7 and 4 (darker step).
make_fig_lost_demographics <- function(lost_demographics, base_size = 8) {
  pick <- function(what, labels) {
    lost_demographics |>
      dplyr::filter(analysis == what) |>
      dplyr::mutate(variable = factor(labels[variable], levels = labels))
  }
  quartile <- c(Q1 = "#6da7ec", Q2 = "#2a78d6", Q3 = "#1c5cab", Q4 = "#0d366b")
  sex <- c(F = "#4a3aa7", M = "#c98500")
  interval <- ggplot2::geom_pointrange(
    ggplot2::aes(xmin = lo, xmax = hi),
    color = "#2a78d6",
    size = 0.15,
    linewidth = 0.4
  )

  a <- pick("rate", c(age = "Age", bmi = "BMI", sex = "Sex")) |>
    ggplot2::ggplot(ggplot2::aes(x = est, y = group)) +
    # The span of each row's points is the size of the difference
    ggplot2::geom_line(
      ggplot2::aes(group = group),
      color = "grey60",
      linewidth = 0.4
    ) +
    ggplot2::geom_point(ggplot2::aes(color = level), size = 1.6) +
    ggplot2::scale_colour_manual(
      values = c(quartile, sex),
      breaks = c(names(quartile), names(sex)),
      labels = c("Q1 (lowest)", "Q2", "Q3", "Q4 (highest)", "Female", "Male"),
      name = NULL
    ) +
    ggplot2::scale_x_continuous(
      labels = scales::label_percent(),
      limits = c(0, 1),
      breaks = c(0, 0.5, 1)
    ) +
    ggplot2::labs(x = "Runs excluded", title = "Exclusion rate within groups") +
    cohort_rows(base_size, facets = Dataset ~ variable) +
    ggplot2::guides(color = ggplot2::guide_legend(nrow = 1))

  b <- pick(
    "or",
    c(age = "Age (per SD)", bmi = "BMI (per SD)", sex = "Male vs. female")
  ) |>
    ggplot2::ggplot(ggplot2::aes(x = est, y = group)) +
    ggplot2::geom_vline(xintercept = 1, color = "grey40") +
    interval +
    # Columns are narrow, so only every other tick is labeled
    ggplot2::scale_x_log10(
      breaks = c(0.25, 0.5, 1, 2, 4),
      labels = c("0.25", "", "1", "", "4")
    ) +
    ggplot2::labs(
      x = "Odds ratio (log scale)",
      title = "Adjusted odds of exclusion"
    ) +
    cohort_rows(base_size, facets = Dataset ~ variable)

  c <- pick(
    "shift",
    c(age = "Age (years)", bmi = "BMI (kg/m²)", sex = "Female (% points)")
  ) |>
    ggplot2::ggplot(ggplot2::aes(x = est, y = group)) +
    ggplot2::geom_vline(xintercept = 0, color = "grey40") +
    interval +
    ggplot2::labs(
      x = "Change after exclusion",
      title = "Shift in the retained sample"
    ) +
    cohort_rows(base_size, facets = Dataset ~ variable, scales = "free") +
    ggplot2::theme(
      strip.text.y.left = ggplot2::element_blank(),
      strip.background.y = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_blank()
    )

  a /
    (b | c) +
    patchwork::plot_annotation(tag_levels = "a", tag_suffix = ")") &
    # Keeps the last tick label of one column clear of the next column's first
    ggplot2::theme(panel.spacing.x = ggplot2::unit(8, "pt"))
}

make_fig_all_motion_exclusion <- function(
  lost,
  filtered = FALSE,
  base_size = 7
) {
  a <- lost |>
    dplyr::filter(dataset == "hcpya", filtered == .env$filtered) |>
    ggplot2::ggplot(ggplot2::aes(y = task, x = lost)) +
    ggplot2::facet_wrap(~type) +
    ggplot2::geom_col(
      ggplot2::aes(fill = scan),
      position = ggplot2::position_dodge(preserve = "single")
    ) +
    ggplot2::geom_errorbar(
      ggplot2::aes(xmin = lower, xmax = upper, group = scan),
      position = ggplot2::position_dodge(preserve = "single")
    ) +
    ggplot2::scale_fill_viridis_d(
      option = "turbo",
      drop = FALSE,
      guide = "none"
    ) +
    ggplot2::ggtitle("HCPYA") +
    ggplot2::theme_gray(base_size = base_size) +
    ggplot2::ylab(NULL) +
    ggplot2::xlab("Proportion Participants Excluded") +
    ggplot2::xlim(0, 1)

  b <- lost |>
    dplyr::filter(dataset == "hcpd", filtered == .env$filtered) |>
    ggplot2::ggplot(ggplot2::aes(y = task, x = lost)) +
    ggplot2::facet_wrap(~type) +
    ggplot2::geom_col(
      ggplot2::aes(fill = scan),
      position = ggplot2::position_dodge(preserve = "single")
    ) +
    ggplot2::geom_errorbar(
      ggplot2::aes(xmin = lower, xmax = upper, group = scan),
      position = ggplot2::position_dodge(preserve = "single"),
    ) +
    ggplot2::scale_fill_viridis_d(
      option = "turbo",
      drop = FALSE,
      guide = "none"
    ) +
    ggplot2::ggtitle("HCPD") +
    ggplot2::theme_gray(base_size = base_size) +
    ggplot2::ylab(NULL) +
    ggplot2::xlab("Proportion Participants Excluded") +
    ggplot2::xlim(0, 1)

  c <- lost |>
    dplyr::filter(dataset == "hcpa", filtered == .env$filtered) |>
    ggplot2::ggplot(ggplot2::aes(y = task, x = lost)) +
    ggplot2::facet_wrap(~type) +
    ggplot2::geom_col(
      ggplot2::aes(fill = scan),
      position = ggplot2::position_dodge(preserve = "single")
    ) +
    ggplot2::geom_errorbar(
      ggplot2::aes(xmin = lower, xmax = upper, group = scan),
      position = ggplot2::position_dodge(preserve = "single"),
    ) +
    ggplot2::scale_fill_viridis_d(
      option = "turbo",
      drop = FALSE,
      guide = "none"
    ) +
    ggplot2::ggtitle("HCPA") +
    ggplot2::theme_gray(base_size = base_size) +
    ggplot2::ylab(NULL) +
    ggplot2::xlab("Proportion Participants Excluded") +
    ggplot2::xlim(0, 1)

  d <- lost |>
    dplyr::filter(dataset == "ukb", filtered == .env$filtered) |>
    ggplot2::ggplot(ggplot2::aes(y = task, x = lost)) +
    ggplot2::facet_grid(ses ~ type) +
    ggplot2::geom_col(
      ggplot2::aes(fill = scan),
      position = ggplot2::position_dodge(preserve = "single")
    ) +
    ggplot2::geom_errorbar(
      ggplot2::aes(xmin = lower, xmax = upper, group = scan),
      position = ggplot2::position_dodge(preserve = "single"),
    ) +
    ggplot2::scale_fill_viridis_d(
      option = "turbo",
      drop = FALSE,
      guide = "none"
    ) +
    ggplot2::ggtitle("UKB") +
    ggplot2::theme_gray(base_size = base_size) +
    ggplot2::ylab(NULL) +
    ggplot2::xlab("Proportion Participants Excluded") +
    ggplot2::xlim(0, 1)

  e <- lost |>
    dplyr::filter(dataset == "abcd", filtered == .env$filtered) |>
    ggplot2::ggplot(ggplot2::aes(y = task, x = lost)) +
    ggplot2::facet_grid(ses ~ type) +
    ggplot2::geom_col(
      ggplot2::aes(fill = scan),
      position = ggplot2::position_dodge(preserve = "single")
    ) +
    ggplot2::geom_errorbar(
      ggplot2::aes(xmin = lower, xmax = upper, group = scan),
      position = ggplot2::position_dodge(preserve = "single"),
    ) +
    ggplot2::scale_fill_viridis_d(
      option = "turbo",
      drop = FALSE,
      guide = "none"
    ) +
    ggplot2::ggtitle("ABCD") +
    ggplot2::theme_gray(base_size = base_size) +
    ggplot2::ylab(NULL) +
    ggplot2::xlab("Proportion Participants Excluded") +
    ggplot2::xlim(0, 1)

  f <- lost |>
    dplyr::filter(dataset == "spacetop", filtered == .env$filtered) |>
    ggplot2::ggplot(ggplot2::aes(y = task, x = lost)) +
    ggplot2::facet_grid(ses ~ type, scales = "free_y") +
    ggplot2::geom_col(
      ggplot2::aes(fill = scan),
      position = ggplot2::position_dodge(preserve = "single")
    ) +
    ggplot2::geom_errorbar(
      ggplot2::aes(xmin = lower, xmax = upper, group = scan),
      position = ggplot2::position_dodge(preserve = "single"),
    ) +
    ggplot2::scale_fill_viridis_d(option = "turbo", drop = FALSE) +
    ggplot2::ggtitle("Spacetop") +
    ggplot2::theme_gray(base_size = 7) +
    ggplot2::ylab(NULL) +
    ggplot2::xlab("Proportion Participants Excluded") +
    ggplot2::xlim(0, 1) +
    ggplot2::guides(fill = ggplot2::guide_legend(nrow = 1))

  a +
    b +
    c +
    d +
    e +
    f +
    patchwork::plot_layout(
      guides = "collect",
      design = "
    555111
    555111
    222333
    666444
    666444
    "
    ) &
    ggplot2::theme(legend.position = "bottom")
}

make_group_highlow <- function(by_run) {
  rest1_abcd <- by_run |>
    dplyr::filter(
      dataset == "abcd",
      task == "rest",
      scan == 1,
      !filtered,
      ses == "Baseline"
    ) |>
    dplyr::mutate(split = loc > median(loc)) |>
    dplyr::select(sub, split)

  rest1_hcpya <- by_run |>
    dplyr::filter(dataset == "hcpya", task == "rest", scan == 1, !filtered) |>
    dplyr::mutate(split = loc > median(loc)) |>
    dplyr::select(sub, split)

  dplyr::bind_rows(
    list(abcd = rest1_abcd, hcpya = rest1_hcpya),
    .id = "dataset"
  ) |>
    dplyr::mutate(
      split = dplyr::if_else(split, "High Movers", "Low Movers") |>
        factor(levels = c("Low Movers", "High Movers"), ordered = TRUE)
    )
}

make_fig_cluster <- function(by_run, group_highlow, base_size = 10) {
  a <- by_run |>
    dplyr::filter(dataset == "hcpya", !filtered) |>
    dplyr::inner_join(group_highlow) |>
    dplyr::summarize(
      avg = mean(loc),
      sem = sd(loc) / sqrt(dplyr::n()),
      .by = c(task, split, scan)
    ) |>
    ggplot2::ggplot(ggplot2::aes(x = scan, y = avg, group = split)) +
    ggplot2::facet_wrap(~task, scales = "free_x", nrow = 1) +
    ggplot2::geom_line(ggplot2::aes(linetype = split)) +
    ggplot2::geom_errorbar(
      ggplot2::aes(ymin = avg - 2 * sem, ymax = avg + 2 * sem),
      alpha = 0.5
    ) +
    ggplot2::ylim(0, NA) +
    ggplot2::ylab("Framewise\nDisp. (mm)") +
    ggplot2::xlab(NULL) +
    ggplot2::theme_gray(base_size = base_size) +
    ggplot2::ggtitle("HCPYA")

  b <- by_run |>
    dplyr::filter(dataset == "abcd", !filtered) |>
    dplyr::inner_join(group_highlow) |>
    dplyr::summarize(
      avg = mean(loc),
      sem = sd(loc) / sqrt(dplyr::n()),
      .by = c(task, split, scan, ses)
    ) |>
    ggplot2::ggplot(ggplot2::aes(x = scan, y = avg, group = split)) +
    ggplot2::facet_grid(ses ~ task, scales = "free_x") +
    ggplot2::geom_line(ggplot2::aes(linetype = split)) +
    ggplot2::geom_errorbar(
      ggplot2::aes(ymin = avg - 2 * sem, ymax = avg + 2 * sem),
      alpha = 0.5
    ) +
    ggplot2::ylim(0, NA) +
    ggplot2::ylab("Framewise Disp. (mm)") +
    ggplot2::theme_gray(base_size = base_size) +
    ggplot2::ggtitle("ABCD")

  a +
    b +
    patchwork::plot_layout(guides = "collect", ncol = 1, heights = c(1, 3)) +
    patchwork::plot_annotation(tag_levels = "a", tag_suffix = ")") &
    ggplot2::theme(legend.position = "bottom", legend.box = "vertical")
}


make_fig_cost <- function(cost_plot, cost_lost_plot, acc_decrease_plot) {
  cost_plot +
    cost_lost_plot +
    acc_decrease_plot +
    patchwork::plot_layout(guides = "collect", ncol = 3) +
    patchwork::plot_annotation(tag_levels = "a", tag_suffix = ")") &
    ggplot2::theme_minimal(base_size = 9) +
      ggplot2::theme(legend.position = "bottom")
}

# Base theme for the prediction figures: theme_minimal() with hairline major
# gridlines, secondary ink for ticks and legend text, and plot-aligned titles.
# Colors as in make_fig_spread().
theme_panel_base <- function(base_size = 9) {
  ink <- "#0b0b0b"
  ink_secondary <- "#52514e"
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(
        color = "#e1e0d9",
        linewidth = 0.3
      ),
      axis.text = ggplot2::element_text(color = ink_secondary),
      axis.title = ggplot2::element_text(color = ink, size = base_size - 1),
      plot.title = ggplot2::element_text(color = ink, size = base_size),
      plot.title.position = "plot",
      plot.subtitle = ggplot2::element_text(
        color = ink_secondary,
        size = base_size - 1.5
      ),
      legend.title = ggplot2::element_text(color = ink, size = base_size - 1),
      legend.text = ggplot2::element_text(color = ink_secondary),
      strip.text = ggplot2::element_text(color = ink, size = base_size - 1.5)
    )
}

# Colors for training-set sizes: five steps of the sequential blue ramp from
# the dataviz guidelines (steps 250 to 700), which pass its ordinal checks
# (monotone lightness, visible steps, light end at 2:1 on white).
nsub_colors <- function(nsub) {
  levels <- sort(unique(nsub))
  stopifnot(length(levels) == 5)
  rlang::set_names(
    c("#84b9f3", "#519ced", "#257de0", "#1b64be", "#0e3d7e"),
    levels
  )
}

# Accuracy of the motion groups' models (fig-performance).
# (a) Each phenotype's accuracy at the largest training-set size and scan
#     length (50 splits), against the central 95% of each group's accuracy had
#     the participants it excludes been excluded at random (from the
#     permutations, compare_with_random()). Rows are ordered by the difference
#     between the groups, and the last row is the mean over phenotypes (on
#     Fisher's z scale, back-transformed), with the band of that mean.
# (b) The mean over phenotypes at every training-set size and scan length,
#     against the amount of training data (participants x hours). Lines join
#     the scan lengths of each training-set size, and points mark 58 min. These
#     are observed means: the curves of Ooi et al. (2025) are fit to each
#     phenotype (make_fig_performance_grid()), and their average does not
#     follow the plateaus within each 14.4-min run.
# Groups are distinguished by shape (open for low motion), as in fig-spread.
make_fig_performance <- function(performance, random_exclusion) {
  ink <- "#0b0b0b"
  band_color <- "#d6d5cd"
  groups <- c(low = "Low Motion", high = "High Motion")
  shapes <- c("Low Motion" = 21, "High Motion" = 16)
  linetypes <- c("Low Motion" = "22", "High Motion" = "solid")
  summary_label <- "Mean"
  settings <- random_exclusion$settings

  by_measure <- random_exclusion$by_measure |>
    dplyr::mutate(label = label_measure(measure, " ", "full"))
  wide <- tidyr::pivot_wider(
    by_measure,
    id_cols = c(measure, label),
    names_from = group,
    values_from = z
  )
  rows <- c(summary_label, wide$label[order(wide$high - wide$low)])
  d_a <- by_measure |>
    dplyr::select(group, label, r, band_low, band_high) |>
    dplyr::bind_rows(
      dplyr::transmute(
        random_exclusion$tests,
        group,
        label = summary_label,
        r,
        band_low,
        band_high
      )
    ) |>
    dplyr::mutate(
      row = factor(label, levels = rows),
      section = factor(label == summary_label, levels = c(FALSE, TRUE)),
      group = factor(groups[group], levels = groups)
    )

  d_b <- performance |>
    dplyr::summarise(r = tanh(mean(atanh(r))), .by = c(nsub, length, low)) |>
    dplyr::mutate(
      hours = nsub * length / 60,
      group = factor(low, levels = groups),
      nsub = factor(nsub)
    )
  # The mean row of (a) is the last point of (b) for the largest training set
  corner <- d_b |>
    dplyr::filter(
      nsub == settings$nsub,
      length == settings$length
    ) |>
    dplyr::arrange(group)
  stopifnot(
    nrow(corner) == 2,
    isTRUE(all.equal(
      corner$r,
      dplyr::filter(d_a, label == summary_label) |>
        dplyr::arrange(group) |>
        dplyr::pull(r)
    ))
  )

  dodge <- ggplot2::position_dodge(
    width = 0.7,
    orientation = "y",
    reverse = TRUE
  )
  a <- ggplot2::ggplot(d_a, ggplot2::aes(y = row, group = group)) +
    ggplot2::facet_grid(section ~ ., scales = "free_y", space = "free_y") +
    ggplot2::geom_linerange(
      ggplot2::aes(xmin = band_low, xmax = band_high),
      color = band_color,
      linewidth = 2.2,
      position = dodge
    ) +
    ggplot2::geom_point(
      ggplot2::aes(x = r, shape = group),
      color = ink,
      fill = "white",
      size = 1.7,
      stroke = 0.5,
      position = dodge
    ) +
    ggplot2::scale_shape_manual(values = shapes, guide = "none") +
    ggplot2::scale_x_continuous("Accuracy (r)") +
    ggplot2::labs(
      title = sprintf(
        "a) Each Phenotype: %d Participants, %d Minutes",
        settings$nsub,
        settings$length
      ),
      subtitle = "Gray bars: central 95% had the same number of\nparticipants been excluded at random"
    ) +
    theme_panel_base() +
    ggplot2::theme(
      strip.text = ggplot2::element_blank(),
      axis.title.y = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_blank(),
      panel.spacing.y = grid::unit(6, "pt")
    )

  b <- ggplot2::ggplot(
    d_b,
    ggplot2::aes(
      x = hours,
      y = r,
      color = nsub,
      group = interaction(nsub, group)
    )
  ) +
    ggplot2::geom_line(ggplot2::aes(linetype = group), linewidth = 0.5) +
    ggplot2::geom_point(
      data = dplyr::filter(d_b, length == max(length)),
      ggplot2::aes(shape = group),
      fill = "white",
      size = 1.7,
      stroke = 0.6
    ) +
    ggplot2::scale_x_log10(
      "Training Data (Participants \u00d7 Hours)",
      breaks = c(10, 30, 100, 300)
    ) +
    ggplot2::scale_y_continuous("Mean Accuracy (r)") +
    ggplot2::scale_color_manual(
      "Training Participants",
      values = nsub_colors(d_b$nsub),
      guide = ggplot2::guide_legend(
        order = 2,
        override.aes = list(linetype = "solid", shape = NA)
      )
    ) +
    ggplot2::scale_shape_manual(
      NULL,
      values = shapes,
      guide = ggplot2::guide_legend(order = 1)
    ) +
    ggplot2::scale_linetype_manual(
      NULL,
      values = linetypes,
      guide = ggplot2::guide_legend(order = 1)
    ) +
    ggplot2::labs(
      title = "b) Mean Across Phenotypes",
      subtitle = "Lines join scan lengths of 2 to 58 minutes"
    ) +
    theme_panel_base()

  a +
    b +
    patchwork::plot_layout(widths = c(1, 1), guides = "collect") &
    ggplot2::theme(
      legend.position = "bottom",
      legend.box = "vertical",
      legend.spacing.y = grid::unit(2, "pt"),
      legend.key.width = grid::unit(18, "pt"),
      legend.margin = ggplot2::margin(0, 0, 0, 0)
    )
}

# Accuracy of each phenotype's models against the amount of training data
# (fig-performance-grid), with the curves of Ooi et al. (2025) fit to each
# phenotype and motion group (fit_performance_curves()), drawn over the scan
# lengths of each training-set size. Rows are phenotypes, in two blocks of
# nine; columns are the motion groups.
make_fig_performance_grid <- function(performance, performance_fits) {
  groups <- c("Low Motion", "High Motion")
  d <- performance |>
    dplyr::mutate(
      label = label_measure(measure, "\n", "full"),
      group = factor(low, levels = groups),
      hours = nsub * length / 60,
      nsub = factor(nsub)
    )
  curves <- performance_fits$params |>
    tidyr::expand_grid(
      nsub = sort(unique(performance$nsub)),
      length = seq(min(performance$length), max(performance$length), 0.5)
    ) |>
    dplyr::mutate(
      r = model(k0, k1, k2, nsub, length = length),
      label = label_measure(measure, "\n", "full"),
      group = factor(low, levels = groups),
      hours = nsub * length / 60,
      nsub = factor(nsub)
    )
  stopifnot(
    setequal(paste(d$measure, d$low), paste(curves$measure, curves$low))
  )
  labels <- sort(unique(d$label))
  blocks <- split(labels, rep(1:2, each = ceiling(length(labels) / 2)))

  panel <- function(block) {
    ggplot2::ggplot(
      dplyr::filter(d, label %in% block),
      ggplot2::aes(x = hours, y = r, color = nsub)
    ) +
      ggplot2::facet_grid(label ~ group, scales = "free_y") +
      ggplot2::geom_point(size = 0.5, alpha = 0.5, stroke = 0) +
      ggplot2::geom_line(
        data = dplyr::filter(curves, label %in% block),
        linewidth = 0.4
      ) +
      ggplot2::scale_color_manual(
        "Training Participants",
        values = nsub_colors(d$nsub)
      ) +
      ggplot2::scale_x_log10(
        "Training Data (Participants \u00d7 Hours)",
        breaks = c(10, 30, 100, 300)
      ) +
      ggplot2::scale_y_continuous(
        "Accuracy (r)",
        breaks = scales::breaks_extended(n = 4),
        expand = ggplot2::expansion(mult = 0.1)
      ) +
      theme_panel_base(base_size = 8) +
      ggplot2::theme(
        strip.text.y = ggplot2::element_text(angle = 0, hjust = 0),
        panel.spacing.x = grid::unit(4, "pt"),
        panel.spacing.y = grid::unit(9, "pt")
      )
  }

  panel(blocks[[1]]) +
    panel(blocks[[2]]) +
    patchwork::plot_layout(guides = "collect", axis_titles = "collect") &
    ggplot2::theme(legend.position = "bottom")
}

# Names of the 18 phenotypes, for readers outside the HCP (`full` style of
# label_measure()).
phenotype_labels <- function() {
  tibble::tribble(
    ~measure                                   , ~full                          ,
    "CardSort_Unadj"                           , "Card Sorting"                 ,
    "DDisc_AUC_40K"                            , "Delay Discounting"            ,
    "Emotion_Task_Face_Acc"                    , "Emotion Task Accuracy"        ,
    "Flanker_Unadj"                            , "Flanker"                      ,
    "Language_Task_Story_Avg_Difficulty_Level" , "Language Task Difficulty"     ,
    "LifeSatisf_Unadj"                         , "Life Satisfaction"            ,
    "NEOFAC_O"                                 , "Openness"                     ,
    "NEOFAC_C"                                 , "Conscientiousness"            ,
    "NEOFAC_E"                                 , "Extraversion"                 ,
    "PicVocab_Unadj"                           , "Picture Vocabulary"           ,
    "PMAT24_A_CR"                              , "Fluid Intelligence (PMAT)"    ,
    "ProcSpeed_Unadj"                          , "Processing Speed"             ,
    "PSQI_Score"                               , "Sleep Quality (PSQI)"         ,
    "ReadEng_Unadj"                            , "Reading"                      ,
    "Relational_Task_Acc"                      , "Relational Task Accuracy"     ,
    "SCPT_SPEC"                                , "Sustained Attention (SCPT)"   ,
    "VSPLOT_TC"                                , "Spatial Orientation (VSPLOT)" ,
    "WM_Task_Acc"                              , "Working Memory Task Accuracy"
  )
}

# Phenotype names with words separated by `sep`: `short` as in the earlier
# figures (abbreviated HCP names), `full` from phenotype_labels().
label_measure <- function(measure, sep = "\n", style = c("short", "full")) {
  style <- match.arg(style)
  if (style == "full") {
    labels <- phenotype_labels()
    i <- match(measure, labels$measure)
    stopifnot(!anyNA(i))
    return(stringr::str_replace_all(labels$full[i], " ", sep))
  }
  measure |>
    stringr::str_remove("_Unadj") |>
    stringr::str_remove("_Score") |>
    dplyr::replace_values(
      "CardSort" ~ "Card_Sort",
      "PMAT24_A_CR" ~ "PMAT_A_CR",
      "ReadEng" ~ "Read",
      "LifeSatisf" ~ "Life_Satisf",
      "PicVocab" ~ "Pic_Vocab",
      "ProcSpeed" ~ "Proc_Speed",
      "Emotion_Task_Face_Acc" ~ "Emot._Task_Acc",
      "Language_Task_Story_Avg_Difficulty_Level" ~ "Lng_Task_Avg_Diff.",
      "Relational_Task_Acc" ~ "Rel._Task_Acc"
    ) |>
    stringr::str_replace_all("_", sep)
}

# Phenotypic spread and model accuracy in the motion groups (fig-spread):
# (a) SD ratios of the age- and sex-residualized phenotypes, (b) differences in
# accuracy between the groups' models as observed, corrected for spread, and on
# the shared participants, and (c) accuracy of the motion-only baseline. Rows
# are ordered by the observed difference, and the last row summarizes all
# phenotypes. Colors are the first three slots of the validated categorical
# palette from the dataviz guidelines, doubled by shape.
make_fig_spread <- function(motion_comparison, phenotype_spread) {
  ink <- "#0b0b0b"
  ink_secondary <- "#52514e"
  rule <- "#c3c2b7"
  comparisons <- c(
    observed = "All Test Participants",
    adjusted = "Adjusted for Spread",
    shared = "Shared Test Participants"
  )
  colors <- rlang::set_names(c("#2a78d6", "#eb6834", "#1baf7a"), comparisons)
  shapes <- rlang::set_names(c(16, 17, 15), comparisons)
  summary_label <- "Mean"

  by_measure <- motion_comparison$by_measure
  row_order <- by_measure$measure[order(by_measure$observed)]
  add_rows <- function(d) {
    d |>
      dplyr::mutate(
        summary = measure == summary_label,
        row = factor(
          replace(
            measure,
            !summary,
            label_measure(measure[!summary], " ", "full")
          ),
          levels = c(summary_label, label_measure(row_order, " ", "full"))
        ),
        section = factor(summary, levels = c(FALSE, TRUE))
      )
  }

  omnibus <- dplyr::filter(phenotype_spread$omnibus, scale == "residual")
  d_spread <- phenotype_spread$by_measure |>
    dplyr::filter(scale == "residual") |>
    dplyr::select(measure, estimate = ratio, conf.low, conf.high) |>
    dplyr::bind_rows(
      tibble::tibble(
        measure = summary_label,
        estimate = omnibus$geomean_ratio,
        conf.low = omnibus$conf.low,
        conf.high = omnibus$conf.high
      )
    ) |>
    add_rows()

  d_difference <- by_measure |>
    dplyr::select(measure, dplyr::all_of(names(comparisons))) |>
    tidyr::pivot_longer(
      -measure,
      names_to = "comparison",
      values_to = "estimate"
    ) |>
    dplyr::bind_rows(
      motion_comparison$differences |>
        dplyr::filter(comparison %in% names(comparisons)) |>
        dplyr::transmute(
          measure = summary_label,
          comparison,
          estimate,
          conf.low,
          conf.high
        )
    ) |>
    dplyr::mutate(
      comparison = factor(comparisons[comparison], levels = comparisons)
    ) |>
    add_rows()

  d_baseline <- by_measure |>
    dplyr::select(measure, low = r_fd_low, high = r_fd_high) |>
    dplyr::bind_rows(
      tibble::tibble(
        measure = summary_label,
        low = mean(by_measure$r_fd_low),
        high = mean(by_measure$r_fd_high)
      )
    ) |>
    add_rows()
  d_baseline_long <- d_baseline |>
    tidyr::pivot_longer(c(low, high), names_to = "group", values_to = "r") |>
    dplyr::mutate(
      group = factor(
        dplyr::if_else(group == "low", "Low Motion", "High Motion"),
        levels = c("Low Motion", "High Motion")
      )
    )

  facets <- ggplot2::facet_grid(
    section ~ .,
    scales = "free_y",
    space = "free_y"
  )
  dodge <- ggplot2::position_dodge(
    width = 0.75,
    orientation = "y",
    reverse = TRUE
  )
  theme_panel <- ggplot2::theme_minimal(base_size = 9) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_line(
        color = "#e1e0d9",
        linewidth = 0.3
      ),
      strip.text = ggplot2::element_blank(),
      axis.title.y = ggplot2::element_blank(),
      axis.text = ggplot2::element_text(color = ink_secondary),
      axis.title.x = ggplot2::element_text(color = ink, size = 8),
      plot.title = ggplot2::element_text(color = ink, size = 9),
      plot.title.position = "plot",
      legend.title = ggplot2::element_blank(),
      legend.text = ggplot2::element_text(color = ink_secondary),
      panel.spacing.y = grid::unit(6, "pt")
    )
  no_row_labels <- ggplot2::theme(axis.text.y = ggplot2::element_blank())

  a <- ggplot2::ggplot(d_spread, ggplot2::aes(x = estimate, y = row)) +
    facets +
    ggplot2::geom_vline(xintercept = 1, color = rule, linewidth = 0.4) +
    ggplot2::geom_linerange(
      ggplot2::aes(xmin = conf.low, xmax = conf.high),
      color = ink_secondary,
      linewidth = 0.5
    ) +
    ggplot2::geom_point(color = ink, size = 1.8) +
    ggplot2::scale_x_log10(
      "SD Ratio (High / Low)",
      breaks = c(0.9, 1, 1.1, 1.25, 1.5),
      labels = c("0.9", "1", "1.1", "1.25", "1.5")
    ) +
    ggplot2::ggtitle("a) Phenotypic Spread") +
    theme_panel

  b <- d_difference |>
    ggplot2::ggplot(
      ggplot2::aes(x = estimate, y = row, color = comparison, shape = comparison)
    ) +
    facets +
    ggplot2::geom_vline(xintercept = 0, color = rule, linewidth = 0.4) +
    ggplot2::geom_linerange(
      ggplot2::aes(xmin = conf.low, xmax = conf.high),
      linewidth = 0.5,
      position = dodge,
      na.rm = TRUE
    ) +
    ggplot2::geom_point(size = 1.6, position = dodge) +
    ggplot2::scale_color_manual(values = colors) +
    ggplot2::scale_shape_manual(values = shapes) +
    ggplot2::scale_x_continuous("Accuracy Difference\n(r, High - Low)") +
    ggplot2::ggtitle("b) Connectivity Models") +
    theme_panel +
    no_row_labels

  c <- ggplot2::ggplot(d_baseline_long, ggplot2::aes(x = r, y = row)) +
    facets +
    ggplot2::geom_vline(xintercept = 0, color = rule, linewidth = 0.4) +
    ggplot2::geom_segment(
      data = d_baseline,
      ggplot2::aes(x = low, xend = high, y = row, yend = row),
      color = rule,
      linewidth = 0.6
    ) +
    ggplot2::geom_point(
      ggplot2::aes(fill = group),
      shape = 21,
      color = ink,
      size = 1.8,
      stroke = 0.5
    ) +
    ggplot2::scale_fill_manual(
      values = c("Low Motion" = "white", "High Motion" = ink)
    ) +
    ggplot2::scale_x_continuous("Accuracy (r) From\nMean FD Alone") +
    ggplot2::ggtitle("c) Motion-Only Baseline") +
    theme_panel +
    no_row_labels

  a +
    b +
    c +
    patchwork::plot_layout(widths = c(1, 1.35, 1), guides = "collect") &
    ggplot2::theme(
      legend.position = "bottom",
      legend.box = "vertical",
      legend.margin = ggplot2::margin(0, 0, 0, 0),
      legend.spacing.y = grid::unit(2, "pt")
    )
}

# Permutation test of the difference in accuracy between the motion groups'
# models (fig-permutation), from summarise_permutations(), for fold-averaged
# accuracy at the largest training-set size and scan length: (a) the mean
# difference across phenotypes against its permutation distribution; (b) the
# number of phenotypes favoring the high-motion group against its permutation
# distribution and the binomial distribution that a sign test assumes, with
# shading where the sign test rejects at .05; (c) each phenotype's difference
# against the central 95% of its permutation distribution. Colors are the
# first two slots of the categorical palette in fig-spread.
make_fig_permutation <- function(permutation_tests, alpha = 0.05) {
  ink <- "#0b0b0b"
  ink_secondary <- "#52514e"
  rule <- "#c3c2b7"
  blue <- "#2a78d6"
  orange <- "#eb6834"
  fmt_p <- function(p) sub("^0", "", sprintf("%.3f", p))

  test <- dplyr::filter(permutation_tests$tests, comparison == "fold")
  null <- dplyr::filter(permutation_tests$null, comparison == "fold", perm > 0)
  by_measure <- dplyr::filter(permutation_tests$by_measure, comparison == "fold")
  n_measures <- nrow(by_measure)

  theme_panel <- ggplot2::theme_minimal(base_size = 9) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(color = "#e1e0d9", linewidth = 0.3),
      axis.text = ggplot2::element_text(color = ink_secondary),
      axis.title = ggplot2::element_text(color = ink, size = 8),
      plot.title = ggplot2::element_text(color = ink, size = 9),
      plot.title.position = "plot",
      legend.title = ggplot2::element_blank(),
      legend.text = ggplot2::element_text(color = ink_secondary),
      plot.subtitle = ggplot2::element_text(color = ink_secondary, size = 7.5)
    )
  observed_label <- function(x, hjust) {
    ggplot2::annotate(
      "text",
      x = x,
      y = Inf,
      label = "Observed",
      hjust = hjust,
      vjust = 1.4,
      size = 2.6,
      color = ink
    )
  }

  a <- ggplot2::ggplot(null, ggplot2::aes(x = statistic)) +
    ggplot2::geom_histogram(bins = 40, fill = blue, color = "white", linewidth = 0.2) +
    ggplot2::geom_vline(xintercept = test$estimate, color = ink, linewidth = 0.5) +
    observed_label(test$estimate, hjust = 1.08) +
    ggplot2::scale_x_continuous("Mean Accuracy Difference (Fisher z, High - Low)") +
    ggplot2::scale_y_continuous("Permutations", expand = ggplot2::expansion(c(0, 0.05))) +
    ggplot2::labs(
      title = "a) Mean Across Phenotypes",
      subtitle = sprintf(
        "Observed %.3f: permutation p = %s",
        test$estimate,
        fmt_p(test$p.value)
      )
    ) +
    theme_panel +
    ggplot2::theme(panel.grid.major.x = ggplot2::element_blank())

  counts <- tibble::tibble(k = 0:n_measures) |>
    dplyr::mutate(
      permutation = purrr::map_dbl(k, \(x) mean(null$n_pos == x)),
      binomial = stats::dbinom(k, n_measures, 0.5),
      rejects = purrr::map_lgl(k, \(x) stats::binom.test(x, n_measures)$p.value < alpha)
    )
  shade <- function(rows) {
    ggplot2::annotate(
      "rect",
      xmin = min(rows$k) - 0.5,
      xmax = max(rows$k) + 0.5,
      ymin = -Inf,
      ymax = Inf,
      fill = "#f1f0ea"
    )
  }
  b <- ggplot2::ggplot(counts, ggplot2::aes(x = k)) +
    shade(dplyr::filter(counts, rejects, k < n_measures / 2)) +
    shade(dplyr::filter(counts, rejects, k > n_measures / 2)) +
    ggplot2::geom_col(ggplot2::aes(y = permutation, fill = "Permutations"), width = 0.75) +
    ggplot2::geom_line(
      ggplot2::aes(y = binomial, color = "Binomial (sign test)"),
      linewidth = 0.5
    ) +
    ggplot2::geom_point(
      ggplot2::aes(y = binomial, color = "Binomial (sign test)"),
      size = 1.2
    ) +
    ggplot2::geom_vline(xintercept = test$n_above, color = ink, linewidth = 0.5) +
    observed_label(test$n_above, hjust = -0.08) +
    ggplot2::scale_fill_manual(values = c("Permutations" = blue)) +
    ggplot2::scale_color_manual(values = c("Binomial (sign test)" = orange)) +
    ggplot2::scale_x_continuous(
      "Phenotypes Favoring High Motion",
      breaks = seq(0, n_measures, 3)
    ) +
    ggplot2::scale_y_continuous("Proportion", expand = ggplot2::expansion(c(0, 0.05))) +
    ggplot2::labs(
      title = "b) Count of Phenotypes",
      subtitle = sprintf(
        "Observed %d of %d: permutation p = %s,\nbinomial p = %s",
        test$n_above,
        n_measures,
        fmt_p(test$n_above_p),
        fmt_p(test$binom_p)
      )
    ) +
    theme_panel +
    ggplot2::theme(panel.grid.major.x = ggplot2::element_blank())

  rows <- label_measure(
    by_measure$measure[order(by_measure$estimate)],
    " ",
    "full"
  )
  c <- by_measure |>
    dplyr::mutate(
      row = factor(label_measure(measure, " ", "full"), levels = rows)
    ) |>
    ggplot2::ggplot(ggplot2::aes(y = row)) +
    ggplot2::geom_vline(xintercept = 0, color = rule, linewidth = 0.4) +
    ggplot2::geom_linerange(
      ggplot2::aes(xmin = null_low, xmax = null_high),
      color = blue,
      alpha = 0.35,
      linewidth = 2.4
    ) +
    ggplot2::geom_point(ggplot2::aes(x = estimate), color = ink, size = 1.6) +
    ggplot2::scale_x_continuous("Accuracy Difference (Fisher z, High - Low)") +
    ggplot2::labs(
      title = "c) Each Phenotype",
      subtitle = "Points: observed. Bars: central 95% of permutations."
    ) +
    theme_panel +
    ggplot2::theme(
      axis.title.y = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_blank()
    )

  (a / b | c) +
    patchwork::plot_layout(widths = c(1, 1.15), guides = "collect") &
    ggplot2::theme(legend.position = "bottom")
}

# Comparisons of the motion groups under each adjustment of the models for
# motion (fig-motion-adjustment), from summarise_motion_adjustment(): (a)
# fold-averaged Fisher-z accuracy, high minus low motion and each group minus
# random exclusion; (b) the comparisons of fig-spread b, from predictions
# pooled over the test folds of each split. Bars are 95% intervals from each
# adjustment's permutations. Colors are the first three slots of the
# categorical palette in fig-spread, doubled by shape.
make_fig_motion_adjustment <- function(motion_adjustment) {
  rule <- "#c3c2b7"
  adjustments <- c(
    none = "No Adjustment",
    fd = "FD Regressed From Phenotypes",
    fdconn = "FD Regressed From Connectivity"
  )
  colors <- rlang::set_names(c("#2a78d6", "#eb6834", "#1baf7a"), adjustments)
  shapes <- rlang::set_names(c(16, 17, 15), adjustments)
  rows_z <- c(
    fold = "High - Low",
    low_vs_random = "Low - Random Exclusion",
    high_vs_random = "High - Random Exclusion"
  )
  rows_r <- c(
    observed = "All Test Participants",
    adjusted = "Adjusted for Spread",
    shared = "Shared Test Participants",
    beyond_spread = "Beyond Spread",
    exclusive = "Exclusive Test Participants"
  )
  d <- dplyr::mutate(
    motion_adjustment$table,
    adjustment = factor(adjustments[as.character(adjustment)], levels = adjustments)
  )
  dodge <- ggplot2::position_dodge(
    width = 0.7,
    orientation = "y",
    reverse = TRUE
  )
  panel <- function(rows, title, x_title) {
    d |>
      dplyr::filter(comparison %in% names(rows)) |>
      dplyr::mutate(row = factor(rows[comparison], levels = rev(rows))) |>
      ggplot2::ggplot(
        ggplot2::aes(
          x = estimate,
          y = row,
          color = adjustment,
          shape = adjustment
        )
      ) +
      ggplot2::geom_vline(xintercept = 0, color = rule, linewidth = 0.4) +
      ggplot2::geom_linerange(
        ggplot2::aes(xmin = conf.low, xmax = conf.high),
        linewidth = 0.5,
        position = dodge
      ) +
      ggplot2::geom_point(size = 1.6, position = dodge) +
      ggplot2::scale_color_manual(NULL, values = colors) +
      ggplot2::scale_shape_manual(NULL, values = shapes) +
      ggplot2::scale_x_continuous(x_title) +
      ggplot2::ggtitle(title) +
      theme_panel_base() +
      ggplot2::theme(
        axis.title.y = ggplot2::element_blank(),
        panel.grid.major.y = ggplot2::element_blank()
      )
  }

  # R's pdf device sets "-" as a minus sign, so the titles avoid hyphens
  panel(rows_z, "a) Averaged Over Test Folds", "Difference (Fisher z)") +
    panel(rows_r, "b) Pooled Over Test Folds", "Difference (r, High - Low)") +
    patchwork::plot_layout(widths = c(1, 1), guides = "collect") &
    ggplot2::theme(legend.position = "bottom")
}

make_fig_power <- function(by_run, lost) {
  background <- tidyr::crossing(
    r = seq(0.01, 0.2, length.out = 200),
    n = exp(seq(log(100), log(50000), length.out = 1000))
  ) |>
    dplyr::mutate(p = pwr::pwr.r.test(n = n, r = r)$power)

  d <- by_run |>
    dplyr::filter(scan == 1, task == "rest") |>
    dplyr::count(dataset, ses, task, scan, filtered) |>
    dplyr::left_join(lost) |>
    dplyr::mutate(nn = n * (1 - lost)) |>
    dplyr::rename(none = n, Filtered = filtered) |>
    dplyr::select(-lower, -upper, -prop, -max, -avg, -lost) |>
    tidyr::pivot_wider(names_from = type, values_from = nn) |>
    tidyr::pivot_longer(none:strict, values_to = "n") |>
    dplyr::mutate(
      ses = dplyr::case_when(
        dataset == "spacetop" ~ " ",
        stringr::str_detect(dataset, "hcp") ~ "",
        TRUE ~ as.character(ses)
      ),
      dataset = stringr::str_to_upper(dataset),
      name = factor(name, levels = c("none", "lenient", "strict"))
    )

  d |>
    ggplot2::ggplot() +
    ggplot2::geom_raster(
      ggplot2::aes(fill = p, x = n, y = r),
      data = background
    ) +
    ggplot2::geom_vline(
      ggplot2::aes(xintercept = n, linetype = name, color = Filtered),
      data = d
    ) +
    ggplot2::facet_wrap(~ dataset + ses, nrow = 3) +
    ggplot2::scale_fill_viridis_c(
      name = "Statistical\nPower",
      option = "turbo"
    ) +
    ggplot2::scale_x_continuous(name = "Dataset Size", transform = "log10") +
    ggplot2::ylab("Effect Size (Correlation)") +
    ggplot2::labs(linetype = "Exclusion\nStrategy")
}

make_fig_hcp_psych <- function(by_run, base_size = 10) {
  splits <- by_run |>
    dplyr::filter(
      task == "rest",
      !filtered,
      scan == 1,
      dataset %in% c("abcd", "hcpya"),
      ses %in% c("Baseline", 1)
    ) |>
    dplyr::mutate(
      group = dplyr::if_else(loc > median(loc), "high", "low"),
      .by = c(dataset)
    ) |>
    dplyr::select(dataset, sub, group, loc)

  toshow2 <- readr::read_csv(
    "data/human-connectome-project-restricted/RESTRICTED_martin_2_5_2024_10_18_28.csv"
  ) |>
    dplyr::select(
      sub = Subject,
      tidyselect::starts_with("ASR_"),
      tidyselect::starts_with("DSM_")
    ) |>
    dplyr::select(
      !tidyselect::ends_with("Pct") & !tidyselect::ends_with("Sum")
    ) |>
    dplyr::mutate(sub = as.character(sub)) |>
    dplyr::rename_with(
      ~ .x |>
        stringr::str_remove("ASR_") |>
        stringr::str_remove("DSM_") |>
        stringr::str_remove("_T")
    ) |>
    dplyr::inner_join(splits) |>
    dplyr::select(-dataset)

  # Full scale names, worded as in the HCP-YA data dictionary
  asr_scales <- tibble::tribble(
    ~name   , ~label                            ,
    "Witd"  , "Withdrawn"                       ,
    "Soma"  , "Somatic Complaints"              ,
    "Thot"  , "Thought Problems"                ,
    "Attn"  , "Attention Problems"              ,
    "Aggr"  , "Aggressive Behavior"             ,
    "Rule"  , "Rule Breaking Behavior"          ,
    "Intr"  , "Intrusive"                       ,
    "Intn"  , "Internalizing"                   ,
    "Extn"  , "Externalizing"                   ,
    "Totp"  , "Total Problems"                  ,
    "Depr"  , "Depressive Problems"             ,
    "Anxi"  , "Anxiety Problems"                ,
    "Somp"  , "Somatic Problems"                ,
    "Avoid" , "Avoidant Personality Problems"   ,
    "Adh"   , "AD/H Problems"                   ,
    "Antis" , "Antisocial Personality Problems"
  )

  toshow2 |>
    dplyr::select(-tidyselect::ends_with("Raw")) |>
    tidyr::pivot_longer(c(-sub, -group, -loc)) |>
    dplyr::group_nest(name) |>
    dplyr::mutate(
      data = purrr::map(
        data,
        ~ lm(value ~ loc, .x) |> broom::tidy(conf.int = TRUE)
      )
    ) |>
    tidyr::unnest(data) |>
    dplyr::filter(stringr::str_detect(term, "Inter", TRUE)) |>
    # Errors rather than silently dropping a row if a scale has no label (or a
    # label no scale)
    dplyr::inner_join(
      asr_scales,
      by = dplyr::join_by(name),
      unmatched = "error"
    ) |>
    # The first level is drawn at the bottom, so the largest estimate is on top
    dplyr::arrange(estimate) |>
    dplyr::mutate(label = factor(label, levels = label)) |>
    ggplot2::ggplot(ggplot2::aes(y = label)) +
    ggplot2::geom_vline(xintercept = 0, color = "grey40") +
    ggplot2::geom_point(ggplot2::aes(x = estimate)) +
    ggplot2::geom_segment(ggplot2::aes(x = conf.low, xend = conf.high)) +
    ggplot2::labs(x = "Slope (T-score per mm of average FD)", y = NULL) +
    ggplot2::theme_gray(base_size = base_size)
}
