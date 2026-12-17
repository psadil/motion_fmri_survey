# Event files, read in R. A file that is missing is skipped; any other error
# stops the batch. Each batch is written to one parquet file, which
# combine_parts() then concatenates.

# Read a file, or return NULL if it does not exist. Only a failed read costs
# the extra check for the file.
read_if_exists <- function(path, read) {
  tryCatch(read(path), error = function(e) {
    if (file.exists(path)) stop(e)
    NULL
  })
}

# HCP EV files: onset, duration and amplitude, separated by white space, read
# as data/events/hcp.py read them. Empty files have no rows.
read_ev_file <- function(path) {
  read_if_exists(path, function(p) {
    readr::read_table(
      p,
      col_names = c("onset", "duration", "amplitude"),
      col_types = "ddd",
      progress = FALSE
    )
  })
}

# One batch of HCP EV files, with the columns of the legacy event files
# (data/events/derivatives/*.parquet).
read_hcp_evs <- function(batch) {
  evs <- purrr::map(batch$path, read_ev_file)
  n <- purrr::map_int(evs, NROW)
  tibble::tibble(
    onset = unlist(purrr::map(evs, "onset"), use.names = FALSE) %||% double(),
    duration = unlist(purrr::map(evs, "duration"), use.names = FALSE) %||%
      double(),
    sub = rep(batch$sub, n),
    task = rep(batch$task, n),
    dir = rep(batch$dir, n),
    trial_type = rep(batch$trial_type, n)
  )
}

# ABCC events.tsv: onset, duration, trial_type and, for some tasks,
# response_time; other columns are dropped.
read_events_tsv <- function(path) {
  d <- read_if_exists(path, function(p) {
    readr::read_tsv(
      p,
      col_types = readr::cols(.default = readr::col_character()),
      na = c("", "NA", "n/a"),
      progress = FALSE
    )
  })
  if (is.null(d)) {
    return(NULL)
  }
  tibble::tibble(
    onset = as.numeric(d$onset),
    duration = as.numeric(d$duration),
    trial_type = d$trial_type %||% NA_character_,
    response_time = suppressWarnings(as.numeric(
      d$response_time %||% NA_character_
    ))
  )
}

# One batch of ABCC events files, with the run's entities and src.
read_abcc_events <- function(batch) {
  events <- purrr::map(batch$path, read_events_tsv)
  n <- purrr::map_int(events, NROW)
  dplyr::bind_rows(
    tibble::tibble(
      onset = double(),
      duration = double(),
      trial_type = character(),
      response_time = double()
    ),
    events
  ) |>
    dplyr::mutate(
      src = rep(batch$src, n),
      sub = rep(batch$sub, n),
      ses = rep(batch$ses, n),
      task = rep(batch$task, n),
      run = rep(batch$run, n)
    )
}

EVENT_READERS <- list(hcp = read_hcp_evs, abcc = read_abcc_events)

write_parquet_atomic <- function(d, out) {
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  tmp <- file.path(dirname(out), paste0(".", basename(out), ".tmp"))
  arrow::write_parquet(d, tmp)
  if (!file.rename(tmp, out)) {
    stop("Could not move ", tmp, " to ", out, call. = FALSE)
  }
  out
}

events_batch <- function(batch, dataset, reader) {
  out <- work_file(dataset, "events", batch_name(batch))
  write_parquet_atomic(EVENT_READERS[[reader]](batch), out)
}
