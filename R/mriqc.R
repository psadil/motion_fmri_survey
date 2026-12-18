# RepetitionTime comes from the BIDS sidecar, spacing_tr from the image header.
summarise_mriqc_tr <- function(mriqc_src, min_tr = 1.5) {
  bold <- duckplyr::read_parquet_duckdb(mriqc_src, prudence = "lavish") |>
    dplyr::select(id = `_id`, task_id, RepetitionTime, spacing_tr) |>
    dplyr::collect() |>
    dplyr::distinct(id, .keep_all = TRUE)

  dplyr::bind_rows(
    all = bold,
    rest = dplyr::filter(bold, stringr::str_detect(task_id, "rest")),
    .id = "records"
  ) |>
    tidyr::pivot_longer(
      c(RepetitionTime, spacing_tr),
      names_to = "tr_source",
      values_to = "tr"
    ) |>
    dplyr::summarise(
      n_records = dplyr::n(),
      n_with_tr = sum(!is.na(tr)),
      share_min_tr = mean(tr[!is.na(tr)] >= min_tr),
      .by = c(records, tr_source)
    )
}
