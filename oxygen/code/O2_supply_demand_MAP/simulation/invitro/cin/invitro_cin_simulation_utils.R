# CIN and missegregation-derived in-vitro simulation tables.

ivt_sim_compute_missegregation_timecourse <- function(dist_df, run_params) {
  empty <- data.frame(
    cohort = character(),
    lineage_label = character(),
    lineage_terminal_key = character(),
    segment_id = character(),
    parent_segment_id = character(),
    passage_index = numeric(),
    lineage_passage_index = numeric(),
    oxygen_pct = numeric(),
    selected_day = numeric(),
    mean_p_misseg = numeric(),
    p_wgd_base = numeric(),
    p_wgd_induced = numeric(),
    p_wgd_effective = numeric(),
    wgd_flux = numeric(),
    weighted_mean_N = numeric(),
    total_fraction = numeric(),
    stringsAsFactors = FALSE
  )
  required <- c("cohort", "passage_index", "oxygen_pct", "N", "fraction")
  if (is.null(dist_df) || !is.data.frame(dist_df) || !all(required %in% names(dist_df))) {
    return(empty)
  }
  if (!exists(".pmisseg_of_O2", mode = "function", inherits = TRUE)) return(empty)

  df <- ivt_sim_normalize_lineage_columns(dist_df)
  numeric_columns <- c(
    "passage_index", "lineage_passage_index", "oxygen_pct", "selected_day", "N", "fraction"
  )
  for (name in numeric_columns) df[[name]] <- suppressWarnings(as.numeric(df[[name]]))
  df$fraction <- pmax(df$fraction, 0)
  df <- df[
    is.finite(df$oxygen_pct) & is.finite(df$N) &
      is.finite(df$fraction) & df$fraction > 0,
    ,
    drop = FALSE
  ]
  if (!nrow(df)) return(empty)
  rp <- o2sd_normalize_wgd(run_params)
  df$pw <- .p_wgd_of_O2(df$oxygen_pct, rp, df$N)
  df$divisions <- df$fraction * .lambda_eff_of_O2(
    df$oxygen_pct, rp, df$N, O2_growth = !identical(rp$O2_growth, FALSE)
  )
  df$p_misseg <- pmax(pmin(as.numeric(.pmisseg_of_O2(
    O2 = df$oxygen_pct,
    run_params = run_params,
    N = df$N
  )), 1), 0)
  df <- df[is.finite(df$p_misseg), , drop = FALSE]
  if (!nrow(df)) return(empty)

  out <- df |>
    dplyr::group_by(
      .data$cohort,
      .data$lineage_label,
      .data$lineage_terminal_key,
      .data$segment_id,
      .data$parent_segment_id,
      .data$passage_index,
      .data$lineage_passage_index,
      .data$oxygen_pct,
      .data$selected_day
    ) |>
    dplyr::summarise(
      mean_p_misseg = sum(.data$fraction * .data$p_misseg, na.rm = TRUE) /
        pmax(sum(.data$fraction, na.rm = TRUE), 1e-12),
      p_wgd_base = rp$p_wgd_base,
      p_wgd_effective = if (sum(.data$divisions) > 0) {
        sum(.data$divisions * .data$pw) / sum(.data$divisions)
      } else NA_real_,
      p_wgd_induced = .data$p_wgd_effective - .data$p_wgd_base,
      wgd_flux = sum(.data$divisions * .data$pw) / sum(.data$fraction),
      weighted_mean_N = sum(.data$fraction * .data$N, na.rm = TRUE) /
        pmax(sum(.data$fraction, na.rm = TRUE), 1e-12),
      total_fraction = sum(.data$fraction, na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::arrange(
      .data$cohort,
      .data$lineage_label,
      .data$lineage_passage_index,
      .data$passage_index,
      .data$segment_id
    )
  as.data.frame(out, stringsAsFactors = FALSE)
}
