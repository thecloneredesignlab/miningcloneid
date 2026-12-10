# Fixed-parameter forward evaluations through the verified production v2 scorer.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 5L)
archive <- args[[1L]]
registry_path <- args[[2L]]
phase <- args[[3L]]
output <- args[[4L]]
plan_path <- args[[5L]]
stopifnot(!dir.exists(output))
dir.create(output, recursive = TRUE)
options(digits = 17)

write_rows <- function(x, path) {
  append <- file.exists(path)
  x[] <- lapply(x, function(v) if (is.double(v)) ifelse(is.na(v), "", sprintf("%.17g", v)) else v)
  write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "",
              append = append, col.names = !append)
}
read_rows <- function(path) read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
source_root <- file.path(archive, "source")
code <- file.path(source_root, "code", "oxygen", "code", "O2_supply_demand_MAP")
inputs <- file.path(source_root, "inputs", "oxygen")
seed <- file.path(source_root, "seed144")
fit <- readRDS(file.path(seed, "fit_result.rds"))
base <- fit$best_params
saved <- fit$best_components
cfg <- fit$cfg
cfg$parameter_table <- file.path(seed, "parameter_table_input.csv")
Sys.setenv(MININGCLONEID_OXYGEN_CODE_DIR = file.path(code, "model"),
           MININGCLONEID_RCPP_REBUILD = "FALSE")
source(file.path(code, "model", "model_O2_supply_demand_MAP.R"))
source(file.path(code, "util", "o2_supply_demand_map_invitro_utils.R"))
stopifnot(identical(INVITRO_PASSAGE_IMPLEMENTATION, "v2"))
objects <- ivt_load_fit_objects(
  repo_root = inputs, fit_objects_dir = file.path(inputs, "ploidyOxygen", "data", "fit_objects"),
  flow_csv_path = file.path(inputs, "data", "g0g1_ploidy_density_grid.csv")
)
stopifnot(identical(objects$death_enabled, FALSE))

mechanisms <- subset(read_rows(registry_path), role == "Mechanism")$parameter
limits <- read.csv(cfg$parameter_table, stringsAsFactors = FALSE)
limits <- limits[match(mechanisms, limits$param_symbol), ]
transformed <- read_rows(file.path(seed, "de_parameter_init.tsv"))
transformed <- transformed[match(mechanisms, sub("^log10_", "", transformed$parameter)), ]
log_parameter <- startsWith(transformed$parameter, "log10_")
mapped_bound <- function(raw) {
  raw[log_parameter] <- log10(raw[log_parameter])
  raw
}
stopifnot(
  length(mechanisms) == 14L, !anyDuplicated(mechanisms), all(mechanisms %in% names(base)),
  max(abs(mapped_bound(limits$lower_bound) - transformed$transformed_lower)) < 1e-12,
  max(abs(mapped_bound(limits$upper_bound) - transformed$transformed_upper)) < 1e-12
)
model_score <- function(params) {
  tryCatch(ivt_objective_components(
    run_params = params, fit_objects = objects, cfg = cfg, fallback_max_passage_days = 14,
    growth_weight = 1, ploidy_weight = 1, flow_weight = 1,
    ploidy_prob_floor = 1e-12, flow_density_floor = 1e-12
  ), error = identity)
}
result_ids <- function(result) list(growth = as.character(result$growth_df$passage_id),
                                    karyotype = as.character(result$ploidy_df$passage_id),
                                    flow = as.character(result$flow_df$passage_id))
archived_ids <- result_ids(saved)
stopifnot(identical(lengths(archived_ids), c(growth = 114L, karyotype = 12L, flow = 20L)))
same_observations <- function(result) {
  identical(result_ids(result), archived_ids) && result$n_kary_cells == 220L &&
    result$n_growth_missing_pred == 0L && result$n_death_observations == 0L
}
score <- function(result) {
  c(total = result$objective, growth = -result$growth_loglik,
    karyotype = -result$ploidy_loglik, flow = -result$flow_loglik)
}

if (startsWith(phase, "refit_opt_")) {
  script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  source(file.path(dirname(script), "native_refit_optimizer.R"))
  optimize_mechanisms()
  quit(save = "no", status = 0)
}
if (phase %in% c("refit_preflight", "refit_scan", "refit_replay")) {
  checkpoint <- readRDS(file.path(dirname(plan_path), "refit_reference.rds"))
  fixed <- setdiff(names(base), mechanisms)
  stopifnot(identical(names(base), names(checkpoint$params)),
            identical(base[fixed], checkpoint$params[fixed]), same_observations(checkpoint$result))
  base <- checkpoint$params
  saved <- checkpoint$result
}
registry <- data.frame(parameter = mechanisms, center = vapply(base[mechanisms], as.numeric, 0.0),
                       lower = limits$lower_bound, upper = limits$upper_bound,
                       transform = ifelse(log_parameter, "log", "linear"))
write_rows(registry, file.path(output, "parameter_registry.tsv"))
write_rows(data.frame(parameter = names(base), value = vapply(base, function(v) {
  if (is.double(v)) sprintf("%.17g", v) else as.character(v)
}, "")),
           file.path(output, "reference_vector.tsv"))

runs <- function(result) c(result$run_2N$segment_results, result$run_4N$segment_results)
segments <- runs(saved)
segment_keys <- vapply(segments, function(s) paste(s$segment$cohort, s$segment$segment_id), "")
stopifnot(length(segments) == 122L, !anyDuplicated(segment_keys))
segment_ids <- setNames(sprintf("P%03d", seq_along(segments)), segment_keys)
segment_days <- function(result, point) {
  rows <- lapply(runs(result), function(s) {
    seg <- s$segment
    pb <- s$parent_boundary_selection
    number <- function(x) if (length(x)) as.numeric(x) else NA_real_
    key <- paste(seg$cohort, seg$segment_id)
    parent <- if (length(seg$parent_segment_id) && !is.na(seg$parent_segment_id)) {
      unname(segment_ids[paste(seg$cohort, seg$parent_segment_id)])
    } else ""
    data.frame(point_id = point, segment = unname(segment_ids[key]), parent_segment = parent,
               cohort = seg$cohort, oxygen_pct = seg$oxygen_pct, nominal_day = seg$duration_days,
               observation_day = s$selection$selected_day,
               target_live_cells = number(s$selection$target_live_cells),
               selected_live_cells = s$selection$selected_live_cells,
               propagation_day = number(pb$selected_day),
               required_cells = number(pb$required_cells), available_cells = number(pb$available_cells),
               supply_ratio = number(pb$supply_ratio),
               donor_status = if (is.null(pb)) "Founder" else as.character(pb$reseed_mode))
  })
  result <- do.call(rbind, rows)
  stopifnot(identical(result$segment, unname(segment_ids)))
  result
}
base_days <- segment_days(saved, "reference")
sample_labels <- lapply(names(archived_ids), function(kind) {
  ids <- archived_ids[[kind]]
  setNames(sprintf("%s%03d", toupper(substr(kind, 1L, 1L)), seq_along(ids)), ids)
})
names(sample_labels) <- names(archived_ids)
manifest <- do.call(rbind, lapply(names(archived_ids), function(kind) {
  sample <- saved$summary[match(archived_ids[[kind]], saved$summary$passage_id), ]
  data.frame(readout = kind, sample = unname(sample_labels[[kind]]), cohort = sample$cohort,
             segment = unname(segment_ids[paste(sample$cohort, sample$segment_id)]),
             oxygen_pct = sample$oxygen_pct, baseline_selected_day = sample$selected_day)
}))
write_rows(manifest, file.path(output, "samples.tsv"))

predictions <- function(result, point) {
  row <- function(kind, label, bin, value) {
    data.frame(point_id = point, readout = kind, sample = unname(label), bin = bin, prediction = value)
  }
  growth <- result$growth_df
  growth_rows <- row("growth", sample_labels$growth[growth$passage_id], "", growth$predicted_growth_rate)
  flow <- subset(result$flow_overlay_df, series == "Predicted")
  flow <- flow[flow$passage_id %in% archived_ids$flow, ]
  stopifnot(setequal(unique(flow$passage_id), archived_ids$flow))
  flow_rows <- row("flow", sample_labels$flow[flow$passage_id], flow$ploidy, flow$density)
  kary <- list()
  for (cohort in c("2N", "4N")) {
    run <- result[[paste0("run_", cohort)]]
    grid <- run$grid_pre
    kernel <- outer(grid, grid, function(obs, state) stats::dnorm(obs, state, base$sigma_kary))
    kernel <- sweep(kernel, 2L, colSums(kernel), "/")
    for (s in run$segment_results) {
      ids <- intersect(s$segment$data_ids, archived_ids$karyotype)
      if (!length(ids)) next
      prob <- pmax(as.numeric(s$selection$selected_frac), 0)
      prob <- as.numeric(kernel %*% (prob / sum(prob)))
      for (id in ids) {
        label <- sample_labels$karyotype[id]
        kary[[length(kary) + 1L]] <- rbind(row("karyotype", label, grid, prob),
                                         row("mean_ploidy", label, "", sum(grid * prob) / cfg$N_UNIT))
      }
    }
  }
  result <- rbind(growth_rows, do.call(rbind, kary), flow_rows)
  stopifnot(!anyNA(result), !anyDuplicated(result[c("readout", "sample", "bin")]),
            all(is.finite(result$prediction)), sum(result$readout == "mean_ploidy") == 12L)
  result[order(result$readout, result$sample, result$bin), ]
}
reference_pred <- predictions(saved, "reference")
pred_handle <- gzfile(file.path(output, "predictions.tsv.gz"), "wt")
write.table(transform(reference_pred[0, ], reference = numeric(), delta = numeric()),
            pred_handle, sep = "\t", row.names = FALSE, quote = FALSE)

reference_score <- score(saved)
write_rows(as.data.frame(as.list(reference_score)), file.path(output, "reference_score.tsv"))
caps <- c(preflight = 20L, scan = 350L, refine = 235L, replay = 70L,
          endpoint_preflight = 4L, endpoint_solver = 154L, endpoint_replay = 42L,
          refit_preflight = 2L, refit_scan = 500L, refit_replay = 56L)
stopifnot(phase %in% names(caps))

write_peak_changes <- function(pred, point_id) {
  rows <- lapply(c("growth", "karyotype", "flow"), function(kind) {
    samples <- split(pred[pred$readout == kind, ], pred$sample[pred$readout == kind])
    max_change <- vapply(samples, function(sample) {
      if (kind == "growth") return(max(abs(sample$delta)))
      step <- 1
      if (kind == "flow") {
        bins <- as.numeric(sample$bin)
        step <- diff(range(bins)) / (length(bins) - 1)
      }
      sum(abs(sample$delta)) * 0.5 * step
    }, 0.0)
    i <- which.max(max_change)
    data.frame(point_id = point_id, readout = kind, change = unname(max_change[i]),
               sample = names(max_change)[i])
  })
  write_rows(do.call(rbind, rows), file.path(output, "prediction_peaks.tsv"))
}

evaluate_point <- function(point) {
  params <- base
  if (nzchar(point$parameter)) {
    spec <- registry[match(point$parameter, registry$parameter), ]
    stopifnot(nrow(spec) == 1L, !is.na(spec$parameter), point$value >= spec$lower,
              point$value <= spec$upper, point$value != spec$center)
    params[[point$parameter]] <- point$value
    still_fixed <- setdiff(names(base), point$parameter)
    stopifnot(identical(params[still_fixed], base[still_fixed]))
  }
  write_rows(data.frame(point_id = point$point_id, kind = "production_score"),
             file.path(output, "call_ledger.tsv"))
  ans <- model_score(params)
  peak <- c(total = NA_real_, growth = NA_real_, karyotype = NA_real_, flow = NA_real_)
  margins <- changed_observation <- changed_propagation <- NA_real_
  limiting <- ""
  status <- "Verified"
  if (inherits(ans, "invitro_protocol_infeasible")) {
    status <- "Infeasible donor supply"
    child <- ans$child_segment
    limiting <- unname(segment_ids[paste(child$cohort, child$segment_id)])
    selection <- ans$selection
    margins <- selection$supply_ratio - 1
    write_rows(data.frame(point_id = point$point_id, failed_child = limiting,
                          parent_segment = unname(segment_ids[paste(ans$parent_segment$cohort,
                                                                  ans$parent_segment$segment_id)]),
                          required_cells = selection$required_cells, available_cells = selection$available_cells,
                          supply_ratio = selection$supply_ratio),
               file.path(output, "donor_failures.tsv"))
  } else if (inherits(ans, "error")) {
    status <- "Numerical failure"
  } else if (!same_observations(ans)) {
    status <- "Observation coverage changed"
  } else {
    peak <- score(ans)
    stopifnot(all(is.finite(peak)))
    independent <- c(growth = -mean(ans$growth_df$loglik), karyotype = -mean(ans$ploidy_df$mean_loglik),
                     flow = -mean(ans$flow_df$mean_loglik))
    stopifnot(max(abs(peak[-1L] - independent)) <= 1e-8,
              abs(sum(independent) - peak[["total"]]) <= 1e-8)
    days <- segment_days(ans, point$point_id)
    stopifnot(sum(is.finite(days$supply_ratio)) == 120L, min(days$supply_ratio, na.rm = TRUE) >= 1 - 1e-12)
    margins <- min(days$supply_ratio, na.rm = TRUE) - 1
    limiting <- days$segment[which.min(days$supply_ratio)]
    changed_observation <- sum(days$observation_day != base_days$observation_day)
    changed_propagation <- sum(days$propagation_day != base_days$propagation_day, na.rm = TRUE)
    days$baseline_observation_day <- base_days$observation_day
    days$baseline_propagation_day <- base_days$propagation_day
    write_rows(days, file.path(output, "passage_days.tsv"))
    pred <- predictions(ans, point$point_id)
    stopifnot(identical(pred[c("readout", "sample", "bin")],
                        reference_pred[c("readout", "sample", "bin")]))
    pred$reference <- reference_pred$prediction
    pred$delta <- pred$prediction - pred$reference
    write.table(pred, pred_handle, sep = "\t", row.names = FALSE, col.names = FALSE,
                quote = FALSE, na = "")
    if (startsWith(phase, "endpoint_") || startsWith(phase, "refit_")) write_peak_changes(pred, point$point_id)
    if (!nzchar(point$parameter)) {
      stopifnot(max(abs(peak - reference_score)) < 1e-8, changed_observation == 0L,
                changed_propagation == 0L,
                all(abs(pred$delta) <= 1e-8 + 1e-8 * abs(pred$reference)))
    }
  }
  write_rows(data.frame(point_id = point$point_id, parameter = point$parameter, value = point$value,
                        status = status, total = peak[["total"]], growth = peak[["growth"]],
                        count = NA_real_, death = NA_real_, karyotype = peak[["karyotype"]],
                        flow = peak[["flow"]], count_scale = NA_real_, donor_margin = margins,
                        limiting_constraint = limiting, changed_observation_days = changed_observation,
                        changed_propagation_days = changed_propagation), file.path(output, "scores.tsv"))
  if (!nzchar(point$parameter)) stopifnot(status == "Verified")
}

if (phase %in% c("endpoint_solver", "refit_scan")) {
  input <- file("stdin", open = "r")
  ids <- character()
  repeat {
    line <- readLines(input, n = 1L, warn = FALSE)
    if (!length(line)) break
    fields <- strsplit(line, "\t", fixed = TRUE)[[1L]]
    stopifnot(length(fields) == 3L, !(fields[1L] %in% ids), length(ids) < caps[[phase]])
    point <- list(point_id = fields[1L], parameter = fields[2L], value = as.numeric(fields[3L]))
    evaluate_point(point)
    ids <- c(ids, point$point_id)
    cat("NATIVE_POINT_DONE", point$point_id, sep = "\t")
    cat("\n")
    flush(stdout())
  }
  close(input)
  calls <- length(ids)
} else {
  plan <- if (phase %in% c("preflight", "refit_preflight")) {
    data.frame(point_id = c("Base1", "Base2"), parameter = "", value = NA_real_)
  } else read_rows(plan_path)
  stopifnot(nrow(plan) > 0L, nrow(plan) <= caps[[phase]], !anyDuplicated(plan$point_id))
  for (i in seq_len(nrow(plan))) evaluate_point(plan[i, ])
  calls <- nrow(plan)
}
close(pred_handle)
write_rows(data.frame(phase = phase, status = "Complete", points = calls, calls = calls),
           file.path(output, "receipt.tsv"))
