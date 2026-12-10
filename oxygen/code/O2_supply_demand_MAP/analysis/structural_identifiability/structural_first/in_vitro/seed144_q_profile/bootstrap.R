# Working conditional observation laws for calibration of the production estimator.
count_design <- function(generator) {
  raw <- read_rows(file.path(study, "design", "growth_raw_count_manifest.tsv"))
  stopifnot(nrow(raw) == 335L, !anyDuplicated(raw$record_id))
  growth <- generator$result$growth_df
  raw <- split(raw, raw$passage_id)
  stopifnot(setequal(names(raw), growth$passage_id))
  runs <- c(generator$result$run_2N$segment_results, generator$result$run_4N$segment_results)
  result <- lapply(growth$passage_id, function(id) {
    observed <- raw[[id]][order(raw[[id]]$relative_day), ]
    segment <- Filter(function(run) id %in% run$segment$data_ids, runs)
    stopifnot(length(segment) == 1L)
    run <- segment[[1L]]
    day <- observed$relative_day
    position <- match(day, run$segment$obs_days_local)
    n <- length(day)
    observed_log <- log(pmax(1, observed$corrected_count))
    modeled <- log(pmax(1, run$sim$Ntot_live_obs[position]))
    stopifnot(n >= 2L, day[[n]] > day[[1L]], !anyNA(position), all(is.finite(modeled)))
    t <- (day - day[[1L]]) / (day[[n]] - day[[1L]])
    offset <- observed_log - modeled
    center <- modeled + (1 - t) * offset[[1L]] + t * offset[[n]]
    fixed <- c(1L, n)
    center[fixed] <- observed_log[fixed]
    residual <- observed_log - center
    inner <- setdiff(seq_len(n), fixed)
    weights <- (day - mean(day)) / sum((day - mean(day))^2)
    stopifnot(abs(sum(weights * observed_log) -
                    objects$fit_data[[id]]$g) <= 1e-8)
    list(id = id, day = day, mean = center, weights = weights, inner = inner,
         counts = observed$corrected_count, residual = residual[inner])
  })
  sigma <- sqrt(mean(unlist(lapply(result, function(passage) passage$residual^2))))
  stopifnot(is.finite(sigma), sigma > 0)
  list(passages = result, sigma = sigma)
}

draw_observations <- function(generator, replicate, rho, bridge = NULL) {
  growth <- generator$result$growth_df
  karyotype <- generator$result$ploidy_df
  simulated <- objects
  set.seed(replicate)
  errors <- rnorm(nrow(growth))
  if (rho != 0) {
    days <- native_days(generator$result)
    runs <- c(generator$result$run_2N$segment_results, generator$result$run_4N$segment_results)
    parent <- vapply(runs, function(run) {
      id <- run$segment$parent_segment_id
      if (!length(id) || is.na(id)) "" else paste(run$segment$cohort, id)
    }, "")
    segment <- paste(days$cohort, days$segment)
    segment_error <- setNames(numeric(length(segment)), segment)
    parent_index <- match(parent, segment)
    stopifnot(!anyDuplicated(segment),
              all(is.na(parent_index) | parent_index < seq_along(parent_index)))
    for (i in seq_along(segment)) {
      previous <- if (parent[[i]] %in% names(segment_error)) segment_error[[parent[[i]]]] else NA_real_
      segment_error[[i]] <- if (is.na(previous)) {
        rnorm(1)
      } else rho * previous + sqrt(1 - rho^2) * rnorm(1)
    }
    measured <- paste(growth$cohort, growth$segment_id)
    stopifnot(all(measured %in% names(segment_error)))
    errors <- (errors + unname(segment_error[measured])) / sqrt(2)
  }
  value <- growth$predicted_growth_rate + generator$params$sigma_growth * errors
  if (!is.null(bridge)) {
    value <- vapply(seq_along(bridge$passages), function(i) {
      passage <- bridge$passages[[i]]
      count <- passage$counts
      inner <- passage$inner
      # Endpoints are conditioned on exactly. Interior log counts use a
      # mean corrected to the measured endpoints of the native trajectory.
      z <- if (rho == 0) rnorm(length(inner)) else {
        (rnorm(length(inner)) + errors[[i]]) / sqrt(2)
      }
      count[inner] <- round(pmax(1, exp(passage$mean[inner] + bridge$sigma * z)))
      sum(passage$weights * log(pmax(1, count)))
    }, 0.0)
  }
  for (i in seq_len(nrow(growth))) {
    simulated$fit_data[[growth$passage_id[[i]]]]$g <- value[[i]]
  }
  runs <- list("2N" = generator$result$run_2N, "4N" = generator$result$run_4N)
  for (i in seq_len(nrow(karyotype))) {
    row <- karyotype[i, ]
    run <- runs[[row$cohort]]
    hit <- which(vapply(run$segment_results, function(segment) {
      row$passage_id %in% segment$segment$data_ids
    }, TRUE))
    stopifnot(length(hit) == 1L)
    p <- ivt_smooth_kary_distribution(run$grid_pre,
           run$segment_results[[hit]]$selection$selected_frac, generator$params$sigma_kary)
    simulated$fit_data[[row$passage_id]]$kary <-
      sample(run$grid_pre, row$n_cells, replace = TRUE, prob = p)
  }
  stopifnot(identical(simulated$jobs_2N, objects$jobs_2N),
            identical(simulated$jobs_4N, objects$jobs_4N))
  simulated
}

check_draw <- function(generator, data) {
  conditioning <- function(data) lapply(data$fit_data, function(entry) {
    entry[c("passage_duration", "initial_cells", "final_cells", "flow")]
  })
  stopifnot(identical(conditioning(data), conditioning(objects)))
  result <- production_score(generator$params, data)
  stopifnot(score_status(result) == "Verified",
            identical(native_days(result), native_days(generator$result)),
            abs(components(result)[["flow"]] - components(generator$result)[["flow"]]) < 1e-9)
  result
}

bootstrap_preflight <- function(count_bridge = FALSE) {
  folder <- file.path(study, if (count_bridge) "bootstrap_count_preflight" else "bootstrap_preflight")
  stopifnot(!dir.exists(folder))
  dir.create(folder)
  reference <- list(params = seed$best_params, result = production_score(seed$best_params))
  bridge <- if (count_bridge) count_design(reference) else NULL
  if (count_bridge) {
    fixed_slopes <- sum(vapply(bridge$passages, function(passage) {
      all(abs(passage$weights[passage$inner]) < 1e-14)
    }, TRUE))
    write_rows(data.frame(passages = length(bridge$passages),
                          inner_counts = sum(lengths(lapply(bridge$passages, function(p) p$inner))),
                          fixed_slopes = fixed_slopes, conditional_log_count_rms = bridge$sigma),
               file.path(folder, "count_design.tsv"))
  }
  rows <- lapply(c(0, 0.5), function(rho) {
    data <- draw_observations(reference, 144L, rho, bridge)
    stopifnot(identical(data, draw_observations(reference, 144L, rho, bridge)))
    result <- check_draw(reference, data)
    data.frame(rho = rho, growth = length(result$growth_df$passage_id),
               karyotype = length(result$ploidy_df$passage_id),
               cells = sum(result$ploidy_df$n_cells), flow = length(result$flow_df$passage_id),
               days_identical = TRUE, flow_score_identical = TRUE, status = "Passed")
  })
  write_rows(do.call(rbind, rows), file.path(folder, "receipt.tsv"))
}

bootstrap_rho <- function(scenario) {
  switch(scenario, independent = 0, correlated = 0.5, count_bridge = 0,
         count_bridge_correlated = 0.5, count_bridge_v2 = 0, count_bridge_v3 = 0,
         stop("Unknown scenario"))
}

anchor_folder <- function(group, point, scenario) {
  file.path(study, "anchors", group, sprintf("point_%03d", point), scenario)
}

freeze_bootstrap <- function(group, point, scenario, require_polished = FALSE, fixed_starts = FALSE) {
  stopifnot(group %in% c("pilot", "remaining", "limits_beta_lower", "limits_pilot_near",
                         "limits_beta_upper", "limits_smax_lower", "limits_pmisseg_lower"))
  rho <- bootstrap_rho(scenario)
  folder <- file.path(study, group)
  baseline <- baseline_reference()
  profile <- read_rows(file.path(folder, "profile.tsv"))
  row <- profile[profile$point == point, ]
  stopifnot(nrow(row) == 1L, is.finite(row$Q), row$Q >= baseline$Q - 1e-9)
  row$delta_q <- row$Q - baseline$Q
  generator <- profile_result(group, row)
  stopifnot(abs(generator$x[[row$index]] - row$coordinate) <= 1e-15)
  checks <- file.path(study, c("observed_gradient_followup5", "observed_gradient_followup4",
                               "observed_gradient_followup3", "observed_gradient_followup2",
                               "observed_gradient_followup", "observed_gradient_checks"),
                      group, sprintf("point_%03d", point))
  if (scenario == "count_bridge_v3") {
    require_polished <- TRUE
    earlier <- if (file.exists(file.path(anchor_folder(group, point, "count_bridge_v2"), "design.rds"))) {
      "count_bridge_v2"
    } else "count_bridge"
    point_dir <- sprintf("point_%03d", point)
    folders <- list.files(study, pattern = "^observed_joint_polish(_[0-9]{2})?(_retry)?$",
                          full.names = TRUE)
    stopifnot(length(folders) > 0L)
    checks <- file.path(folders, group, point_dir, earlier)
    checks <- checks[file.exists(file.path(checks, "receipt.tsv"))]
    stopifnot(length(checks) > 0L)
    history <- do.call(rbind, lapply(file.path(checks, "receipt.tsv"), read_rows))
    tolerance <- pmax(2e-5, pmin(2e-4, abs(history$best_q - baseline$Q) * 0.01))
    eligible <- is.finite(history$agreement) & history$agreement <= tolerance &
      history$best_q >= baseline$Q - 1e-9
    recent <- file.path(study, paste0("observed_joint_recheck", baseline$joint_suffix),
                        group, point_dir, earlier, "receipt.tsv")
    if (file.exists(recent)) eligible <- eligible & history$best_q <= read_rows(recent)$best_q + tolerance
    checks <- checks[order(history$best_q)]
    checks <- checks[eligible[order(history$best_q)]]
  }
  observed_polish <- checks[which(file.exists(file.path(checks, "receipt.tsv")))[1L]]
  observed_path <- file.path(observed_polish, "receipt.tsv")
  row$observed_fit_status <- "Frozen finite-search fit"
  if (!is.na(observed_polish)) {
    evidence <- read_rows(observed_path)
    tolerance <- max(2e-5, min(2e-4, abs(evidence$best_q - baseline$Q) * 0.01))
    if (is.finite(evidence$agreement) && evidence$agreement <= tolerance) {
      improved <- readRDS(file.path(observed_polish, "best.rds"))
      stopifnot(abs(improved$x[[row$index]] - row$coordinate) <= 1e-15,
                improved$Q <= generator$Q + 1e-9, improved$Q >= baseline$Q - 1e-9)
      generator <- improved
      row$Q <- generator$Q
      row$delta_q <- generator$Q - baseline$Q
      scores <- components(generator$result)
      row[c("growth", "karyotype", "flow")] <- as.list(scores[c("growth", "karyotype", "flow")])
      row$observed_fit_status <- "Verified and polished before freezing"
    } else {
      row$observed_fit_status <- "Observed polishing disagreement"
    }
  }
  if (require_polished) stopifnot(identical(row$observed_fit_status, "Verified and polished before freezing"))
  bridge <- if (startsWith(scenario, "count_bridge")) count_design(generator) else NULL
  starts <- NULL
  if (fixed_starts) {
    stopifnot(require_polished, scenario %in% c("count_bridge", "count_bridge_v3"))
    peer_groups <- if (row$target == "buffer_beta") {
      unique(c(group, "pilot", "limits_beta_lower", "limits_beta_upper"))
    } else group
    peers <- do.call(rbind, lapply(peer_groups, function(peer_group) {
      candidates <- read_rows(file.path(study, peer_group, "profile.tsv"))
      candidates$group <- peer_group
      candidates[candidates$target == row$target & is.finite(candidates$Q) &
                 abs(candidates$coordinate - row$coordinate) > 1e-12, ]
    }))
    peers <- peers[order(abs(peers$coordinate - row$coordinate), peers$Q), ]
    peers <- head(peers[!duplicated(peers$coordinate), ], 10L)
    starts <- unique(c(list(generator$x, baseline$x), lapply(seq_len(nrow(peers)), function(i) {
      profile_result(peers$group[[i]], peers[i, ])$x
    })))
    stopifnot(length(starts) >= 2L,
              all(vapply(starts, function(x) length(x) == length(keys) &&
                         all(is.finite(x)) && all(x >= 0 & x <= 1), TRUE)))
  }
  offset <- switch(group, pilot = 3000000L, remaining = 6000000L,
                   limits_beta_lower = 9000000L, limits_pilot_near = 12000000L,
                   limits_beta_upper = 15000000L, limits_smax_lower = 18000000L,
                   limits_pmisseg_lower = 21000000L)
  seeds <- offset + point * 10000L + seq_len(799L)
  data <- draw_observations(generator, seeds[[1L]], rho, bridge)
  check_draw(generator, data)
  output <- anchor_folder(group, point, scenario)
  stopifnot(!dir.exists(output))
  dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
  temporary <- tempfile(pattern = ".anchor_", tmpdir = dirname(output))
  stopifnot(dir.create(temporary))
  on.exit(unlink(temporary, recursive = TRUE), add = TRUE)
  design <- list(generator = generator, baseline = baseline, row = row, bridge = bridge,
                 rho = rho, seeds = seeds)
  if (fixed_starts) {
    design$fixed_starts <- starts
    start_table <- as.data.frame(do.call(rbind, starts))
    names(start_table) <- natural_keys
    write_rows(start_table, file.path(temporary, "fixed_starts.tsv"))
  }
  saveRDS(design, file.path(temporary, "design.rds"))
  write_rows(data.frame(replicate = seq_along(seeds), seed = seeds),
             file.path(temporary, "seeds.tsv"))
  write_rows(data.frame(row, baseline_q = baseline$Q, scenario = scenario, rho = rho),
             file.path(temporary, "anchor.tsv"))
  stopifnot(!dir.exists(output), file.rename(temporary, output))
}

replay_bootstrap_anchor <- function(group, point, scenario) {
  folder <- anchor_folder(group, point, scenario)
  design <- readRDS(file.path(folder, "design.rds"))
  fit <- production_score(design$generator$params)
  stopifnot(score_status(fit) == "Verified",
            abs(fit$objective - design$row$Q) <= 1e-9,
            identical(native_days(fit), native_days(design$generator$result)))
  write_rows(data.frame(group = group, point = point, scenario = scenario,
                        value = design$row$value, t(components(fit)),
                        delta_q = fit$objective - design$baseline$Q),
             file.path(folder, "anchor_replay.tsv"))
}

bootstrap_pair <- function(group, point, replicate, scenario, role = "bootstrap") {
  stopifnot(role %in% c("bootstrap", "coverage"))
  if (group == "baseline") {
    generator <- readRDS(file.path(study, "baseline", "reference.rds"))
    baseline <- generator
    point_row <- data.frame(index = point, coordinate = baseline$x[[point]], delta_q = 0)
    rho <- bootstrap_rho(scenario)
    bridge <- if (startsWith(scenario, "count_bridge")) count_design(generator) else NULL
    entropy <- 144000L + 10000L * point + replicate
  } else {
    design <- readRDS(file.path(anchor_folder(group, point, scenario), "design.rds"))
    generator <- design$generator
    baseline <- design$baseline
    point_row <- design$row
    rho <- design$rho
    bridge <- design$bridge
    entropy <- design$seeds[[replicate]]
  }
  output <- file.path(study, role, group, sprintf("point_%03d", point),
                      scenario, sprintf("draw_%04d", replicate))
  stopifnot(!dir.exists(output))
  dir.create(output, recursive = TRUE)
  if (role == "coverage") entropy <- entropy + 144000000L
  data <- draw_observations(generator, entropy, rho, bridge)
  check_draw(generator, data)
  saveRDS(lapply(data$fit_data, function(entry) entry[c("g", "kary")]),
          file.path(output, "observations.rds"))

  began <- proc.time()
  fixed <- point_row$index
  coordinate <- point_row$coordinate
  starts <- readRDS(file.path(study, "baseline", "starts.rds"))
  distance <- vapply(starts, function(start) max(abs(start$x[-fixed] - generator$x[-fixed])), 0.0)
  alternate <- if (max(abs(baseline$x[-fixed] - generator$x[-fixed])) > 1e-3) {
    baseline$x
  } else starts[[which.max(distance)]]$x
  restricted <- search(generator$x, fixed, coordinate, 155L, file.path(output, "restricted_1.tsv"), data,
                       profile_sigma_growth = TRUE)
  restricted_check <- search(alternate, fixed, coordinate, 155L, file.path(output, "restricted_2.tsv"), data,
                             profile_sigma_growth = TRUE)
  r <- list(restricted, restricted_check)
  scores <- function(attempts) vapply(attempts, function(result) result$best$Q, 0.0)
  winner <- function(attempts) attempts[[which.min(scores(attempts))]]
  agreement <- function(attempts) {
    ordered <- sort(scores(attempts))
    if (!is.finite(ordered[2L])) Inf else ordered[2L] - ordered[1L]
  }
  tolerance <- max(2e-5, min(2e-4, abs(point_row$delta_q) * 0.01))
  polish_start <- function(result) {
    x <- result$best$x
    direction <- rep(c(-1, 1), length.out = length(x))
    change <- ifelse(x <= 0.001, 0.001, ifelse(x >= 0.999, -0.001, 0.001 * direction))
    x + change
  }
  r_best <- winner(r)
  if (!is.finite(r_best$best$Q)) stop("No feasible restricted score")
  if (group != "baseline" && agreement(r) > tolerance) {
    r[[3L]] <- search(polish_start(r_best), fixed, coordinate, 260L,
                      file.path(output, "restricted_3.tsv"), data, profile_sigma_growth = TRUE)
    r_best <- winner(r)
  }
  unrestricted <- search(r_best$best$x, maxeval = 155L,
                         ledger = file.path(output, "unrestricted_1.tsv"), data = data,
                         profile_sigma_growth = TRUE)
  unrestricted_check <- search(alternate, maxeval = 155L,
                               ledger = file.path(output, "unrestricted_2.tsv"), data = data,
                               profile_sigma_growth = TRUE)
  u <- list(unrestricted, unrestricted_check)
  u_best <- winner(u)
  if (group != "baseline" && agreement(u) > tolerance) {
    u[[3L]] <- search(polish_start(u_best), maxeval = 260L,
                      ledger = file.path(output, "unrestricted_3.tsv"), data = data,
                      profile_sigma_growth = TRUE)
    u_best <- winner(u)
  }
  delta <- r_best$best$Q - u_best$best$Q
  nesting <- is.finite(delta) && delta >= -1e-9
  r_gap <- agreement(r)
  u_gap <- agreement(u)
  elapsed <- proc.time() - began
  saveRDS(list(restricted = r_best$best$z, unrestricted = u_best$best$z),
          file.path(output, "optima.rds"))
  write_rows(data.frame(point = point, replicate = replicate, scenario = scenario, rho = rho,
                        seed = entropy,
                        analytic_growth_scale = TRUE,
                        observed_delta = point_row$delta_q,
                        restricted = r_best$best$Q, unrestricted = u_best$best$Q,
                        delta = delta, restricted_gap = r_gap, unrestricted_gap = u_gap,
                        nested = nesting, elapsed_seconds = elapsed[["elapsed"]],
                        cpu_seconds = sum(elapsed[c("user.self", "sys.self")]),
                        calls = sum(vapply(c(r, u), function(result) result$calls, 0L)),
                        status = if (!nesting) "Unresolved nesting" else
                          if (max(r_gap, u_gap) > tolerance) "Unresolved start agreement" else "Verified pair"),
             file.path(output, "receipt.tsv"))
}

recover_pair <- function(group, point, replicate, scenario, role) {
  stopifnot(role %in% c("bootstrap", "coverage"), group %in% c("pilot", "remaining"))
  relative <- file.path(group, sprintf("point_%03d", point), scenario, sprintf("draw_%04d", replicate))
  previous <- file.path(study, role, relative)
  previous_receipt <- read_rows(file.path(previous, "receipt.tsv"))
  if (previous_receipt$status == "Verified pair") return(invisible(NULL))
  original <- readRDS(file.path(previous, "optima.rds"))
  anchor <- readRDS(file.path(anchor_folder(group, point, scenario), "design.rds"))
  entropy <- anchor$seeds[[replicate]] + if (role == "coverage") 144000000L else 0L
  data <- draw_observations(anchor$generator, entropy, anchor$rho, anchor$bridge)
  observations <- lapply(data$fit_data, function(entry) entry[c("g", "kary")])
  stopifnot(identical(observations, readRDS(file.path(previous, "observations.rds"))))

  folder <- file.path(study, paste0(role, "_recovery"), relative)
  stopifnot(!dir.exists(folder))
  dir.create(folder, recursive = TRUE)
  started <- proc.time()
  fixed <- anchor$row$index
  coordinate <- anchor$row$coordinate
  tolerance <- max(2e-5, min(2e-4, abs(anchor$row$delta_q) * 0.01))
  continue_arm <- function(start, alternate, restricted, label) {
    idx <- if (restricted) fixed else integer()
    value <- if (restricted) coordinate else numeric()
    fits <- list(
      search(start, idx, value, 310L, file.path(folder, paste0(label, "_1.tsv")), data,
             profile_sigma_growth = TRUE),
      search(alternate, idx, value, 310L, file.path(folder, paste0(label, "_2.tsv")), data,
             profile_sigma_growth = TRUE)
    )
    q <- vapply(fits, function(fit) fit$best$Q, 0.0)
    order_q <- order(q)
    if (is.finite(q[order_q[[1L]]]) && diff(q[order_q[1:2]]) > tolerance) {
      restart <- fits[[order_q[[1L]]]]$best$x
      j <- match("log10_sigma_kary", keys)
      restart[j] <- if (restart[j] > 0.9999) restart[j] - 0.0001 else restart[j] + 0.0001
      fits[[3L]] <- search(restart, idx, value, 210L, file.path(folder, paste0(label, "_3.tsv")),
                          data, profile_sigma_growth = TRUE)
      q <- vapply(fits, function(fit) fit$best$Q, 0.0)
      order_q <- order(q)
    }
    best <- fits[[order_q[[1L]]]]$best
    list(best = best, gap = diff(q[order_q[1:2]]), calls = sum(vapply(fits, `[[`, 0L, "calls")))
  }
  original_r <- normalize(original$restricted)
  original_u <- normalize(original$unrestricted)
  restricted <- continue_arm(original_r, original_u, TRUE, "restricted")
  stopifnot(is.finite(restricted$best$Q))
  free <- continue_arm(original_u, restricted$best$x, FALSE, "unrestricted")
  stopifnot(restricted$best$Q <= previous_receipt$restricted + 1e-9,
            free$best$Q <= previous_receipt$unrestricted + 1e-9)
  difference <- restricted$best$Q - free$best$Q
  nested <- is.finite(difference) && difference >= -1e-9
  elapsed <- proc.time() - started
  saveRDS(list(restricted = restricted$best$z, unrestricted = free$best$z),
          file.path(folder, "optima.rds"))
  write_rows(data.frame(point = point, replicate = replicate, scenario = scenario, rho = anchor$rho,
                        seed = entropy, analytic_growth_scale = TRUE,
                        observed_delta = anchor$row$delta_q,
                        restricted = restricted$best$Q, unrestricted = free$best$Q,
                        delta = difference, restricted_gap = restricted$gap, unrestricted_gap = free$gap,
                        nested = nested, elapsed_seconds = elapsed[["elapsed"]],
                        cpu_seconds = sum(elapsed[c("user.self", "sys.self")]),
                        calls = restricted$calls + free$calls,
                        status = if (!nested) "Unresolved nesting" else
                          if (!is.finite(max(restricted$gap, free$gap)) ||
                              max(restricted$gap, free$gap) > tolerance) {
                            "Unresolved start agreement"
                          } else "Verified pair"),
             file.path(folder, "receipt.tsv"))
}
