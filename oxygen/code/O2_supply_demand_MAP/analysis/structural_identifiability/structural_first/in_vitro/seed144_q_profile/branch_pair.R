# Branch-aware continuation of the original frozen production bootstrap.

karyotype_profile <- function(data, witness) {
  index <- match("log10_sigma_kary", keys)
  grid <- witness$run_2N$grid_pre
  stopifnot(identical(grid, witness$run_4N$grid_pre))
  days <- native_days(witness)
  samples <- witness$ploidy_df
  segment <- match(paste(samples$cohort, samples$segment_id), paste(days$cohort, days$segment))
  stopifnot(!anyNA(segment), length(segment) == 12L)
  sample_weights <- vapply(samples$passage_id, function(id) {
    values <- ivt_observed_passage_summary(data$fit_data[[id]])$observed_kary
    position <- match(values, grid)
    stopifnot(!anyNA(position), length(position) > 0L)
    tabulate(position, nbins = length(grid)) / length(position)
  }, numeric(length(grid)))
  stopifnot(all(abs(colSums(sample_weights) - 1) < 1e-14))
  distance <- outer(grid, grid, "-")^2
  kernel <- function(log10_sigma) {
    weight <- exp(-distance / (2 * 10^(2 * log10_sigma)))
    sweep(weight, 2L, colSums(weight), "/")
  }
  sigma_grid <- seq(spec$lower[[index]], spec$upper[[index]], length.out = 25L)
  fixed_kernels <- lapply(sigma_grid, kernel)
  function(result, old) {
    runs <- c(result$run_2N$segment_results, result$run_4N$segment_results)
    selected <- vapply(runs[segment], function(run) {
      p <- pmax(as.numeric(run$selection$selected_frac), 0)
      mass <- sum(p)
      if (is.finite(mass) && mass > 0) p / mass else rep(1 / length(grid), length(grid))
    }, numeric(length(grid)))
    loglik_from_kernel <- function(weight) {
      sum(sample_weights * log(pmax(weight %*% selected, 1e-12))) / ncol(selected)
    }
    scores <- vapply(fixed_kernels, loglik_from_kernel, 0.0)
    evaluate <- function(x) loglik_from_kernel(kernel(x))
    j <- seq.int(2L, length(scores) - 1L)
    peaks <- j[scores[j] >= scores[j - 1L] & scores[j] >= scores[j + 1L] &
                 (scores[j] > scores[j - 1L] + 1e-12 | scores[j] > scores[j + 1L] + 1e-12)]
    edge_peaks <- c(if (scores[[1L]] >= scores[[2L]]) 1L,
                    if (tail(scores, 1) >= tail(scores, 2)[[1]]) length(scores))
    peaks <- unique(c(which.max(scores), peaks, edge_peaks))
    refinements <- lapply(peaks, function(i) {
      bracket <- sigma_grid[c(max(1L, i - 1L), min(length(scores), i + 1L))]
      optimize(evaluate, bracket, maximum = TRUE, tol = 1e-7)
    })
    coords <- c(old, sigma_grid, vapply(refinements, `[[`, 0.0, "maximum"))
    values <- c(evaluate(old), scores, vapply(refinements, `[[`, 0.0, "objective"))
    winner <- which.max(values)
    c(log10_sigma = coords[[winner]], loglik = values[[winner]])
  }
}

branch_signature <- function(result) {
  days <- native_days(result)
  paste(days$observation_day, days$propagation_day, collapse = ";")
}

branch_inputs <- function(group, point, replicate, scenario, role, fresh = FALSE) {
  point_dir <- sprintf("point_%03d", point)
  draw_dir <- sprintf("draw_%04d", replicate)
  part <- file.path(group, point_dir, scenario, draw_dir)
  before <- file.path(study, role, part)
  recovered <- file.path(study, paste0(role, "_recovery"), part)
  output <- file.path(study, paste0(role, "_branch"), part)
  anchor <- readRDS(file.path(anchor_folder(group, point, scenario), "design.rds"))
  entropy <- anchor$seeds[[replicate]] + if (role == "coverage") 144000000L else 0L
  data <- draw_observations(anchor$generator, entropy, anchor$rho, anchor$bridge)
  observations <- lapply(data$fit_data, function(entry) entry[c("g", "kary")])
  if (!fresh) {
    saved_data <- readRDS(file.path(before, "observations.rds"))
    stopifnot(identical(saved_data, observations))
  }
  if (role == "bootstrap_bank_review") {
    original <- file.path(study, "bootstrap_branch", part, "observations.rds")
    stopifnot(fresh, identical(readRDS(original), observations))
  }
  list(before = before, recovered = recovered, output = output, anchor = anchor,
       entropy = entropy, data = data, observations = observations,
       group = group, point = point, replicate = replicate, role = role, scenario = scenario)
}

verify_branch_solver <- function() {
  input <- branch_inputs("pilot", 14L, 1L, "count_bridge", "bootstrap")
  anchor <- input$anchor
  saved <- readRDS(file.path(input$recovered, "optima.rds"))
  for (z in saved) {
    original <- production_score(decode(z), input$data)
    optimize_kary <- karyotype_profile(input$data, original)
    k <- match("log10_sigma_kary", keys)
    best <- optimize_kary(original, z[[k]])
    z[k] <- best[["log10_sigma"]]
    improved <- production_score(decode(z), input$data)
    stopifnot(score_status(original) == "Verified", score_status(improved) == "Verified",
              identical(native_days(original), native_days(improved)),
              max(abs(components(original)[c("growth", "flow")] -
                      components(improved)[c("growth", "flow")])) <= 1e-10,
              abs(improved$ploidy_loglik - best[["loglik"]]) <= 1e-10,
              improved$objective <= original$objective + 1e-10)
  }
  folder <- file.path(study, "branch_solver_preflight")
  dir.create(folder, showWarnings = FALSE)
  write_rows(data.frame(status = "Passed", point = 14L, replicate = 1L,
                        check = "Native karyotype profile and unchanged day selections"),
             file.path(folder, "receipt.tsv"))
}

branch_starts <- function(input) {
  anchor <- input$anchor
  if (!is.null(anchor$fixed_starts)) return(anchor$fixed_starts)
  bank_review <- input$role == "bootstrap_bank_review"
  previous <- list()
  for (directory in c(input$recovered, input$before)) {
    path <- file.path(directory, "optima.rds")
    if (file.exists(path)) previous <- c(previous, readRDS(path))
  }
  candidates <- c(lapply(previous, normalize), list(anchor$generator$x, anchor$baseline$x))
  peer_group <- if (input$group %in% c("limits_pilot_near", "limits_beta_upper", "limits_smax_lower", "limits_pmisseg_lower")) {
    "pilot"
  } else input$group
  if (!bank_review) {
    points <- read_rows(file.path(study, peer_group, "profile.tsv"))
    near <- subset(points, target == anchor$row$target & is.finite(Q) &
                     abs(coordinate - anchor$row$coordinate) > 1e-12)
    near <- near[order(abs(near$coordinate - anchor$row$coordinate)), ]
    for (i in seq_len(min(4L, nrow(near)))) {
      candidates <- c(candidates, list(profile_result(peer_group, near[i, ])$x))
    }
  }
  bank_group <- if (input$group == "limits_beta_lower") "pilot" else input$group
  bank_point <- if (input$group == "limits_beta_lower") 14L else input$point
  bank_role <- if (bank_review) "bootstrap" else input$role
  prior_bank <- file.path(study, paste0(bank_role, "_recovery"), bank_group,
                          sprintf("point_%03d", bank_point), input$scenario)
  saved <- sort(list.files(prior_bank, pattern = "^optima[.]rds$", recursive = TRUE, full.names = TRUE))
  if (length(saved)) {
    distributed <- unique(round(seq(1, length(saved), length.out = min(14L, length(saved)))))
    for (path in saved[distributed]) {
      candidates <- c(candidates, lapply(readRDS(path), normalize))
    }
  }
  if (input$replicate > 199L || bank_review) {
    layers <- paste0(bank_role, c("_gradient_retry5", "_gradient_retry4", "_gradient_retry3",
                                  "_gradient_retry2", "_gradient_retry", "_gradient", "_branch"))
    parts <- file.path(input$group, sprintf("point_%03d", input$point), input$scenario)
    prior_folders <- file.path(study, layers, parts)
    shared_draws <- setdiff(unique(round(seq(1, 199, length.out = 12L))), input$replicate)
    draws <- c(if (bank_review) input$replicate, shared_draws)
    for (draw in draws) {
      paths <- file.path(prior_folders, sprintf("draw_%04d", draw), "optima.rds")
      found <- paths[file.exists(paths)]
      if (length(found)) candidates <- c(candidates, lapply(readRDS(found[[1L]]), normalize))
    }
  }
  unique(candidates)
}

check_observed_anchor <- function(group, point, scenario) {
  anchor <- readRDS(file.path(anchor_folder(group, point, scenario), "design.rds"))
  row <- anchor$row
  output <- file.path(study, "observed_branch_checks", group, sprintf("point_%03d", point))
  stopifnot(!dir.exists(output))
  dir.create(output, recursive = TRUE)
  replay <- production_score(anchor$generator$params)
  stopifnot(score_status(replay) == "Verified", abs(replay$objective - anchor$generator$Q) < 1e-9)
  kary <- karyotype_profile(objects, replay)
  neighbors <- read_rows(file.path(study, "limits_beta_lower", "profile.tsv"))
  neighbors <- neighbors[is.finite(neighbors$Q) & abs(neighbors$coordinate - row$coordinate) > 1e-12, ]
  neighbors <- neighbors[order(abs(neighbors$coordinate - row$coordinate)), ]
  starts <- c(list(anchor$generator$x, baseline_reference()$x),
              lapply(seq_len(min(3L, nrow(neighbors))), function(i) {
                profile_result("limits_beta_lower", neighbors[i, ])$x
              }))
  attempts <- lapply(seq_along(starts), function(i) {
    search(starts[[i]], row$index, row$coordinate, maxeval = 270L, poll = FALSE,
           profile_sigma_growth = TRUE, kary_profile = kary, radius = 0.10,
           algorithm = if (i %% 2L) "NLOPT_LN_BOBYQA" else "NLOPT_LN_SBPLX",
           ledger = file.path(output, paste0("start_", i, ".tsv")))
  })
  scores <- vapply(attempts, function(fit) fit$best$Q, 0.0)
  order_q <- order(scores)
  best <- attempts[[order_q[[1L]]]]$best
  stopifnot(is.finite(best$Q), best$Q <= anchor$generator$Q + 1e-9)
  saveRDS(best, file.path(output, "best.rds"))
  write_rows(data.frame(group = group, point = point, value = row$value, frozen_q = anchor$generator$Q,
                        best_q = best$Q, difference = anchor$generator$Q - best$Q,
                        agreement = diff(scores[order_q[1:2]]),
                        baseline_q = baseline_reference()$Q),
             file.path(output, "receipt.tsv"))
}

joint_observed_fits <- function(group, point_dir, scenario) {
  folders <- list.files(study, pattern = "^observed_joint_(recheck|polish)(_[0-9]{2})?(_retry)?$",
                        full.names = TRUE)
  if (!length(folders)) return(list())
  paths <- file.path(folders, group, point_dir, scenario, "best.rds")
  lapply(paths[file.exists(paths)], readRDS)
}

profile_joint_domain_face <- function(group, point, scenario) {
  reference <- baseline_reference()
  profile <- read_rows(file.path(study, group, "profile.tsv"))
  row <- profile[profile$point == point, ]
  stopifnot(nrow(row) == 1L, row$coordinate %in% c(0, 1), is.finite(row$Q))
  side <- if (row$coordinate == 0) "Lower" else "Upper"
  known <- c(list(profile_result(group, row)),
             joint_observed_fits(group, sprintf("point_%03d", point), scenario))
  best_known <- known[[which.min(vapply(known, `[[`, 0.0, "Q"))]]
  output <- file.path(study, "baseline", paste0("domain_face_checks", reference$joint_suffix),
                      row$target, side)
  stopifnot(!dir.exists(output))
  dir.create(output, recursive = TRUE)
  kary <- karyotype_profile(objects, reference$result)
  j <- match("init_mean_2N", keys)
  perturb <- function(x) {
    x[j] <- x[j] + if (x[j] < 0.999) 0.001 else -0.001
    x
  }
  solve <- function(starts, index, coordinate, label) {
    fits <- lapply(seq_along(starts), function(i) {
      search(starts[[i]], index, coordinate, maxeval = 32L, max_calls = 2000L,
             poll = FALSE, profile_sigma_growth = TRUE, kary_profile = kary,
             algorithm = "NATIVE_LBFGS", radius = 0.012,
             ledger = file.path(output, sprintf("%s_%d.tsv", label, i)))$best
    })
    score <- vapply(fits, `[[`, 0.0, "Q")
    ranked <- order(score)
    stopifnot(sum(is.finite(score)) >= 2L)
    best <- fits[[ranked[[1L]]]]
    replay <- production_score(best$params)
    stopifnot(score_status(replay) == "Verified", abs(replay$objective - best$Q) <= 1e-9,
              identical(native_days(replay), native_days(best$result)))
    list(best = best, agreement = diff(score[ranked[1:2]]))
  }
  fixed <- solve(list(best_known$x, reference$x, perturb(best_known$x)),
                 row$index, row$coordinate, "restricted")
  free <- solve(list(fixed$best$x, reference$x, perturb(fixed$best$x)),
                integer(), numeric(), "unrestricted")
  free_q <- min(reference$Q, free$best$Q)
  tolerance <- 2e-5
  delta <- fixed$best$Q - free_q
  stopifnot(abs(fixed$best$x[[row$index]] - row$coordinate) <= 1e-15)
  write_rows(data.frame(parameter = row$target, side = side, value = row$value,
                        reference_q = reference$Q, delta_q = delta,
                        days_equal = identical(native_days(fixed$best$result), native_days(reference$result)),
                        equivalent = max(abs(delta), reference$Q - free_q,
                                         fixed$agreement, free$agreement) <= tolerance,
                        restricted_q = fixed$best$Q, unrestricted_q = free_q,
                        restricted_agreement = fixed$agreement, unrestricted_agreement = free$agreement,
                        tolerance = tolerance), file.path(output, "receipt.tsv"))
  saveRDS(fixed$best, file.path(output, "restricted.rds"))
  saveRDS(free$best, file.path(output, "unrestricted.rds"))
}

polish_observed_anchor <- function(group, point, scenario, followup = FALSE, resume = 0L,
                                   from_joint = FALSE, retry_joint = FALSE) {
  stopifnot(!retry_joint || from_joint)
  point_dir <- sprintf("point_%03d", point)
  frozen <- file.path(anchor_folder(group, point, scenario), "design.rds")
  if (file.exists(frozen)) {
    anchor <- readRDS(frozen)
    previous_file <- file.path(study, "observed_branch_checks", group, point_dir, "best.rds")
    previous <- if (file.exists(previous_file)) readRDS(previous_file) else anchor$generator
  } else {
    profile <- read_rows(file.path(study, group, "profile.tsv"))
    row <- profile[profile$point == point, ]
    stopifnot(nrow(row) == 1L, is.finite(row$Q))
    previous <- profile_result(group, row)
    anchor <- list(row = row, generator = previous)
  }
  stage <- "observed_gradient_checks"
  if (followup) stage <- "observed_gradient_followup"
  if (resume > 0L) {
    stopifnot(followup, resume %in% 1:4)
    previous_stage <- if (resume == 1L) stage else paste0(stage, resume)
    previous <- readRDS(file.path(study, previous_stage, group, point_dir, "best.rds"))
    stage <- paste0(stage, resume + 1L)
  }
  if (from_joint) {
    stopifnot(followup, resume == 0L, file.exists(frozen))
    suffix <- baseline_reference()$joint_suffix
    known <- joint_observed_fits(group, point_dir, scenario)
    stopifnot(length(known) > 0L)
    best <- vapply(known, `[[`, 0.0, "Q")
    previous <- known[[which.min(best)]]
    stopifnot(abs(previous$x[[anchor$row$index]] - anchor$row$coordinate) <= 1e-15)
    stage <- paste0("observed_joint_polish", suffix)
    if (retry_joint) {
      prior <- file.path(study, stage, group, point_dir, scenario, "receipt.tsv")
      stopifnot(file.exists(prior))
      stage <- paste0(stage, "_retry")
    }
  }
  output <- file.path(study, stage, group, point_dir)
  if (from_joint) output <- file.path(output, scenario)
  stopifnot(!dir.exists(output))
  dir.create(output, recursive = TRUE)
  row <- anchor$row
  kary <- karyotype_profile(objects, previous$result)
  start <- previous$x
  attempts <- list()
  max_calls <- c(650L, 500L, 350L)
  iterations <- 12L
  baseline_q <- baseline_reference()$Q
  if (followup) {
    peer_group <- if (group %in% c("limits_pilot_near", "limits_beta_upper", "limits_smax_lower", "limits_pmisseg_lower")) {
      "pilot"
    } else group
    peers <- read_rows(file.path(study, peer_group, "profile.tsv"))
    peers <- peers[peers$target == row$target & is.finite(peers$Q) &
                     abs(peers$coordinate - row$coordinate) > 1e-12, ]
    peers <- head(peers[order(abs(peers$coordinate - row$coordinate)), ], 4L)
    known <- lapply(seq_len(nrow(peers)), function(i) profile_result(peer_group, peers[i, ])$x)
    points <- file.path(peer_group, sprintf("point_%03d", peers$point))
    if (row$target == "buffer_beta") {
      points <- unique(c(points, "pilot/point_014", sprintf("limits_beta_lower/point_%03d", c(1L, 3:5))))
    }
    checks <- c(file.path(study, "observed_gradient_checks", points, "best.rds"),
                file.path(study, "observed_gradient_followup", points, "best.rds"))
    known <- c(known, lapply(checks[file.exists(checks)], function(path) readRDS(path)$x))
    screen <- lapply(c(list(start, baseline_reference()$x), known), function(candidate) {
      search(candidate, row$index, row$coordinate, maxeval = 0L, poll = FALSE,
             profile_sigma_growth = TRUE, kary_profile = kary)$best
    })
    ranked <- order(vapply(screen, `[[`, 0.0, "Q"))
    start <- screen[[ranked[[1L]]]]$x
    max_calls <- c(950L, 750L, 650L, 550L)
    write_rows(data.frame(start = ranked, Q = vapply(screen[ranked], `[[`, 0.0, "Q")),
               file.path(output, "screen.tsv"))
  }
  if (resume == 4L || from_joint) {
    max_calls <- c(1800L, 1400L, 1000L, 750L)
    iterations <- 26L
  }
  for (i in seq_along(max_calls)) {
    attempts[[i]] <- search(
      start, row$index, row$coordinate, maxeval = iterations, poll = FALSE,
      profile_sigma_growth = TRUE, kary_profile = kary, algorithm = "NATIVE_LBFGS",
      max_calls = max_calls[[i]], radius = 0.012,
      ledger = file.path(output, paste0("start_", i, ".tsv"))
    )
    scores <- vapply(attempts, function(fit) fit$best$Q, 0.0)
    best <- attempts[[which.min(scores)]]$best
    if (followup) saveRDS(best, file.path(output, paste0("checkpoint_", i, ".rds")))
    delta <- if (followup) best$Q - baseline_q else row$delta_q
    if (i >= 2L && diff(sort(scores)[1:2]) <= max(2e-5, min(2e-4, abs(delta) * 0.01))) break
    start <- best$x
    j <- match(c("log10_lam_max", "init_mean_2N", "log10_buffer_beta")[min(i, 3L)], keys)
    if (is.na(j) || j == row$index) j <- match("init_mean_4N", keys)
    start[j] <- start[j] + if (start[j] >= 0.9999) -0.0001 else 0.0001
  }
  stopifnot(is.finite(best$Q), best$Q <= previous$Q + 1e-9)
  saveRDS(best, file.path(output, "best.rds"))
  write_rows(data.frame(group = group, point = point, value = row$value, frozen_q = anchor$generator$Q,
                        best_q = best$Q, difference = anchor$generator$Q - best$Q,
                        agreement = diff(sort(scores)[1:2]), baseline_q = baseline_q,
                        calendar_unchanged = identical(native_days(best$result),
                                                       native_days(anchor$generator$result))),
             file.path(output, "receipt.tsv"))
}

check_joint_from_beta <- function() {
  reference <- baseline_reference()
  output <- file.path(study, "baseline", "beta_branch_check")
  stopifnot(!dir.exists(output))
  dir.create(output, recursive = TRUE)
  checks <- file.path(study, "observed_gradient_checks", "limits_beta_lower",
                      sprintf("point_%03d", 3:4), "best.rds")
  starts <- lapply(checks[file.exists(checks)], readRDS)
  stopifnot(length(starts) > 0L)
  kary <- karyotype_profile(objects, reference$result)
  fits <- lapply(seq_along(starts), function(i) {
    search(starts[[i]]$x, maxeval = 16L, poll = FALSE, profile_sigma_growth = TRUE,
           kary_profile = kary, algorithm = "NATIVE_LBFGS", radius = 0.025, max_calls = 1050L,
           ledger = file.path(output, paste0("start_", i, ".tsv")))$best
  })
  scores <- vapply(fits, `[[`, 0.0, "Q")
  best <- fits[[which.min(scores)]]
  if (is.finite(best$Q)) saveRDS(best, file.path(output, "best.rds"))
  write_rows(data.frame(baseline_q = reference$Q, beta_branch_q = min(scores),
                        difference = reference$Q - min(scores), feasible = sum(is.finite(scores))),
             file.path(output, "receipt.tsv"))
}

joint_plan_suffix <- function(plan) {
  if (!"wave" %in% names(plan)) return("")
  wave <- unique(plan$wave)
  stopifnot(length(wave) == 1L, is.finite(wave), wave >= 2L, wave <= 99L, wave == as.integer(wave))
  sprintf("_%02d", wave)
}

refit_joint_reference <- function(plan, task) {
  stopifnot(task <= nrow(plan))
  candidate <- plan[task, ]
  reference <- baseline_reference()
  domain_fit <- function(arm) {
    stopifnot(candidate$face_side %in% c("Lower", "Upper"), candidate$face_parameter %in% natural_keys)
    readRDS(file.path(study, "baseline", paste0("domain_face_checks", reference$joint_suffix),
                      candidate$face_parameter, candidate$face_side, paste0(arm, ".rds")))
  }
  start <- switch(candidate$source,
    observed = readRDS(file.path(study, "observed_gradient_followup", candidate$group,
                                 sprintf("point_%03d", candidate$point), "best.rds")),
    observed_check = readRDS(file.path(study, "observed_gradient_followup2", candidate$group,
                                       sprintf("point_%03d", candidate$point), "best.rds")),
    observed_continue = readRDS(file.path(study, "observed_gradient_followup3", candidate$group,
                                          sprintf("point_%03d", candidate$point), "best.rds")),
    observed_joint = readRDS(file.path(study, paste0("observed_joint_recheck", reference$joint_suffix),
                                       candidate$group, sprintf("point_%03d", candidate$point),
                                       "count_bridge", "best.rds")),
    observed_polished_joint = readRDS(file.path(study, paste0("observed_joint_polish", reference$joint_suffix),
                                                candidate$group, sprintf("point_%03d", candidate$point),
                                                "count_bridge", "best.rds")),
    domain_restricted = domain_fit("restricted"),
    domain_unrestricted = domain_fit("unrestricted"),
    archived = {
      points <- read_rows(file.path(study, candidate$group, "profile.tsv"))
      row <- points[points$point == candidate$point, ]
      stopifnot(nrow(row) == 1L, is.finite(row$Q))
      profile_result(candidate$group, row)
    },
    recheck = readRDS(file.path(study, "baseline", "joint_recheck",
                               sprintf("start_%02d", candidate$point), "best.rds")),
    wave_recheck = readRDS(file.path(study, "baseline", paste0("joint_recheck", joint_plan_suffix(plan)),
                                   sprintf("start_%02d", candidate$point), "best.rds")),
    reference = reference,
    stop("Unknown joint reference start")
  )
  x <- start$x
  if (candidate$perturbation != 0) {
    parameter <- if ("perturb_parameter" %in% names(candidate)) candidate$perturb_parameter else "init_mean_2N"
    j <- match(parameter, natural_keys)
    stopifnot(!is.na(j))
    x[j] <- pmin(1, pmax(0, x[j] + candidate$perturbation))
  }
  output <- file.path(study, "baseline", paste0("joint_recheck", joint_plan_suffix(plan)),
                      sprintf("start_%02d", task))
  stopifnot(!dir.exists(output))
  dir.create(output, recursive = TRUE)
  kary <- karyotype_profile(objects, reference$result)
  iterations <- if ("iterations" %in% names(candidate)) as.integer(candidate$iterations) else 24L
  max_calls <- if ("max_calls" %in% names(candidate)) as.integer(candidate$max_calls) else 1350L
  stopifnot(iterations > 0L, max_calls > 0L)
  fit <- search(x, maxeval = iterations, poll = FALSE, profile_sigma_growth = TRUE, kary_profile = kary,
                algorithm = "NATIVE_LBFGS", radius = 0.025, max_calls = max_calls,
                ledger = file.path(output, "calls.tsv"))
  stopifnot(is.finite(fit$best$Q))
  save_search(fit, output, candidate$label)
}

seal_joint_reference <- function(plan) {
  folder <- file.path(study, "baseline")
  suffix <- joint_plan_suffix(plan)
  destination <- file.path(folder, paste0("reference_joint_recheck", suffix))
  stopifnot(!dir.exists(destination))
  previous <- baseline_reference()
  runs <- file.path(folder, paste0("joint_recheck", suffix), sprintf("start_%02d", seq_len(nrow(plan))))
  paths <- file.path(runs, "best.rds")
  fits <- lapply(paths[file.exists(paths)], readRDS)
  stopifnot(length(fits) >= 2L)
  score <- vapply(fits, `[[`, 0.0, "Q")
  ranked <- order(score)
  best <- fits[[ranked[[1L]]]]
  gap <- diff(score[ranked[1:2]])
  replay <- production_score(best$params)
  stopifnot(is.finite(gap), gap <= 2e-5, best$Q < previous$Q,
            score_status(replay) == "Verified", abs(replay$objective - best$Q) <= 1e-9,
            identical(native_days(replay), native_days(best$result)))
  temporary <- tempfile(pattern = ".reference_joint_recheck_", tmpdir = folder)
  dir.create(temporary)
  saveRDS(best, file.path(temporary, "reference.rds"))
  write_rows(data.frame(parameter = natural_keys, normalized = best$x, transformed = best$z,
                        value = vapply(best$params[natural_keys], as.numeric, 0.0)),
             file.path(temporary, "reference.tsv"))
  write_rows(data.frame(previous_q = previous$Q, best_q = best$Q, gap = gap,
                        feasible_starts = length(score), t(components(replay))),
             file.path(temporary, "receipt.tsv"))
  write_rows(native_days(replay), file.path(temporary, "days.tsv"))
  stopifnot(file.rename(temporary, destination))
}

recheck_observed_candidate <- function(group, point, scenario) {
  reference <- baseline_reference()
  frozen <- readRDS(file.path(anchor_folder(group, point, scenario), "design.rds"))
  row <- frozen$row
  stopifnot(reference$Q <= frozen$baseline$Q + 1e-9)
  if (abs(reference$Q - frozen$baseline$Q) <= 1e-9) return(invisible(NULL))
  point_dir <- sprintf("point_%03d", point)
  output <- file.path(study, paste0("observed_joint_recheck", reference$joint_suffix), group, point_dir, scenario)
  known <- c(list(frozen$generator), joint_observed_fits(group, point_dir, scenario))
  known <- known[!duplicated(lapply(known, `[[`, "x"))]
  prior_scores <- vapply(known, `[[`, 0.0, "Q")
  previous_best <- known[[which.min(prior_scores)]]
  stopifnot(!dir.exists(output))
  dir.create(output, recursive = TRUE)
  kary <- karyotype_profile(objects, frozen$generator$result)
  starts <- list(reference$x, (reference$x + previous_best$x) / 2)
  attempts <- lapply(seq_along(starts), function(i) {
    search(starts[[i]], row$index, row$coordinate, maxeval = 17L, poll = FALSE,
           profile_sigma_growth = TRUE, kary_profile = kary, algorithm = "NATIVE_LBFGS",
           radius = 0.018, max_calls = 950L, ledger = file.path(output, paste0("start_", i, ".tsv")))$best
  })
  scores <- vapply(attempts, `[[`, 0.0, "Q")
  candidates <- c(attempts, known)
  candidate_scores <- c(scores, prior_scores)
  best <- candidates[[which.min(candidate_scores)]]
  tol <- max(2e-5, min(2e-4, abs(best$Q - reference$Q) * 0.01))
  replay <- production_score(best$params)
  stopifnot(is.finite(best$Q), abs(best$x[[row$index]] - row$coordinate) <= 1e-15,
            score_status(replay) == "Verified", abs(replay$objective - best$Q) <= 1e-9,
            identical(native_days(replay), native_days(best$result)))
  saveRDS(best, file.path(output, "best.rds"))
  write_rows(data.frame(group = group, point = point, scenario = scenario, value = row$value,
                        previous_baseline_q = frozen$baseline$Q, baseline_q = reference$Q,
                        frozen_q = frozen$generator$Q, best_q = best$Q,
                        difference = frozen$generator$Q - best$Q, tolerance = tol,
                        feasible_new_starts = sum(is.finite(scores)),
                        native_replay = TRUE,
                        generator_days_unchanged = identical(native_days(replay),
                                                             native_days(frozen$generator$result)),
                        agreement = diff(sort(candidate_scores)[1:2])),
             file.path(output, "receipt.tsv"))
}

audit_pair_from_joint_reference <- function(group, point, replicate, scenario, role) {
  input <- branch_inputs(group, point, replicate, scenario, role, fresh = TRUE)
  reference <- baseline_reference()
  stopifnot(reference$Q < input$anchor$baseline$Q - 1e-9)
  archived <- file.path(c(input$before, input$output), "observations.rds")
  stored <- archived[which(file.exists(archived))[[1L]]]
  stopifnot(identical(input$observations, readRDS(stored)))
  phases <- c("", "_recovery", "_branch", "_gradient", "_gradient_retry", "_gradient_retry2",
              "_gradient_retry3", "_gradient_retry4", "_gradient_retry5", "_gradient_retry6",
              "_gradient_retry7", "_gradient_retry8")
  part <- file.path(group, sprintf("point_%03d", point), scenario, sprintf("draw_%04d", replicate))
  folders <- file.path(study, paste0(role, phases), part)
  folders <- folders[file.exists(file.path(folders, "receipt.tsv"))]
  receipts <- lapply(file.path(folders, "receipt.tsv"), read_rows)
  verified <- vapply(receipts, function(row) row$status == "Verified pair", TRUE)
  stopifnot(any(verified))
  previous <- receipts[[which(verified)[[1L]]]]
  output <- file.path(study, paste0(role, "_joint_audit", reference$joint_suffix), part)
  stopifnot(!dir.exists(output))
  dir.create(output, recursive = TRUE)
  anchor <- input$anchor
  kary <- karyotype_profile(input$data, anchor$generator$result)
  check <- function(index, coordinate) {
    search(reference$x, index, coordinate, maxeval = 0L, poll = FALSE, data = input$data,
           profile_sigma_growth = TRUE, kary_profile = kary)$best
  }
  restricted <- check(anchor$row$index, anchor$row$coordinate)
  unrestricted <- check(integer(), numeric())
  r_drop <- previous$restricted - restricted$Q
  u_drop <- previous$unrestricted - unrestricted$Q
  tolerance <- max(2e-5, min(2e-4, abs(previous$observed_delta) * 0.01))
  if (max(r_drop, u_drop) > tolerance) {
    saveRDS(list(restricted = restricted, unrestricted = unrestricted), file.path(output, "starts.rds"))
  }
  write_rows(data.frame(point = point, replicate = replicate, scenario = scenario, seed = input$entropy,
                        previous_restricted = previous$restricted, previous_unrestricted = previous$unrestricted,
                        restricted_witness = restricted$Q, unrestricted_witness = unrestricted$Q,
                        restricted_drop = r_drop, unrestricted_drop = u_drop, tolerance = tolerance,
                        new_start_improved = max(r_drop, u_drop) > tolerance),
             file.path(output, "receipt.tsv"))
}

solve_branch_pair <- function(group, point, replicate, scenario, role, fresh = FALSE) {
  input <- branch_inputs(group, point, replicate, scenario, role, fresh)
  if (!fresh) {
    previous <- read_rows(file.path(input$before, "receipt.tsv"))
    recovered <- file.path(input$recovered, "receipt.tsv")
    if (previous$status == "Verified pair" ||
        (file.exists(recovered) && read_rows(recovered)$status == "Verified pair")) {
      return(invisible(NULL))
    }
  }
  stopifnot(!dir.exists(input$output))
  dir.create(input$output, recursive = TRUE)
  if (fresh) {
    check_draw(input$anchor$generator, input$data)
    saveRDS(input$observations, file.path(input$output, "observations.rds"))
  }
  anchor <- input$anchor
  fixed <- anchor$row$index
  coordinate <- anchor$row$coordinate
  tolerance <- max(2e-5, min(2e-4, abs(anchor$row$delta_q) * 0.01))
  optimize_kary <- karyotype_profile(input$data, anchor$generator$result)
  starts <- branch_starts(input)
  started <- proc.time()

  solve <- function(restricted, extra = list()) {
    idx <- if (restricted) fixed else integer()
    target <- if (restricted) coordinate else numeric()
    arm <- if (restricted) "restricted" else "unrestricted"
    start_vectors <- unique(lapply(c(extra, starts), function(vector) {
      vector[idx] <- target
      vector
    }))
    screening <- lapply(start_vectors, function(vector) {
      fit <- search(vector, idx, target, maxeval = 0L, poll = FALSE, data = input$data,
                    profile_sigma_growth = TRUE, kary_profile = optimize_kary)
      list(Q = fit$best$Q, x = fit$best$x, calls = fit$calls,
           branch = if (is.finite(fit$best$Q)) branch_signature(fit$best$result) else "")
    })
    score <- vapply(screening, `[[`, 0.0, "Q")
    feasible <- which(is.finite(score))
    stopifnot(length(feasible) >= 1L)
    feasible <- feasible[order(score[feasible])]
    signatures <- vapply(screening[feasible], `[[`, "", "branch")
    chosen <- feasible[!duplicated(signatures)]
    chosen <- head(unique(c(head(chosen, 3L), feasible)), 3L)
    write_rows(data.frame(start = feasible, Q = score[feasible], branch = match(signatures, signatures),
                          selected = feasible %in% chosen),
               file.path(input$output, paste0(arm, "_screen.tsv")))
    fits <- lapply(seq_along(chosen), function(i) {
      search(screening[[chosen[[i]]]]$x, idx, target, maxeval = 240L, poll = FALSE,
             data = input$data, profile_sigma_growth = TRUE, kary_profile = optimize_kary,
             algorithm = "NLOPT_LN_BOBYQA", radius = 0.075,
             ledger = file.path(input$output, paste0(arm, "_branch_", i, ".tsv")))
    })
    value <- function(fit) fit$best$Q
    ordered <- function() order(vapply(fits, value, 0.0))
    current <- function() fits[[ordered()[[1L]]]]$best
    for (i in seq_len(2L)) {
      start <- current()$x
      free <- setdiff(seq_along(start), c(idx, match(c("log10_sigma_growth", "log10_sigma_kary"), keys)))
      j <- free[[if (i == 1L) 1L else length(free)]]
      start[j] <- start[j] + if (start[j] < 0.9998) 0.0002 else -0.0002
      fits[[length(fits) + 1L]] <- search(
        start, idx, target, maxeval = if (i == 1L) 310L else 210L,
        data = input$data, profile_sigma_growth = TRUE, kary_profile = optimize_kary,
        algorithm = if (i == 1L) "NLOPT_LN_SBPLX" else "NLOPT_LN_BOBYQA",
        radius = if (i == 1L) 0.06 else 0.015,
        ledger = file.path(input$output, paste0(arm, "_check_", i, ".tsv"))
      )
    }
    rank <- ordered()
    list(best = fits[[rank[[1L]]]]$best,
         second = value(fits[[rank[[2L]]]]),
         calls = sum(vapply(c(screening, fits), `[[`, 0L, "calls")))
  }
  restricted <- solve(TRUE)
  unrestricted <- solve(FALSE, list(restricted$best$x))
  delta <- restricted$best$Q - unrestricted$best$Q
  nested <- is.finite(delta) && delta >= -1e-9
  r_gap <- restricted$second - restricted$best$Q
  u_gap <- unrestricted$second - unrestricted$best$Q
  used <- proc.time() - started
  saveRDS(list(restricted = restricted$best$z, unrestricted = unrestricted$best$z),
          file.path(input$output, "optima.rds"))
  write_rows(data.frame(
    point = point, replicate = replicate, scenario = scenario, rho = anchor$rho,
    seed = input$entropy, analytic_growth_scale = TRUE, profiled_karyotype_scale = TRUE,
    observed_delta = anchor$row$delta_q, restricted = restricted$best$Q,
    unrestricted = unrestricted$best$Q, delta = delta, restricted_gap = r_gap,
    unrestricted_gap = u_gap, nested = nested, elapsed_seconds = used[["elapsed"]],
    cpu_seconds = sum(used[c("user.self", "sys.self")]), calls = restricted$calls + unrestricted$calls,
    status = if (!nested) "Unresolved nesting" else if (max(r_gap, u_gap) > tolerance) {
      "Unresolved start agreement"
    } else "Verified pair"
  ), file.path(input$output, "receipt.tsv"))
}

solve_rebased_pair <- function(group, point, replicate, scenario, role) {
  stopifnot(scenario %in% c("count_bridge_v2", "count_bridge_v3"))
  input <- branch_inputs(group, point, replicate, scenario, role, fresh = TRUE)
  stopifnot(identical(input$anchor$row$observed_fit_status, "Verified and polished before freezing"))
  earlier_scenario <- "count_bridge"
  polished_design <- file.path(anchor_folder(group, point, "count_bridge_v2"), "design.rds")
  if (scenario == "count_bridge_v3" && file.exists(polished_design)) earlier_scenario <- "count_bridge_v2"
  earlier <- readRDS(file.path(anchor_folder(group, point, earlier_scenario), "design.rds"))
  stopifnot(identical(input$anchor$seeds, earlier$seeds))
  earlier_path <- file.path(group, sprintf("point_%03d", point), earlier_scenario, sprintf("draw_%04d", replicate))
  paths <- file.path(study, paste0(role, c("_gradient_retry5", "_gradient_retry4", "_gradient_retry3",
                                           "_gradient_retry2", "_gradient_retry", "_gradient",
                                           "_branch", "_recovery", "")),
                     earlier_path, "optima.rds")
  anchors <- unlist(lapply(paths[file.exists(paths)], readRDS), recursive = FALSE)
  check_draw(input$anchor$generator, input$data)
  stopifnot(!dir.exists(input$output))
  dir.create(input$output, recursive = TRUE)
  saveRDS(input$observations, file.path(input$output, "observations.rds"))
  kary <- karyotype_profile(input$data, input$anchor$generator$result)
  row <- input$anchor$row
  starts <- unique(c(lapply(anchors, normalize), list(input$anchor$generator$x, input$anchor$baseline$x)))
  if (length(anchors) < 2L) starts <- unique(c(starts, branch_starts(input)))
  screen <- function(idx, coord, extra = list()) {
    tested <- lapply(unique(c(extra, starts)), function(start) {
      fit <- search(start, idx, coord, maxeval = 0L, poll = FALSE, data = input$data,
                    profile_sigma_growth = TRUE, kary_profile = kary)
      list(Q = fit$best$Q, z = fit$best$z, x = fit$best$x)
    })
    score <- vapply(tested, `[[`, 0.0, "Q")
    stopifnot(any(is.finite(score)))
    tested[[which.min(score)]]
  }
  r <- screen(row$index, row$coordinate)
  u <- screen(integer(), numeric(), list(r$x))
  saveRDS(list(restricted = r$z, unrestricted = u$z), file.path(input$output, "optima.rds"))
  write_rows(data.frame(
    point = point, replicate = replicate, scenario = scenario, rho = input$anchor$rho,
    seed = input$entropy, observed_delta = row$delta_q,
    restricted = r$Q, unrestricted = u$Q, delta = r$Q - u$Q,
    restricted_gap = Inf, unrestricted_gap = Inf, nested = r$Q >= u$Q - 1e-9,
    elapsed_seconds = NA_real_, calls = NA_integer_, status = "Unresolved start agreement"
  ), file.path(input$output, "receipt.tsv"))
  polish_branch_pair(group, point, replicate, scenario, role, fresh = TRUE)
}

polish_branch_pair <- function(group, point, replicate, scenario, role, fresh = FALSE, retry = 0L) {
  input <- branch_inputs(group, point, replicate, scenario, role, fresh)
  if (fresh) {
    stopifnot(identical(input$observations, readRDS(file.path(input$output, "observations.rds"))))
  }
  layers <- c("_branch", "_gradient", "_gradient_retry", "_gradient_retry2", "_gradient_retry3",
              "_gradient_retry4", "_gradient_retry5", "_gradient_retry6", "_gradient_retry7",
              "_gradient_retry8")
  stopifnot(retry %in% 0:8)
  layer_path <- function(layer) {
    sub(paste0("/", role, "_branch/"), paste0("/", role, layer, "/"), input$output, fixed = TRUE)
  }
  previous <- layer_path(layers[[retry + 1L]])
  output <- layer_path(layers[[retry + 2L]])
  if (retry %in% c(4L, 7L) && !file.exists(file.path(previous, "receipt.tsv"))) {
    prior <- vapply(layers[seq_len(retry)], layer_path, "")
    previous <- tail(prior[file.exists(file.path(prior, "receipt.tsv"))], 1L)
  }
  branch <- read_rows(file.path(previous, "receipt.tsv"))
  if (branch$status == "Verified pair") return(invisible(NULL))
  stopifnot(identical(as.integer(branch$seed), as.integer(input$entropy)))
  before <- readRDS(file.path(previous, "optima.rds"))
  stopifnot(!identical(output, previous), !dir.exists(output))
  dir.create(output, recursive = TRUE)
  anchor <- input$anchor
  kary <- karyotype_profile(input$data, anchor$generator$result)
  fixed <- anchor$row$index
  x <- anchor$row$coordinate
  tolerance <- max(2e-5, min(2e-4, abs(anchor$row$delta_q) * 0.01))
  call_budgets <- if (retry == 0L) c(650L, 500L, 350L) else c(1000L, 780L, 620L)
  iterations <- c(15L, 12L, 12L)
  if (retry >= 4L) {
    call_budgets <- c(2250L, 1750L, 1350L)
    iterations <- c(44L, 32L, 26L)
  }
  radius <- if (retry == 5L) 0.008 else 0.012
  if (retry >= 6L) {
    call_budgets <- c(3200L, 2400L, 1800L)
    iterations <- c(60L, 44L, 35L)
  }
  started <- proc.time()
  arm <- function(start, restricted, extra = NULL) {
    idx <- if (restricted) fixed else integer()
    value <- if (restricted) x else numeric()
    name <- if (restricted) "restricted" else "unrestricted"
    run <- function(vector, sequence_number) {
      search(vector, idx, value, maxeval = iterations[[sequence_number]], data = input$data, poll = FALSE,
             profile_sigma_growth = TRUE, kary_profile = kary, algorithm = "NATIVE_LBFGS",
             radius = radius, max_calls = call_budgets[[sequence_number]],
             ledger = file.path(output, paste0(name, "_", sequence_number, ".tsv")))
    }
    v <- normalize(start)
    if (!is.null(extra)) {
      q <- production_score(decode(start), input$data)
      if (extra$Q < q$objective) v <- extra$x
    }
    branch_calls <- 0L
    if (retry %in% c(6L, 8L)) {
      starts <- unique(c(list(v), branch_starts(input)))
      screened <- lapply(starts, function(start) {
        search(start, idx, value, maxeval = 0L, poll = FALSE, data = input$data,
               profile_sigma_growth = TRUE, kary_profile = kary)
      })
      scores <- vapply(screened, function(fit) fit$best$Q, 0.0)
      ranked <- order(scores)
      ranked <- ranked[is.finite(scores[ranked])]
      stopifnot(length(ranked) > 0L)
      signatures <- vapply(screened[ranked], function(fit) branch_signature(fit$best$result), "")
      alternatives <- head(ranked[!duplicated(signatures)], 3L)
      explored <- lapply(seq_along(alternatives), function(i) {
        search(screened[[alternatives[[i]]]]$best$x, idx, value, maxeval = 420L,
               poll = FALSE, data = input$data, profile_sigma_growth = TRUE, kary_profile = kary,
               algorithm = "NLOPT_LN_BOBYQA", radius = 0.035,
               ledger = file.path(output, paste0(name, "_calendar_", i, ".tsv")))
      })
      bank_fits <- c(screened, explored)
      scores <- vapply(bank_fits, function(fit) fit$best$Q, 0.0)
      v <- bank_fits[[which.min(scores)]]$best$x
      branch_calls <- sum(vapply(bank_fits, `[[`, 0L, "calls"))
    }
    fits <- list(run(v, 1L))
    select_dimension <- setdiff(seq_along(v), c(idx, match(c("log10_sigma_growth", "log10_sigma_kary"), keys)))
    separate_start <- function(v, dimension) {
      v[dimension] <- v[dimension] + if (v[dimension] >= 0.9999) -0.0001 else 0.0001
      v
    }
    feasible_start <- function(best, dimensions, excluded = list()) {
      signature <- branch_signature(best$result)
      alternative <- NULL
      for (step in c(0.0002, 0.00005, 0.00001)) {
        for (dimension in dimensions) {
          for (sign in c(-1, 1)) {
            proposal <- best$x
            proposal[dimension] <- proposal[dimension] + sign * step
            if (proposal[dimension] < 0 || proposal[dimension] > 1 ||
                any(vapply(excluded, identical, TRUE, y = proposal))) next
            screen <- search(proposal, idx, value, maxeval = 0L, poll = FALSE, data = input$data,
                             profile_sigma_growth = TRUE, kary_profile = kary)
            branch_calls <<- branch_calls + screen$calls
            probe <- screen$best
            if (!is.finite(probe$Q)) next
            if (identical(branch_signature(probe$result), signature)) return(proposal)
            if (is.null(alternative) || probe$Q < alternative$Q) alternative <- list(x = proposal, Q = probe$Q)
          }
        }
      }
      if (!is.null(alternative)) alternative$x else NULL
    }
    second_dimension <- if (retry >= 5L) intersect(match("init_mean_2N", keys), select_dimension) else integer()
    if (!length(second_dimension)) second_dimension <- head(select_dimension, 1L)
    directions <- unique(c(intersect(match(c("init_sd_4N", "init_sd_2N", "init_mean_2N", "init_mean_4N"), keys),
                                     select_dimension), select_dimension))
    second <- if (retry >= 7L) feasible_start(fits[[1L]]$best, directions, list(v)) else
      separate_start(fits[[1L]]$best$x, second_dimension)
    if (is.null(second)) return(list(best = fits[[1L]]$best, gap = Inf, calls = branch_calls + fits[[1L]]$calls))
    fits[[2L]] <- run(second, 2L)
    scores <- vapply(fits, function(fit) fit$best$Q, 0.0)
    if (any(!is.finite(scores)) || abs(diff(scores)) > tolerance) {
      best <- fits[[which.min(scores)]]$best
      third <- if (retry >= 7L) feasible_start(best, rev(directions), list(v, second)) else
        separate_start(best$x, tail(select_dimension, 1L))
      if (!is.null(third)) fits[[3L]] <- run(third, 3L)
      scores <- vapply(fits, function(fit) fit$best$Q, 0.0)
    }
    order_q <- order(scores)
    list(best = fits[[order_q[[1L]]]]$best, gap = diff(scores[order_q[1:2]]),
         calls = branch_calls + sum(vapply(fits, `[[`, 0L, "calls")))
  }
  replay_arm <- function(z, score, gap) {
    params <- decode(z)
    result <- production_score(params, input$data)
    stopifnot(score_status(result) == "Verified", abs(result$objective - score) <= 1e-9)
    list(best = list(x = normalize(z), z = z, params = params, Q = result$objective, result = result),
         gap = gap, calls = 1L)
  }
  reuse_r <- is.finite(branch$restricted_gap) && branch$restricted_gap <= tolerance
  r <- if (reuse_r) replay_arm(before$restricted, branch$restricted, branch$restricted_gap) else
    arm(before$restricted, TRUE)
  reuse_u <- is.finite(branch$unrestricted_gap) && branch$unrestricted_gap <= tolerance &&
             branch$unrestricted <= r$best$Q + 1e-9
  u <- if (reuse_u) replay_arm(before$unrestricted, branch$unrestricted, branch$unrestricted_gap) else
    arm(before$unrestricted, FALSE, r$best)
  stopifnot(r$best$Q <= branch$restricted + 1e-9, u$best$Q <= branch$unrestricted + 1e-9)
  delta <- r$best$Q - u$best$Q
  nested <- is.finite(delta) && delta >= -1e-9
  used <- proc.time() - started
  saveRDS(list(restricted = r$best$z, unrestricted = u$best$z), file.path(output, "optima.rds"))
  write_rows(data.frame(
    point = point, replicate = replicate, scenario = scenario, rho = anchor$rho,
    seed = input$entropy, analytic_growth_scale = TRUE, profiled_karyotype_scale = TRUE,
    observed_delta = anchor$row$delta_q, restricted = r$best$Q, unrestricted = u$best$Q,
    delta = delta, restricted_gap = r$gap, unrestricted_gap = u$gap,
    nested = nested, elapsed_seconds = used[["elapsed"]],
    cpu_seconds = sum(used[c("user.self", "sys.self")]), calls = r$calls + u$calls,
    restricted_reused = reuse_r, unrestricted_reused = reuse_u,
    status = if (!nested) "Unresolved nesting" else if (max(r$gap, u$gap) > tolerance) {
      "Unresolved start agreement"
    } else "Verified pair"
  ), file.path(output, "receipt.tsv"))
}
