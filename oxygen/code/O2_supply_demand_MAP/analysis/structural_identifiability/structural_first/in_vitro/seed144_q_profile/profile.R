args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 5L)
archive <- args[[1L]]
prior <- args[[2L]]
study <- args[[3L]]
phase <- args[[4L]]
task <- as.integer(args[[5L]])
options(digits = 17)

write_rows <- function(rows, path, append = FALSE) {
  has_header <- append && file.exists(path)
  rows[] <- lapply(rows, function(value) {
    if (is.double(value)) ifelse(is.na(value), "", sprintf("%.17g", value)) else value
  })
  write.table(rows, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "",
              append = has_header, col.names = !has_header)
}
read_rows <- function(path) read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)

code <- file.path(archive, "code/oxygen/code/O2_supply_demand_MAP")
inputs <- file.path(archive, "inputs/oxygen")
seed_dir <- file.path(archive, "seed144")
seed <- readRDS(file.path(seed_dir, "fit_result.rds"))
cfg <- seed$cfg
cfg$parameter_table <- file.path(seed_dir, "parameter_table_input.csv")
Sys.setenv(MININGCLONEID_OXYGEN_CODE_DIR = file.path(code, "model"),
           MININGCLONEID_RCPP_REBUILD = "FALSE")
source(file.path(code, "model/model_O2_supply_demand_MAP.R"))
source(file.path(code, "util/o2_supply_demand_map_invitro_utils.R"))
objects <- ivt_load_fit_objects(
  repo_root = inputs, fit_objects_dir = file.path(inputs, "ploidyOxygen/data/fit_objects"),
  flow_csv_path = file.path(inputs, "data/g0g1_ploidy_density_grid.csv")
)
stopifnot(identical(INVITRO_PASSAGE_IMPLEMENTATION, "v2"), identical(objects$death_enabled, FALSE))

spec <- ivt_optimizer_spec(cfg)
keys <- spec$param_name
natural_keys <- sub("^log10_", "", keys)
stopifnot(length(keys) == 20L,
          identical(keys, names(seed$local_optim$par)),
          identical(unname(spec$lower), unname(seed$deoptim$member$lower)),
          identical(unname(spec$upper), unname(seed$deoptim$member$upper)))
span <- spec$upper - spec$lower
normalize <- function(transformed) {
  setNames(pmin(1, pmax(0, (transformed[keys] - spec$lower) / span)), keys)
}
transform <- function(x) {
  z <- spec$lower + x * span
  z[x == 0] <- spec$lower[x == 0]
  z[x == 1] <- spec$upper[x == 1]
  setNames(z, keys)
}
encode <- function(params) {
  z <- vapply(params[natural_keys], as.numeric, 0.0)
  z[startsWith(keys, "log10_")] <- log10(z[startsWith(keys, "log10_")])
  normalize(setNames(z, keys))
}
decode <- function(z) ivt_optim_par_to_run_params(z, cfg)
origin <- normalize(seed$local_optim$par)

observation_ids <- function(result) {
  lapply(result[c("growth_df", "ploidy_df", "flow_df")], function(table) as.character(table$passage_id))
}
expected <- observation_ids(seed$best_components)
stopifnot(identical(unname(lengths(expected)), c(114L, 12L, 20L)))

production_score <- function(params, data = objects) {
  tryCatch(ivt_objective_components(
    run_params = params, fit_objects = data, cfg = cfg, fallback_max_passage_days = 14,
    growth_weight = 1, ploidy_weight = 1, flow_weight = 1,
    ploidy_prob_floor = 1e-12, flow_density_floor = 1e-12
  ), error = identity)
}
components <- function(result) {
  c(Q = result$objective, growth = -result$growth_loglik,
    karyotype = -result$ploidy_loglik, flow = -result$flow_loglik)
}
score_status <- function(result) {
  if (inherits(result, "invitro_protocol_infeasible")) return("Donor infeasible")
  if (inherits(result, "error")) return("Evaluation error")
  if (!identical(observation_ids(result), expected) || result$n_kary_cells != 220L ||
      result$n_growth_missing_pred != 0L || result$n_death_observations != 0L) {
    return("Invalid observation mask")
  }
  values <- components(result)
  if (!all(is.finite(values)) || abs(values[[1L]] - sum(values[-1L])) > 1e-9) {
    return("Invalid score")
  }
  "Verified"
}

production_penalty <- local({
  # Load only the frozen infeasibility function and its constant.
  backend <- parse(file.path(code, "util/o2_supply_demand_map_fit_invitro_backend.R"))
  keys <- c("INVITRO_DE_PENALTY_OBJECTIVE", "invitro_protocol_penalty_objective")
  declarations <- Filter(function(expr) {
    is.call(expr) && identical(expr[[1L]], as.name("<-")) &&
      is.symbol(expr[[2L]]) && as.character(expr[[2L]]) %in% keys
  }, as.list(backend))
  stopifnot(length(declarations) == 2L)
  for (declaration in declarations) eval(declaration)
  invitro_protocol_penalty_objective
})

native_days <- function(result) {
  runs <- c(result$run_2N$segment_results, result$run_4N$segment_results)
  scalar <- function(x) if (length(x)) as.numeric(x) else NA_real_
  do.call(rbind, lapply(runs, function(run) {
    data.frame(cohort = run$segment$cohort, segment = run$segment$segment_id,
               observation_day = scalar(run$selection$selected_day),
               propagation_day = scalar(run$parent_boundary_selection$selected_day))
  }))
}

search <- function(start, fixed_index = integer(), fixed_coordinate = numeric(),
                   maxeval = 320L, ledger = NULL, data = objects, try_feasibility = FALSE,
                   profile_sigma_growth = FALSE, kary_profile = NULL,
                   algorithm = "NLOPT_LN_SBPLX", radius = 1, poll = TRUE, max_calls = Inf) {
  sigma_index <- match("log10_sigma_growth", keys)
  kary_index <- match("log10_sigma_kary", keys)
  analytic_sigma <- profile_sigma_growth && !sigma_index %in% fixed_index
  analytic_kary <- !is.null(kary_profile) && !kary_index %in% fixed_index
  free <- setdiff(seq_along(keys), c(fixed_index, if (analytic_sigma) sigma_index,
                                   if (analytic_kary) kary_index))
  start[fixed_index] <- fixed_coordinate
  lower <- pmax(0, start[free] - radius)
  upper <- pmin(1, start[free] + radius)
  seen <- new.env(parent = emptyenv())
  calendar <- new.env(parent = emptyenv())
  best <- list(Q = Inf)
  calls <- 0L
  coordinate_key <- function(free_x) paste(sprintf("%.17g", free_x), collapse = "|")
  evaluate <- function(free_x, label = "Search") {
    x <- start
    x[free] <- free_x
    key <- coordinate_key(free_x)
    if (exists(key, seen, inherits = FALSE)) return(get(key, seen, inherits = FALSE))
    if (calls >= max_calls) {
      stop(structure(list(message = "Search evaluation budget reached", call = NULL),
                     class = c("native_search_budget", "error", "condition")))
    }
    z <- transform(x)
    params <- decode(z)
    result <- production_score(params, data)
    status <- score_status(result)
    calls <<- calls + 1L
    value <- if (status == "Donor infeasible") production_penalty(result) else 1e9
    if (status == "Verified") {
      if (algorithm == "NATIVE_LBFGS") assign(key, branch_signature(result), calendar)
      if (analytic_sigma) {
        growth <- result$growth_df
        residual <- growth$observed_growth - growth$predicted_growth_rate
        sigma <- sqrt(mean(residual^2))
        z[sigma_index] <- min(spec$upper[[sigma_index]],
                              max(spec$lower[[sigma_index]], log10(sigma)))
        x[sigma_index] <- normalize(z)[[sigma_index]]
        params$sigma_growth <- 10^z[[sigma_index]]
        result$growth_df$loglik <- dnorm(residual, 0, params$sigma_growth, log = TRUE)
        result$growth_loglik <- mean(result$growth_df$loglik)
      }
      if (analytic_kary) {
        kary <- kary_profile(result, z[[kary_index]])
        z[kary_index] <- kary[["log10_sigma"]]
        x[kary_index] <- normalize(z)[[kary_index]]
        params$sigma_kary <- 10^z[[kary_index]]
        result$ploidy_loglik <- kary[["loglik"]]
      }
      if (analytic_sigma || analytic_kary) {
        result$objective <- -(result$growth_loglik + result$ploidy_loglik + result$flow_loglik)
      }
      value <- result$objective
      if (value < best$Q) best <<- list(Q = value, x = x, z = z, params = params,
                                        result = result, call = calls)
    }
    if (!is.null(ledger)) {
      write_rows(data.frame(call = calls, label = label, status = status,
                            Q = if (status == "Verified") value else NA_real_,
                            message = if (inherits(result, "error")) {
                              gsub("[\t\r\n]+", " ", conditionMessage(result))
                            } else ""), ledger, append = TRUE)
    }
    assign(key, value, seen)
    value
  }
  start_q <- evaluate(start[free], "Start")
  if (!is.finite(best$Q) && try_feasibility) {
    nloptr::nloptr(start[free], function(x) evaluate(x, "Feasibility search"),
                  lb = rep(0, length(free)), ub = rep(1, length(free)),
                  opts = list(algorithm = "NLOPT_LN_SBPLX", maxeval = 120L, xtol_rel = 1e-7))
  }
  if (!is.finite(best$Q)) {
    return(list(best = best, calls = calls, start_q = start_q, nlopt_status = NA_integer_,
                status = "Start infeasible or unverified"))
  }
  local_gradient_search <- function(x) {
    reference <- get(coordinate_key(x), calendar, inherits = FALSE)
    local_value <- function(z) {
      q <- evaluate(z, "Branch-local evaluation")
      calendar_id <- get0(coordinate_key(z), calendar, inherits = FALSE)
      if (identical(calendar_id, reference)) q else NA_real_
    }
    local_gradient <- function(z) {
      q <- local_value(z)
      if (!is.finite(q)) return(rep(0, length(z)))
      vapply(seq_along(z), function(j) {
        for (step in c(2e-5, 4e-6, 8e-7)) {
          left <- right <- z
          left[j] <- max(lower[j], z[j] - step)
          right[j] <- min(upper[j], z[j] + step)
          below <- if (left[j] < z[j]) local_value(left) else NA_real_
          above <- if (right[j] > z[j]) local_value(right) else NA_real_
          if (is.finite(below) && is.finite(above)) {
            return((above - below) / (right[j] - left[j]))
          }
          if (is.finite(above)) return((above - q) / (right[j] - z[j]))
          if (is.finite(below)) return((q - below) / (z[j] - left[j]))
        }
        0
      }, 0.0)
    }
    objective <- function(z) {
      q <- local_value(z)
      if (is.finite(q)) q else 1e8
    }
    tryCatch({
      fit <- stats::optim(x, objective, local_gradient, method = "L-BFGS-B", lower = lower,
                          upper = upper, control = list(maxit = maxeval, factr = 1e6, pgtol = 1e-6))
      list(status = fit$convergence)
    }, native_search_budget = function(error) list(status = 1L))
  }
  optimizer <- if (algorithm == "NATIVE_LBFGS" && maxeval > 0L) {
    local_gradient_search(best$x[free])
  } else if (maxeval > 0L) nloptr::nloptr(
    best$x[free], function(x) evaluate(x), lb = lower, ub = upper,
    opts = list(algorithm = algorithm, maxeval = maxeval, xtol_rel = 1e-8)
  ) else list(status = NA_integer_)
  for (step in if (poll) c(2e-4, 5e-5) else numeric()) {
    anchor <- best$x[free]
    for (j in seq_along(anchor)) {
      for (direction in c(-1, 1)) {
        candidate <- anchor
        candidate[j] <- min(upper[j], max(lower[j], candidate[j] + step * direction))
        if (candidate[j] != anchor[j]) evaluate(candidate, "Direction check")
      }
    }
  }
  replay <- production_score(best$params, data)
  stopifnot(score_status(replay) == "Verified", abs(replay$objective - best$Q) <= 1e-9,
            identical(native_days(replay), native_days(best$result)),
            identical(unname(best$x[fixed_index]), unname(fixed_coordinate)))
  best$result <- replay
  list(best = best, calls = calls, start_q = start_q, nlopt_status = optimizer$status,
       status = "Feasible endpoint replayed")
}

save_search <- function(result, output, label) {
  best <- result$best
  if (is.finite(best$Q)) {
    write_rows(data.frame(parameter = natural_keys, normalized = best$x, transformed = best$z,
                          value = vapply(best$params[natural_keys], as.numeric, 0.0)),
               file.path(output, "vector.tsv"))
    write_rows(native_days(best$result), file.path(output, "days.tsv"))
    saveRDS(best, file.path(output, "best.rds"))
  }
  write_rows(data.frame(label = label, status = result$status, start_q = result$start_q,
                        best_q = if (is.finite(best$Q)) best$Q else NA_real_,
                        calls = result$calls, nlopt_status = result$nlopt_status),
             file.path(output, "receipt.tsv"))
}

baseline_reference <- function() {
  folder <- file.path(study, "baseline")
  joint <- list.files(folder, pattern = "^reference_joint_recheck(_[0-9]{2})?$", full.names = TRUE)
  paths <- file.path(folder, c("reference_refined.rds", "reference.rds"))
  if (length(joint)) paths <- c(file.path(rev(sort(joint)), "reference.rds"), paths)
  path <- paths[which(file.exists(paths))[[1L]]]
  result <- readRDS(path)
  result$joint_suffix <- sub("^reference_joint_recheck", "", basename(dirname(path)))
  if (!startsWith(basename(dirname(path)), "reference_joint_recheck")) result$joint_suffix <- ""
  result
}

check_joint_domain_face <- function(parameter, side) {
  reference <- baseline_reference()
  index <- match(parameter, natural_keys[seq_len(14L)])
  stopifnot(!is.na(index), side %in% c("Lower", "Upper"))
  edge <- if (side == "Lower") 0 else 1
  x <- reference$x
  stopifnot(abs(x[[index]] - edge) <= 1e-8)
  x[[index]] <- edge
  parameters <- decode(transform(x))
  result <- production_score(parameters)
  stopifnot(score_status(result) == "Verified")
  delta <- result$objective - reference$Q
  days_equal <- identical(native_days(result), native_days(reference$result))
  output <- file.path(study, "baseline", paste0("domain_face_checks", reference$joint_suffix),
                      parameter, side)
  stopifnot(!dir.exists(output))
  dir.create(output, recursive = TRUE)
  write_rows(data.frame(parameter = parameter, side = side, value = parameters[[parameter]],
                        reference_q = reference$Q, delta_q = delta, days_equal = days_equal,
                        equivalent = days_equal && abs(delta) <= 1e-9),
             file.path(output, "receipt.tsv"))
}

profile_result <- function(group, row) {
  readRDS(file.path(study, group, row$source, sprintf("point_%03d", row$point), "best.rds"))
}

seal_baseline <- function() {
  folder <- file.path(study, "baseline")
  paths <- file.path(folder, sprintf("start_%02d", seq_len(5L)))
  receipts <- do.call(rbind, lapply(file.path(paths, "receipt.tsv"), read_rows))
  available <- which(is.finite(receipts$best_q))
  stopifnot(length(available) >= 2L)
  order_by_score <- available[order(receipts$best_q[available])]
  candidates <- lapply(file.path(paths[order_by_score], "best.rds"), readRDS)
  best <- candidates[[1L]]
  replay <- production_score(best$params)
  stopifnot(score_status(replay) == "Verified", abs(replay$objective - best$Q) < 1e-9)
  archive <- read_rows(file.path(study, "preflight", "receipt.tsv"))
  stopifnot(best$Q <= archive$Q + 1e-9)
  saveRDS(best, file.path(folder, "reference.rds"))
  saveRDS(candidates, file.path(folder, "starts.rds"))
  write_rows(data.frame(start_id = basename(paths), receipts), file.path(folder, "summary.tsv"))
  write_rows(native_days(replay), file.path(folder, "days.tsv"))
  write_rows(data.frame(parameter = natural_keys, normalized = best$x, transformed = best$z,
                        value = vapply(best$params[natural_keys], as.numeric, 0.0)),
             file.path(folder, "reference.tsv"))
  write_rows(data.frame(status = "Replayed finite-search reference", archive_q = archive$Q,
                        best_q = best$Q, winning_start = basename(paths[order_by_score[[1L]]]),
                        feasible_starts = length(available)), file.path(folder, "receipt.tsv"))
}

make_grid <- function(group) {
  targets <- c("p_misseg", "buffer_beta", "buffer_smax")
  stopifnot(group %in% c("pilot", "remaining"))
  if (group == "remaining") {
    pilot <- read_rows(file.path(study, "pilot", "profile.tsv"))
    verified <- table(pilot$target[is.finite(pilot$Q)])
    stopifnot(all(targets %in% names(verified)), all(verified[targets] >= 2L))
    targets <- setdiff(natural_keys[seq_len(14L)], targets)
  }
  best <- baseline_reference()
  grid <- do.call(rbind, lapply(targets, function(target) {
    index <- match(target, natural_keys)
    center <- best$x[[index]]
    x <- sort(unique(c(seq(0, 1, length.out = 6L), center,
                       max(0, center - 0.025), min(1, center + 0.025))))
    z <- vapply(x, function(value) {
      vector <- best$x
      vector[index] <- value
      transform(vector)[[index]]
    }, 0.0)
    data.frame(target = target, index = index, coordinate = x, transformed = z,
               value = if (startsWith(keys[[index]], "log10_")) 10^z else z,
               side = ifelse(x == center, "Center", ifelse(x < center, "Lower", "Upper")))
  }))
  output <- file.path(study, group)
  dir.create(output, showWarnings = FALSE)
  write_rows(data.frame(point = seq_len(nrow(grid)), grid), file.path(output, "grid.tsv"))
}

prepare_beta_lower_grid <- function() {
  baseline <- baseline_reference()
  profile <- read_rows(file.path(study, "pilot", "profile.tsv"))
  bound <- profile[profile$point == 14L, ]
  stopifnot(nrow(bound) == 1L, bound$target == "buffer_beta",
            is.finite(bound$Q), baseline$x[[bound$index]] > bound$coordinate)
  center <- baseline$x[[bound$index]]
  divisions <- ceiling((center - bound$coordinate) / 0.005)
  interior <- seq(bound$coordinate, center, length.out = divisions + 1L)[-c(1L, divisions + 1L)]
  output <- file.path(study, "limits_beta_lower")
  dir.create(output, showWarnings = FALSE)
  z <- spec$lower[[bound$index]] + interior * span[[bound$index]]
  write_rows(data.frame(point = seq_along(interior), target = bound$target, index = bound$index,
                        coordinate = interior, transformed = z, value = 10^z, side = "Lower"),
             file.path(output, "grid.tsv"))
}

prepare_targeted_grid <- function(group, plan_path, append = FALSE) {
  stopifnot(group %in% c("remaining", "limits_pilot_near", "limits_beta_lower", "limits_beta_upper",
                        "limits_smax_lower", "limits_pmisseg_lower"))
  plan <- read_rows(plan_path)
  baseline <- baseline_reference()
  index <- match(plan$target, natural_keys[seq_len(14L)])
  coordinate <- if ("coordinate" %in% names(plan)) plan$coordinate else baseline$x[index] + plan$offset
  offset <- coordinate - baseline$x[index]
  stopifnot(nrow(plan) > 0L, !anyNA(index), all(is.finite(coordinate)),
            all(coordinate >= 0 & coordinate <= 1), all(offset != 0),
            !anyDuplicated(data.frame(target = plan$target, coordinate = coordinate)))
  z <- spec$lower[index] + coordinate * span[index]
  value <- ifelse(startsWith(keys[index], "log10_"), 10^z, z)
  output <- file.path(study, group)
  dest <- file.path(output, "grid.tsv")
  grid <- data.frame(point = seq_len(nrow(plan)), target = plan$target, index = index,
                     coordinate = coordinate, transformed = z, value = value,
                     side = ifelse(offset < 0, "Lower", "Upper"))
  if (append) {
    existing <- read_rows(dest)
    stopifnot(identical(existing$point, seq_len(nrow(existing))))
    grid$point <- grid$point + nrow(existing)
    grid <- rbind(existing, grid)
    stopifnot(!anyDuplicated(grid[c("target", "coordinate")]))
  } else {
    stopifnot(!dir.exists(output))
    dir.create(output)
  }
  temporary <- tempfile(pattern = ".grid_", tmpdir = output)
  write_rows(grid, temporary)
  stopifnot(file.rename(temporary, dest))
}

refine_grid <- function(group) {
  folder <- file.path(study, group)
  plan <- read_rows(file.path(folder, "grid.tsv"))
  profile <- read_rows(file.path(folder, "profile.tsv"))
  baseline <- baseline_reference()
  additions <- lapply(split(profile, profile$target), function(rows) {
    rows <- rows[order(rows$coordinate), ]
    center <- baseline$x[[rows$index[[1L]]]]
    near <- vapply(c(-1, 1), function(direction) {
      outward <- rows$coordinate[(rows$coordinate - center) * direction > 1e-5]
      if (!length(outward)) return(NA_real_)
      (center + outward[which.min(abs(outward - center))]) / 2
    }, 0.0)
    verified <- rows[is.finite(rows$Q), ]
    switches <- numeric()
    if (nrow(verified) >= 2L) {
      left <- seq_len(nrow(verified) - 1L)
      right <- left + 1L
      branch <- lapply(seq_len(nrow(verified)), function(i) {
        read_rows(file.path(folder, verified$source[[i]],
                            sprintf("point_%03d", verified$point[[i]]), "days.tsv"))
      })
      transition <- vapply(left, function(i) !identical(branch[[i]], branch[[i + 1L]]), TRUE)
      midpoint <- (verified$coordinate[left] + verified$coordinate[right]) / 2
      eligible <- transition & verified$coordinate[right] - verified$coordinate[left] > 0.005
      switches <- midpoint[eligible]
      if (length(switches)) switches <- switches[which.min(abs(switches - center))]
    }
    values <- unique(c(center, near, switches))
    values <- values[is.finite(values)]
    values <- values[vapply(values, function(x) min(abs(rows$coordinate - x)) > 1e-6, TRUE)]
    if (!length(values)) return(NULL)
    index <- rows$index[[1L]]
    transformed <- spec$lower[[index]] + values * span[[index]]
    data.frame(point = NA_integer_, target = rows$target[[1L]], index = index,
               coordinate = values, transformed = transformed,
               value = if (startsWith(keys[[index]], "log10_")) 10^transformed else transformed,
               side = ifelse(values == center, "Center", ifelse(values < center, "Lower", "Upper")))
  })
  added <- do.call(rbind, Filter(Negate(is.null), additions))
  if (is.null(added)) return(invisible(NULL))
  added$point <- nrow(plan) + seq_len(nrow(added))
  write_rows(added, file.path(folder, "refinement_grid.tsv"))
  write_rows(rbind(plan, added), file.path(folder, "grid.tsv"))
}

profile_point <- function(group, round, task) {
  folder <- file.path(study, group)
  plan <- read_rows(file.path(folder, "grid.tsv"))
  if (task > nrow(plan)) return(invisible(NULL))
  stopifnot(task <= nrow(plan), round %in% c("initial", "check"))
  point <- plan[task, ]
  output <- file.path(folder, round, sprintf("point_%03d", task))
  stopifnot(!dir.exists(output))
  dir.create(output, recursive = TRUE)
  write_rows(point, file.path(output, "point.tsv"))
  baseline <- baseline_reference()
  alternates <- readRDS(file.path(study, "baseline", "starts.rds"))
  starts <- if (round == "initial") {
    distance <- vapply(alternates, function(candidate) {
      max(abs(candidate$x[-point$index] - baseline$x[-point$index]))
    }, 0.0)
    list(baseline$x, alternates[[which.max(distance)]]$x)
  } else {
    same <- plan$target == point$target
    from_first_round <- function(i) {
      path <- file.path(folder, "initial", sprintf("point_%03d", i), "best.rds")
      if (file.exists(path)) readRDS(path)$x else NULL
    }
    closest <- function(indices) {
      for (i in indices) {
        candidate <- from_first_round(i)
        if (!is.null(candidate)) return(candidate)
      }
      NULL
    }
    below <- which(same & plan$coordinate < point$coordinate)
    above <- which(same & plan$coordinate > point$coordinate)
    below <- below[order(plan$coordinate[below], decreasing = TRUE)]
    above <- above[order(plan$coordinate[above])]
    Filter(Negate(is.null), list(closest(below), closest(above), from_first_round(task)))
  }
  starts <- c(starts, lapply(alternates, function(candidate) candidate$x), list(origin))
  starts <- lapply(starts, function(x) {
    x[point$index] <- point$coordinate
    x
  })
  starts <- unique(starts)
  maximum_starts <- if (round == "initial") 2L else 3L
  attempts <- list()
  for (i in seq_along(starts)) {
    if (i > maximum_starts && any(vapply(attempts, function(fit) is.finite(fit$best$Q), TRUE))) break
    attempt_folder <- file.path(output, sprintf("start_%02d", i))
    dir.create(attempt_folder)
    result <- search(starts[[i]], point$index, point$coordinate,
                     maxeval = if (round == "initial") 240L else 180L,
                     ledger = file.path(attempt_folder, "calls.tsv"),
                     try_feasibility = round == "check" && i == 1L)
    save_search(result, attempt_folder, as.character(i))
    attempts[[i]] <- result
  }
  scores <- vapply(attempts, function(result) result$best$Q, 0.0)
  winner <- which.min(scores)
  save_search(attempts[[winner]], output, sprintf("start_%02d", winner))
}

seal_points <- function(group) {
  folder <- file.path(study, group)
  plan <- read_rows(file.path(folder, "grid.tsv"))
  baseline <- baseline_reference()
  rows <- lapply(seq_len(nrow(plan)), function(i) {
    paths <- file.path(folder, c("initial", "check"), sprintf("point_%03d", i))
    attempts <- do.call(rbind, lapply(file.path(paths, "receipt.tsv"), read_rows))
    valid <- which(is.finite(attempts$best_q))
    if (!length(valid)) {
      return(data.frame(plan[i, ], status = "Unresolved", Q = NA_real_, delta_q = NA_real_,
                        first_q = NA_real_, check_q = NA_real_, growth = NA_real_,
                        karyotype = NA_real_, flow = NA_real_, observation_switches = NA_integer_,
                        propagation_switches = NA_integer_, source = ""))
    }
    winner <- valid[which.min(attempts$best_q[valid])]
    best <- readRDS(file.path(paths[[winner]], "best.rds"))
    stopifnot(abs(best$x[plan$index[[i]]] - plan$coordinate[[i]]) <= 1e-15)
    score <- components(best$result)
    days <- native_days(best$result)
    baseline_days <- native_days(baseline$result)
    n_switch <- function(a, b) sum((is.na(a) != is.na(b)) | (!is.na(a) & !is.na(b) & a != b))
    data.frame(plan[i, ], status = "Replayed finite-search point", Q = best$Q,
               delta_q = best$Q - baseline$Q, first_q = attempts$best_q[[1L]],
               check_q = attempts$best_q[[2L]], growth = score[["growth"]],
               karyotype = score[["karyotype"]], flow = score[["flow"]],
               observation_switches = n_switch(days$observation_day, baseline_days$observation_day),
               propagation_switches = n_switch(days$propagation_day, baseline_days$propagation_day),
               source = basename(dirname(paths[[winner]])))
  })
  table <- do.call(rbind, rows)
  temporary <- tempfile(pattern = ".profile_", tmpdir = folder)
  write_rows(table, temporary)
  stopifnot(file.rename(temporary, file.path(folder, "profile.tsv")))
}

refine_baseline <- function() {
  groups <- c("pilot", "remaining")
  anchor <- baseline_reference()
  candidate <- anchor
  start_label <- "Previous unrestricted reference"
  for (group in groups) {
    path <- file.path(study, group, "profile.tsv")
    if (!file.exists(path)) next
    table <- read_rows(path)
    if (!any(is.finite(table$Q))) next
    row <- table[which.min(table$Q), ]
    if (row$Q < candidate$Q - 1e-9) {
      candidate <- profile_result(group, row)
      start_label <- paste(group, row$target, row$point)
    }
  }
  folder <- file.path(study, "baseline", paste0("refinement_", format(Sys.time(), "%Y%m%dT%H%M%S")))
  stopifnot(!dir.exists(folder))
  dir.create(folder)
  result <- search(candidate$x, maxeval = 650L, ledger = file.path(folder, "calls.tsv"))
  stopifnot(is.finite(result$best$Q), result$best$Q <= candidate$Q + 1e-9)
  save_search(result, folder, start_label)
  best <- result$best
  saveRDS(best, file.path(study, "baseline", "reference_refined.rds"))
  write_rows(data.frame(parameter = natural_keys, normalized = best$x, transformed = best$z,
                        value = vapply(best$params[natural_keys], as.numeric, 0.0)),
             file.path(study, "baseline", "reference_refined.tsv"))
  for (group in groups) {
    if (file.exists(file.path(study, group, "profile.tsv"))) seal_points(group)
  }
}

if (phase == "preflight") {
  output <- file.path(study, "preflight")
  stopifnot(!dir.exists(output))
  dir.create(output)
  stopifnot(requireNamespace("nloptr", quietly = TRUE))
  original <- production_score(seed$best_params)
  decoded <- decode(seed$local_optim$par)
  stopifnot(identical(decoded[natural_keys], seed$best_params[natural_keys]))
  rebuilt <- production_score(decoded)
  stopifnot(score_status(original) == "Verified", score_status(rebuilt) == "Verified",
            max(abs(components(original) - components(seed$best_components))) < 1e-9,
            max(abs(components(original) - components(rebuilt))) < 1e-9,
            identical(native_days(original), native_days(seed$best_components)))
  write_rows(data.frame(parameter = natural_keys, transformed = keys,
                        lower = spec$lower, upper = spec$upper), file.path(output, "bounds.tsv"))
  write_rows(data.frame(status = "Passed", coordinates = length(keys), t(components(original))),
             file.path(output, "receipt.tsv"))
} else if (phase == "baseline") {
  output <- file.path(study, "baseline", sprintf("start_%02d", task))
  stopifnot(!dir.exists(output))
  dir.create(output, recursive = TRUE)
  starts <- list(
    seed144 = origin,
    production_DE = normalize(seed$deoptim$optim$bestmem),
    later_native_refit = encode(readRDS(file.path(
      prior, "production/refit_opt_historical/best_reference.rds"
    ))$params),
    native_lam_max_scan = encode(replace(seed$best_params, "lam_max", 1.350897107000115)),
    archived_search_history = normalize(setNames(
      seed$deoptim$member$bestmemit[round(nrow(seed$deoptim$member$bestmemit) / 2), ], keys
    ))
  )
  stopifnot(task <= length(starts))
  result <- search(starts[[task]], ledger = file.path(output, "calls.tsv"))
  save_search(result, output, names(starts)[[task]])
} else if (phase == "seal_baseline") {
  seal_baseline()
} else if (phase == "joint_domain_face") {
  check_joint_domain_face(args[[6L]], args[[7L]])
} else if (phase == "grid") {
  make_grid(args[[6L]])
} else if (phase == "grid_beta_lower") {
  prepare_beta_lower_grid()
} else if (phase == "grid_beta_lower_extend") {
  prepare_targeted_grid("limits_beta_lower", args[[6L]], append = TRUE)
} else if (phase == "grid_pilot_near") {
  prepare_targeted_grid("limits_pilot_near", args[[6L]])
} else if (phase == "grid_pilot_near_extend") {
  prepare_targeted_grid("limits_pilot_near", args[[6L]], append = TRUE)
} else if (phase == "grid_beta_upper") {
  prepare_targeted_grid("limits_beta_upper", args[[6L]])
} else if (phase == "grid_beta_upper_extend") {
  prepare_targeted_grid("limits_beta_upper", args[[6L]], append = TRUE)
} else if (phase == "grid_smax_lower") {
  prepare_targeted_grid("limits_smax_lower", args[[6L]])
} else if (phase == "grid_pmisseg_lower") {
  prepare_targeted_grid("limits_pmisseg_lower", args[[6L]])
} else if (phase == "grid_pmisseg_lower_extend") {
  prepare_targeted_grid("limits_pmisseg_lower", args[[6L]], append = TRUE)
} else if (phase == "grid_remaining_extend") {
  prepare_targeted_grid("remaining", args[[6L]], append = TRUE)
} else if (phase == "refine_grid") {
  refine_grid(args[[6L]])
} else if (phase == "point") {
  profile_point(args[[6L]], args[[7L]], task)
} else if (phase == "seal_points") {
  seal_points(args[[6L]])
} else if (phase == "refine_baseline") {
  refine_baseline()
} else if (startsWith(phase, "bootstrap_")) {
  script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  source(file.path(dirname(script), "bootstrap.R"))
  if (phase == "bootstrap_preflight") {
    bootstrap_preflight()
  } else if (phase == "bootstrap_count_preflight") {
    bootstrap_preflight(count_bridge = TRUE)
  } else if (phase == "bootstrap_solver_preflight") {
    output <- file.path(study, "bootstrap_solver_preflight")
    dir.create(output)
    fit <- search(baseline_reference()$x, maxeval = 2L,
                  ledger = file.path(output, "calls.tsv"), profile_sigma_growth = TRUE)
    stopifnot(is.finite(fit$best$Q))
    save_search(fit, output, "Analytic growth scale replay")
  } else if (phase %in% c("bootstrap_freeze", "bootstrap_freeze_polished")) {
    freeze_bootstrap(args[[6L]], as.integer(args[[7L]]), args[[8L]],
                     require_polished = phase == "bootstrap_freeze_polished")
  } else if (phase %in% c("bootstrap_freeze_batch", "bootstrap_freeze_fixed_starts")) {
    plan <- read_rows(args[[6L]])
    stopifnot(task <= nrow(plan))
    row <- plan[task, ]
    freeze_bootstrap(row$group, row$point, row$scenario, require_polished = TRUE,
                     fixed_starts = phase == "bootstrap_freeze_fixed_starts")
  } else if (phase == "bootstrap_anchor_replay") {
    plan <- read_rows(args[[6L]])
    stopifnot(task <= nrow(plan))
    row <- plan[task, ]
    replay_bootstrap_anchor(row$group, row$point, row$scenario)
  } else if (phase == "bootstrap_pair") {
    role <- if (length(args) >= 9L) args[[9L]] else "bootstrap"
    bootstrap_pair(args[[6L]], as.integer(args[[7L]]), task, args[[8L]], role)
  } else if (phase == "bootstrap_batch") {
    plan <- read_rows(args[[6L]])
    stopifnot(task <= nrow(plan))
    row <- plan[task, ]
    bootstrap_pair(row$group, row$point, row$replicate, row$scenario, row$role)
  } else if (phase == "bootstrap_recover") {
    plan <- read_rows(args[[6L]])
    stopifnot(task <= nrow(plan))
    row <- plan[task, ]
    recover_pair(row$group, row$point, row$replicate, row$scenario, row$role)
  } else if (phase %in% c("bootstrap_branch_verify", "bootstrap_gradient_verify", "bootstrap_branch_pair",
                          "bootstrap_branch_fresh", "bootstrap_branch_combined", "bootstrap_branch_polish",
                          "bootstrap_fresh_polish", "bootstrap_observed_check", "bootstrap_observed_polish",
                          "bootstrap_observed_followup", "bootstrap_observed_followup2", "bootstrap_observed_followup3",
                          "bootstrap_observed_followup4", "bootstrap_observed_followup5",
                          "bootstrap_joint_reference_start", "bootstrap_joint_reference_seal",
                          "bootstrap_observed_joint_recheck", "bootstrap_polish_joint_observed",
                          "bootstrap_joint_pair_audit",
                          "bootstrap_observed_joint_check", "bootstrap_profile_joint_domain_face",
                          "bootstrap_rebased_pair", "bootstrap_gradient_retry", "bootstrap_gradient_retry2",
                          "bootstrap_gradient_retry3", "bootstrap_gradient_retry4", "bootstrap_gradient_retry5",
                          "bootstrap_gradient_retry6", "bootstrap_gradient_retry7", "bootstrap_gradient_retry8")) {
    source(file.path(dirname(script), "branch_pair.R"))
    if (phase == "bootstrap_branch_verify") {
      verify_branch_solver()
    } else if (phase == "bootstrap_joint_reference_start") {
      refit_joint_reference(read_rows(args[[6L]]), task)
    } else if (phase == "bootstrap_joint_reference_seal") {
      seal_joint_reference(read_rows(args[[6L]]))
    } else if (phase == "bootstrap_observed_joint_check") {
      check_joint_from_beta()
    } else if (phase == "bootstrap_profile_joint_domain_face") {
      profile_joint_domain_face(args[[6L]], as.integer(args[[7L]]), args[[8L]])
    } else if (phase == "bootstrap_gradient_verify") {
      input <- branch_inputs("pilot", 14L, 1L, "count_bridge", "bootstrap")
      old <- readRDS(file.path(input$recovered, "optima.rds"))
      kary <- karyotype_profile(input$data, input$anchor$generator$result)
      fit <- search(normalize(old$restricted), input$anchor$row$index, input$anchor$row$coordinate,
                    maxeval = 1L, poll = FALSE, data = input$data, profile_sigma_growth = TRUE,
                    kary_profile = kary, algorithm = "NATIVE_LBFGS", radius = 0.012)
      stopifnot(is.finite(fit$best$Q), fit$calls > 1L)
      output <- file.path(study, "gradient_solver_preflight")
      dir.create(output, showWarnings = FALSE)
      save_search(fit, output, "Branch-local gradient and full native replay")
    } else {
      plan <- read_rows(args[[6L]])
      stopifnot(task <= nrow(plan))
      row <- plan[task, ]
      if (phase == "bootstrap_observed_joint_recheck") {
        recheck_observed_candidate(row$group, row$point, row$scenario)
      } else if (phase == "bootstrap_polish_joint_observed") {
        polish_observed_anchor(row$group, row$point, row$scenario, followup = TRUE, from_joint = TRUE,
                               retry_joint = isTRUE(row$retry_joint))
      } else if (phase == "bootstrap_joint_pair_audit") {
        audit_pair_from_joint_reference(row$group, row$point, row$replicate, row$scenario, row$role)
      } else if (phase == "bootstrap_observed_check") {
        check_observed_anchor(row$group, row$point, row$scenario)
      } else if (phase %in% c("bootstrap_observed_polish", "bootstrap_observed_followup",
                              "bootstrap_observed_followup2", "bootstrap_observed_followup3",
                              "bootstrap_observed_followup4", "bootstrap_observed_followup5")) {
        resume <- switch(phase, bootstrap_observed_followup2 = 1L, bootstrap_observed_followup3 = 2L,
                         bootstrap_observed_followup4 = 3L, bootstrap_observed_followup5 = 4L, 0L)
        polish_observed_anchor(row$group, row$point, row$scenario,
                               followup = phase != "bootstrap_observed_polish",
                               resume = resume)
      } else if (phase == "bootstrap_rebased_pair") {
        solve_rebased_pair(row$group, row$point, row$replicate, row$scenario, row$role)
      } else if (phase %in% c("bootstrap_branch_polish", "bootstrap_fresh_polish",
                              "bootstrap_gradient_retry", "bootstrap_gradient_retry2", "bootstrap_gradient_retry3",
                              "bootstrap_gradient_retry4", "bootstrap_gradient_retry5", "bootstrap_gradient_retry6",
                              "bootstrap_gradient_retry7", "bootstrap_gradient_retry8")) {
        retry <- switch(phase, bootstrap_gradient_retry = 1L, bootstrap_gradient_retry2 = 2L,
                        bootstrap_gradient_retry3 = 3L, bootstrap_gradient_retry4 = 4L,
                        bootstrap_gradient_retry5 = 5L, bootstrap_gradient_retry6 = 6L,
                        bootstrap_gradient_retry7 = 7L, bootstrap_gradient_retry8 = 8L, 0L)
        polish_branch_pair(row$group, row$point, row$replicate, row$scenario, row$role,
                           fresh = phase != "bootstrap_branch_polish", retry = retry)
      } else {
        solve_branch_pair(row$group, row$point, row$replicate, row$scenario, row$role,
                          fresh = phase %in% c("bootstrap_branch_fresh", "bootstrap_branch_combined"))
        if (phase == "bootstrap_branch_combined") {
          polish_branch_pair(row$group, row$point, row$replicate, row$scenario, row$role, fresh = TRUE)
        }
      }
    }
  } else {
    stop("Unrecognized bootstrap phase: ", phase)
  }
} else {
  stop("Unrecognized phase: ", phase)
}
