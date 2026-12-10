# Fit the 14 culture mechanisms with production nuisance values held fixed.
optimize_mechanisms <- function() {
  start <- read_rows(plan_path)
  stopifnot(identical(start$parameter, mechanisms), all(is.finite(start$value)))
  on_log_scale <- function(value) {
    value[log_parameter] <- log10(value[log_parameter])
    value
  }
  low <- on_log_scale(limits$lower_bound)
  high <- on_log_scale(limits$upper_bound)
  span <- high - low
  unit <- (on_log_scale(start$value) - low) / span
  stopifnot(all(unit >= -1e-12 & unit <= 1 + 1e-12))
  unit <- pmin(1, pmax(0, unit))
  write_rows(start, file.path(output, "start.tsv"))
  fixed <- setdiff(names(base), mechanisms)
  limit <- 360L
  calls <- 0L
  best <- list(total = Inf)
  tracker <- new.env(parent = emptyenv())
  evaluate <- function(x, kind = "Sbplx") {
    key <- paste(sprintf("%.17g", x), collapse = "|")
    if (exists(key, tracker, inherits = FALSE)) return(get(key, tracker, inherits = FALSE))
    stopifnot(calls < limit, all(x >= 0 & x <= 1))
    physical <- low + x * span
    physical[log_parameter] <- 10^physical[log_parameter]
    physical[x == 0] <- limits$lower_bound[x == 0]
    physical[x == 1] <- limits$upper_bound[x == 1]
    params <- base
    for (j in seq_along(mechanisms)) params[[mechanisms[j]]] <- physical[j]
    stopifnot(identical(params[fixed], base[fixed]))
    calls <<- calls + 1L
    write_rows(data.frame(point_id = calls, kind = kind), file.path(output, "call_ledger.tsv"))
    result <- model_score(params)
    status <- "Verified"
    components <- c(total = NA_real_, growth = NA_real_, karyotype = NA_real_, flow = NA_real_)
    if (inherits(result, "invitro_protocol_infeasible")) {
      status <- "Infeasible donor supply"
    } else if (inherits(result, "error")) {
      status <- "Numerical failure"
    } else {
      stopifnot(same_observations(result))
      components <- score(result)
      stopifnot(all(is.finite(components)), abs(components[1] - sum(components[-1])) <= 1e-8)
    }
    value <- if (status == "Verified") unname(components[1]) else 1e8
    write_rows(data.frame(call = calls, kind = kind, status = status, t(components), t(physical)),
               file.path(output, "evaluations.tsv"))
    if (value < best$total && status == "Verified") {
      best <<- list(par = x, params = params, result = result, total = value, call = calls)
    }
    assign(key, value, tracker)
    value
  }

  start_score <- evaluate(unit, "Start")
  if (!is.finite(best$total)) {
    write_rows(data.frame(status = "Infeasible start", calls = calls),
               file.path(output, "optimizer_receipt.tsv"))
    return(invisible(NULL))
  }
  objective <- function(x) evaluate(x)
  fitted <- nloptr::nloptr(unit, objective, lb = rep(0, 14), ub = rep(1, 14),
                          opts = list(algorithm = "NLOPT_LN_SBPLX", maxeval = 300L, xtol_rel = 1e-8))
  # Poll both sides of all active directions after the native derivative-free search.
  for (step in c(2e-4, 5e-5)) {
    anchor <- best$par
    for (i in seq_along(anchor)) {
      for (d in c(-1, 1)) {
        x <- anchor
        x[i] <- pmin(1, pmax(0, x[i] + d * step))
        if (x[i] != anchor[i]) evaluate(x, "Direction check")
      }
    }
  }
  stopifnot(best$total <= start_score, calls <= limit)
  saveRDS(best, file.path(output, "best_reference.rds"))
  write_rows(data.frame(parameter = mechanisms, value = vapply(best$params[mechanisms], as.numeric, 0.0)),
             file.path(output, "best_mechanisms.tsv"))
  write_rows(data.frame(status = "Complete", start_q = start_score, best_q = best$total, best_call = best$call,
                        calls = calls, nlopt_status = fitted$status,
                        mechanism_coordinates = length(mechanisms), fixed_coordinates = length(fixed)),
             file.path(output, "optimizer_receipt.tsv"))
}
