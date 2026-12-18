#!/usr/bin/env Rscript
# Run from the project root with a separate pre-WGD checkout as the only argument.
# Each version loads its own compiled backend in a fresh R process.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 1L) {
  script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L]))
  evaluate <- function(root, version) {
    output <- tempfile(fileext = ".rds")
    status <- system2(file.path(R.home("bin"), "Rscript"), c(
      "--vanilla", shQuote(script), "--capture", shQuote(normalizePath(root)), shQuote(output), version
    ))
    if (status != 0L) stop("Failed to evaluate ", version)
    values <- readRDS(output)
    unlink(output)
    values
  }
  old <- evaluate(args[[1L]], "old")
  new <- evaluate(getwd(), "new")
  for (label in names(old)) {
    for (item in c("objective", "predictions", "trajectories")) {
      if (!identical(old[[label]][[item]], new[[label]][[item]], num.eq = FALSE)) {
        stop("In vivo mismatch at ", label, " for ", item)
      }
    }
    cat(sprintf("PASS %-8s objective %.17g, %d scenarios, %d trajectory rows\n",
                label, new[[label]]$objective$L, length(new[[label]]$trajectories),
                sum(vapply(new[[label]]$trajectories, function(x) nrow(x$live_state_obs), integer(1)))))
  }
  quit(status = 0L)
}
if (length(args) != 4L || args[[1L]] != "--capture") {
  stop("Usage: Rscript oxygen/tests/check_wgd_invivo_equivalence.R /path/to/pre-change-checkout")
}
setwd(args[[2L]])
# The dispatcher otherwise treats this test script as the fitting entrypoint.
commandArgs <- function(trailingOnly = FALSE) character()
workflow <- normalizePath("oxygen/code/O2_supply_demand_MAP")
Sys.setenv(MININGCLONEID_OXYGEN_CODE_DIR = file.path(workflow, "model"))
backend <- new.env()
sys.source(file.path(workflow, "util", "o2_supply_demand_map_fit_joint_backend.R"),
           envir = backend, chdir = TRUE)
cfg <- backend$resolve_joint_raw_config(list(
  config = normalizePath("oxygen/config/O2_supply_demand.yaml"), joint_warmup_enable = FALSE
))
context <- backend$build_joint_invivo_context(cfg)
vivo <- backend$INVIVO_ENV
opt <- context$param_bundle$optimizer
key <- if (args[[4L]] == "old") "log10_p_wgd" else "log10_p_wgd_base"
stopifnot(identical(c(opt$lower[[key]], opt$init[[key]], opt$upper[[key]]), c(-5, -4, -3)),
          length(context$scenarios) == 8L, length(opt$init) == 20L,
          !any(c("per_thousand_p_wgd", "log10_k_o_wgd") %in% names(opt$init)))
set.seed(5826)
points <- list(lower = opt$init, initial = opt$init, upper = opt$init)
points$lower[[key]] <- -5
points$upper[[key]] <- -3
for (i in 1:2) {
  points[[paste0("random", i)]] <- opt$lower + runif(length(opt$init)) * (opt$upper - opt$lower)
}

native <- vivo$cpp_o2simps_simulate_one
capture <- function(sim_args) {
  sim_args$obs_steps <- seq.int(0L, sim_args$sim_end_step)
  sim_args$return_full_trajectory <- TRUE
  trajectory <<- native(sim_args)
  trajectory
}
results <- lapply(points, function(theta) {
  comp <- vivo$evaluate_objective_components(theta, context$scenarios, context$cfg)
  rp <- vivo$decode_params(theta, fit_treatment = FALSE, cfg = context$cfg)
  if (args[[4L]] == "new") stopifnot(rp$p_wgd == 0, rp$p_wgd_base == 10^theta[[key]])
  preds <- vivo$collect_predictions(rp, context$scenarios, context$cfg)
  stopifnot(is.finite(comp$L), comp$L < 1e9, length(preds) > 0)
  vivo$cpp_o2simps_simulate_one <- capture
  on.exit(vivo$cpp_o2simps_simulate_one <- native)
  paths <- lapply(context$scenarios, function(scenario) {
    trajectory <<- NULL
    vivo$simulate_one(rp, scenario, context$cfg)
    stopifnot(is.matrix(trajectory$live_state_obs), ncol(trajectory$live_state_obs) == 133L)
    trajectory
  })
  list(objective = comp, predictions = preds, trajectories = paths)
})
saveRDS(results, args[[3L]], compress = FALSE)
