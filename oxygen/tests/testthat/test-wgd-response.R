wgd_test_generator <- function(o2, params) {
  do.call(cpp_o2simps_build_G_for_o2_triplet, c(list(
    O2 = o2, N0min = 22L, N0max = 110L, N1min = 22L, N1max = 110L,
    lam_max = 0.4, p_mis_base = 0, p_misseg = 0, k_o_mis = 0.001,
    eps_tail = 0, O2_growth = FALSE
  ), params))
}

testthat::test_that("WGD and missegregation use the same maternal death hazard", {
  rp <- list(O2_crit = 0.8, mu_hp = 0.002, gamma_mu = 2, n_O = 1.5,
             p_wgd_base = 1e-5, p_wgd = 1e-4, k_o_wgd = 0.001)
  states <- 22:110
  for (mode in c("uniform", "diploid_NULL", "ploidy_related")) {
    rp$ploidy_O2_death <- mode
    for (o2 in c(0, 0.8, 5)) {
      effective <- .p_wgd_of_O2(o2, rp, states)
      mis <- c(rp, list(p_mis_base = rp$p_wgd_base, p_misseg = rp$p_wgd, k_o_mis = rp$k_o_wgd))
      testthat::expect_equal(effective, .pmisseg_of_O2(o2, mis, states), tolerance = 1e-14)
      tri <- wgd_test_generator(o2, rp)
      testthat::expect_equal(tri$p_wgd_effective, effective, tolerance = 1e-14)
      # A WGD event routes one parent to one doubled state, provided it fits on the grid.
      G <- Matrix::sparseMatrix(i = tri$i, j = tri$j, x = tri$x, dims = c(tri$nrow, tri$ncol))
      testthat::expect_equal(as.numeric(G[88L - 21L, 44L - 21L]), 0.4 * effective[44L - 21L],
                             tolerance = 1e-14)
    }
  }
  testthat::expect_equal(.p_wgd_of_O2(0.8, rp, 44), 6e-5, tolerance = 1e-14)
  rp$p_wgd_base <- 0.99
  rp$p_wgd <- 0.8
  testthat::expect_true(all(wgd_test_generator(0, rp)$p_wgd_effective == 1))
})

testthat::test_that("zero increment and legacy probabilities give identical generators", {
  legacy <- list(O2_crit = 1, mu_hp = 0, p_wgd = 0.0003)
  current <- list(O2_crit = 1, mu_hp = 0, p_wgd_base = 0.0003, p_wgd = 0)
  expected <- wgd_test_generator(0, legacy)
  for (k in c(0, 1e-5, 0.02)) {
    current$k_o_wgd <- k
    testthat::expect_identical(wgd_test_generator(0, current), expected)
    testthat::expect_identical(.p_wgd_of_O2(0, current, 22:110), rep(0.0003, 89))
  }
  testthat::expect_identical(.p_wgd_of_O2(0, list(p_wgd_base = 1e-4)), 1e-4)
  current$p_wgd <- 0.0001
  current$k_o_wgd <- 0
  testthat::expect_error(wgd_test_generator(0, current), "positive k_o_wgd")
  testthat::expect_error(.p_wgd_of_O2(0, current), "positive k_o_wgd")
  current$k_o_wgd <- NULL
  testthat::expect_error(.p_wgd_of_O2(0, current), "positive k_o_wgd")
})

testthat::test_that("population WGD is division weighted and undefined without divisions", {
  root <- dirname(dirname(repo_info$model))
  source(file.path(root, "util", "o2_supply_demand_map_invitro_postfit_io_utils.R"), local = TRUE)
  source(file.path(root, "simulation", "invitro", "cin", "invitro_cin_simulation_utils.R"), local = TRUE)
  d <- data.frame(cohort = "2N", segment_id = "0.5", passage_index = 1, oxygen_pct = 0.5, N = c(44, 88),
                  fraction = c(0.4, 0.6), selected_day = 3)
  rp <- list(O2_crit = 0.8, mu_hp = 0.002, gamma_mu = 2, n_O = 1.5, lam_max = 0.4,
             alpha_o2 = 1, gamma_growth = 2, p_wgd_base = 1e-5, p_wgd = 1e-4, k_o_wgd = 0.001)
  obs <- ivt_sim_compute_missegregation_timecourse(d, rp)
  weights <- d$fraction * .lambda_eff_of_O2(d$oxygen_pct, rp, d$N)
  p <- .p_wgd_of_O2(d$oxygen_pct, rp, d$N)
  testthat::expect_equal(obs$p_wgd_effective, weighted.mean(p, weights))
  testthat::expect_equal(obs$wgd_flux, sum(weights * p))
  rp$lam_max <- 0
  obs <- ivt_sim_compute_missegregation_timecourse(d, rp)
  testthat::expect_true(is.na(obs$p_wgd_effective))
  testthat::expect_equal(obs$wgd_flux, 0)
})

testthat::test_that("joint postfit preserves the in vitro projection and replays archived constants", {
  root <- dirname(dirname(repo_info$model))
  source(file.path(root, "util", "o2_supply_demand_map_invitro_postfit_io_utils.R"), local = TRUE)
  fit <- tempfile("wgd-project-")
  dir.create(fit)
  writeLines(c("parameter\tvalue", "p_wgd_base\t0.0002", "p_wgd\t0"), file.path(fit, "best_params.tsv"))
  result <- list(ctx = list(invitro_cfg = list(N_UNIT = 22L, start_with = "chr_number")), best_components = list(
    invitro = list(), invitro_run_params = list(tau_O2 = 0.1, p_wgd_base = 1e-5, p_wgd = 1e-4, k_o_wgd = 1e-3)
  ))
  rp <- ivt_sim_extract_payload(result, fit)$run_params
  testthat::expect_equal(rp$p_wgd_base, 1e-5)
  testthat::expect_equal(rp$p_wgd, 1e-4)
  writeLines(c("parameter\tvalue", "p_wgd\t0.0004"), file.path(fit, "invitro_effective_params.tsv"))
  archived <- ivt_sim_extract_payload(result, fit)$run_params
  testthat::expect_equal(archived$p_wgd_base, 4e-4)
  testthat::expect_equal(archived$p_wgd, 0)
  testthat::expect_null(archived$k_o_wgd)
})
