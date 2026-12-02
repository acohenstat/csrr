test_that("synthetic design realizes the requested spectrum", {
  d <- c(9, 4, 1, 0.25)

  sim <- simulate_csrr_design(
    n = 20,
    d = d,
    seed = 1
  )

  realized <- sort(eigen(crossprod(sim$X), symmetric = TRUE)$values,
                   decreasing = TRUE)

  expect_equal(
    realized[seq_along(d)],
    sort(d, decreasing = TRUE),
    tolerance = 1e-10
  )
})


test_that("signal allocator gives exact weak-space norm fraction", {
  d <- c(10, 5, 2, 1, 0.5, 0.1)
  W <- weak_spectral_set(d, n_weak = 2)

  for (eta in c(0, 0.25, 0.5, 0.75, 1)) {
    theta <- allocate_csrr_signal(
      d = d,
      W = W,
      eta = eta,
      signal_norm = 4
    )

    frac <- sum(theta[W]^2) / sum(theta^2)

    expect_equal(frac, eta, tolerance = 1e-12)
    expect_equal(sqrt(sum(theta^2)), 4, tolerance = 1e-12)
  }
})


test_that("population suppression target matches direct calculation", {
  d <- c(10, 2, 0.5)
  theta <- c(1, 2, 3)
  W <- c(2, 3)
  mu <- 1
  sigma2 <- 2

  out <- csrr_truth_diagnostics(
    theta = theta,
    d = d,
    mu = mu,
    sigma2 = sigma2,
    W = W
  )

  a <- mu^2 / (d^2 + mu^2)

  S <- sum(a[W]^2 * theta[W]^2)
  N <- sum(a[W]^2 * sigma2 / d[W])

  expect_equal(out$S_W, S, tolerance = 1e-14)
  expect_equal(out$N_W, N, tolerance = 1e-14)
  expect_equal(out$pi_star_W, S / (S + N), tolerance = 1e-14)
})


test_that("known-truth simulation preserves CSRR identities", {
  d <- exp(seq(log(20), log(0.2), length.out = 8))
  W <- weak_spectral_set(d, fraction = 0.25)

  theta <- allocate_csrr_signal(
    d = d,
    W = W,
    eta = 0.5,
    signal_norm = 2
  )

  sim <- simulate_csrr_data(
    n = 40,
    d = d,
    theta = theta,
    sigma = 1,
    seed = 11
  )

  out <- evaluate_csrr_simulation(
    sim = sim,
    mu = 1,
    W = W
  )

  expect_lt(out$identity_error_spectral, 1e-10)
  expect_lt(out$identity_error_coefficient, 1e-10)
  expect_lt(out$identity_error_residual_score, 1e-8)
  expect_true(out$pi_hat_W >= 0 && out$pi_hat_W <= 1)
  expect_true(out$pi_star_W >= 0 && out$pi_star_W <= 1)
})


test_that("simulation runner returns requested eta conditions", {
  d <- exp(seq(log(10), log(0.5), length.out = 6))
  W <- weak_spectral_set(d, n_weak = 2)

  theta_fun <- function(eta, d, W) {
    allocate_csrr_signal(
      d = d,
      W = W,
      eta = eta,
      signal_norm = 2
    )
  }

  out <- run_csrr_simulation(
    eta = c(0, 0.5, 1),
    n = 30,
    d = d,
    W = W,
    mu = 1,
    sigma = 1,
    theta_fun = theta_fun,
    reps = 4,
    seed = 99
  )

  expect_s3_class(out, "csrr_simulation")
  expect_equal(nrow(out$replicates), 12)
  expect_equal(sort(unique(out$replicates$eta)), c(0, 0.5, 1))
  expect_equal(nrow(out$summary), 3)
  expect_s3_class(tidy_csrr(out), "data.frame")
  expect_s3_class(summary(out), "summary.csrr_simulation")
})
