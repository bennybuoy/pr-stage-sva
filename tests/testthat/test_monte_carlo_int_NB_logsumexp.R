test_that("monte_carlo_int_NB avoids linear-space underflow at large batch size (n >= 150)", {
  set.seed(42)
  # Case 1: Large batch (n = 200) where prod(dnbinom(...)) underflows to 0 for 100% of genes
  G <- 40L
  n <- 200L
  dat <- matrix(rnbinom(G * n, mu = 500, size = 5), nrow = G, ncol = n)
  mu <- matrix(500, nrow = G, ncol = n)
  gamma <- rnorm(G, mean = 0, sd = 0.5)
  phi <- rep(0.2, G)

  res_big <- sva:::monte_carlo_int_NB(dat = dat, mu = mu, gamma = gamma, phi = phi, gene.subset.n = NULL)
  expect_true(all(is.finite(res_big$gamma_star)))
  expect_true(all(is.finite(res_big$phi_star)))
  expect_true(all(is.finite(res_big$weights)))
  # Shrinkage must actually occur (previously 100% fell back to gamma_star == gamma)
  frac_unshrunk <- mean(abs(res_big$gamma_star - gamma) < 1e-12)
  expect_true(frac_unshrunk < 0.05)

  # Case 2: Small batch (n = 10) matches exact linear-space calculation to machine precision
  n_sm <- 10L
  dat_sm <- dat[, 1:n_sm]
  mu_sm <- mu[, 1:n_sm]
  res_sm <- sva:::monte_carlo_int_NB(dat = dat_sm, mu = mu_sm, gamma = gamma, phi = phi, gene.subset.n = NULL)
  lh_ref <- sapply(2:G, function(j) prod(dnbinom(dat_sm[1, ], mu = mu_sm[j, ], size = 1 / phi[j])))
  g_ref <- sum(gamma[-1] * lh_ref) / sum(lh_ref)
  expect_equal(unname(res_sm$gamma_star[1]), g_ref, tol = 1e-12)

  # Case 3: Non-finite max_log_LH fallback (all log_LH == -Inf when mu = 0 and counts > 0)
  dat_pos <- matrix(5L, nrow = 5L, ncol = 4L)
  mu_zero <- matrix(0, nrow = 5L, ncol = 4L)
  g_fb <- seq(0.1, 0.5, by = 0.1)
  p_fb <- rep(0.2, 5L)
  res_fb <- sva:::monte_carlo_int_NB(dat = dat_pos, mu = mu_zero, gamma = g_fb, phi = p_fb, gene.subset.n = NULL)
  expect_equal(unname(res_fb$gamma_star), g_fb)
  expect_equal(unname(res_fb$phi_star), p_fb)
  expect_true(all(is.na(res_fb$weights)))
  expect_equal(dim(res_fb$weights), c(4L, 5L))

  # Case 4a: NaN entry in log_LH (invalid negative phi for one component) mapped to -Inf -> 0 weight
  phi_bad <- rep(0.2, 10L)
  phi_bad[2L] <- -1
  res_nan <- suppressWarnings(
    sva:::monte_carlo_int_NB(dat = dat_sm[1:10, ], mu = mu_sm[1:10, ],
                             gamma = gamma[1:10], phi = phi_bad, gene.subset.n = NULL)
  )
  expect_true(all(is.finite(res_nan$gamma_star)))
  expect_true(all(is.finite(res_nan$phi_star)))
  expect_true(all(is.finite(res_nan$weights)))
  expect_equal(unname(res_nan$weights[1L, 1L]), 0)

  # Case 4b: NA_real_ in mu or phi must be treated as -Inf (0 weight) so clean genes still shrink
  mu_na <- mu_sm[1:10, ]
  mu_na[2L, 1L] <- NA_real_
  res_mu_na <- sva:::monte_carlo_int_NB(dat = dat_sm[1:10, ], mu = mu_na,
                                        gamma = gamma[1:10], phi = phi[1:10], gene.subset.n = NULL)
  expect_true(all(is.finite(res_mu_na$gamma_star)))
  expect_equal(unname(res_mu_na$weights[1L, 1L]), 0)
  expect_true(mean(abs(res_mu_na$gamma_star[-2L] - gamma[1:10][-2L]) < 1e-12) < 0.1)

  phi_na <- phi[1:10]
  phi_na[2L] <- NA_real_
  res_phi_na <- sva:::monte_carlo_int_NB(dat = dat_sm[1:10, ], mu = mu_sm[1:10, ],
                                         gamma = gamma[1:10], phi = phi_na, gene.subset.n = NULL)
  expect_true(all(is.finite(res_phi_na$gamma_star)))
  expect_true(all(is.finite(res_phi_na$phi_star)))
  expect_equal(unname(res_phi_na$weights[1L, 1L]), 0)
  expect_true(mean(abs(res_phi_na$gamma_star[-2L] - gamma[1:10][-2L]) < 1e-12) < 0.1)

  # Case 5: Subsampled Monte Carlo integration (gene.subset.n != NULL) works cleanly
  res_sub <- sva:::monte_carlo_int_NB(dat = dat_sm, mu = mu_sm, gamma = gamma, phi = phi, gene.subset.n = 10L)
  expect_true(all(is.finite(res_sub$gamma_star)))
  expect_equal(nrow(res_sub$weights), 10L)
})
