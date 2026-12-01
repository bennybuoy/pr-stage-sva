test_that("int.eprior avoids underflow and NaN poisoning at large batch size (n >= 750)", {
  set.seed(123)
  # Case 1: Large batch (n = 800) where 1/(2*pi*d)^(n/2)*exp(-sum2/(2*d)) underflows to 0 -> 0/0 = NaN
  G <- 30L
  n <- 800L
  sdat <- matrix(rnorm(G * n, mean = 0, sd = 1), nrow = G, ncol = n)
  g.hat <- rowMeans(sdat)
  d.hat <- apply(sdat, 1, var)

  res_big <- sva:::int.eprior(sdat, g.hat = g.hat, d.hat = d.hat)
  expect_true(all(is.finite(res_big)))
  expect_equal(rownames(res_big), c("g.star", "d.star"))

  # Full ComBat(..., par.prior = FALSE) with n_B1 = 800, n_B2 = 20 produces 0 NaNs across BOTH batches
  dat_all <- cbind(sdat, matrix(rnorm(G * 20L, mean = 1, sd = 1.2), nrow = G, ncol = 20L))
  batch <- c(rep(1L, n), rep(2L, 20L))
  cb <- suppressMessages(ComBat(dat_all, batch = batch, par.prior = FALSE))
  expect_true(all(is.finite(cb)))

  # Case 2: Small batch (n = 20) matches exact linear-space calculation to machine precision
  sdat_sm <- sdat[, 1:20]
  g_sm <- rowMeans(sdat_sm)
  d_sm <- apply(sdat_sm, 1, var)
  res_sm <- sva:::int.eprior(sdat_sm, g.hat = g_sm, d.hat = d_sm)
  sum2_1 <- rowSums((matrix(sdat_sm[1, ], G - 1, 20, byrow = TRUE) - g_sm[-1])^2)
  lh_ref <- 1 / (2 * pi * d_sm[-1])^(20 / 2) * exp(-sum2_1 / (2 * d_sm[-1]))
  expect_equal(unname(res_sm["g.star", 1]), sum(g_sm[-1] * lh_ref) / sum(lh_ref), tol = 1e-12)
  expect_equal(unname(res_sm["d.star", 1]), sum(d_sm[-1] * lh_ref) / sum(lh_ref), tol = 1e-12)

  # Case 3: All-fallback (all d.hat == 0 -> all log_LH NaN -> -Inf -> !is.finite(max_log_LH))
  s_fb <- matrix(1, nrow = 5L, ncol = 4L, dimnames = list(paste0("G", 1:5), NULL))
  g_fb <- setNames(seq(0.1, 0.5, by = 0.1), paste0("G", 1:5))
  d_fb <- setNames(rep(0, 5L), paste0("G", 1:5))
  res_fb <- sva:::int.eprior(s_fb, g.hat = g_fb, d.hat = d_fb)
  expect_equal(unname(res_fb["g.star", ]), unname(g_fb))
  expect_equal(unname(res_fb["d.star", ]), unname(d_fb))
  expect_true(is.null(colnames(res_fb)))

  # Case 4: Mixed fallback (i=1, all d[-1] == 0) + normal with NaN log_LH components (i=2..5)
  # Named g.hat/d.hat must not leak partial colnames onto adjust matrix.
  s_mix <- sdat[1:5, 1:8]
  rownames(s_mix) <- paste0("G", 1:5)
  g_mix <- setNames(rowMeans(s_mix), paste0("G", 1:5))
  d_mix <- setNames(c(1, 0, 0, 0, 0), paste0("G", 1:5))
  res_mix <- sva:::int.eprior(s_mix, g.hat = g_mix, d.hat = d_mix)
  expect_true(all(is.finite(res_mix)))
  expect_equal(unname(res_mix["g.star", 1]), unname(g_mix[1]))
  expect_equal(unname(res_mix["d.star", 1]), unname(d_mix[1]))
  expect_true(is.null(colnames(res_mix)))

  # Case 5: Single missing-variance gene (NA_real_ in d.hat) must not disable EB shrinkage
  # for clean genes in int.eprior() or public ComBat(..., par.prior = FALSE).
  d_na <- d_sm
  d_na[1L] <- NA_real_
  res_na <- sva:::int.eprior(sdat_sm, g.hat = g_sm, d.hat = d_na)
  expect_true(all(is.finite(res_na[, -1L])))
  expect_true(mean(abs(res_na["g.star", -1L] - g_sm[-1L]) < 1e-12) < 0.1)

  dat_na <- matrix(rnorm(12L * 10L), nrow = 12L, ncol = 10L)
  dat_na[1L, 1:4] <- NA_real_  # gene 1 observed once in batch 1 -> NA variance
  cb_na <- suppressMessages(ComBat(dat_na, batch = c(rep(1L, 5L), rep(2L, 5L)), par.prior = FALSE))
  expect_true(all(is.finite(cb_na[-1L, ])))
})
