test_that("it.sol uses abs(g.old), guards zero denominators, and does not swallow NA/NaN", {
  set.seed(1)
  n_genes <- 20
  n_samp <- 8
  sdat <- matrix(rnorm(n_genes * n_samp), nrow = n_genes, ncol = n_samp)

  # Case 1a: gamma.hat identically zero (previously 0/0 = NaN crashed while(change > conv))
  g.hat <- rep(0, n_genes)
  d.hat <- rep(1, n_genes)
  res0 <- sva:::it.sol(sdat, g.hat = g.hat, d.hat = d.hat, g.bar = 0, t2 = 1, a = 3, b = 2)
  expect_true(all(is.finite(res0)))

  # Case 1b: public ComBat() with exact-zero-mean symmetric batches (crashes unpatched sva)
  b1 <- matrix(c(-1, 1, -1, 1), nrow = n_genes, ncol = 4L, byrow = TRUE) * seq_len(n_genes)
  b2 <- matrix(c(-2, 2, -2, 2), nrow = n_genes, ncol = 4L, byrow = TRUE) * rev(seq_len(n_genes))
  dat_z <- cbind(b1, b2)
  cb_z <- suppressMessages(ComBat(dat_z, batch = rep(1:2, each = 4L)))
  expect_true(all(is.finite(cb_z)))
  expect_equal(dim(cb_z), dim(dat_z))

  # Case 1c: exact zero d.hat (constant gene in a batch) hits d.denom == 0 guard cleanly
  sdat_d0 <- sdat
  sdat_d0[1, ] <- 0
  d.hat0 <- rep(1, n_genes)
  d.hat0[1] <- 0
  res_d0 <- sva:::it.sol(sdat_d0, g.hat = g.hat, d.hat = d.hat0, g.bar = 0, t2 = 1, a = 3, b = 2)
  expect_true(all(is.finite(res_d0)))

  # Case 2: negative gamma.hat must converge on relative |g| scale (< conv)
  set.seed(908)
  s_neg <- matrix(rnorm(60, sd = runif(6, 0.3, 3)), nrow = 6)
  g.neg <- rowMeans(s_neg) - 1.5
  d.neg <- apply(s_neg, 1, var)
  gb <- mean(g.neg)
  tt <- var(g.neg)
  a <- sva:::aprior(d.neg)
  b <- sva:::bprior(d.neg)
  res_neg <- sva:::it.sol(s_neg, g.hat = g.neg, d.hat = d.neg, g.bar = gb, t2 = tt, a = a, b = b)
  expect_true(all(is.finite(res_neg)))
  gn_next <- sva:::postmean(g.neg, gb, ncol(s_neg), res_neg[2, ], tt)
  expect_lt(max(abs(gn_next - res_neg[1, ]) / abs(res_neg[1, ])), 1e-4)

  # Case 3: NA/NaN in d.hat or g.hat must still error rather than silently
  # declaring convergence via na.rm = TRUE and returning all-NaN output.
  expect_error(
    sva:::it.sol(s_neg, g.hat = g.neg, d.hat = replace(d.neg, 1, NA_real_),
                 g.bar = gb, t2 = tt, a = a, b = b)
  )
  expect_error(
    sva:::it.sol(s_neg, g.hat = replace(g.neg, 1, NA_real_), d.hat = d.neg,
                 g.bar = gb, t2 = tt, a = a, b = b)
  )
})
