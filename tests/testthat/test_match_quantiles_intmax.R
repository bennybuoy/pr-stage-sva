test_that("match_quantiles warns on > INT_MAX blow-ups without discarding valid doubles and guards non-finite values", {
  cap_warn <- function(expr) {
    warns <- character()
    val <- withCallingHandlers(
      expr,
      warning = function(w) {
        warns <<- c(warns, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    list(val = val, warns = warns)
  }

  # 1. In-range inputs (<= INT_MAX) blowing up to finite doubles > INT_MAX:
  #    preserve valid finite doubles AND emit a clear diagnostic warning.
  counts_sub <- matrix(c(7, 50, 2, 100), nrow = 2, ncol = 2, byrow = TRUE)
  old_mu     <- matrix(c(5, 50, 2, 100), nrow = 2, ncol = 2, byrow = TRUE)
  old_phi    <- c(0.5, 0.2)
  new_mu     <- matrix(c(1e10, 55, 1e10, 95), nrow = 2, ncol = 2, byrow = TRUE)
  new_phi    <- c(0.5, 0.2)

  out_blow <- cap_warn(sva:::match_quantiles(counts_sub, old_mu, old_phi, new_mu, new_phi))
  expect_equal(length(out_blow$warns), 1L)
  expect_true(grepl("exceeding 32-bit INT_MAX", out_blow$warns[1]))
  expect_true(all(is.finite(out_blow$val)))
  # Finite doubles are preserved (not silently reverted to original counts)
  expect_equal(out_blow$val[1, 1], 1 + qnbinom(pnbinom(6, mu = 5, size = 1 / 0.5), mu = 1e10, size = 1 / 0.5))
  expect_equal(out_blow$val[2, 1], 1 + qnbinom(pnbinom(1, mu = 2, size = 1 / 0.2), mu = 1e10, size = 1 / 0.2))
  expect_equal(out_blow$val[1, 2], 1 + qnbinom(pnbinom(49, mu = 50, size = 1 / 0.5), mu = 55, size = 1 / 0.5))

  # 2. Already > INT_MAX input counts remain valid finite doubles without triggering
  #    the in-range blow-up warning.
  out_large_in <- cap_warn(sva:::match_quantiles(matrix(3e9), matrix(3e9), 0.2, matrix(5e9), 0.2))
  expect_equal(length(out_large_in$warns), 0L)
  expect_true(is.finite(out_large_in$val[1, 1]) && out_large_in$val[1, 1] > .Machine$integer.max)

  # 3. Invalid old/new parameters (all pre-check branches) and valid-parameter qnbinom Inf overflow:
  #    retain original count and emit ONLY the 1 concise summary warning (zero "NaNs produced" spam).
  bad_cases <- list(
    list(om = NA_real_, op = 0.2,     nm = 5,       np = 0.2),
    list(om = -1,       op = 0.2,     nm = 5,       np = 0.2),
    list(om = 5,        op = NA_real_, nm = 5,      np = 0.2),
    list(om = 5,        op = -0.2,    nm = 5,       np = 0.2),
    list(om = 5,        op = 0.2,     nm = Inf,     np = 0.2),
    list(om = 5,        op = 0.2,     nm = -1,      np = 0.2),
    list(om = 5,        op = 0.2,     nm = 5,       np = NA_real_),
    list(om = 5,        op = 0.2,     nm = 5,       np = -0.5),
    list(om = 5,        op = 0.2,     nm = 1e308,   np = 0.2)
  )
  for (bc in bad_cases) {
    res <- cap_warn(sva:::match_quantiles(matrix(8), matrix(bc$om), bc$op, matrix(bc$nm), bc$np))
    expect_equal(length(res$warns), 1L)
    expect_true(grepl("non-finite", res$warns[1]))
    expect_equal(res$val[1, 1], 8)
  }

  # 3b. >= 60 invalid-parameter cells emit ONLY 1 summary warning (never hits R nwarnings = 50 cap)
  out_many <- cap_warn(sva:::match_quantiles(
    matrix(8, nrow = 13, ncol = 5), matrix(5, nrow = 13, ncol = 5), rep(0.2, 13),
    matrix(5, nrow = 13, ncol = 5), rep(-0.5, 13)
  ))
  expect_equal(length(out_many$warns), 1L)
  expect_true(grepl("65 quantile-mapped count\\(s\\) were non-finite", out_many$warns[1]))
  expect_equal(out_many$val, matrix(8, nrow = 13, ncol = 5))

  # 4. Normal in-range mappings emit zero warnings and match upstream exactly.
  out_ok <- cap_warn(sva:::match_quantiles(
    matrix(c(50, 100), nrow = 2), matrix(c(50, 100), nrow = 2), c(0.5, 0.2),
    matrix(c(55, 95), nrow = 2), c(0.5, 0.2)
  ))
  expect_equal(length(out_ok$warns), 0L)
  expect_equal(out_ok$val[1, 1], 1 + qnbinom(pnbinom(49, mu = 50, size = 1 / 0.5), mu = 55, size = 1 / 0.5))

  # 4b. Zero dispersion (phi == 0 -> size = Inf, R's Poisson limit) maps cleanly with zero warnings.
  out_p0_old <- cap_warn(sva:::match_quantiles(matrix(10), matrix(10), 0, matrix(12), 0.2))
  expect_equal(length(out_p0_old$warns), 0L)
  expect_equal(out_p0_old$val[1, 1], 1 + qnbinom(pnbinom(9, mu = 10, size = Inf), mu = 12, size = 1 / 0.2))

  out_p0_new <- cap_warn(sva:::match_quantiles(matrix(10), matrix(10), 0.2, matrix(12), 0))
  expect_equal(length(out_p0_new$warns), 0L)
  expect_equal(out_p0_new$val[1, 1], 1 + qnbinom(pnbinom(9, mu = 10, size = 1 / 0.2), mu = 12, size = Inf))

  out_p0_both <- cap_warn(sva:::match_quantiles(matrix(10), matrix(10), 0, matrix(12), 0))
  expect_equal(length(out_p0_both$warns), 0L)
  expect_equal(out_p0_both$val[1, 1], 1 + qnbinom(pnbinom(9, mu = 10, size = Inf), mu = 12, size = Inf))

  # 5. Extreme outlier count (abs(tmp_p - 1) < 1e-4) retains original count with zero warnings.
  out_p1 <- cap_warn(sva:::match_quantiles(matrix(1e6), matrix(5), 0.2, matrix(1e10), 0.2))
  expect_equal(length(out_p1$warns), 0L)
  expect_equal(out_p1$val[1, 1], 1e6)

  # 6. Combined matrix: <= 1 counts pass through, non-finite and > INT_MAX warnings both fire.
  out_both <- cap_warn(sva:::match_quantiles(
    matrix(c(0, 1, 8, 7), nrow = 2, byrow = TRUE),
    matrix(c(5, 5, NA_real_, 5), nrow = 2, byrow = TRUE),
    c(0.2, 0.5),
    matrix(c(1e10, 1e10, 5, 1e10), nrow = 2, byrow = TRUE),
    c(0.2, 0.5)
  ))
  expect_equal(out_both$val[1, 1], 0)
  expect_equal(out_both$val[1, 2], 1)
  expect_equal(out_both$val[2, 1], 8)
  expect_true(is.finite(out_both$val[2, 2]) && out_both$val[2, 2] > .Machine$integer.max)
  expect_true(any(grepl("non-finite", out_both$warns)))
  expect_true(any(grepl("exceeding 32-bit INT_MAX", out_both$warns)))

  # 7. End-to-end staggered multi-batch ComBat_seq() triggers the > INT_MAX diagnostic warning
  set.seed(1)
  batch_e2e <- rep(1:5, each = 4L)
  group_e2e <- c(1,1,2,2, 2,2,3,3, 3,3,4,4, 4,4,5,5, 5,5,6,6)
  cnt_e2e <- matrix(rnbinom(12L * 20L, mu = 100, size = 10), nrow = 12L, ncol = 20L)
  cnt_e2e[1L, ] <- rep(c(2, 3, 20000, 25000), times = 5L)
  out_e2e <- cap_warn(suppressMessages(ComBat_seq(cnt_e2e, batch = batch_e2e, group = group_e2e)))
  expect_true(any(grepl("exceeding 32-bit INT_MAX", out_e2e$warns)))
  expect_true(all(is.finite(out_e2e$val)))
  expect_true(max(out_e2e$val) > .Machine$integer.max)
})
