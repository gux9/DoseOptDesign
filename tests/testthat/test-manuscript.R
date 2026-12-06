# Values from the manuscript (Utility_Score_V13 and its Supplement)

test_that("scores with an interaction follow Equation utility_eta", {
  expect_equal(calc_utility(0.10 / 0.15, eta = 0.2), c(1, 0.48, 0.32, 0))
  expect_equal(calc_utility(0.10 / 0.15, eta = -0.2), c(1, 0.72, 0.48, 0))
  expect_identical(calc_utility(0.10 / 0.15, eta = 0), calc_utility(0.10 / 0.15))
  u <- calc_utility(0.5, eta = 0.3)
  expect_equal(u[1] - u[2] - u[3] + u[4], 0.3)
  expect_equal(u[3] / u[2], 0.5)
  # admissible range [-min(r, 1/r), 1]
  expect_error(calc_utility(2 / 3, eta = -0.7), "outside")
  expect_error(calc_utility(2 / 3, eta = 1.1), "outside")
  expect_no_error(calc_utility(2 / 3, eta = -2 / 3))
})

test_that("eta and u cannot both be given", {
  expect_error(calc_sample_size_utility_approx(
    pL = 0.3, qL = 0.5, delta = 0.10, d = 0.15, u = c(1, 0.6, 0.4, 0),
    eta = 0.2), "either u or eta")
})

test_that("Table S6: designs with an interaction", {
  # p = 0.3, q = 0.5, delta = 0.10, d = 0.15, phi = 0, eta = 0.2:
  # n_A = 44, n_E = 44, n_E,0 = 45
  a <- calc_sample_size_utility_approx(
    pL = 0.3, qL = 0.5, delta = 0.10, d = 0.15, phi = 0, eta = 0.2)
  expect_equal(a$n, 44)
  expect_equal(a$utility, c(1, 0.48, 0.32, 0))
  expect_true(is.finite(a$PCS_L_exact))   # attained PCS on the den = 100 lattice
  e <- calc_sample_size_utility_exact(
    pL = 0.3, qL = 0.5, delta = 0.10, d = 0.15, phi = 0, eta = 0.2)
  expect_equal(e$n, 44)
  expect_equal(e$search_info$den, 100)
  e0 <- calc_sample_size_utility_exact(
    pL = 0.3, qL = 0.5, delta = 0.10, d = 0.15, phi = 0, eta = 0.2,
    lambda_u = 0)
  expect_equal(e0$n, 45)
  expect_equal(e0$lambda_u, 0)
  expect_true(e0$PCS_L >= 0.8 && e0$PCS_H >= 0.8)
})

test_that("Table S6: a negative optimal threshold", {
  # p = 0.3, q = 0.5, delta = 0.15, d = 0.15, phi = 0, eta = -0.2:
  # n_A = 29, n_E = 30, n_E,0 = 34
  a <- calc_sample_size_utility_approx(
    pL = 0.3, qL = 0.5, delta = 0.15, d = 0.15, phi = 0, eta = -0.2)
  expect_equal(a$n, 29)
  expect_lt(a$lambda_u, 0)
  expect_output(print(a), "A tie selects Dose H")
  e <- calc_sample_size_utility_exact(
    pL = 0.3, qL = 0.5, delta = 0.15, d = 0.15, phi = 0, eta = -0.2)
  expect_equal(e$n, 30)
  e0 <- calc_sample_size_utility_exact(
    pL = 0.3, qL = 0.5, delta = 0.15, d = 0.15, phi = 0, eta = -0.2,
    lambda_u = 0)
  expect_equal(e0$n, 34)
})

test_that("exact search from n = 2 and with lambda_u = 0 reproduce Table 4", {
  # p = 0.3, q = 0.5, delta = 0.10, phi = 0, alpha = 0.8: n = 46,
  # PCS (0.812, 0.802); lambda_u = 0 attains the same PCS (Supplement S5)
  e <- calc_sample_size_utility_exact(
    pL = 0.3, qL = 0.5, delta = 0.10, d = 0.15, phi = 0)
  e0 <- calc_sample_size_utility_exact(
    pL = 0.3, qL = 0.5, delta = 0.10, d = 0.15, phi = 0, lambda_u = 0)
  expect_equal(e$search_info$min_search, 2)
  expect_equal(c(e$n, e0$n), c(46, 46))
  expect_equal(round(c(e$PCS_L, e$PCS_H), 3), c(0.812, 0.802))
  expect_equal(c(e0$PCS_L, e0$PCS_H), c(e$PCS_L, e$PCS_H))
})

test_that("a fixed threshold outside the scenario differences is rejected", {
  expect_error(calc_sample_size_utility_approx(
    pL = 0.3, qL = 0.5, delta = 0.10, d = 0.15, lambda_u = 0.5), "strictly between")
  expect_error(calc_sample_size_utility_exact(
    pL = 0.3, qL = 0.5, delta = 0.10, d = 0.15, lambda_u = -0.5), "strictly between")
})

test_that("Section 4.2: bias when the doses differ", {
  u <- c(1, 0.6, 0.4, 0)
  b <- function(pL, qL, pH, qH, lambda_u = 0)
    calc_analytical_bias_nonnull(pL, qL, pH, qH, phi = 0, u = u, n1 = 46,
                                 lambda_u = lambda_u)$bias_stage1
  expect_equal(round(b(0.30, 0.5, 0.30, 0.5), 3), 0.031)    # identical doses
  expect_equal(round(b(0.25, 0.5, 0.30, 0.5), 3), 0.027)    # half of delta
  expect_equal(round(b(0.20, 0.5, 0.30, 0.5), 3), 0.019)    # scenario S_H
  expect_equal(round(b(0.30, 0.5, 0.30, 0.425), 3), 0.028)  # half of d
  expect_equal(round(b(0.30, 0.5, 0.30, 0.35), 3), 0.022)   # scenario S_L
  expect_equal(round(b(0.30, 0.5, 0.30, 0.5, 0.05), 3), 0.024)
  expect_equal(round(b(0.30, 0.5, 0.30, 0.625, 0.05), 3), 0.031)
})

test_that("bias when the doses differ reduces to Equation bias_final", {
  for (lam in c(0, 0.03)) {
    a <- calc_analytical_bias(0.4, 0.8, -0.3, c(1, 0.8, 0.2, 0), 60, 140,
                              lambda_u = lam)
    b <- calc_analytical_bias_nonnull(0.4, 0.8, 0.4, 0.8, -0.3,
                                      c(1, 0.8, 0.2, 0), 60, 140,
                                      lambda_u = lam)
    expect_equal(b$bias_stage1, a$bias_utility_stage1, tolerance = 1e-12)
    expect_equal(b$bias_combined, a$bias_utility_combined, tolerance = 1e-12)
  }
})

test_that("Supplement S4: design-value plug-in of Table 6", {
  f <- function(p, n1) calc_analytical_bias(p, 0.8, 0, c(1, 0.8, 0.2, 0),
                                            n1, 200 - n1)$bias_utility_combined
  expect_equal(round(c(f(0.3, 40), f(0.4, 60), f(0.5, 40)), 5),
               c(0.00799, 0.01049, 0.00875))
})

test_that("bound over the null hypothesis (Proposition 1(c))", {
  u <- c(1, 0.8, 0.2, 0)
  b3 <- calc_analytical_bias(0.3, 0.8, 0, u, 40, 160)
  expect_equal(b3$bias_bound_null_combined, b3$bias_response_combined)
  b6 <- calc_analytical_bias(0.6, 0.8, 0, u, 40, 160)
  expect_equal(b6$bias_bound_null_combined, 0.2 * 0.5 / sqrt(40 * pi))
  expect_gt(b6$bias_bound_null_combined, b6$bias_response_combined)
})

test_that("binomial critical value follows Equation type_one_error_bin", {
  t1 <- calc_analytical_type1_error(p0 = 0.3, bias_combined = 0.01,
                                    n_total = 200, alpha = 0.025)
  expect_lte(pbinom(t1$k_c, 200, 0.3, lower.tail = FALSE), 0.025)
  expect_gt(pbinom(t1$k_c - 1, 200, 0.3, lower.tail = FALSE), 0.025)
  expect_equal(t1$type1_bin,
               pbinom(t1$k_c, 200, 0.31, lower.tail = FALSE))
})
