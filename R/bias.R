#' Calculate Analytical Bias Estimates
#'
#' Selection-induced bias of the response rate of the selected dose when the
#' two doses have the same efficacy and safety, its maximum under selection on
#' efficacy alone (Section 4.1 of the paper), and the bound over the
#' confirmatory null hypothesis (Proposition 1(c)). The combined values are
#' diluted by the confirmatory stage with the factor n1 / (n1 + n2)
#' (Section 4.3).
#'
#' @param p Response rate under null hypothesis
#' @param q No-AE rate under null hypothesis
#' @param phi Correlation between efficacy and safety
#' @param u Utility scores (4-element vector)
#' @param n1 Stage 1 sample size per arm
#' @param n2 Stage 2 sample size per arm
#' @param lambda_u Selection threshold
#'
#' @return List with bias estimates:
#'   - bias_utility_stage1, bias_utility_combined: the bias for identical
#'     doses and its combined-stage value, at the planning values `p`, `q`, `phi` and
#'     `lambda_u`.
#'   - bias_response_stage1, bias_response_combined: the maximum bias,
#'     sqrt(p(1-p) / (n1 pi)), the bias under selection on efficacy alone
#'     with `lambda_u = 0`, and its combined-stage value.
#'   - bias_bound_null_stage1, bias_bound_null_combined: bound on the bias
#'     over the null hypothesis p <= `p`, for any no-AE rates, correlations
#'     and threshold (Proposition 1(c)). Equal to the bias_response values for
#'     `p` <= 1/2; for `p` > 1/2, sqrt(p(1-p)) is replaced by 1/2.
#'   - bias_U_score_combined: combined-stage bias of the mean utility score.
#'   - cov_XU, sigma_U, mu_U: Cov(X, U), the standard deviation and the mean
#'     of the utility score.
#'
#' @seealso [calc_analytical_bias_nonnull()] for doses that differ,
#'   [calc_analytical_type1_error()] for the Type I error.
#'
#' @examples
#' b <- calc_analytical_bias(p = 0.3, q = 0.8, phi = 0, u = c(1, 0.8, 0.2, 0),
#'                           n1 = 60, n2 = 140)
#' b$bias_utility_combined
#' b$bias_bound_null_combined
#' @export
calc_analytical_bias <- function(p, q, phi, u, n1, n2, lambda_u = 0) {

  # Calculate joint probabilities and moments
  pi_vec <- calc_pi(p, q, phi)
  moments <- calc_utility_moments(pi_vec, u)

  mu <- moments$mu
  sigma2 <- moments$sigma2
  sigma <- sqrt(sigma2)

  # Covariance between X and U
  # X is binary: x = (1, 1, 0, 0) for the four outcomes
  x_vec <- c(1, 1, 0, 0)
  E_XU <- sum(x_vec * u * pi_vec)
  cov_XU <- E_XU - p * mu

  # Exponential term
  exp_term <- exp(-(lambda_u^2 * n1) / (4 * sigma2))

  # Utility-based bias for identical doses (Section 4.1)
  bias_utility_stage1 <- (cov_XU / (sigma * sqrt(n1))) * (1 / sqrt(pi)) * exp_term
  bias_utility_combined <- (n1 / (n1 + n2)) * bias_utility_stage1

  # Maximum bias (response-only selection, lambda_u = 0, Section 4.1)
  bias_response_stage1 <- sqrt(p * (1 - p)) / sqrt(n1 * pi)
  bias_response_combined <- (n1 / (n1 + n2)) * bias_response_stage1

  # Bound over the null hypothesis p <= p0 = p, for any threshold
  # (Proposition 1(c)): the largest sd of X over p <= p0
  sigma_X_max <- if (p <= 0.5) sqrt(p * (1 - p)) else 0.5
  bias_bound_null_stage1 <- sigma_X_max / sqrt(n1 * pi)
  bias_bound_null_combined <- (n1 / (n1 + n2)) * bias_bound_null_stage1

  list(
    bias_utility_stage1 = bias_utility_stage1,
    bias_utility_combined = bias_utility_combined,
    bias_response_stage1 = bias_response_stage1,
    bias_response_combined = bias_response_combined,
    bias_bound_null_stage1 = bias_bound_null_stage1,
    bias_bound_null_combined = bias_bound_null_combined,
    bias_U_score_combined = (n1 / (n1 + n2)) * (sigma / sqrt(n1 * pi)) * exp_term,
    cov_XU = cov_XU,
    sigma_U = sigma,
    mu_U = mu
  )
}

#' Analytical Bias When the Doses Differ
#'
#' Selection-induced bias of the response rate of the selected dose for any
#' configuration of the two doses (Section 4.2 of the paper, from
#' Proposition 1(a)):
#'
#' E\[p_hat_selected - p_J\] = (Cov_H(X,U) + Cov_L(X,U)) / (n1 omega) *
#' dnorm((lambda_u - Delta_mu) / omega),
#'
#' where Delta_mu = mu_H - mu_L is the true difference in mean utility and
#' omega^2 = (sigma_U,H^2 + sigma_U,L^2) / n1 is the variance of the observed
#' difference. With identical doses it reduces to [calc_analytical_bias()].
#' The bias is largest when the true difference equals the threshold.
#'
#' @param pL,qL Response and no-AE rates of Dose L.
#' @param pH,qH Response and no-AE rates of Dose H.
#' @param phi Correlation between efficacy and safety: one value for both
#'   doses, or `c(phi_L, phi_H)`.
#' @param u Utility scores (4-element vector).
#' @param n1 Stage 1 sample size per arm.
#' @param n2 Stage 2 sample size on the selected dose (default 0).
#' @param lambda_u Selection threshold (default 0).
#'
#' @return List with:
#'   - bias_stage1: E\[p_hat_selected - p_J\].
#'   - bias_combined: `n1 / (n1 + n2)` times bias_stage1.
#'   - prob_select_H: P(Ubar_H - Ubar_L > lambda_u), normal approximation.
#'   - mean_p_selected: E\[p_J\], the expected true response rate of the
#'     selected dose.
#'   - delta_mu, omega: the true difference in mean utility and the standard
#'     deviation of its estimate.
#'   - cov_XU_L, cov_XU_H, sigma_U_L, sigma_U_H: per-dose moments.
#'
#' @seealso [calc_analytical_bias()]
#'
#' @examples
#' # Section 4.2 of the paper: p = 0.3, q = 0.5, u = (1, 0.6, 0.4, 0),
#' # n1 = 46. Identical doses, then Dose H with half the efficacy advantage.
#' u <- c(1, 0.6, 0.4, 0)
#' calc_analytical_bias_nonnull(0.30, 0.5, 0.30, 0.5, phi = 0, u = u, n1 = 46)$bias_stage1
#' calc_analytical_bias_nonnull(0.25, 0.5, 0.30, 0.5, phi = 0, u = u, n1 = 46)$bias_stage1
#' @export
calc_analytical_bias_nonnull <- function(pL, qL, pH, qH, phi = 0, u, n1,
                                         n2 = 0, lambda_u = 0) {
  if (!is.numeric(phi) || !(length(phi) %in% 1:2)) {
    stop("phi must be one number or c(phi_L, phi_H)")
  }
  if (length(u) != 4) stop("u must be length 4")
  if (!is.numeric(n1) || n1 <= 0) stop("n1 must be positive")
  if (!is.numeric(n2) || n2 < 0) stop("n2 must be non-negative")
  phi <- rep(phi, length.out = 2)

  x_vec <- c(1, 1, 0, 0)
  arm <- function(p, q, phi) {
    pi_vec <- calc_pi(p, q, phi)
    m <- calc_utility_moments(pi_vec, u)
    list(mu = m$mu, sigma2 = m$sigma2,
         cov_XU = sum(x_vec * u * pi_vec) - p * m$mu)
  }
  L <- arm(pL, qL, phi[1])
  H <- arm(pH, qH, phi[2])

  delta_mu <- H$mu - L$mu
  omega <- sqrt((H$sigma2 + L$sigma2) / n1)
  t <- (lambda_u - delta_mu) / omega
  bias_stage1 <- (H$cov_XU + L$cov_XU) / (n1 * omega) * dnorm(t)
  prob_H <- 1 - pnorm(t)

  list(
    bias_stage1 = bias_stage1,
    bias_combined = (n1 / (n1 + n2)) * bias_stage1,
    prob_select_H = prob_H,
    mean_p_selected = pH * prob_H + pL * (1 - prob_H),
    delta_mu = delta_mu,
    omega = omega,
    cov_XU_L = L$cov_XU,
    cov_XU_H = H$cov_XU,
    sigma_U_L = sqrt(L$sigma2),
    sigma_U_H = sqrt(H$sigma2)
  )
}

#' Calculate Analytical Type I Error Estimates
#'
#' Type I error of the Z-test and of the exact binomial test of
#' H0: p <= p0 when the dose optimization data are pooled with the
#' confirmatory data, so that the response rate is shifted by
#' `bias_combined` (Section 4.3 of the paper). With `bias_combined` from the bound of
#' [calc_analytical_bias()] (`bias_bound_null_combined`) the values bound the
#' Type I error over the whole null hypothesis.
#'
#' @param p0 Null hypothesis response rate
#' @param bias_combined Combined bias estimate
#' @param n_total Total sample size (n1 + n2)
#' @param alpha Nominal significance level
#'
#' @return List with:
#'   - type1_z: Type I error of the Z-test.
#'   - type1_bin: Type I error of the exact binomial test.
#'   - k_c: critical value of the binomial test, the smallest k with
#'     P(R > k | n_total, p0) <= alpha; the test rejects when R > k_c.
#'   - se_null: standard error under the null hypothesis.
#' @export
calc_analytical_type1_error <- function(p0, bias_combined, n_total, alpha = 0.025) {

  # Standard error under null
  se_null <- sqrt(p0 * (1 - p0) / n_total)

  # Critical value for one-sided test
  z_crit <- qnorm(1 - alpha)

  # Type I error for Z-test
  type1_z <- 1 - pnorm(z_crit - bias_combined / se_null)

  # Critical value for binomial test: smallest k_c with
  # P(R > k_c | H0) <= alpha. tail[k + 1] = P(R > k).
  tail <- pbinom(0:n_total, size = n_total, prob = p0, lower.tail = FALSE)
  k_c <- min(which(tail <= alpha)) - 1

  # Type I error for binomial test
  type1_bin <- pbinom(k_c, size = n_total,
                      prob = p0 + bias_combined,
                      lower.tail = FALSE)

  list(
    type1_z = type1_z,
    type1_bin = type1_bin,
    k_c = k_c,
    se_null = se_null
  )
}
