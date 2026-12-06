# Helper functions for DoseOptDesign

#' Calculate Joint Probabilities from Marginals and Correlation
#' 
#' Computes the joint probabilities for four outcome categories:
#' (1) Response & No AE, (2) Response & AE, (3) No Response & No AE, (4) No Response & AE
#' 
#' @param p Response probability
#' @param q No adverse event probability  
#' @param phi Correlation coefficient between response and no-AE (-1 to 1)
#' @return Vector of joint probabilities (pi1, pi2, pi3, pi4)
#' @export
calc_pi <- function(p, q, phi) {
  if (phi < -1 || phi > 1) stop("phi must be in [-1, 1]")
  
  sqrt_term <- sqrt(p * (1 - p) * q * (1 - q))
  pi1 <- p * q + phi * sqrt_term       # Response & No AE
  pi2 <- p - pi1                        # Response & AE
  pi3 <- q - pi1                        # No Response & No AE  
  pi4 <- 1 - p - q + pi1                # No Response & AE
  
  pi <- c(pi1, pi2, pi3, pi4)
  
  if (any(pi < 0) || any(pi > 1)) {
    stop("Invalid joint probabilities. phi may be incompatible with p and q.")
  }
  
  return(pi)
}

#' Calculate Utility Scores from the Trade-off Ratio and the Interaction
#'
#' Computes the margin-based utility scores u = (u1, u2, u3, u4) from the
#' trade-off ratio r = delta/d and the interaction eta. The margins set the
#' ratio u3/u2 = r and the interaction sets the total u2 + u3 = 1 - eta.
#'
#' Under additive independence (`eta = 0`) the scores are
#' u = (1, 1/(1+r), r/(1+r), 0). With an interaction they are
#' u = (1, (1-eta)/(1+r), r(1-eta)/(1+r), 0). For example, delta = 0.10 and
#' d = 0.15 give u = (1, 0.6, 0.4, 0) at eta = 0 and (1, 0.48, 0.32, 0) at
#' eta = 0.2.
#'
#' @param r Trade-off ratio delta/d, must be positive.
#' @param eta Interaction: the utility of a response without the adverse event
#'   beyond the sum of the pure gains, eta = 1 - (u2 + u3). Default 0
#'   (additive independence). Must lie in \[-min(r, 1/r), 1\], the range in
#'   which every score lies between u4 = 0 and u1 = 1.
#' @return Vector of utility scores (u1, u2, u3, u4) for the outcomes
#'   (response, no AE), (response, AE), (no response, no AE),
#'   (no response, AE).
#' @examples
#' calc_utility(0.10 / 0.15)             # (1, 0.6, 0.4, 0)
#' calc_utility(0.10 / 0.15, eta = 0.2)  # (1, 0.48, 0.32, 0)
#' @export
calc_utility <- function(r, eta = 0) {
  if (!is.numeric(r) || length(r) != 1 || !is.finite(r) || r <= 0) {
    stop("r must be a positive number")
  }
  if (!is.numeric(eta) || length(eta) != 1 || !is.finite(eta)) {
    stop("eta must be a finite number")
  }
  eta_min <- -min(r, 1 / r)
  if (eta > 1 || eta < eta_min - 1e-12) {
    stop(sprintf(paste0("eta = %g is outside [%.4f, 1]: a score would fall ",
                        "outside [0, 1]."), eta, eta_min))
  }
  c(1, (1 - eta) / (1 + r), r * (1 - eta) / (1 + r), 0)
}

#' Integer Lattice Denominator for Utility Scores
#'
#' The exact calculations put the scores on the integer lattice `u * den`.
#' Returns `den` if `u * den` is integral, otherwise the first of 100, 1000,
#' 10000 and then 1, 2, ..., 1000 that is, or `NA` if none is.
#'
#' @param u Utility scores (length 4).
#' @param den Preferred denominator.
#' @return An integer denominator, or `NA`.
#' @keywords internal
#' @noRd
.lattice_den <- function(u, den = 10) {
  for (k in unique(c(den, 10^(2:4), seq_len(1000)))) {
    if (max(abs(u * k - round(u * k))) < 1e-8) return(k)
  }
  NA_integer_
}

#' Calculate Mean and Variance of Utility Score
#' 
#' Computes the first two moments of the utility distribution
#' 
#' @param pi Joint probabilities (length 4)
#' @param u Utility scores (length 4)
#' @return List with:
#'   - mu: Expected utility E(U)
#'   - sigma2: Variance Var(U)
#' @export
calc_utility_moments <- function(pi, u) {
  mu <- sum(u * pi)
  sigma2 <- sum(u^2 * pi) - mu^2
  list(mu = mu, sigma2 = max(sigma2, 1e-10))
}

#' Compute Binomial PMF Vector
#'
#' @param p Success probability
#' @param n Sample size
#' @return PMF vector of length (n + 1) where pmf[k+1] = P(X = k)
#' @keywords internal
#' @noRd
compute_pmf_binomial <- function(p, n) {
  dbinom(0:n, size = n, prob = p)
}
