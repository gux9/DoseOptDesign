#' Compute PMF of Sum of Utilities Using Dynamic Programming
#'
#' Calculates the probability mass function of S = sum(u_int * n_i) where 
#' (n_1, n_2, n_3, n_4) follows a multinomial distribution.
#'
#' @param pi Numeric vector of length 4. Multinomial probabilities.
#' @param u_int Integer vector of length 4. Integer-scaled utility scores.
#' @param n Integer. Sample size (number of multinomial trials).
#'
#' @return Numeric vector representing the PMF of S, where element k 
#'   corresponds to P(S = k-1).
#'
#' @details
#' This function uses dynamic programming to efficiently compute the exact 
#' distribution of the weighted sum of multinomial counts. The algorithm 
#' iteratively updates the PMF by convolving with the single-trial distribution 
#' n times, with complexity O(n * max(u_int)).
#'
#' @examples
#' pi <- c(0.3, 0.2, 0.1, 0.4)
#' u_int <- c(10, 6, 3, 0)
#' n <- 50
#' pmf <- compute_pmf_S(pi, u_int, n)
#'
#' @keywords internal
#' @export
compute_pmf_S <- function(pi, u_int, n) {
  if (length(pi) != 4 || length(u_int) != 4) {
    stop("pi and u_int must be length 4")
  }
  
  max_S <- n * max(u_int)
  pmf <- rep(0, max_S + 1)
  pmf[1] <- 1  # S=0 has probability 1 initially
  
  for (i in 1:n) {
    new_pmf <- rep(0, max_S + 1)
    for (j in 1:4) {
      shift <- u_int[j]
      if (shift == 0) {
        new_pmf <- new_pmf + pi[j] * pmf
      } else {
        new_pmf[(shift + 1):(max_S + 1)] <- new_pmf[(shift + 1):(max_S + 1)] + 
          pi[j] * pmf[1:(max_S + 1 - shift)]
      }
    }
    pmf <- new_pmf
  }
  
  pmf
}

#' Compute PMF of Difference Between Two Distributions (Nested Loop Method)
#'
#' Internal function using nested loops to compute P(D = S_H - S_L).
#'
#' @param pmf_L Numeric vector. PMF of S_L.
#' @param pmf_H Numeric vector. PMF of S_H.
#' @param max_S Integer. Maximum value for both S_L and S_H.
#'
#' @return Numeric vector of length (2*max_S + 1) representing the PMF of D.
#'
#' @keywords internal
compute_pmf_diff_nested <- function(pmf_L, pmf_H, max_S) {
  pmf_diff <- rep(0, 2 * max_S + 1)
  offset <- max_S + 1  # Index for d=0

  # For each value s_L of S_L, add P(S_L = s_L) * P(S_H = s_H) at
  # d = s_H - s_L for all s_H at once. The terms are added in the same order
  # as a double loop over s_L and s_H, so the result is identical.
  pos_H <- (0:max_S) + offset
  for (s_L in which(pmf_L[seq_len(max_S + 1)] != 0) - 1) {
    idx <- pos_H - s_L
    pmf_diff[idx] <- pmf_diff[idx] + pmf_L[s_L + 1] * pmf_H[seq_len(max_S + 1)]
  }

  pmf_diff
}

#' Compute PMF of Difference Using FFT Convolution
#'
#' Internal function using Fast Fourier Transform for computing P(D = S_H - S_L).
#'
#' @param pmf_L Numeric vector. PMF of S_L.
#' @param pmf_H Numeric vector. PMF of S_H.
#' @param max_S Integer. Maximum value for both S_L and S_H.
#'
#' @return Numeric vector of length (2*max_S + 1) representing the PMF of D.
#'
#' @keywords internal
compute_pmf_diff_fft <- function(pmf_L, pmf_H, max_S) {
  # Reverse pmf_L for subtraction (convolution with reversed = correlation)
  pmf_L_rev <- rev(pmf_L)
  
  # Pad to avoid circular convolution
  target_length <- 2 * max_S + 1
  len_L <- length(pmf_L_rev)
  len_H <- length(pmf_H)
  
  fft_length <- target_length + max(len_L, len_H) - 1
  fft_length <- 2^ceiling(log2(fft_length))
  
  # Zero-pad
  pmf_L_padded <- c(pmf_L_rev, rep(0, fft_length - len_L))
  pmf_H_padded <- c(pmf_H, rep(0, fft_length - len_H))
  
  # FFT convolution
  fft_L <- stats::fft(pmf_L_padded)
  fft_H <- stats::fft(pmf_H_padded)
  conv_result <- stats::fft(fft_L * fft_H, inverse = TRUE) / fft_length
  conv_result <- Re(conv_result)
  
  # Extract valid range
  start_idx <- len_L
  end_idx <- start_idx + target_length - 1
  pmf_diff <- conv_result[start_idx:end_idx]
  
  # Numerical cleanup
  pmf_diff[abs(pmf_diff) < 1e-15] <- 0
  pmf_diff[pmf_diff < 0] <- 0
  
  pmf_diff
}

#' Compute PMF of Difference D = S_H - S_L (Unified Interface)
#'
#' Computes the probability mass function of the difference between two 
#' discrete random variables S_H and S_L, given their PMFs.
#'
#' @param pmf_L Numeric vector. PMF of S_L, element k is P(S_L = k-1).
#' @param pmf_H Numeric vector. PMF of S_H, element k is P(S_H = k-1).
#' @param max_S Integer, optional. Maximum value for S_L and S_H.
#'   If NULL, inferred as length(pmf_L) - 1. Default: NULL.
#' @param method Character. Computation method: "nested" (exact, recommended) 
#'   or "fft" (faster but approximate). Default: "nested".
#' @param validate Logical. Whether to validate inputs. Default: TRUE.
#'
#' @return Numeric vector of length (2*max_S + 1) representing P(D = d) where
#'   d ranges from -max_S to +max_S. Index (max_S + 1) corresponds to d = 0.
#'
#' @details
#' The function computes:
#' \deqn{P(D = d) = P(S_H - S_L = d) = \sum_{s_L} P(S_L = s_L) P(S_H = s_L + d)}
#'
#' **Method Comparison:**
#'
#' *Nested Loops (method = "nested")*:
#' \itemize{
#'   \item Complexity: O(N^2) worst case, O(k^2) with sparsity
#'   \item Precision: Exact (machine precision ~10^-16)
#'   \item Speed: 2-4ms for N=300
#'   \item Recommended for: Scientific calculations, N < 2000
#' }
#'
#' *FFT Convolution (method = "fft")*:
#' \itemize{
#'   \item Complexity: O(N log N)
#'   \item Precision: Approximate (FFT errors ~10^-15 to 10^-12)
#'   \item Speed: 1-2ms for N=300
#'   \item Recommended for: Large N (>2000), approximate OK
#' }
#'
#' @examples
#' # Basic usage with nested loops (recommended)
#' pmf_L <- c(0.3, 0.5, 0.2, rep(0, 97))
#' pmf_H <- c(0.2, 0.4, 0.3, 0.1, rep(0, 96))
#' pmf_diff <- compute_pmf_diff_unified(pmf_L, pmf_H)
#'
#' # Using FFT for large arrays
#' pmf_L <- dpois(0:2000, lambda = 500)
#' pmf_H <- dpois(0:2000, lambda = 600)
#' pmf_diff <- compute_pmf_diff_unified(pmf_L, pmf_H, method = "fft")
#'
#' @references
#' Wang, S., Yuan, Y., and Liu, S. (2025). 
#' Randomized Optimal Selection Design for Dose Optimization. 
#' arXiv preprint arXiv:2505.03898v4.
#'
#' @export
compute_pmf_diff_unified <- function(pmf_L, pmf_H, 
                                     max_S = NULL, 
                                     method = c("nested", "fft"),
                                     validate = TRUE) {
  
  method <- match.arg(method)
  
  # Input validation
  if (validate) {
    if (!is.numeric(pmf_L) || !is.vector(pmf_L)) {
      stop("pmf_L must be a numeric vector")
    }
    if (!is.numeric(pmf_H) || !is.vector(pmf_H)) {
      stop("pmf_H must be a numeric vector")
    }
    if (length(pmf_L) != length(pmf_H)) {
      stop("pmf_L and pmf_H must have the same length")
    }
    if (any(pmf_L < 0, na.rm = TRUE) || any(pmf_H < 0, na.rm = TRUE)) {
      stop("Probabilities must be non-negative")
    }
    
    sum_L <- sum(pmf_L, na.rm = TRUE)
    sum_H <- sum(pmf_H, na.rm = TRUE)
    if (abs(sum_L - 1) > 1e-6 || abs(sum_H - 1) > 1e-6) {
      warning("PMFs should sum to 1")
    }
  }
  
  # Determine max_S
  if (is.null(max_S)) {
    max_S <- length(pmf_L) - 1
  }
  
  # Compute based on method
  if (method == "nested") {
    pmf_diff <- compute_pmf_diff_nested(pmf_L, pmf_H, max_S)
  } else {
    pmf_diff <- compute_pmf_diff_fft(pmf_L, pmf_H, max_S)
  }
  
  pmf_diff
}

# CDF of the lattice difference D = S_H - S_L on -max_S .. max_S, where
# max_S = n * max(u_int). The PMFs are computed on the lattice divided by the
# greatest common divisor g of the nonzero scores, where D takes every value,
# and mapped back with P(D <= k) = P(D / g <= floor(k / g)). The full lattice
# holds only zeros between multiples of g, so the result is the same as on the
# full lattice, at a fraction of the cost.
.cdf_diff <- function(pi_L, pi_H, u_int, n, method = "nested") {
  pos <- u_int[u_int > 0]
  g <- if (length(pos)) Reduce(function(a, b) {
    while (b != 0) { r <- a %% b; a <- b; b <- r }
    a
  }, pos) else 1
  u_red <- u_int %/% g
  max_S_red <- n * max(u_red)
  pmf_d <- compute_pmf_diff_unified(compute_pmf_S(pi_L, u_red, n),
                                    compute_pmf_S(pi_H, u_red, n),
                                    max_S = max_S_red, method = method,
                                    validate = FALSE)
  cdf_red <- cumsum(pmf_d)
  max_S <- n * max(u_int)
  cdf_red[seq.int(-max_S, max_S) %/% g + max_S_red + 1]
}

#' Calculate Exact Sample Size for Utility-Based Design
#'
#' Determines sample size using exact multinomial distribution calculations
#' via dynamic programming and probability mass functions.
#'
#' @param pL,qL Base response/no-AE rates for low dose (Mode 1 & 2).
#' @param pL_L,qL_L Response/no-AE rates for low dose in Scenario L (Mode 3).
#' @param pH_L,qH_L Response/no-AE rates for high dose in Scenario L.
#' @param pL_H,qL_H Response/no-AE rates for low dose in Scenario H (Mode 3).
#' @param pH_H,qH_H Response/no-AE rates for high dose in Scenario H.
#' @param phi Correlation coefficient between efficacy and safety.
#' @param delta Efficacy margin (Mode 1).
#' @param d Safety margin (Mode 1).
#' @param alpha_L Target PCS under scenario L. Default: 0.8.
#' @param alpha_H Target PCS under scenario H. Default: 0.8.
#' @param u Utility scores (4-element vector). If NULL, calculated from
#'   r = delta/d and `eta` by [calc_utility()].
#' @param max_n Maximum sample size to search. Default: 500.
#' @param buffer Optional. If given, the search starts at
#'   `max(n_min, n_approx - buffer)`, where `n_approx` is the normal
#'   approximation. Because the PCS is not monotone in n on the lattice, such a
#'   start can miss a smaller n; the default NULL searches from `n_min`.
#' @param den Denominator for integer scaling. Default: 10. If `u * den` is
#'   not integral, 100, 1000, 10000 and then 1, 2, ..., 1000 are tried in turn.
#' @param diff_method PMF difference method: "nested" or "fft". Default: "nested".
#' @param verbose Print progress messages. Default: FALSE.
#' @param eta Interaction between efficacy and safety, eta = 1 - (u2 + u3).
#'   Default 0 (additive independence). Used only when `u` is NULL.
#' @param lambda_u Selection threshold. If NULL (default), the search returns
#'   the smallest n at which some threshold meets both targets, and the
#'   midpoint of the feasible thresholds; with an interaction it can be
#'   negative. If a number, the threshold is fixed, and the search returns the
#'   smallest n at which it meets both targets. `lambda_u = 0` gives a design
#'   in which a tie selects Dose L.
#' @param n_min Smallest sample size searched. Default: 2.
#'
#' @return A list containing exact design parameters.
#'
#' @details
#' Uses dynamic programming to compute exact PMFs of utility scores
#' under multinomial sampling, then searches upward from `n_min` for the
#' minimal n satisfying the PCS constraints (Section 3.4 of the paper). A
#' difference equal to the threshold selects Dose L.
#'
#' **Special case**: For ROSE designs (u = c(1,1,0,0)), automatically
#' sets den=1 to preserve integer structure.
#'
#' @examples
#' \dontrun{
#' # Utility-based design with exact calculation (n = 46)
#' util_exact <- calc_sample_size_utility_exact(
#'   pL = 0.3, qL = 0.5,
#'   delta = 0.10, d = 0.15,
#'   phi = 0,
#'   alpha_L = 0.8, alpha_H = 0.8
#' )
#'
#' # With an interaction eta = 0.2 (n = 44), and with the threshold fixed at
#' # 0 (n = 45)
#' calc_sample_size_utility_exact(
#'   pL = 0.3, qL = 0.5, delta = 0.10, d = 0.15, phi = 0, eta = 0.2
#' )
#' calc_sample_size_utility_exact(
#'   pL = 0.3, qL = 0.5, delta = 0.10, d = 0.15, phi = 0, eta = 0.2,
#'   lambda_u = 0
#' )
#' }
#'
#' @export
calc_sample_size_utility_exact <- function(
    pL = NULL, qL = NULL,
    delta = NULL, d = NULL,
    pL_L = NULL, qL_L = NULL,
    pH_L = NULL, qH_L = NULL,
    pL_H = NULL, qL_H = NULL,
    pH_H = NULL, qH_H = NULL,
    phi = 0,
    alpha_L = 0.8, alpha_H = 0.8,
    u = NULL,
    max_n = 500,
    buffer = NULL,
    den = 10,
    diff_method = c("nested", "fft"),
    verbose = FALSE,
    eta = 0,
    lambda_u = NULL,
    n_min = 2
) {
  
  diff_method <- match.arg(diff_method)
  
  # Input validation
  if (!is.numeric(eta) || length(eta) != 1 || !is.finite(eta)) {
    stop("eta must be a finite number")
  }
  if (!is.null(u) && eta != 0) {
    stop("Give either u or eta, not both: eta enters only through the ",
         "utility scores calculated when u is NULL.")
  }
  if (!is.null(lambda_u) &&
      (!is.numeric(lambda_u) || length(lambda_u) != 1 || !is.finite(lambda_u))) {
    stop("lambda_u must be NULL or a finite number")
  }
  if (!is.numeric(n_min) || length(n_min) != 1 || n_min < 1) {
    stop("n_min must be a positive integer")
  }
  if (!is.numeric(phi) || phi < -1 || phi > 1) {
    stop("phi must be between -1 and 1")
  }
  if (!is.numeric(alpha_L) || alpha_L <= 0 || alpha_L >= 1) {
    stop("alpha_L must be between 0 and 1")
  }
  if (!is.numeric(alpha_H) || alpha_H <= 0 || alpha_H >= 1) {
    stop("alpha_H must be between 0 and 1")
  }
  
  # Determine mode
  margin_based <- !is.null(delta) || !is.null(d)
  partial_direct <- !is.null(pL) && !is.null(qL) && (!is.null(pH_L) || !is.null(qH_L) || !is.null(pL_H) || !is.null(qL_H))
  full_direct <- !is.null(pL_L) && !is.null(qL_L) && !is.null(pL_H) && !is.null(qL_H) && !is.null(pH_L) && !is.null(qH_L) && !is.null(pH_H) && !is.null(qH_H)
  
  # Check for conflicting modes
  modes_specified <- sum(margin_based, partial_direct, full_direct)
  if (modes_specified > 1) {
    stop("Cannot mix parameters from different modes. Use either:\n",
         "  Mode 1: pL, qL, delta, d\n",
         "  Mode 2: pL, qL, pH_L, qH_L, pL_H, qL_H\n",
         "  Mode 3: pL_L, qL_L, pH_L, qH_L, pL_H, qL_H, pH_H, qH_H")
  }
  if (modes_specified == 0) {
    stop("Must specify parameters for one of the three modes")
  }
  
  r <- NA
  delta_calculated <- NA
  d_calculated <- NA
  mode_name <- ""
  
  # ===== Mode 1: Margin-based =====
  if (margin_based) {
    mode_name <- "margin-based"
    if (is.null(pL) || is.null(qL) || is.null(delta) || is.null(d)) {
      stop("Mode 1 requires: pL, qL, delta, d")
    }
    
    # Validate parameter values
    if (!is.numeric(pL) || pL <= 0 || pL >= 1) {
      stop("pL must be between 0 and 1")
    }
    if (!is.numeric(qL) || qL <= 0 || qL >= 1) {
      stop("qL must be between 0 and 1")
    }
    if (!is.numeric(delta) || delta <= 0) {
      stop("delta must be positive")
    }
    if (!is.numeric(d) || d < 0) {
      stop("d must be non-negative")
    }
    
    # Validate derived values
    if (pL - delta < 0) {
      stop("pL - delta must be non-negative (would create invalid probability)")
    }
    if (qL - d < 0) {
      stop("qL - d must be non-negative (would create invalid probability)")
    }
    
    # Scenario L: Low dose baseline, High dose same efficacy but worse safety
    pL_L <- pL
    qL_L <- qL
    pH_L <- pL
    qH_L <- qL - d
    
    # Scenario H: Low dose worse efficacy, High dose baseline
    pL_H <- pL - delta
    qL_H <- qL
    pH_H <- pL
    qH_H <- qL
    
    delta_calculated <- delta
    d_calculated <- d
    
    if (is.null(u)) {
      if (d == 0) stop("d cannot be zero for automatic utility calculation")
      r <- delta / d
      u <- calc_utility(r, eta)
    }
  }
  
  # ===== Mode 2: Partial direct =====
  if (partial_direct) {
    mode_name <- "partial-direct"
    if (is.null(pL) || is.null(qL) || is.null(pH_L) || is.null(qH_L) ||
        is.null(pL_H) || is.null(qL_H)) {
      stop("Mode 2 requires: pL, qL, pH_L, qH_L, pL_H, qL_H")
    }
    
    # Validate all probability parameters
    if (!is.numeric(pL) || pL <= 0 || pL >= 1) {
      stop("pL must be between 0 and 1")
    }
    if (!is.numeric(qL) || qL <= 0 || qL >= 1) {
      stop("qL must be between 0 and 1")
    }
    if (!is.numeric(pH_L) || pH_L <= 0 || pH_L >= 1) {
      stop("pH_L must be between 0 and 1")
    }
    if (!is.numeric(qH_L) || qH_L <= 0 || qH_L >= 1) {
      stop("qH_L must be between 0 and 1")
    }
    if (!is.numeric(pL_H) || pL_H <= 0 || pL_H >= 1) {
      stop("pL_H must be between 0 and 1")
    }
    if (!is.numeric(qL_H) || qL_H <= 0 || qL_H >= 1) {
      stop("qL_H must be between 0 and 1")
    }
    
    # Scenario L: Low dose baseline
    pL_L <- pL
    qL_L <- qL
    
    # Scenario H: High dose baseline
    pH_H <- pL
    qH_H <- qL
    
    delta_calculated <- pL - pL_H
    d_calculated <- qL - qH_L
    
    if (is.null(u)) {
      if (d_calculated == 0) {
        stop("d cannot be zero for automatic utility calculation")
      }
      r <- delta_calculated / d_calculated
      u <- calc_utility(r, eta)
    }
  }
  
  # ===== Mode 3: Full direct =====
  if (full_direct) {
    mode_name <- "full-direct"
    if (is.null(pL_L) || is.null(qL_L) || is.null(pH_L) || is.null(qH_L) ||
        is.null(pL_H) || is.null(qL_H) || is.null(pH_H) || is.null(qH_H)) {
      stop("Mode 3 requires all 8 probabilities: pL_L, qL_L, pH_L, qH_L, pL_H, qL_H, pH_H, qH_H")
    }
    
    # Validate all 8 probability parameters
    if (!is.numeric(pL_L) || pL_L <= 0 || pL_L >= 1) {
      stop("pL_L must be between 0 and 1")
    }
    if (!is.numeric(qL_L) || qL_L <= 0 || qL_L >= 1) {
      stop("qL_L must be between 0 and 1")
    }
    if (!is.numeric(pH_L) || pH_L <= 0 || pH_L >= 1) {
      stop("pH_L must be between 0 and 1")
    }
    if (!is.numeric(qH_L) || qH_L <= 0 || qH_L >= 1) {
      stop("qH_L must be between 0 and 1")
    }
    if (!is.numeric(pL_H) || pL_H <= 0 || pL_H >= 1) {
      stop("pL_H must be between 0 and 1")
    }
    if (!is.numeric(qL_H) || qL_H <= 0 || qL_H >= 1) {
      stop("qL_H must be between 0 and 1")
    }
    if (!is.numeric(pH_H) || pH_H <= 0 || pH_H >= 1) {
      stop("pH_H must be between 0 and 1")
    }
    if (!is.numeric(qH_H) || qH_H <= 0 || qH_H >= 1) {
      stop("qH_H must be between 0 and 1")
    }
    
    delta_calculated <- mean(c(pH_L - pL_L, pH_H - pL_H))
    d_calculated <- mean(c(qL_L - qH_L, qL_H - qH_H))
    
    if (is.null(u)) {
      stop("Mode 3 requires utility scores 'u' to be provided")
    }
  }
  
  if (!is.numeric(u) || length(u) != 4) {
    stop("u must be a numeric vector of length 4")
  }
  
  # Rest of the function remains the same...
  # Calculate probabilities and moments
  pi_L_SL <- calc_pi(pL_L, qL_L, phi)
  pi_H_SL <- calc_pi(pH_L, qH_L, phi)
  pi_L_SH <- calc_pi(pL_H, qL_H, phi)
  pi_H_SH <- calc_pi(pH_H, qH_H, phi)
  
  mom_L_L <- calc_utility_moments(pi_L_SL, u)
  mom_H_L <- calc_utility_moments(pi_H_SL, u)
  mom_L_H <- calc_utility_moments(pi_L_SH, u)
  mom_H_H <- calc_utility_moments(pi_H_SH, u)
  
  delta_mu_L <- mom_H_L$mu - mom_L_L$mu
  v_L <- mom_H_L$sigma2 + mom_L_L$sigma2
  delta_mu_H <- mom_H_H$mu - mom_L_H$mu
  v_H <- mom_H_H$sigma2 + mom_L_H$sigma2
  
  if (delta_mu_L >= 0) warning("Scenario L: high dose not inferior")
  if (delta_mu_H <= 0) warning("Scenario H: high dose not superior")
  if (delta_mu_H - delta_mu_L <= 0) stop("Utility difference not positive")
  if (!is.null(lambda_u) &&
      (lambda_u <= delta_mu_L || lambda_u >= delta_mu_H)) {
    stop(sprintf(paste0("lambda_u = %g must lie strictly between the mean ",
                        "utility differences of Scenario L (%.4f) and ",
                        "Scenario H (%.4f)."),
                 lambda_u, delta_mu_L, delta_mu_H))
  }
  # Approximate starting point
  if (verbose) cat("Step 1: approximate n ...\n")
  zL <- qnorm(alpha_L)
  zH <- qnorm(1 - alpha_H)
  n_cont <- ((zL * sqrt(v_L) - zH * sqrt(v_H)) / (delta_mu_H - delta_mu_L))^2
  n_approx <- ceiling(n_cont)
  lambda_approx <- delta_mu_H + zH * sqrt(v_H / n_approx)
  # PCS is not monotone in n on the lattice, so the search starts at n_min
  # rather than just below the approximate n.
  min_search <- as.integer(n_min)
  if (!is.null(buffer)) min_search <- max(min_search, n_approx - buffer)
  if (min_search > max_n) {
    stop(sprintf("The search range [%d, %d] is empty. Increase max_n.",
                 min_search, max_n))
  }
  
  if (verbose) {
    cat(sprintf("  approx n = %d, lambda = %.6f\n", n_approx, lambda_approx))
    cat(sprintf("Step 2: exact search [%d,%d] (method=%s)\n", 
                min_search, max_n, diff_method))
  }
  
  # Special case: ROSE design
  if (sum(u == c(1, 1, 0, 0)) == 4) den <- 1
  
  # The scores must lie on an integer lattice; (1, 0.48, 0.32, 0), from an
  # interaction, needs den = 100.
  den_used <- .lattice_den(u, den)
  if (is.na(den_used)) {
    stop("u * den is not integral for any den up to 1000, so the exact ",
         "calculation cannot use an integer lattice. Round the utility scores, ",
         "e.g. u = round(u, 2).")
  }
  den <- den_used
  
  u_int <- round(u * den)
  found <- FALSE
  n_tested <- 0
  
  for (n in min_search:max_n) {
    n_tested <- n_tested + 1
    if (verbose && (n_tested %% 5 == 0 || n == min_search)) {
      cat(sprintf("  testing n = %d ...\n", n))
    }
    
    max_S <- n * max(u_int)
    
    # Exact CDFs of the difference S_H - S_L under each scenario
    cdf_SL <- .cdf_diff(pi_L_SL, pi_H_SL, u_int, n, method = diff_method)
    cdf_SH <- .cdf_diff(pi_L_SH, pi_H_SH, u_int, n, method = diff_method)
    offset <- max_S + 1
    
    if (is.null(lambda_u)) {
      # Feasible integer cut points c satisfy P(D <= c | S_L) >= alpha_L and
      # P(D > c | S_H) >= alpha_H; they form the interval [q_SL_int, q_SH_int].
      ok_L <- which(cdf_SL >= alpha_L)
      ok_H <- which(cdf_SH <= 1 - alpha_H)
      if (length(ok_L) == 0 || length(ok_H) == 0) next
      q_SL_int <- min(ok_L) - offset
      q_SH_int <- max(ok_H) - offset
      feasible <- q_SL_int <= q_SH_int
      if (feasible) lambda_int <- round((q_SL_int + q_SH_int) / 2)
    } else {
      # Fixed threshold: Dose H is selected when D > lambda_u * den * n.
      lambda_int <- floor(lambda_u * den * n + 1e-9)
      lambda_int <- min(max(lambda_int, -max_S - 1), max_S)
      pcs_L_n <- if (lambda_int < -max_S) 0 else cdf_SL[lambda_int + offset]
      pcs_H_n <- if (lambda_int < -max_S) 1 else 1 - cdf_SH[lambda_int + offset]
      feasible <- pcs_L_n >= alpha_L && pcs_H_n >= alpha_H
    }
    
    if (feasible) {
      found <- TRUE
      n_final <- n
      if (is.null(lambda_u)) {
        threshold <- "searched"
        lambda_out <- lambda_int / (den * n)
        pcs_L <- cdf_SL[lambda_int + offset]
        pcs_H <- 1 - cdf_SH[lambda_int + offset]
      } else {
        threshold <- "fixed"
        lambda_out <- lambda_u
        pcs_L <- pcs_L_n
        pcs_H <- pcs_H_n
      }
      
      if (verbose) {
        cat(sprintf("  SOLUTION: n = %d, lambda = %.6f\n", n, lambda_out))
        cat(sprintf("    PCS_L = %.4f (target %.2f)\n", pcs_L, alpha_L))
        cat(sprintf("    PCS_H = %.4f (target %.2f)\n", pcs_H, alpha_H))
      }
      break
    }
  }
  
  if (!found) {
    stop(sprintf("No solution in [%d,%d]. Increase max_n.", min_search, max_n))
  }
  
  result <- list(
    n = n_final,
    lambda_u = lambda_out,
    threshold = threshold,
    PCS_L = unname(pcs_L),
    PCS_H = unname(pcs_H),
    scenario_L = list(
      delta_mu = delta_mu_L, v = v_L,
      pL = pL_L, qL = qL_L, pH = pH_L, qH = qH_L,
      pi_L = pi_L_SL, pi_H = pi_H_SL
    ),
    scenario_H = list(
      delta_mu = delta_mu_H, v = v_H,
      pL = pL_H, qL = qL_H, pH = pH_H, qH = qH_H,
      pi_L = pi_L_SH, pi_H = pi_H_SH
    ),
    utility = u,
    r = r,
    eta = if (is.na(r)) u[1] - u[2] - u[3] + u[4] else eta,
    delta = delta_calculated,
    d = d_calculated,
    method = sprintf("exact_%s", diff_method),
    inputs = list(
      mode = mode_name, phi = phi, eta = eta,
      lambda_u = lambda_u,
      alpha_L = alpha_L, alpha_H = alpha_H,
      pL = pL, qL = qL, delta = delta, d = d,
      pL_L = pL_L, qL_L = qL_L, pH_L = pH_L, qH_L = qH_L,
      pL_H = pL_H, qL_H = qL_H, pH_H = pH_H, qH_H = qH_H,
      max_n = max_n, n_min = n_min, buffer = buffer, den = den,
      diff_method = diff_method
    ),
    search_info = list(
      n_approx = n_approx,
      lambda_u_approx = lambda_approx,
      n_continuous = n_cont,
      min_search = min_search,
      max_search = max_n,
      n_tested = n_tested,
      algorithm = sprintf("DP + %s convolution", diff_method),
      den = den
    )
  )
  
  class(result) <- c("dose_design_exact", "dose_design", "list")
  return(result)
}
