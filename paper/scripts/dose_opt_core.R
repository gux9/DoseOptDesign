# =============================================================================
# dose_opt_core.R
#
# Shared engine for the scripts that reproduce the tables and figures of
#   "A Utility Score Framework for Dose Optimization Studies with Binary
#    Efficacy-Safety Endpoints: Sample Size Determination and Bias
#    Characterization"  (Gu, Xu, Xu, Yuan)
#
# Every table script in this directory loads THIS file first, before it does
# anything else, so that the whole of the arithmetic behind a table is visible
# in one place.  Nothing here reads a file, writes a file, sets a seed or
# prints anything on load: sourcing it only defines functions.
#
# Dependencies: base R and the `stats` package only.  No contributed packages,
# no compiled code.  (scripts/table08_type1_tte.R additionally uses `survival`
# for the log-rank and Cox tests; that is the only exception in the directory
# and it is declared at the top of that script.)
#
# Equation, table and section numbers in the comments refer to the paper.  Where
# an implementation choice is not forced by the equations -- the integer
# lattice, the tie convention at the selection threshold, the search window for
# the exact sample size -- the choice is stated explicitly, because those are
# the places where an independent re-implementation can silently disagree.
#
# The functions here were written from the paper, and were then checked
# against the R package DoseOptDesign (the authors' implementation) on the
# published designs.  Where the two agree, the table scripts say so.
# =============================================================================

DOSE_OPT_CORE_VERSION <- "1.1.0 (2026-11-23)"


# -----------------------------------------------------------------------------
# 1.  OUTCOME PROBABILITIES AND UTILITY MOMENTS
# -----------------------------------------------------------------------------

#' Fréchet-Hoeffding bounds on the efficacy-safety correlation.  Eq. (15).
#'
#' @param p response rate  Pr(X = 1)
#' @param q no-AE rate     Pr(Y = 1)
#' @return named vector c(phi_min, phi_max)
phi_bounds <- function(p, q) {
  s <- sqrt(p * (1 - p) * q * (1 - q))
  c(phi_min = (max(0, p + q - 1) - p * q) / s,
    phi_max = (min(p, q)          - p * q) / s)
}


#' Outcome probability vector pi = (pi_1, pi_2, pi_3, pi_4).  Eq. (14).
#'
#' Ordering follows Table 1 of the paper:
#'   1 = (X=1, Y=1) response, no AE      3 = (X=0, Y=1) no response, no AE
#'   2 = (X=1, Y=0) response, AE         4 = (X=0, Y=0) no response, AE
#'
#' The same ordering is used for the utility vector u and for the efficacy
#' indicator x = (1, 1, 0, 0) throughout: permuting the outcomes would require
#' the same permutation of pi, u and x.
calc_pi <- function(p, q, phi) {
  stopifnot(p > 0, p < 1, q > 0, q < 1, phi >= -1, phi <= 1)
  s   <- sqrt(p * (1 - p) * q * (1 - q))
  pi1 <- p * q + phi * s
  pi  <- c(pi1, p - pi1, q - pi1, 1 - p - q + pi1)
  if (any(pi < -1e-12)) {
    b <- phi_bounds(p, q)
    stop(sprintf(paste0("phi = %.4f is outside the attainable range ",
                        "[%.4f, %.4f] at p = %.3f, q = %.3f (Eq. 15)."),
                 phi, b[1], b[2], p, q))
  }
  pmax(pi, 0)
}


#' Margin-based utility scores from the trade-off ratio r = delta / d.  Eq. (10).
#'
#' u = (1, 1/(1+r), r/(1+r), 0).  r > 1 gives u_3 > u_2 (Section 2.3.2); no
#' result used in this directory depends on the order of u_2 and u_3.
calc_utility <- function(r) {
  stopifnot(r > 0)
  c(1, 1 / (1 + r), r / (1 + r), 0)
}


#' Mean and variance of the per-patient utility score U.  Eq. (16).
utility_moments <- function(pi, u) {
  mu     <- sum(u * pi)
  sigma2 <- sum(u^2 * pi) - mu^2
  list(mu = mu, sigma2 = max(sigma2, 0))
}


#' Cov(X, U) with X the efficacy indicator, as defined after Eq. (30).
#'
#' Cov(X, U) = sum_k x_k u_k pi_k - p * mu, with x = (1, 1, 0, 0).
cov_XU <- function(pi, u) {
  x  <- c(1, 1, 0, 0)
  p  <- sum(x * pi)
  mu <- sum(u * pi)
  sum(x * u * pi) - p * mu
}


#' The two sample size scenarios of Table 2.
#'
#'   Scenario S_L :  Dose L = (p, q),        Dose H = (p, q - d)
#'   Scenario S_H :  Dose L = (p - delta, q), Dose H = (p, q)
#'
#' Returns the four outcome vectors, the two mean utility differences
#' Delta mu(S) = mu_H(S) - mu_L(S), and v(S) = sigma_H^2(S) + sigma_L^2(S).
scenario_moments <- function(p, q, delta, d, phi, u) {
  pi_L_SL <- calc_pi(p,         q,     phi)
  pi_H_SL <- calc_pi(p,         q - d, phi)
  pi_L_SH <- calc_pi(p - delta, q,     phi)
  pi_H_SH <- calc_pi(p,         q,     phi)

  m_L_SL <- utility_moments(pi_L_SL, u); m_H_SL <- utility_moments(pi_H_SL, u)
  m_L_SH <- utility_moments(pi_L_SH, u); m_H_SH <- utility_moments(pi_H_SH, u)

  list(pi_L_SL = pi_L_SL, pi_H_SL = pi_H_SL,
       pi_L_SH = pi_L_SH, pi_H_SH = pi_H_SH,
       dmu_L = m_H_SL$mu - m_L_SL$mu,
       v_L   = m_H_SL$sigma2 + m_L_SL$sigma2,
       dmu_H = m_H_SH$mu - m_L_SH$mu,
       v_H   = m_H_SH$sigma2 + m_L_SH$sigma2)
}


#' The same two scenarios for a ROSE design, where U = X identically.
#'
#' With u = (1, 1, 0, 0) the utility score is the response indicator, so the
#' outcome vector may be written (p, 0, 1 - p, 0) and the safety endpoint drops
#' out.  Supplementary Section S2.
scenario_moments_rose <- function(p, delta) {
  list(pi_L_SL = c(p,         0, 1 - p,         0),
       pi_H_SL = c(p,         0, 1 - p,         0),
       pi_L_SH = c(p - delta, 0, 1 - p + delta, 0),
       pi_H_SH = c(p,         0, 1 - p,         0),
       dmu_L = 0,
       v_L   = 2 * p * (1 - p),
       dmu_H = delta,
       v_H   = p * (1 - p) + (p - delta) * (1 - p + delta))
}


# -----------------------------------------------------------------------------
# 2.  APPROXIMATE SAMPLE SIZE  (normal approximation, Eqs. 24-25)
# -----------------------------------------------------------------------------

#' Jointly optimal n and threshold from the normal approximation.
#'
#'   n            = ceiling( [ (z_{alpha_L} sqrt(v_L) + z_{alpha_H} sqrt(v_H))
#'                             / (dmu_H - dmu_L) ]^2 )                Eq. (24)
#'   lambda_u^*   = dmu_H + z_{1-alpha_H} sqrt(v_H / n)               Eq. (25)
#'
#' with z_{alpha_H} = -z_{1-alpha_H}.  The ceiling is applied to n BEFORE
#' lambda_u^* is computed, as in Section 3.3.2; this makes lambda_u^*
#' slightly conservative rather than exactly at the intersection.
#'
#' PCS_L and PCS_H returned here are the NOMINAL normal-approximation values.
#' They equal the targets by construction (n and lambda were solved from these
#' same equations) and are not what the design attains -- use attained_pcs()
#' for that.  Table 4 reports the attained values.
design_approx <- function(sm, alpha_L, alpha_H) {
  z_L <- qnorm(alpha_L)          #  > 0 for alpha_L > 0.5
  z_H <- qnorm(1 - alpha_H)      #  < 0 for alpha_H > 0.5
  n_cont <- ((z_L * sqrt(sm$v_L) - z_H * sqrt(sm$v_H)) /
               (sm$dmu_H - sm$dmu_L))^2
  n <- ceiling(n_cont)
  lambda_u <- sm$dmu_H + z_H * sqrt(sm$v_H / n)
  list(n = n, n_continuous = n_cont, lambda_u = lambda_u,
       PCS_L_nominal = pnorm((lambda_u - sm$dmu_L) / sqrt(sm$v_L / n)),
       PCS_H_nominal = 1 - pnorm((lambda_u - sm$dmu_H) / sqrt(sm$v_H / n)))
}


# -----------------------------------------------------------------------------
# 3.  EXACT MULTINOMIAL MACHINERY  (Eqs. 26-28)
# -----------------------------------------------------------------------------
#
# The exact calculations put the utility scores on an integer lattice.  With
# den = 10 and u = (1, 0.6, 0.4, 0) the lattice values are u_int = (10, 6, 4, 0)
# and the total utility of an arm, S = sum_i u_int(category_i), is an integer in
# 0 .. n * max(u_int).  Ubar_H - Ubar_L = (S_H - S_L) / (den * n), so every
# comparison against lambda_u can be done in integer arithmetic and no rounding
# error enters the probabilities.
#
# den must be large enough that u * den is integral.  The scripts check this.

#' Exact PMF of S = sum of integer utilities over n multinomial draws.
#'
#' Dynamic programming: n convolutions with the single-draw distribution.
#' Returns a vector of length n * max(u_int) + 1 with element k+1 = P(S = k).
pmf_S <- function(pi, u_int, n) {
  stopifnot(length(pi) == 4, length(u_int) == 4, n >= 1)
  max_S <- n * max(u_int)
  pmf   <- c(1, numeric(max_S))
  for (i in seq_len(n)) {
    new <- numeric(max_S + 1L)
    for (j in 1:4) {
      if (pi[j] == 0) next
      s <- u_int[j]
      if (s == 0L) {
        new <- new + pi[j] * pmf
      } else {
        idx <- (s + 1L):(max_S + 1L)
        new[idx] <- new[idx] + pi[j] * pmf[seq_len(max_S + 1L - s)]
      }
    }
    pmf <- new
  }
  pmf
}


#' Exact PMF of the difference D = S_H - S_L for independent arms.
#'
#'   P(D = d) = sum_l P(S_L = l) P(S_H = l + d),   d = -max_S .. max_S
#'
#' Returned as a vector of length 2*max_S + 1 whose element (d + max_S + 1)
#' is P(D = d).  This is a plain cross-correlation, done as max_S + 1
#' vectorised updates.  No FFT, so no round-off beyond double precision --
#' the paper's numbers are quoted to 3-4 decimals and an FFT convolution
#' can move the last of those.
pmf_diff <- function(pmf_L, pmf_H) {
  stopifnot(length(pmf_L) == length(pmf_H))
  max_S <- length(pmf_L) - 1L
  out   <- numeric(2L * max_S + 1L)
  for (i in which(pmf_L > 0)) {
    l   <- i - 1L
    pos <- (0L:max_S) - l + max_S + 1L
    out[pos] <- out[pos] + pmf_L[i] * pmf_H
  }
  out
}


#' Exact attained PCS of a given design (n, lambda_u).
#'
#'   PCS_L = P(Ubar_H - Ubar_L <= lambda_u | S_L)          Eq. (26)
#'   PCS_H = P(Ubar_H - Ubar_L >  lambda_u | S_H)          Eq. (27)
#'
#' Tie convention: the selection rule (Eq. 12) selects H on a STRICT excess, so
#' a realised difference exactly equal to lambda_u selects L.  On the integer
#' lattice this makes the cut point floor(lambda_u * den * n), and the +1e-9
#' guards a lambda_u that should be an exact lattice point but is stored as
#' 0.09999999999.  This convention matters at small n: the approximate designs
#' of Table 4 with delta = d have lambda_u^* ~ 0.003 sitting inside the first
#' lattice cell, which is why they behave as if lambda_u = 0.
attained_pcs <- function(pi_L_SL, pi_H_SL, pi_L_SH, pi_H_SH, u, n, lambda_u,
                         den = 10) {
  n     <- as.integer(n)
  u_int <- round(u * den)
  if (max(abs(u * den - u_int)) > 1e-9)
    stop("u * den is not integral; increase den.")

  max_S <- n * max(u_int)
  cdf_SL <- cumsum(pmf_diff(pmf_S(pi_L_SL, u_int, n), pmf_S(pi_H_SL, u_int, n)))
  cdf_SH <- cumsum(pmf_diff(pmf_S(pi_L_SH, u_int, n), pmf_S(pi_H_SH, u_int, n)))

  lambda_int <- floor(lambda_u * den * n + 1e-9)
  if (lambda_int <  -max_S) return(list(PCS_L = 0, PCS_H = 1))
  if (lambda_int >=  max_S) return(list(PCS_L = 1, PCS_H = 0))

  idx <- lambda_int + max_S + 1L
  list(PCS_L = unname(cdf_SL[idx]), PCS_H = unname(1 - cdf_SH[idx]))
}


#' Minimal exact sample size and its threshold.  Eq. (28).
#'
#' For each candidate n the exact distribution of the lattice difference
#' D = S_H - S_L is computed under both scenarios, and the pair of constraints
#'
#'     P(D <= c | S_L) >= alpha_L     and     P(D >  c | S_H) >= alpha_H
#'
#' is feasible in the integer cut point c iff
#'
#'     q_L := min{ c : cdf_L(c) >= alpha_L }  <=  max{ c : cdf_H(c) <= 1-alpha_H } =: q_H.
#'
#' When feasible the midpoint c = round((q_L + q_H)/2) is taken, giving
#' lambda_u = c / (den * n).  The search runs upward from n_min and stops at the
#' first feasible n, so the n returned is the minimal one over the searched
#' range.  n_min defaults to 2 rather than to a window around the approximate
#' n: PCS is not monotone in n on a lattice, so starting the search just below
#' the normal-approximation answer assumes what it is trying to establish.
design_exact <- function(sm, alpha_L, alpha_H, u, den = 10,
                         n_min = 2L, n_max = 500L) {
  u_int <- round(u * den)
  if (max(abs(u * den - u_int)) > 1e-9)
    stop("u * den is not integral; increase den.")

  for (n in seq.int(n_min, n_max)) {
    max_S  <- n * max(u_int)
    offset <- max_S + 1L
    cdf_L  <- cumsum(pmf_diff(pmf_S(sm$pi_L_SL, u_int, n),
                              pmf_S(sm$pi_H_SL, u_int, n)))
    cdf_H  <- cumsum(pmf_diff(pmf_S(sm$pi_L_SH, u_int, n),
                              pmf_S(sm$pi_H_SH, u_int, n)))

    ok_L <- which(cdf_L >= alpha_L)
    ok_H <- which(cdf_H <= 1 - alpha_H)
    if (!length(ok_L) || !length(ok_H)) next
    q_L <- min(ok_L) - offset
    q_H <- max(ok_H) - offset

    if (q_L <= q_H) {
      c_int <- round((q_L + q_H) / 2)
      return(list(n = n,
                  lambda_u = c_int / (den * n),
                  lambda_int = c_int,
                  PCS_L = unname(cdf_L[c_int + offset]),
                  PCS_H = unname(1 - cdf_H[c_int + offset]),
                  cut_range = c(q_L, q_H)))
    }
  }
  stop(sprintf("no feasible n in [%d, %d]", n_min, n_max))
}


# -----------------------------------------------------------------------------
# 4.  SELECTION-INDUCED BIAS AND TYPE I ERROR  (Eqs. 30-46)
# -----------------------------------------------------------------------------

#' Selection-induced bias of the response rate of the selected dose.
#'
#'   Bias = Cov(X,U) / (sigma_U sqrt(n_1)) * (1/sqrt(pi)) *
#'                exp( -lambda_u^2 n_1 / (4 sigma_U^2) )              Eq. (30)
#'   Bias_max = sqrt(p(1-p) / (n_1 * pi))                             Eq. (31)
#'   Delta p_combined = n_1/(n_1+n_2) * Bias                          Eq. (35)
#'
#' `pi` in the denominators is the constant 3.14159..., which is why the
#' outcome vector is called `pv` here.
#'
#' Bias_max is deliberately evaluated at lambda_u = 0 whatever `lambda_u` is
#' passed, per Proposition 1(c) and the paragraph after Eq. (31): within H_0
#' both doses can sit at p_0 with mean utilities differing by exactly lambda_u
#' through the safety endpoint, which removes the exponential attenuation.  A
#' bound that keeps the attenuation is a bound for one fixed design, not over
#' H_0, and confirmatory planning needs the latter.
analytical_bias <- function(p, q, phi, u, n1, n2, lambda_u = 0) {
  pv     <- calc_pi(p, q, phi)
  m      <- utility_moments(pv, u)
  sigma  <- sqrt(m$sigma2)
  cXU    <- cov_XU(pv, u)
  w1     <- n1 / (n1 + n2)

  atten  <- exp(-(lambda_u^2 * n1) / (4 * m$sigma2))
  b1     <- cXU / (sigma * sqrt(n1)) / sqrt(base::pi) * atten   # Eq. (30)
  bmax1  <- sqrt(p * (1 - p)) / sqrt(n1 * base::pi)             # Eq. (31), lambda_u = 0

  list(bias_stage1        = b1,
       bias_combined      = w1 * b1,
       bias_max_stage1    = bmax1,
       bias_max_combined  = w1 * bmax1,
       cov_XU = cXU, sigma_U = sigma, mu_U = m$mu, pi = pv,
       attenuation = atten, w1 = w1)
}


#' Critical value of the one-sided exact binomial test of H0: p <= p0.
#'
#' Returns the smallest integer k_c with P(R > k_c | n, p0) <= alpha, so the
#' test rejects on R > k_c, as in DoseOptDesign::calc_analytical_type1_error().
binom_crit <- function(n, p0, alpha = 0.025) {
  tail <- pbinom(0:n, size = n, prob = p0, lower.tail = FALSE)  # tail[k+1] = P(R > k)
  min(which(tail <= alpha)) - 1L
}


#' Inflated Type I error of the pooled confirmatory tests.  Eqs. (38), (45).
#'
#'   Z-test:    1 - Phi( z_{1-alpha} - Delta p_combined / SE_0 ),
#'              SE_0 = sqrt( p0 (1-p0) / (n1 + n2) )
#'   Binomial:  1 - F_{n1+n2, p0 + Delta p_combined}( k_c )
analytical_type1 <- function(p0, bias_combined, n_total, alpha = 0.025) {
  se0  <- sqrt(p0 * (1 - p0) / n_total)
  k_c  <- binom_crit(n_total, p0, alpha)
  list(z    = 1 - pnorm(qnorm(1 - alpha) - bias_combined / se0),
       bin  = pbinom(k_c, size = n_total, prob = p0 + bias_combined,
                     lower.tail = FALSE),
       k_c  = k_c, se0 = se0)
}


# -----------------------------------------------------------------------------
# NOTE ON DATA GENERATION
# -----------------------------------------------------------------------------
#
# There is deliberately no simulator here.  The two Monte Carlo engines have
# genuinely different needs -- the binary one draws outcome COUNTS per arm and
# never materialises a patient, the TTE one has to keep per-patient survival
# times for the Cox fit -- so each defines its own generator, next to the code
# that consumes it:
#
#   null_case_simulation.R   binary outcomes (Tables 6-8, S4 and S6; Figure 4)
#   tte_simulation.R         with survival times (Tables 8, S3 and S4; Figure 4)
#
# Both follow Section 5.1.1: efficacy first, then safety conditional on it
# using P(Y=1 | X=x) from Eq. (14), which holds the marginals (p, q) and the
# correlation phi exactly.


# -----------------------------------------------------------------------------
# PARALLEL MAP  (used by the time-to-event scripts and the PCS simulation)
# -----------------------------------------------------------------------------

#' Number of worker processes: DOSEOPT_CORES if set, else all physical cores
#' but one.
doseopt_cores <- function() {
  v <- Sys.getenv("DOSEOPT_CORES")
  if (nzchar(v)) {
    n <- suppressWarnings(as.integer(v))
  } else {
    n <- parallel::detectCores(logical = FALSE)
    if (is.na(n)) n <- parallel::detectCores()
    n <- if (is.na(n)) 1L else n - 1L
  }
  if (is.na(n) || n < 1L) 1L else n
}

#' lapply() on several cores.  Every task sets its own seed, so the result is
#' identical to lapply() whatever the number of cores.
#'
#' macOS and Linux fork the running process (mclapply).  Windows cannot fork:
#' there a socket cluster is started, each worker sources the files in
#' `sources` (in order) and receives the objects named in `export` from
#' `envir`.  A FUN created inside a function carries its local variables with
#' it, so it needs only `sources`.  DOSEOPT_PSOCK=1 forces the socket cluster
#' on any system, which is how the Windows path is tested.
par_lapply <- function(X, FUN, sources = character(0), export = character(0),
                       envir = parent.frame(), cores = doseopt_cores()) {
  cores <- min(cores, length(X))
  if (cores <= 1L) return(lapply(X, FUN))
  if (.Platform$OS.type == "windows" || nzchar(Sys.getenv("DOSEOPT_PSOCK"))) {
    cl <- parallel::makeCluster(cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterCall(cl, function(files) {
      for (f in files) source(f, local = globalenv())
      NULL
    }, sources)
    if (length(export)) parallel::clusterExport(cl, export, envir = envir)
    out <- parallel::parLapplyLB(cl, X, FUN)
  } else {
    out <- parallel::mclapply(X, FUN, mc.cores = cores, mc.preschedule = FALSE)
  }
  bad <- vapply(out, function(o) is.null(o) || inherits(o, "try-error"), logical(1))
  if (any(bad))
    stop(sprintf("par_lapply: %d of %d tasks failed; first: %s", sum(bad),
                 length(out), paste(format(out[[which(bad)[1]]]), collapse = " ")))
  out
}
