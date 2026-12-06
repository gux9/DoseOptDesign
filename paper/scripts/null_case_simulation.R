# =============================================================================
# null_case_simulation.R
#
# The Monte Carlo engine shared by
#   scripts/table06_selection_bias.R   (Table 6, \label{tab:bias_results})
#   scripts/table07_type1_binary.R     (Table 7, \label{tab:type1_results})
# and also used by table09_test_summary.R, table10_tte_summary.R,
# fig_type1_fraction.R and tableS7_margin_scores.R.
#
# Both tables come from ONE simulation -- the same replications produce the
# bias columns of Table 6 and the Type I error columns of Table 7 -- so the
# engine lives here and each table script loads it up front, after
# dose_opt_core.R.  Loading it has no side effects: it only defines functions.
#
# Requires dose_opt_core.R to have been sourced first (for calc_pi,
# utility_moments, cov_XU, binom_crit).
#
# -----------------------------------------------------------------------------
# WHAT IS SIMULATED  (Section 5.1 of the paper)
#
# Stage 1: n_1 patients on each of Dose L and Dose H, under the null
#          p_L = p_H = p, q_L = q_H = q, phi_L = phi_H = phi.
#          Dose H is selected when Ubar_H - Ubar_L > lambda_u  (Eq. 12).
# Stage 2: n_2 further patients on the selected dose.
# Pooled:  phat_combined = (n_1 phat_selected + n_2 phat_2) / (n_1 + n_2),
#          tested against H_0: p <= p_0 with p_0 = p, one-sided alpha.
#
# -----------------------------------------------------------------------------
# WHY THE PATIENTS ARE NEVER MATERIALISED
#
# Everything either table reports is a function of the four outcome counts per
# arm, so the simulation draws the counts directly instead of n_1 individual
# patients.  The draw follows the manuscript's own two-step construction
# (Section 5.1.1): efficacy first, then safety conditional on efficacy.
#
#   n_X   ~ Binomial(n_1, p)                    responders
#   n_11  ~ Binomial(n_X, P(Y=1 | X=1))         of whom no AE
#   n_01  ~ Binomial(n_1 - n_X, P(Y=1 | X=0))   non-responders with no AE
#
# with P(Y=1 | X=x) taken from Eq. (14).  This is exactly the multinomial with
# probability vector pi, factorised so that it can be drawn with three
# vectorised rbinom() calls per arm rather than n_1 * nsim Bernoulli draws.
# It reproduces the marginals (p, q) and the correlation phi exactly, and it is
# what makes 10^6 replications per scenario cheap enough to run here.
#
# -----------------------------------------------------------------------------
# THE TWO PLUG-IN VARIANTS  (Supplementary Section S4)
#
# The Est and Est_max columns of Tables 6 and 7 are SELECTED-ARM plug-ins: the
# design formulas are evaluated at phat, qhat, phihat from the Stage-1 data of
# the arm that happened to be selected, and then averaged over replications.
# They are not the deterministic design-value plug-ins.  Both are returned
# here, separately, because the difference is systematic (~2%) rather than
# random.
#
# Note that the empirical outcome proportions ARE calc_pi(phat, qhat, phihat):
# substituting the sample correlation into Eq. (14) returns n_11/n_1 exactly.
# The plug-ins below therefore use the empirical proportions directly, which
# is the same quantity with no risk of a Frechet violation.
# =============================================================================


#' One null-hypothesis scenario, `nsim` replications.
#'
#' @param p,q,phi   null response rate, no-AE rate, efficacy-safety correlation
#' @param u         utility scores (length 4, Table 1 ordering)
#' @param n1        Stage 1 patients PER ARM
#' @param n2        Stage 2 patients on the selected dose
#' @param lambda_u  selection threshold
#' @param nsim      replications
#' @param seed      RNG seed; set once per scenario so results are reproducible
#' @param chunk     replications per chunk (memory control only; the result
#'                  does not depend on it beyond the RNG stream)
#' @param alpha     one-sided nominal level of the confirmatory tests
#'
#' @return a one-row data.frame; see the assembly at the end for the columns.
simulate_null_binary <- function(p, q, phi, u, n1, n2, lambda_u = 0,
                                 nsim = 1e6, seed = 20260815,
                                 chunk = 2e5, alpha = 0.025) {

  n_total <- n1 + n2
  w1      <- n1 / n_total
  p0      <- p                       # the null the confirmatory trial tests
  se0     <- sqrt(p0 * (1 - p0) / n_total)
  z_crit  <- qnorm(1 - alpha)
  k_c     <- binom_crit(n_total, p0, alpha)   # reject on R > k_c

  pv  <- calc_pi(p, q, phi)
  pY1 <- pv[1] / (pv[1] + pv[2])
  pY0 <- pv[3] / (pv[3] + pv[4])

  set.seed(seed)

  acc <- c(bias_obs = 0, bias_est = 0, bias_max = 0,
           phi_hat_sel = 0, phi_hat_comb = 0,
           p_hat_sel = 0, sel_H = 0,
           t1z_obs = 0, t1b_obs = 0,
           t1z_est = 0, t1b_est = 0, t1z_max = 0, t1b_max = 0)
  done <- 0

  ## Outcome counts for `m` replications of an arm of `n` patients.
  draw_arm <- function(m, n) {
    nX  <- rbinom(m, n, p)
    n11 <- rbinom(m, nX, pY1)
    n01 <- rbinom(m, n - nX, pY0)
    cbind(n11 = n11, n10 = nX - n11, n01 = n01, n00 = n - nX - n01)
  }

  ## Sample efficacy-safety correlation from a matrix of outcome counts.
  phi_of <- function(M, n) {
    ph <- (M[, 1] + M[, 2]) / n
    qh <- (M[, 1] + M[, 3]) / n
    d  <- sqrt(pmax(ph * (1 - ph) * qh * (1 - qh), 0))
    ifelse(d < 1e-12, 0, (M[, 1] / n - ph * qh) / d)
  }

  while (done < nsim) {
    m <- min(chunk, nsim - done)

    A <- draw_arm(m, n1)        # Dose L
    B <- draw_arm(m, n1)        # Dose H

    Ubar_L <- (A %*% u) / n1
    Ubar_H <- (B %*% u) / n1
    take_H <- as.vector(Ubar_H - Ubar_L) > lambda_u

    S <- A
    S[take_H, ] <- B[take_H, ]  # counts of the SELECTED arm

    ## --- Stage 1 estimates on the selected arm ------------------------------
    ph   <- (S[, "n11"] + S[, "n10"]) / n1
    phih <- phi_of(S, n1)

    pihat  <- S / n1                                   # = calc_pi(ph, qh, phih)
    muh    <- as.vector(pihat %*% u)
    s2h    <- pmax(as.vector(pihat %*% (u^2)) - muh^2, 1e-10)
    covh   <- as.vector(pihat %*% (c(1, 1, 0, 0) * u)) - ph * muh

    ## --- Selected-arm plug-ins, Eqs. (30) and (31) --------------------------
    atten    <- exp(-(lambda_u^2 * n1) / (4 * s2h))
    bias_est <- w1 * covh / sqrt(s2h * n1) / sqrt(base::pi) * atten
    ## Eq. (31) carries no attenuation: see Proposition 1(c) and dose_opt_core.R.
    bias_max <- w1 * sqrt(ph * (1 - ph)) / sqrt(n1 * base::pi)

    ## --- Stage 2 and the pooled test ----------------------------------------
    ## Stage 2 enrols on the selected dose, which under the null has the same
    ## outcome distribution as either arm.  The full 2x2 counts are drawn (not
    ## just the responders) so that the pooled Stage 1 + Stage 2 correlation
    ## estimate, phi_hat_combined, is available.
    C2 <- draw_arm(m, n2)
    R1 <- S[, "n11"] + S[, "n10"]
    R2 <- C2[, "n11"] + C2[, "n10"]
    p_comb <- (R1 + R2) / n_total
    phih_comb <- phi_of(S + C2, n_total)

    rej_z <- (p_comb - p0) / se0 > z_crit
    rej_b <- (R1 + R2) > k_c

    ## --- Per-replication plug-in Type I errors, Eqs. (38) and (45) ----------
    t1z_est <- 1 - pnorm(z_crit - bias_est / se0)
    t1z_max <- 1 - pnorm(z_crit - bias_max / se0)
    t1b_est <- pbinom(k_c, n_total, p0 + bias_est, lower.tail = FALSE)
    t1b_max <- pbinom(k_c, n_total, p0 + bias_max, lower.tail = FALSE)

    acc <- acc + c(
      bias_obs  = sum(p_comb - p0),      # p_true_selected = p under the null
      bias_est  = sum(bias_est),
      bias_max  = sum(bias_max),
      phi_hat_sel  = sum(phih),
      phi_hat_comb = sum(phih_comb),
      p_hat_sel = sum(ph),
      sel_H     = sum(take_H),
      t1z_obs   = sum(rej_z),
      t1b_obs   = sum(rej_b),
      t1z_est   = sum(t1z_est),
      t1b_est   = sum(t1b_est),
      t1z_max   = sum(t1z_max),
      t1b_max   = sum(t1b_max))

    done <- done + m
  }

  m <- acc / nsim

  ## --- Deterministic design-value plug-ins (Supplementary Section S4) ------
  dv  <- analytical_bias(p, q, phi, u, n1, n2, lambda_u)
  t1d <- analytical_type1(p0, dv$bias_combined,     n_total, alpha)
  t1m <- analytical_type1(p0, dv$bias_max_combined, n_total, alpha)

  data.frame(
    p = p, q = q, phi = phi, n1 = n1, n2 = n2, n_total = n_total,
    lambda_u = lambda_u, nsim = nsim,

    # ---- Table 6 columns -------------------------------------------------
    bias_observed     = unname(m["bias_obs"]),
    bias_est          = unname(m["bias_est"]),      # selected-arm, Eq. (30)
    bias_est_max      = unname(m["bias_max"]),      # selected-arm, Eq. (31)
    phi_hat_selected  = unname(m["phi_hat_sel"]),   # selected arm, Stage 1 only
    phi_hat_combined  = unname(m["phi_hat_comb"]),  # pooled Stage 1 + Stage 2

    # ---- Table 7 columns -------------------------------------------------
    type1_z_observed  = unname(m["t1z_obs"]),
    type1_z_est       = unname(m["t1z_est"]),
    type1_z_est_max   = unname(m["t1z_max"]),
    type1_bin_observed = unname(m["t1b_obs"]),
    type1_bin_est     = unname(m["t1b_est"]),
    type1_bin_est_max = unname(m["t1b_max"]),

    # ---- design-value plug-ins (deterministic, Supplementary S4) ---------
    bias_design       = dv$bias_combined,
    bias_design_max   = dv$bias_max_combined,
    type1_z_design    = t1d$z,
    type1_bin_design  = t1d$bin,
    type1_z_design_max = t1m$z,
    type1_bin_design_max = t1m$bin,

    # ---- diagnostics ------------------------------------------------------
    p_hat_selected    = unname(m["p_hat_sel"]),
    prop_selected_H   = unname(m["sel_H"]),
    k_c               = k_c,
    se0               = se0,
    cov_XU            = dv$cov_XU,
    sigma_U           = dv$sigma_U,
    # Monte Carlo standard errors of the two observed rates
    mcse_type1_z      = sqrt(m["t1z_obs"] * (1 - m["t1z_obs"]) / nsim),
    mcse_type1_bin    = sqrt(m["t1b_obs"] * (1 - m["t1b_obs"]) / nsim),
    row.names = NULL)
}


#' Replications requested by the caller, defaulting to the manuscript's 10^6.
#'
#' Override with the environment variable DOSEOPT_NSIM, e.g.
#'   DOSEOPT_NSIM=50000 Rscript scripts/table06_selection_bias.R
#' for a quick pass.  The published tables use 10^6.
nsim_from_env <- function(default = 1e6) {
  v <- Sys.getenv("DOSEOPT_NSIM")
  if (nzchar(v)) as.numeric(v) else default
}
