# =============================================================================
# appendixA3_least_favorable.R
#
# SUPPORTS: Appendix A.3 of the paper
#           \label{app:least_favorable}
#           Proposition 1 ("Bias over the null hypothesis") and the claim in
#           Section 4 that Eq. (40) bounds the pooled bias -- and hence the
#           plug-in Type I error -- over the whole of H_0 : p <= p_0.
#           The grid varies q_L, q_H and phi as well as the response rates,
#           because they move the prefactor Cov(X,U)/sigma_U.
#
# This is the one script in the directory that does not correspond to a table.
# It is here because Proposition 1 is what licenses evaluating the bounds,
# Eqs. (31), (40), (41) and (46), at lambda_u = 0.
#
# WHAT IS CHECKED
#
#   (a) DECOMPOSITION.  For an arbitrary configuration (p_L, q_L, p_H, q_H),
#       not just the null one, Eq. (A5)
#
#         E[phat_combined] - p_0
#           = (E[p_J] - p_0)
#             + w_1 * (Cov_H(X,U) + Cov_L(X,U)) / (n_1 omega)
#               * phi_density((lambda_u - Delta mu) / omega)
#
#       is compared against Monte Carlo.  This is the substantive claim: the
#       two terms are what parts (b) and (c) then maximise separately.
#
#   (b) FIRST TERM.  E[p_J] - p_0 <= 0 over the null-admissible region
#       max(p_L, p_H) <= p_0, with equality only at p_L = p_H = p_0.
#
#   (c) BOUND.  For every null-admissible configuration and every
#       lambda_u, E[phat_combined] - p_0 <= w_1 sqrt(p_0 (1 - p_0)) /
#       sqrt(n_1 pi), Eq. (40), for p_0 <= 1/2: Cauchy-Schwarz on Cov_j(X,U), phi <= phi(0),
#       and sigma_H + sigma_L <= sqrt(2 (sigma_H^2 + sigma_L^2)).  Checked
#       over a grid that varies p_L, p_H, q_L, q_H, phi and lambda_u.
#
#   (d) PLANNING NULL.  At p_L = p_H = p_0 with equal q and phi and
#       lambda_u = 0 the decomposition is w_1 times Eq. (30).  It lies below
#       the bound and is not the maximum over H_0.
#
#   With the per-arm moments held fixed, the selection term is unimodal in
#   Delta mu with its peak at lambda_u (CHECK c), which is the content of the
#   threshold argument of Section 4.2: a positive threshold does not attenuate the
#   worst case within H_0.
#
# Deterministic parts run instantly; the Monte Carlo part uses 10^6
# replications per configuration.
#   DOSEOPT_NSIM=1000000 Rscript scripts/appendixA3_least_favorable.R
#
#   Rscript scripts/appendixA3_least_favorable.R
# =============================================================================


# --- Load the shared engine up front -----------------------------------------
.this_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  m <- grep("^--file=", a)
  if (length(m)) return(dirname(normalizePath(sub("^--file=", "", a[m[1]]))))
  if (!is.null(sys.frames()[[1]]$ofile))
    return(dirname(normalizePath(sys.frames()[[1]]$ofile)))
  getwd()
}
CORE <- file.path(.this_dir(), "dose_opt_core.R")
source(CORE)
cat("Loaded", basename(CORE), "- version", DOSE_OPT_CORE_VERSION, "\n\n")


# =============================================================================
# DESIGN PARAMETERS
# =============================================================================

P0        <- 0.4                  # the null the confirmatory trial tests
Q_BASE    <- 0.8
PHI       <- 0.0
U_SCORES  <- c(1, 0.8, 0.2, 0)    # as in Tables 6-8
N1        <- 60
N2        <- 140
NSIM      <- {v <- Sys.getenv("DOSEOPT_NSIM"); if (nzchar(v)) as.numeric(v) else 1e6}
SEED0     <- 20260815


# =============================================================================
# THE DECOMPOSITION OF EQ. (A.6)
# =============================================================================

#' Plug-in evaluation of Proposition 1(a) for an arbitrary configuration.
#'
#' @return list with the two terms of Eq. (A5) and their sum.
lfc_decomposition <- function(pL, qL, pH, qH, phi, u, n1, n2, lambda_u, p0) {
  piL <- calc_pi(pL, qL, phi); piH <- calc_pi(pH, qH, phi)
  mL  <- utility_moments(piL, u); mH <- utility_moments(piH, u)
  cL  <- cov_XU(piL, u);          cH <- cov_XU(piH, u)

  dmu   <- mH$mu - mL$mu                       # Delta mu
  omega <- sqrt((mH$sigma2 + mL$sigma2) / n1)  # sd of Dbar
  w1    <- n1 / (n1 + n2)
  t     <- (lambda_u - dmu) / omega

  pr_H  <- 1 - pnorm(t)                        # Pr(Dbar > lambda_u)
  term1 <- pH * pr_H + pL * (1 - pr_H) - p0    # cost of selecting an inferior dose
  term2 <- w1 * (cH + cL) / (n1 * omega) * dnorm(t)   # selection-induced term

  list(term1 = term1, term2 = term2, total = term1 + w1 * 0 + term2,
       E_pJ = pH * pr_H + pL * (1 - pr_H), dmu = dmu, omega = omega,
       pr_H = pr_H, cov_L = cL, cov_H = cH)
}


#' Monte Carlo evaluation of E[phat_combined] - p_0 for the same configuration.
#'
#' Stage 1 draws outcome counts for each arm (see null_case_simulation.R for
#' why counts rather than patients); Stage 2 enrols n2 on the selected dose,
#' whose true response rate is p_L or p_H according to which was chosen.
mc_bias <- function(pL, qL, pH, qH, phi, u, n1, n2, lambda_u, p0,
                    nsim, seed, chunk = 1e5) {
  draw <- function(m, n, p, q) {
    pv  <- calc_pi(p, q, phi)
    nX  <- rbinom(m, n, p)
    n11 <- rbinom(m, nX, pv[1] / (pv[1] + pv[2]))
    n01 <- rbinom(m, n - nX, pv[3] / (pv[3] + pv[4]))
    cbind(n11, n10 = nX - n11, n01 = n01, n00 = n - nX - n01)
  }
  set.seed(seed)
  tot <- 0; done <- 0
  while (done < nsim) {
    m <- min(chunk, nsim - done)
    A <- draw(m, n1, pL, qL)
    B <- draw(m, n1, pH, qH)
    take_H <- as.vector((B %*% u - A %*% u) / n1) > lambda_u
    R1 <- ifelse(take_H, B[, "n11"] + B[, "n10"], A[, "n11"] + A[, "n10"])
    R2 <- rbinom(m, n2, ifelse(take_H, pH, pL))
    tot  <- tot + sum((R1 + R2) / (n1 + n2) - p0)
    done <- done + m
  }
  tot / nsim
}


# =============================================================================
# CHECK (a) -- the decomposition, against Monte Carlo
# =============================================================================

cat("CHECK (a) -- Proposition 1(a), the decomposition of Eq. (A5)\n")
cat("            six configurations, including unequal arms and lambda_u > 0\n\n")

CONFIGS <- data.frame(
  label   = c("null configuration",
              "H truly inferior in efficacy",
              "both below p_0, equal",
              "unequal safety, equal efficacy",
              "null configuration, lambda_u > 0",
              "equal p_0, mean utilities differ by lambda_u"),
  pL      = c(P0,  P0,   0.30, P0,   P0,   P0),
  qL      = c(Q_BASE, Q_BASE, Q_BASE, Q_BASE, Q_BASE, Q_BASE),
  pH      = c(P0,  0.30, 0.30, P0,   P0,   P0),
  qH      = c(Q_BASE, Q_BASE, Q_BASE, 0.65, Q_BASE, NA),
  lambda_u = c(0,  0,    0,    0,    0.02, 0.02),
  stringsAsFactors = FALSE)

## The last configuration is the one the threshold argument of Section 4.2
## relies on: both doses sit at p_0, so the first term is exactly zero, while their
## mean utilities differ by exactly lambda_u through the safety endpoint, which
## returns the density factor to its maximum phi(0).  Solve for the q_H that
## does it: mu = u_2 p + u_3 q by Eq. (17), so Delta mu = u_3 (q_H - q_L), and
## q_H = q_L + lambda_u / u_3.
CONFIGS$qH[6] <- Q_BASE + CONFIGS$lambda_u[6] / U_SCORES[3]

cat(sprintf("%-46s %9s %9s %9s %9s %8s\n",
            "configuration", "term1", "term2", "plug-in", "MC", "diff"))
cat(strrep("-", 96), "\n")
maxdiff <- 0
for (i in seq_len(nrow(CONFIGS))) with(CONFIGS[i, ], {
  d  <- lfc_decomposition(pL, qL, pH, qH, PHI, U_SCORES, N1, N2, lambda_u, P0)
  mc <- mc_bias(pL, qL, pH, qH, PHI, U_SCORES, N1, N2, lambda_u, P0,
                NSIM, SEED0 + i)
  maxdiff <<- max(maxdiff, abs(d$total - mc))
  cat(sprintf("%-46s %+9.5f %+9.5f %+9.5f %+9.5f %+8.5f\n",
              label, d$term1, d$term2, d$total, mc, d$total - mc))
})
mcse <- sqrt(0.25 / (N1 + N2)) / sqrt(NSIM)
cat(strrep("-", 96), "\n")
cat(sprintf("  largest |plug-in - MC| = %.5f   (Monte Carlo SE about %.5f at nsim = %s)\n",
            maxdiff, mcse, format(NSIM, big.mark = ",", scientific = FALSE)))
cat("  Eq. (A5) rests on the joint-normality approximation of Theorem 1, so the\n")
cat("  residual is approximation error as well as Monte Carlo error.  It is largest\n")
cat("  on the configuration with a genuine efficacy difference between the arms,\n")
cat("  which is where the normal approximation is doing the most work.\n")
cat("\n")


# =============================================================================
# CHECK (b) -- the first term is maximised only at p_L = p_H = p_0
# =============================================================================

cat("CHECK (b) -- Proposition 1(b), E[p_J] - p_0 <= 0 on the null region\n")
gridB <- expand.grid(pL = seq(0.20, P0, by = 0.02),
                     pH = seq(0.20, P0, by = 0.02))
t1 <- mapply(function(a, b)
  lfc_decomposition(a, Q_BASE, b, Q_BASE, PHI, U_SCORES, N1, N2, 0, P0)$term1,
  gridB$pL, gridB$pH)
at_null <- which(abs(gridB$pL - P0) < 1e-9 & abs(gridB$pH - P0) < 1e-9)
cat(sprintf("  [%s] %-52s max = %+.6f over %d configurations\n",
            if (max(t1) <= 1e-12) "ok" else "XX",
            "first term is never positive", max(t1), nrow(gridB)))
cat(sprintf("  [%s] %-52s only at p_L = p_H = %.2f\n",
            if (which.max(t1) == at_null && sum(t1 > -1e-12) == 1) "ok" else "XX",
            "and reaches zero", P0))
cat(sprintf("  [--] %-52s %+.5f\n", "second largest value",
            sort(t1, decreasing = TRUE)[2]))
cat("\n")


# =============================================================================
# CHECK (c) -- the second term peaks at Delta mu = lambda_u
# =============================================================================

cat("CHECK (c) -- Section 4.2: with the moments fixed, the selection term peaks at lambda_u\n")

## (c1) The statement as proved: the per-arm moments are HELD FIXED, so the
## term is a positive constant times phi((lambda_u - Delta mu)/omega) and
## Delta mu is free.  Strictly unimodal with its mode at Delta mu = lambda_u.
om <- d_moments <- NULL
piN <- calc_pi(P0, Q_BASE, PHI); mN <- utility_moments(piN, U_SCORES)
om  <- sqrt(2 * mN$sigma2 / N1)
kon <- (N1 / (N1 + N2)) * (2 * cov_XU(piN, U_SCORES)) / (N1 * om)
for (lam in c(0, 0.02, 0.05, 0.10)) {
  dmu_grid <- seq(-0.15, 0.20, by = 0.0002)
  vals <- kon * dnorm((lam - dmu_grid) / om)
  peak <- dmu_grid[which.max(vals)]
  uni  <- all(diff(vals[dmu_grid <= peak]) >= 0) &&
          all(diff(vals[dmu_grid >= peak]) <= 0)
  cat(sprintf("  [%s] lambda_u = %.2f : peaks at Delta mu = %+.4f, unimodal = %s, max = %.5f\n",
              if (abs(peak - lam) <= 2e-4 && uni) "ok" else "XX",
              lam, peak, uni, max(vals)))
}

## (c2) How much of that is reachable inside H_0 through the safety endpoint
## alone.  By Eq. (17) mu = u_2 p + u_3 q, so with p_L = p_H = p_0 the whole of
## Delta mu comes from u_3 (q_H - q_L), which is bounded by u_3 (1 - q_L).
reach <- U_SCORES[3] * (1 - Q_BASE)
cat(sprintf("  [--] %-52s %.4f (at q = %.2f, u_3 = %.1f)\n",
            "largest Delta mu reachable through safety alone", reach,
            Q_BASE, U_SCORES[3]))
cat(sprintf("       so the worst case Delta mu = lambda_u is attainable for lambda_u <= %.3f\n",
            reach))
cat("       => a positive threshold does not attenuate the WORST case within H_0,\n")
cat("          which is why the bounds, Eqs. (31) and (40), carry no attenuation\n")
cat("\n")


# =============================================================================
# CHECK (d) -- part (c), the bound over H_0, and part (d), the planning null
# =============================================================================

cat("CHECK (d) -- parts (c) and (d): the bound over H_0, Eq. (40), and the planning null\n")

## (i) at the planning null the decomposition equals w_1 * Eq. (30)
d_null <- lfc_decomposition(P0, Q_BASE, P0, Q_BASE, PHI, U_SCORES, N1, N2, 0, P0)
eq18   <- analytical_bias(P0, Q_BASE, PHI, U_SCORES, N1, N2, 0)
cat(sprintf("  [%s] %-52s %.8f vs %.8f\n",
            if (abs(d_null$total - eq18$bias_combined) < 1e-12) "ok" else "XX",
            "Eq. (A5) at the planning null = w_1 x Eq. (30)",
            d_null$total, eq18$bias_combined))

## (ii) part (c): no configuration in H_0 exceeds Eq. (40).  The grid varies
## both doses' response and no-AE rates, the correlation and the threshold;
## configurations outside the attainable range of phi are skipped.
bound <- N1 / (N1 + N2) * sqrt(P0 * (1 - P0)) / sqrt(N1 * pi)
gridD <- expand.grid(pL = seq(0.25, P0, by = 0.05), pH = seq(0.25, P0, by = 0.05),
                     qL = seq(0.05, 0.95, by = 0.05), qH = seq(0.05, 0.95, by = 0.05),
                     phi = seq(-0.3, 0.6, by = 0.15), lam = c(0, 0.02))
tot <- mapply(function(a, b, ql, qh, ph, lam)
  tryCatch(lfc_decomposition(a, ql, b, qh, ph, U_SCORES, N1, N2, lam, P0)$total,
           error = function(e) NA_real_),
  gridD$pL, gridD$pH, gridD$qL, gridD$qH, gridD$phi, gridD$lam)
top  <- which.max(tot); tmax <- tot[top]
cat(sprintf("  [%s] %-52s %.8f vs %.8f (%.4f of it)\n",
            if (tmax <= bound + 1e-12) "ok" else "XX",
            "largest bias over the grid vs the bound, Eq. (40)", tmax, bound, tmax / bound))
cat(sprintf("  [--] %-52s p_L = %.2f, p_H = %.2f, q_L = %.2f, q_H = %.2f, phi = %.2f, lambda_u = %.2f\n",
            "attained at", gridD$pL[top], gridD$pH[top], gridD$qL[top], gridD$qH[top],
            gridD$phi[top], gridD$lam[top]))
cat(sprintf("  [--] %-52s %d of %d\n", "attainable configurations in the grid",
            sum(!is.na(tot)), nrow(gridD)))

## (iii) part (d): the planning null lies below the bound but is not the maximum
cat(sprintf("  [%s] %-52s %.4f of the bound\n",
            if (d_null$total <= bound) "ok" else "XX",
            "planning null (q = 0.8, phi = 0, lambda_u = 0)", d_null$total / bound))
cat(sprintf("  [%s] %-52s %.4f vs %.4f of the bound\n",
            if (tmax > d_null$total) "ok" else "XX",
            "a configuration in H_0 exceeds the planning null", tmax / bound, d_null$total / bound))

## (iv) the plug-in Type I error at the bound, Eqs. (41) and (46), is at least
## its value at the grid maximum
t1_bnd <- analytical_type1(P0, bound, N1 + N2, 0.025)
t1_max <- analytical_type1(P0, tmax,  N1 + N2, 0.025)
cat(sprintf("  [%s] %-52s Z %.5f vs %.5f, binomial %.5f vs %.5f\n",
            if (t1_bnd$z >= t1_max$z - 1e-12 && t1_bnd$bin >= t1_max$bin - 1e-12) "ok" else "XX",
            "Type I error at the bound vs at the grid maximum",
            t1_bnd$z, t1_max$z, t1_bnd$bin, t1_max$bin))
cat("\n")


# =============================================================================
# CHECK (e) -- Section 4.2: with lambda_u > 0 the two maximisers separate
# =============================================================================

cat("CHECK (e) -- the role of the threshold (Section 4.2)\n")
lam <- 0.02
d_lam_null <- lfc_decomposition(P0, Q_BASE, P0, Q_BASE, PHI, U_SCORES,
                                N1, N2, lam, P0)
qH_star    <- Q_BASE + lam / U_SCORES[3]
d_lam_wc   <- lfc_decomposition(P0, Q_BASE, P0, qH_star, PHI, U_SCORES,
                                N1, N2, lam, P0)
b_attenuated <- analytical_bias(P0, Q_BASE, PHI, U_SCORES, N1, N2, lam)
cat(sprintf("  [--] %-52s %.6f\n", "bias at the null config with lambda_u = 0.02",
            d_lam_null$total))
cat(sprintf("  [--] %-52s %.6f\n", "bias at q_H = q_L + lambda_u/u_3 (same H_0)",
            d_lam_wc$total))
cat(sprintf("  [%s] %-52s %.2fx\n",
            if (d_lam_wc$total > d_lam_null$total) "ok" else "XX",
            "the second exceeds the first by a factor of",
            d_lam_wc$total / d_lam_null$total))
cat(sprintf("  [--] %-52s %.4f\n", "attenuation factor exp(-lambda_u^2 n_1 / 4 sigma_U^2)",
            b_attenuated$attenuation))
cat(sprintf("  [%s] %-52s\n",
            if (d_lam_wc$total >= eq18$bias_combined - 1e-12) "ok" else "XX",
            "and it is at least the unattenuated lambda_u = 0 value"))
cat("       => within H_0 the exponential attenuation is not available, so a bound\n")
cat("          that keeps it is a bound for one design, not over H_0\n")
cat("\n")

cat(strrep("=", 96), "\n")
cat("Appendix A.3 checked at p_0 = 0.4, q = 0.8, phi = 0, u = (1, 0.8, 0.2, 0),\n")
cat(sprintf("n_1 = %d, n_2 = %d, nsim = %s.\n", N1, N2,
            format(NSIM, big.mark = ",", scientific = FALSE)))
cat(strrep("=", 96), "\n")
