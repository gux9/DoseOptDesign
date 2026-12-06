# =============================================================================
# table06_selection_bias.R
#
# SUPPORTS: Table 6 of the paper
#           \label{tab:bias_results}
#           "Selection-Induced Bias Under Null Hypothesis"
#           and the statements about it in Section 5.4 and Supplementary
#           Section S4.
#
# WHAT THIS SCRIPT DOES
#   1. Recomputes the analytical columns of Table 6 two ways -- as the
#      deterministic design-value plug-in, and as the selected-arm plug-in the
#      table actually reports (Supplement S4) -- and compares both to the manuscript.
#   2. Recomputes the Observed column by simulation.
#   3. Re-derives the numerical statements of Section 5.4 and Supplementary
#      Section S4, and the deterministic phi-sensitivity of the bias for other
#      utility scores.
#
# Simulation size: 10^6 replications per scenario, matching the manuscript.
# Override for a quick pass:
#   DOSEOPT_NSIM=50000 Rscript scripts/table06_selection_bias.R
#
#   Rscript scripts/table06_selection_bias.R      # ~1 minute at 10^6
# =============================================================================


# --- Load the shared scripts up front ----------------------------------------
# dose_opt_core.R       : the formulas (Eqs. 14-16, 30, 31, 35)
# null_case_simulation.R: the Monte Carlo engine shared with Table 7
.this_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  m <- grep("^--file=", a)
  if (length(m)) return(dirname(normalizePath(sub("^--file=", "", a[m[1]]))))
  if (!is.null(sys.frames()[[1]]$ofile))
    return(dirname(normalizePath(sys.frames()[[1]]$ofile)))
  getwd()
}
CORE <- file.path(.this_dir(), "dose_opt_core.R")
SIMR <- file.path(.this_dir(), "null_case_simulation.R")
source(CORE); source(SIMR)
cat("Loaded", basename(CORE), "- version", DOSE_OPT_CORE_VERSION, "\n")
cat("Loaded", basename(SIMR), "\n\n")


# =============================================================================
# DESIGN PARAMETERS  (table note and Section 5.1.2)
# =============================================================================

P_GRID    <- c(0.3, 0.4, 0.5)        # null response rate p_L = p_H = p
Q_NULL    <- 0.8                     # null no-AE rate q_L = q_H
PHI_GRID  <- c(0.0, -0.3)            # efficacy-safety correlation
N1_GRID   <- c(40, 60, 80, 100)      # Stage 1 patients PER ARM
N_TOTAL   <- 200                     # n_1 + n_2, fixed
U_SCORES  <- c(1, 0.8, 0.2, 0)       # utility weights, r = u_3/u_2 = 0.25
LAMBDA_U  <- 0                       # selection threshold
ALPHA     <- 0.025                   # one-sided nominal level (used in Table 7)

NSIM      <- nsim_from_env(1e6)      # replications per scenario
SEED0     <- 20260815                # base seed; each scenario gets SEED0 + i

TOL       <- 5e-5                    # the table prints 5 decimals
EXACT     <- NSIM == 1e6             # the manuscript's run: same seeds, same values


# =============================================================================
# PUBLISHED VALUES  (Table 6, \label{tab:bias_results})
# =============================================================================
# These are the values this script produced at the default 10^6 replications,
# so a default run reproduces them to the printed 5 decimals (EXACT below).
PUBLISHED <- read.table(header = TRUE, text = "
p    phi  n1  n_total  observed      est     est_max
0.3    0.0   40   200   0.00800   0.00820   0.00837
0.3    0.0   60   200   0.00980   0.01001   0.01023
0.3    0.0   80   200   0.01128   0.01154   0.01179
0.3    0.0  100   200   0.01269   0.01288   0.01316
0.4    0.0   40   200   0.00855   0.00862   0.00878
0.4    0.0   60   200   0.01045   0.01056   0.01077
0.4    0.0   80   200   0.01206   0.01220   0.01244
0.4    0.0  100   200   0.01356   0.01364   0.01390
0.5    0.0   40   200   0.00875   0.00864   0.00881
0.5    0.0   60   200   0.01067   0.01063   0.01083
0.5    0.0   80   200   0.01235   0.01230   0.01254
0.5    0.0  100   200   0.01386   0.01377   0.01403
0.3   -0.3   40   200   0.00801   0.00819   0.00837
0.3   -0.3   60   200   0.00979   0.01000   0.01023
0.3   -0.3   80   200   0.01125   0.01152   0.01179
0.3   -0.3  100   200   0.01262   0.01286   0.01316
0.4   -0.3   40   200   0.00855   0.00861   0.00878
0.4   -0.3   60   200   0.01049   0.01055   0.01077
0.4   -0.3   80   200   0.01209   0.01219   0.01244
0.4   -0.3  100   200   0.01350   0.01362   0.01390
0.5   -0.3   40   200   0.00874   0.00863   0.00881
0.5   -0.3   60   200   0.01073   0.01062   0.01083
0.5   -0.3   80   200   0.01239   0.01228   0.01254
0.5   -0.3  100   200   0.01382   0.01375   0.01403
")


# =============================================================================
# 1.  RUN THE 24 SCENARIOS
# =============================================================================

grid <- expand.grid(n1 = N1_GRID, p = P_GRID, phi = PHI_GRID)
grid <- grid[order(match(grid$phi, PHI_GRID), match(grid$p, P_GRID), grid$n1), ]

cat(sprintf("Simulating %d scenarios at %s replications each ...\n",
            nrow(grid), format(NSIM, big.mark = ",", scientific = FALSE)))
t0  <- Sys.time()
res <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
  simulate_null_binary(p = grid$p[i], q = Q_NULL, phi = grid$phi[i],
                       u = U_SCORES, n1 = grid$n1[i],
                       n2 = N_TOTAL - grid$n1[i], lambda_u = LAMBDA_U,
                       nsim = NSIM, seed = SEED0 + i, alpha = ALPHA)
}))
cat(sprintf("done in %.1f s\n\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))

cat(strrep("=", 96), "\n")
cat("TABLE 6 -- recomputed.  'design' columns are the deterministic plug-ins of Supplementary Section S4.\n")
cat(strrep("=", 96), "\n")
cat(sprintf("%4s %5s %4s %6s | %9s %9s %9s %8s %8s | %9s %9s\n",
            "p", "phi", "n1", "n1+n2", "Observed", "Est", "Est_max",
            "phi_sel", "phi_comb", "design", "design_max"))
cat(strrep("-", 96), "\n")
for (i in seq_len(nrow(res))) with(res[i, ], cat(sprintf(
  "%4.1f %5.1f %4d %6d | %9.5f %9.5f %9.5f %8.3f %8.3f | %9.5f %9.5f\n",
  p, phi, n1, n_total, bias_observed, bias_est, bias_est_max,
  phi_hat_selected, phi_hat_combined, bias_design, bias_design_max)))
cat(strrep("=", 96), "\n\n")


# =============================================================================
# 2.  COMPARE AGAINST TABLE 6 OF THE MANUSCRIPT
# =============================================================================

key <- function(df) sprintf("%.1f|%.1f|%d", df$p, df$phi, as.integer(df$n1))
pub <- PUBLISHED[match(key(res), key(PUBLISHED)), ]
stopifnot(!any(is.na(pub$observed)))

diffs <- 0L
report <- function(label, got, want, tol, note = "") {
  bad <- which(abs(got - want) > tol)
  for (i in bad) {
    diffs <<- diffs + 1L
    cat(sprintf("  MISMATCH %-9s p=%.1f phi=%+.1f n1=%3d : recomputed %.5f, manuscript %.5f (diff %+.5f)\n",
                label, res$p[i], res$phi[i], res$n1[i], got[i], want[i],
                got[i] - want[i]))
  }
  cat(sprintf("  %-9s %2d/%2d agree within %.5f%s (max |diff| = %.5f)\n",
              label, nrow(res) - length(bad), nrow(res), tol, note,
              max(abs(got - want))))
}

cat("CHECK 1 -- the two analytical columns of Table 6 (deterministic given the plug-in)\n")
report("Est",     res$bias_est,     pub$est,     TOL)
report("Est_max", res$bias_est_max, pub$est_max, TOL)
cat("\n")


cat("CHECK 2 -- the Observed column (Monte Carlo)\n")
## At the default 10^6 replications this run reproduces the manuscript to the
## printed 5 decimals.  At any other nsim the Observed column is an average of
## nsim draws of phat_combined, whose standard deviation is sqrt(p(1-p)/(n1+n2)),
## and agreement is asserted at 2.5 Monte Carlo standard errors.
mcse_bias <- sqrt(res$p * (1 - res$p) / res$n_total) / sqrt(NSIM)
tol_obs   <- if (EXACT) rep(TOL + 1e-12, nrow(res)) else 2.5 * mcse_bias
bad <- which(abs(res$bias_observed - pub$observed) > tol_obs)
for (i in bad) {
  diffs <- diffs + 1L
  cat(sprintf("  OUTSIDE  p=%.1f phi=%+.1f n1=%3d : recomputed %.5f, manuscript %.5f (%.1f SE)\n",
              res$p[i], res$phi[i], res$n1[i], res$bias_observed[i],
              pub$observed[i], abs(res$bias_observed[i] - pub$observed[i]) / mcse_bias[i]))
}
cat(sprintf("  Observed  %2d/%2d agree %s (max |diff| = %.5f)\n",
            nrow(res) - length(bad), nrow(res),
            if (EXACT) "to the printed 5 decimals" else "within 2.5 MC SE",
            max(abs(res$bias_observed - pub$observed))))
cat("\n")


# =============================================================================
# 3.  THE CLAIMS OF SECTION 5.4
# =============================================================================

chk <- function(label, got, want, tol = 5e-5, fmt = "%.5f") {
  ok <- all(abs(got - want) <= tol)
  cat(sprintf("  [%s] %-54s recomputed %s, expected %s\n",
              if (ok) "ok" else "XX", label,
              paste(sprintf(fmt, got), collapse = ", "),
              paste(sprintf(fmt, want), collapse = ", ")))
  invisible(ok)
}
pick <- function(pp, ph, nn, col) res[[col]][res$p == pp & res$phi == ph & res$n1 == nn]

## A Monte Carlo quantity: at the default 10^6 replications the manuscript's
## figure is this run's, so agreement to the printed precision is required;
## at any other nsim it is an independent estimate, and the comparison is in
## units of the standard error of the difference of the two estimates.
chk_mc <- function(label, got, want, sd_per_rep, fmt = "%.5f") {
  se <- sqrt(2) * sd_per_rep / sqrt(NSIM)
  z  <- abs(got - want) / se
  ok <- if (EXACT) all(abs(got - want) <= TOL + 1e-12) else all(z <= 3)
  cat(sprintf("  [%s] %-54s recomputed %s, manuscript %s%s\n",
              if (ok) "ok" else "XX", label,
              paste(sprintf(fmt, got), collapse = ", "),
              paste(sprintf(fmt, want), collapse = ", "),
              if (EXACT) "" else sprintf("  (%.1f SE)", max(z))))
  invisible(ok)
}
sd_bias <- function(pp) sqrt(pp * (1 - pp) / N_TOTAL)   # sd of phat_combined

cat("CHECK 3 -- Section 5.4, agreement of the analytical bias with the simulation\n")
err <- abs(res$bias_est - res$bias_observed)
chk_err <- function(label, got, want) cat(sprintf("  [%s] %-54s recomputed %.5f, manuscript %.5f\n",
  if (!EXACT) "--" else if (abs(got - want) <= 5e-6) "ok" else "XX", label, got, want))
chk_err("mean absolute error, Est vs Observed", mean(err), 0.00013)
chk_err("maximum absolute error, Est vs Observed", max(err), 0.00027)
cat(sprintf("       both are themselves Monte Carlo quantities; at nsim = %s the SE of a\n",
            format(NSIM, big.mark = ",", scientific = FALSE)))
cat(sprintf("       single Observed entry is about %.5f\n", sd_bias(0.4) / sqrt(NSIM)))
chk_mc("worked example p=0.4 phi=0 n1=60, Observed",
       pick(0.4, 0, 60, "bias_observed"), 0.01045, sd_bias(0.4))
chk("worked example p=0.4 phi=0 n1=60, Est and Est_max",
    c(pick(0.4, 0, 60, "bias_est"), pick(0.4, 0, 60, "bias_est_max")),
    c(0.01056, 0.01077), 5e-5)
cat(sprintf("  [%s] %-54s %d of %d\n",
            if (all(res$bias_est_max > res$bias_observed)) "ok" else "XX",
            "Est_max exceeds Observed in all 24 scenarios",
            sum(res$bias_est_max > res$bias_observed), nrow(res)))
cat("\n")

cat("CHECK 4 -- Section 5.4, phi has negligible effect on the bias HERE\n")
chk_mc("observed bias at p=0.3, n1=60, phi = 0 and -0.3",
       c(pick(0.3, 0, 60, "bias_observed"), pick(0.3, -0.3, 60, "bias_observed")),
       c(0.00980, 0.00979), sd_bias(0.3))
chk("Est at p=0.3, n1=60, phi = 0 and -0.3 (deterministic given the plug-in)",
    c(pick(0.3, 0, 60, "bias_est"), pick(0.3, -0.3, 60, "bias_est")),
    c(0.01001, 0.01000), 5e-5)
cat("\n")

cat("CHECK 5 -- Section 5.4, that insensitivity is a property of u, not of Eq. (30)\n")
## The bias is proportional to  Cov(X,U)/sigma_U  =
##   (u2 sigX^2 + u3 phi sigX sigY) / sqrt(u2^2 sigX^2 + u3^2 sigY^2 + 2 u2 u3 phi sigX sigY)
## Deterministic: no simulation needed.  Section 5.4 attributes the small
## effect of phi to the small weight on safety in the scores of this table
## (r = 0.25), where the ratio varies by about 1% over phi in [-0.3, 0.3].
## Not stated in the paper: it varies by ~20% at r = 1 and (p,q) = (0.4,0.8),
## 32-36% at r = 1 and q = 0.5, and 45-73% at r = 1.5.  The simulation at the
## margin-based scores is tableS7_margin_scores.R (Supplementary Section S7).
##
## Three denominators for the variation are printed below; the middle one,
## (max - min) relative to the value at phi = 0, is used for the pass/fail
## marks.
ratio_at <- function(u, p, q, ph) {
  pv <- calc_pi(p, q, ph)
  cov_XU(pv, u) / sqrt(utility_moments(pv, u)$sigma2)
}
ratio_span <- function(u, p, q, phis = seq(-0.3, 0.3, by = 0.001)) {
  v <- sapply(phis, ratio_at, u = u, p = p, q = q)
  c(over_min = (max(v) - min(v)) / min(v),
    over_0   = (max(v) - min(v)) / ratio_at(u, p, q, 0),
    over_max = (max(v) - min(v)) / max(v))
}
span0 <- function(u, p, q) 100 * ratio_span(u, p, q)[["over_0"]]

u_r025 <- c(1, 0.8, 0.2, 0)          # r = u_3/u_2 = 0.25, used in this table
u_r1   <- calc_utility(1)            # (1, .5, .5, 0)
u_r15  <- calc_utility(1.5)          # (1, .4, .6, 0)

s_r025 <- sapply(P_GRID, span0, u = u_r025, q = 0.8)
cat(sprintf("  [%s] %-54s %s\n",
            if (max(s_r025) < 2) "ok" else "XX",
            "r = 0.25, q = 0.8: variation over phi in [-0.3, 0.3]",
            paste(sprintf("%.1f%%", s_r025), collapse = ", ")))
cat(sprintf("       (expected: at most about 1%%)\n"))
chk("r = 1, (p,q) = (0.4, 0.8)", span0(u_r1, 0.4, 0.8), 20, 1.5, "%.1f%%")
s_r1q5 <- sapply(P_GRID, span0, u = u_r1, q = 0.5)
chk("r = 1, q = 0.5 (range over p in {0.3, 0.4, 0.5})",
    range(s_r1q5), c(32, 36), 2, "%.1f%%")
s_r15  <- c(sapply(P_GRID, span0, u = u_r15, q = 0.8),
            sapply(P_GRID, span0, u = u_r15, q = 0.5))
chk("r = 1.5 (range over p and q)", range(s_r15), c(45, 73), 2, "%.1f%%")
cat(sprintf("  [--] %-54s\n",
            "the three denominators, at r = 1.5, p = 0.3, q = 0.5:"))
cat(sprintf("       over min %.0f%%, over value at phi=0 %.0f%%, over max %.0f%%\n",
            100 * ratio_span(u_r15, 0.3, 0.5)[["over_min"]],
            100 * ratio_span(u_r15, 0.3, 0.5)[["over_0"]],
            100 * ratio_span(u_r15, 0.3, 0.5)[["over_max"]]))
cat("\n")

cat("CHECK 6 -- Section 5.4, monotone increase of the combined bias with n_1\n")
b40  <- pick(0.4, 0, 40,  "bias_observed")
b100 <- pick(0.4, 0, 100, "bias_observed")
chk_mc("observed bias at p=0.4, phi=0, n1 = 40 and 100", c(b40, b100),
       c(0.00855, 0.01356), sd_bias(0.4))
mono <- all(sapply(split(res, list(res$p, res$phi)),
                   function(g) all(diff(g$bias_observed[order(g$n1)]) > 0)))
cat(sprintf("  [%s] %-54s\n", if (mono) "ok" else "XX",
            "monotone in n_1 in all 6 (p, phi) combinations"))
cat("\n")


# =============================================================================
# 4.  SUPPLEMENTARY SECTION S4  (the two plug-in variants)
# =============================================================================

cat("CHECK 7 -- Supplement S4, design-value plug-in of Eq. (30)\n")
chk("design-value bias at (p,n1) = (0.3,40), (0.4,60), (0.5,40)",
    c(pick(0.3, 0, 40, "bias_design"), pick(0.4, 0, 60, "bias_design"),
      pick(0.5, 0, 40, "bias_design")),
    c(0.00799, 0.01049, 0.00875), 5e-6)
chk("selected-arm plug-in (the Est column) at the same three",
    c(pick(0.3, 0, 40, "bias_est"), pick(0.4, 0, 60, "bias_est"),
      pick(0.5, 0, 40, "bias_est")),
    c(0.00820, 0.01056, 0.00864), 5e-5)
cat("\n")

cat("CHECK 8 -- Supplement S4, the same distinction for Eq. (31)\n")
chk("design-value bound at (p,n1) = (0.3,40) and (0.5,40)",
    c(pick(0.3, 0, 40, "bias_design_max"), pick(0.5, 0, 40, "bias_design_max")),
    c(0.00818, 0.00892), 5e-6)
chk("reported Est_max at the same two",
    c(pick(0.3, 0, 40, "bias_est_max"), pick(0.5, 0, 40, "bias_est_max")),
    c(0.00837, 0.00881), 5e-5)
cat("\n")

cat("CHECK 9 -- Supplement S4, the sign pattern of the selected-arm plug-in\n")
## The selected arm is the one whose phat selection pushed up, so the plug-in
## inherits that: it runs high where p(1-p) is increasing in p and low near 0.5.
d_est <- res$bias_est - res$bias_design
cat(sprintf("  [--] %-54s %s\n", "mean (Est - design) by p",
            paste(sprintf("p=%.1f: %+.5f", P_GRID,
                          sapply(P_GRID, function(pp) mean(d_est[res$p == pp]))),
                  collapse = "; ")))
cat(sprintf("  [%s] %-54s\n",
            if (all(d_est[res$p == 0.3] > 0) && all(d_est[res$p == 0.5] < 0)) "ok" else "XX",
            "Est above design at p = 0.3, below at p = 0.5"))
cat(sprintf("  [--] %-54s %.1f%% to %.1f%%\n", "relative difference |Est - design|/design",
            100 * min(abs(d_est) / res$bias_design),
            100 * max(abs(d_est) / res$bias_design)))
cat(sprintf("  [%s] %-54s\n", if (max(abs(d_est) / res$bias_design) <= 0.03) "ok" else "XX",
            "the two differ by up to 3% (Supplement S4)"))
cat("\n")

cat(strrep("=", 96), "\n")
cat(sprintf("Table 6: %d disagreements with the manuscript (nsim = %s).\n",
            diffs, format(NSIM, big.mark = ",", scientific = FALSE)))
cat(strrep("=", 96), "\n")

## Table 7 is produced from these same replications; scripts/table07_type1_binary.R
## re-runs them with the same seeds so that each script is self-contained.
if (nzchar(Sys.getenv("DOSEOPT_CSV"))) {
  f <- file.path(Sys.getenv("DOSEOPT_CSV"), "table06_recomputed.csv")
  write.csv(res, f, row.names = FALSE); cat("wrote", f, "\n")
}
