# =============================================================================
# table09_test_summary.R
#
# SUPPORTS: Sections 5.5.1 and 5.5.2 of the paper: the means, inflation
#           factors and plug-in summaries of the Z-test and the exact
#           binomial test, given in the text.
#
# These contain no new simulation: every value is a summary over the 24
# scenarios of Table 7.  This script therefore re-runs those 24 scenarios (with
# the same seeds as scripts/table07_type1_binary.R) and forms the summaries.
#
#   Rscript scripts/table09_test_summary.R      # ~1 minute at 10^6
# =============================================================================


# --- Load the shared scripts up front ----------------------------------------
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
# DESIGN PARAMETERS  (identical to Table 7; the table note says so)
# =============================================================================

P_GRID   <- c(0.3, 0.4, 0.5)
Q_NULL   <- 0.8
PHI_GRID <- c(0.0, -0.3)
N1_GRID  <- c(40, 60, 80, 100)
N_TOTAL  <- 200
U_SCORES <- c(1, 0.8, 0.2, 0)
LAMBDA_U <- 0
ALPHA    <- 0.025

NSIM  <- nsim_from_env(1e6)
SEED0 <- 20260815


# =============================================================================
# PUBLISHED VALUES  (Sections 5.5.1 and 5.5.2)
# =============================================================================
# From this script's run at the default 10^6 replications, which a default
# run reproduces to the printed precision (EXACT below).
EXACT <- NSIM == 1e6
PUB <- list(
  mean_obs      = c(z = 0.0463, bin = 0.0334),
  mean_est      = c(z = 0.0512, bin = 0.0416),
  mean_over     = c(z = 0.0049, bin = 0.0081),
  inflation     = c(z = 1.85,   bin = 1.34),
  conservative  = c(z = 96,     bin = 100))


# =============================================================================
# RUN AND SUMMARISE
# =============================================================================

grid <- expand.grid(n1 = N1_GRID, p = P_GRID, phi = PHI_GRID)
grid <- grid[order(match(grid$phi, PHI_GRID), match(grid$p, P_GRID), grid$n1), ]

cat(sprintf("Simulating the %d Table 7 scenarios at %s replications each ...\n",
            nrow(grid), format(NSIM, big.mark = ",", scientific = FALSE)))
t0  <- Sys.time()
res <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
  simulate_null_binary(p = grid$p[i], q = Q_NULL, phi = grid$phi[i],
                       u = U_SCORES, n1 = grid$n1[i],
                       n2 = N_TOTAL - grid$n1[i], lambda_u = LAMBDA_U,
                       nsim = NSIM, seed = SEED0 + i, alpha = ALPHA)
}))
cat(sprintf("done in %.1f s\n\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))

got <- list(
  mean_obs     = c(z = mean(res$type1_z_observed),
                   bin = mean(res$type1_bin_observed)),
  mean_est     = c(z = mean(res$type1_z_est),
                   bin = mean(res$type1_bin_est)),
  mean_over    = c(z = mean(res$type1_z_est   - res$type1_z_observed),
                   bin = mean(res$type1_bin_est - res$type1_bin_observed)),
  inflation    = c(z = mean(res$type1_z_observed) / ALPHA,
                   bin = mean(res$type1_bin_observed) / ALPHA),
  conservative = c(z = 100 * mean(res$type1_z_est   > res$type1_z_observed),
                   bin = 100 * mean(res$type1_bin_est > res$type1_bin_observed)))

cat(strrep("=", 84), "\n")
cat("SECTION 5.5 BINARY SUMMARY -- recomputed (ms. = manuscript)\n")
cat(strrep("=", 84), "\n")
cat(sprintf("%-38s %11s %11s | %10s %10s\n",
            "Metric", "Z-test", "Binomial", "ms. Z", "ms. Bin"))
cat(strrep("-", 84), "\n")
rows <- list(
  c("Mean observed Type I error",       "mean_obs",     "%.4f"),
  c("Mean plugin estimate",             "mean_est",     "%.4f"),
  c("Mean overestimation (Est - Obs)",  "mean_over",    "%+.4f"),
  c("Inflation factor (vs alpha = 0.025)", "inflation", "%.2fx"),
  c("Plugin conservative rate",         "conservative", "%.0f%%"))
for (r in rows) {
  k <- r[2]; f <- r[3]
  cat(sprintf("%-38s %11s %11s | %10s %10s\n", r[1],
              sprintf(f, got[[k]]["z"]),   sprintf(f, got[[k]]["bin"]),
              sprintf(f, PUB[[k]]["z"]),   sprintf(f, PUB[[k]]["bin"])))
}
cat(sprintf("%-38s %11s %11s | %10s %10s\n", "Estimator property",
            if (got$mean_over["z"] > 0) "Conservative" else "Anti-cons.",
            if (got$mean_over["bin"] > 0) "Conservative" else "Anti-cons.",
            "Conservative", "Conservative"))
cat(strrep("=", 84), "\n\n")


# =============================================================================
# COMPARISON
# =============================================================================

## The five metrics are averages of 24 Monte Carlo estimates, so the standard
## error of each is the standard error of one cell divided by sqrt(24) --
## roughly 0.00006 for the Z-test at 10^6 replications.  The conservative rate
## is a count out of 24 and moves in steps of 4.2 percentage points.
se_mean <- c(z = mean(res$mcse_type1_z) / sqrt(24),
             bin = mean(res$mcse_type1_bin) / sqrt(24))

cat("CHECK 1 -- against Sections 5.5.1 and 5.5.2 of the paper\n")
report <- function(label, k, tol, fmt = "%.4f") {
  d <- abs(got[[k]] - PUB[[k]])
  cat(sprintf("  [%s] %-36s Z %s vs %s   Bin %s vs %s\n",
              if (all(d <= tol)) "ok" else "XX", label,
              sprintf(fmt, got[[k]]["z"]),   sprintf(fmt, PUB[[k]]["z"]),
              sprintf(fmt, got[[k]]["bin"]), sprintf(fmt, PUB[[k]]["bin"])))
}
report("mean observed Type I error", "mean_obs",     if (EXACT) 5e-5 else 5e-4)
report("mean plugin estimate",       "mean_est",     if (EXACT) 5e-5 else 5e-4)
report("mean overestimation",        "mean_over",    if (EXACT) 5e-5 else 5e-4, "%+.4f")
report("inflation factor",           "inflation",    if (EXACT) 0.005 else 0.02, "%.2f")
## The conservative rate counts scenarios, so it moves in steps of 100/24 =
## 4.2 points, and the scenarios it counts are the ones where Est and Obs are
## closest.  One tolerance step is allowed and the near-ties are listed.
report("plugin conservative rate",   "conservative", if (EXACT) 0.5 else 4.3, "%.0f%%")
gap <- res$type1_z_est - res$type1_z_observed
near <- order(abs(gap))[1:4]
cat("       Z-test scenarios with the smallest |Est - Obs| (these decide the count):\n")
for (i in near)
  cat(sprintf("         p=%.1f phi=%+.1f n1=%3d : Est - Obs = %+.5f (MC SE %.5f)\n",
              res$p[i], res$phi[i], res$n1[i], gap[i], res$mcse_type1_z[i]))
cat(sprintf("\n  Monte Carlo SE of a 24-scenario mean: %.5f (Z), %.5f (binomial)\n",
            se_mean["z"], se_mean["bin"]))
cat("\n")

cat("CHECK 2 -- the comparative statements of Section 5.5\n")
chk <- function(label, ok, detail) cat(sprintf("  [%s] %-46s %s\n",
                                               if (ok) "ok" else "XX", label, detail))
chk("binomial test has lower inflation than the Z-test",
    got$inflation["bin"] < got$inflation["z"],
    sprintf("%.2fx vs %.2fx", got$inflation["bin"], got$inflation["z"]))
chk("binomial plugin is the more conservative of the two",
    got$mean_over["bin"] > got$mean_over["z"],
    sprintf("%+.4f vs %+.4f", got$mean_over["bin"], got$mean_over["z"]))
chk("both plugins are conservative on average",
    all(got$mean_over > 0),
    sprintf("Z %+.4f, binomial %+.4f", got$mean_over["z"], got$mean_over["bin"]))
cat(sprintf("  [--] %-46s %d and %d of 24\n", "scenarios where each plugin exceeds Observed",
            sum(res$type1_z_est > res$type1_z_observed),
            sum(res$type1_bin_est > res$type1_bin_observed)))
cat("\n")

cat("CHECK 3 -- the 1.85x of Section 5.5 (24 scenarios) and of Table 8 (12 at phi = 0)\n")
f24 <- mean(res$type1_z_observed) / ALPHA
f12 <- mean(res$type1_z_observed[res$phi == 0]) / ALPHA
cat(sprintf("  [%s] %-46s %.4f (24 scenarios) and %.4f (12 at phi = 0)\n",
            if (!EXACT) "--" else if (round(f24, 2) == 1.85 && round(f12, 2) == 1.85) "ok" else "XX",
            "Z-test inflation factor, both 1.85x", f24, f12))
cat("\n")

cat(strrep("=", 84), "\n")
cat(sprintf("Section 5.5 binary summary recomputed at nsim = %s per scenario.\n",
            format(NSIM, big.mark = ",", scientific = FALSE)))
cat(strrep("=", 84), "\n")
