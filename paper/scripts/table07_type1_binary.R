# =============================================================================
# table07_type1_binary.R
#
# SUPPORTS: Table 7 of the paper
#           \label{tab:type1_results}
#           "Type I Error Rate: Z-test vs Binomial Test Under Null Hypothesis"
#           and the statements about it in Sections 5.5.1 and 5.5.2.
#
# Table 7 comes from the SAME replications as Table 6 -- one simulation
# produces the bias columns of one and the Type I error columns of the other.
# This script re-runs them with the same seeds rather than importing anything
# from scripts/table06_selection_bias.R, so that it stands on its own.
#
# Simulation size: 10^6 replications per scenario, matching the manuscript.
#   DOSEOPT_NSIM=50000 Rscript scripts/table07_type1_binary.R   # quick pass
#
#   Rscript scripts/table07_type1_binary.R        # ~1 minute at 10^6
# =============================================================================


# --- Load the shared scripts up front ----------------------------------------
# dose_opt_core.R       : the formulas (Eqs. 30-46)
# null_case_simulation.R: the Monte Carlo engine shared with Table 6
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
# DESIGN PARAMETERS  (table note: "Simulation Setting: Same as Table 6")
# =============================================================================

P_GRID    <- c(0.3, 0.4, 0.5)        # null response rate; also p_0 of the test
Q_NULL    <- 0.8
PHI_GRID  <- c(0.0, -0.3)
N1_GRID   <- c(40, 60, 80, 100)
N_TOTAL   <- 200
U_SCORES  <- c(1, 0.8, 0.2, 0)
LAMBDA_U  <- 0
ALPHA     <- 0.025                   # nominal one-sided level

NSIM      <- nsim_from_env(1e6)
SEED0     <- 20260815                # same seeds as table06_selection_bias.R

TOL       <- 5e-5                    # the table prints 4 decimals
EXACT     <- NSIM == 1e6             # the manuscript's run: same seeds, same values


# =============================================================================
# PUBLISHED VALUES  (Table 7, \label{tab:type1_results})
# =============================================================================
# The values this script produced at the default 10^6 replications, so a
# default run reproduces them to the printed 4 decimals (EXACT below).
PUBLISHED <- read.table(header = TRUE, text = "
p    phi  n1  n_total  z_obs  z_est  z_max  b_obs  b_est  b_max
0.3    0.0   40   200   0.0436 0.0439 0.0444 0.0312 0.0362 0.0366
0.3    0.0   60   200   0.0468 0.0494 0.0501 0.0334 0.0409 0.0415
0.3    0.0   80   200   0.0490 0.0544 0.0552 0.0352 0.0453 0.0460
0.3    0.0  100   200   0.0514 0.0591 0.0601 0.0366 0.0494 0.0503
0.4    0.0   40   200   0.0409 0.0435 0.0440 0.0297 0.0337 0.0340
0.4    0.0   60   200   0.0433 0.0490 0.0496 0.0315 0.0381 0.0386
0.4    0.0   80   200   0.0454 0.0539 0.0547 0.0328 0.0422 0.0428
0.4    0.0  100   200   0.0471 0.0586 0.0596 0.0340 0.0461 0.0468
0.5    0.0   40   200   0.0433 0.0431 0.0436 0.0315 0.0352 0.0356
0.5    0.0   60   200   0.0466 0.0485 0.0491 0.0338 0.0398 0.0403
0.5    0.0   80   200   0.0486 0.0535 0.0542 0.0354 0.0440 0.0447
0.5    0.0  100   200   0.0500 0.0581 0.0590 0.0361 0.0480 0.0488
0.3   -0.3   40   200   0.0436 0.0439 0.0444 0.0312 0.0362 0.0366
0.3   -0.3   60   200   0.0467 0.0493 0.0501 0.0336 0.0409 0.0415
0.3   -0.3   80   200   0.0492 0.0543 0.0552 0.0351 0.0452 0.0460
0.3   -0.3  100   200   0.0505 0.0590 0.0601 0.0362 0.0493 0.0503
0.4   -0.3   40   200   0.0406 0.0435 0.0440 0.0293 0.0337 0.0340
0.4   -0.3   60   200   0.0435 0.0489 0.0496 0.0316 0.0381 0.0386
0.4   -0.3   80   200   0.0454 0.0539 0.0547 0.0331 0.0422 0.0428
0.4   -0.3  100   200   0.0473 0.0586 0.0595 0.0341 0.0460 0.0468
0.5   -0.3   40   200   0.0430 0.0431 0.0436 0.0313 0.0352 0.0356
0.5   -0.3   60   200   0.0464 0.0485 0.0491 0.0337 0.0398 0.0403
0.5   -0.3   80   200   0.0487 0.0534 0.0542 0.0355 0.0440 0.0447
0.5   -0.3  100   200   0.0502 0.0581 0.0590 0.0365 0.0480 0.0488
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

cat(strrep("=", 100), "\n")
cat("TABLE 7 -- recomputed.  k_c is the exact binomial critical value (reject on R > k_c).\n")
cat(strrep("=", 100), "\n")
cat(sprintf("%4s %5s %4s %6s | %7s %7s %7s | %7s %7s %7s | %4s\n",
            "p", "phi", "n1", "n1+n2",
            "Obs", "Est", "Est_max", "Obs", "Est", "Est_max", "k_c"))
cat(sprintf("%4s %5s %4s %6s | %-23s | %-23s |\n", "", "", "", "",
            "        Z-test", "     Binomial Test"))
cat(strrep("-", 100), "\n")
for (i in seq_len(nrow(res))) with(res[i, ], cat(sprintf(
  "%4.1f %5.1f %4d %6d | %7.4f %7.4f %7.4f | %7.4f %7.4f %7.4f | %4d\n",
  p, phi, n1, n_total,
  type1_z_observed, type1_z_est, type1_z_est_max,
  type1_bin_observed, type1_bin_est, type1_bin_est_max, k_c)))
cat(strrep("=", 100), "\n\n")


# =============================================================================
# 2.  COMPARE AGAINST TABLE 7 OF THE MANUSCRIPT
# =============================================================================

key <- function(df) sprintf("%.1f|%.1f|%d", df$p, df$phi, as.integer(df$n1))
pub <- PUBLISHED[match(key(res), key(PUBLISHED)), ]
stopifnot(!any(is.na(pub$z_obs)))

diffs <- 0L
report <- function(label, got, want, tol) {
  bad <- which(abs(got - want) > tol)
  for (i in bad) {
    diffs <<- diffs + 1L
    cat(sprintf("  MISMATCH %-9s p=%.1f phi=%+.1f n1=%3d : recomputed %.4f, manuscript %.4f (diff %+.4f)\n",
                label, res$p[i], res$phi[i], res$n1[i], got[i], want[i], got[i] - want[i]))
  }
  cat(sprintf("  %-9s %2d/%2d agree within %.4f (max |diff| = %.5f)\n",
              label, nrow(res) - length(bad), nrow(res), tol, max(abs(got - want))))
}

cat("CHECK 1 -- the four plug-in columns\n")
## Eqs. (38) and (45) are evaluated at the SELECTED-ARM bias (Supplement S4)
## and averaged over replications, so a small Monte Carlo component survives:
## at the default nsim agreement is to the printed 4 decimals, otherwise to one
## unit in the last printed digit.
TOL_EST <- if (EXACT) TOL + 1e-12 else 1e-4
report("Z Est",     res$type1_z_est,       pub$z_est, TOL_EST)
report("Z Est_max", res$type1_z_est_max,   pub$z_max, TOL_EST)
report("B Est",     res$type1_bin_est,     pub$b_est, TOL_EST)
report("B Est_max", res$type1_bin_est_max, pub$b_max, TOL_EST)
cat("\n")

cat("CHECK 2 -- the two Observed columns (Monte Carlo; to the printed 4 decimals at the\n")
cat("           default 10^6, otherwise at 3 SE of the difference of two estimates)\n")
report_mc <- function(label, got, want, se) {
  z   <- abs(got - want) / (sqrt(2) * se)
  bad <- which(if (EXACT) abs(got - want) > TOL + 1e-12 else z > 3)
  for (i in bad) {
    diffs <<- diffs + 1L
    cat(sprintf("  OUTSIDE %-4s p=%.1f phi=%+.1f n1=%3d : recomputed %.4f, manuscript %.4f (%.1f SE)\n",
                label, res$p[i], res$phi[i], res$n1[i], got[i], want[i], z[i]))
  }
  cat(sprintf("  %-9s %2d/%2d agree %s (max |diff| = %.5f)\n", label, nrow(res) - length(bad),
              nrow(res), if (EXACT) "to the printed 4 decimals" else "within 3 SE", max(abs(got - want))))
}
report_mc("Z Obs", res$type1_z_observed,   pub$z_obs, res$mcse_type1_z)
report_mc("B Obs", res$type1_bin_observed, pub$b_obs, res$mcse_type1_bin)
cat("\n")


# =============================================================================
# 3.  THE CLAIMS OF SECTION 5.5
# =============================================================================

chk <- function(label, got, want, tol, fmt = "%.4f") {
  ok <- all(abs(got - want) <= tol)
  cat(sprintf("  [%s] %-52s recomputed %s, manuscript %s\n",
              if (ok) "ok" else "XX", label,
              paste(sprintf(fmt, got), collapse = ", "),
              paste(sprintf(fmt, want), collapse = ", ")))
  invisible(ok)
}
pick <- function(pp, ph, nn, col) res[[col]][res$p == pp & res$phi == ph & res$n1 == nn]
MC <- if (EXACT) TOL + 1e-12 else 5e-4   # for statistics that average 24 Monte Carlo estimates

## Single-cell Monte Carlo comparisons: to the printed precision at the default
## nsim, otherwise in units of the standard error of the difference between two
## independent nsim-replication estimates.
chk_mc <- function(label, got, want, se, fmt = "%.4f") {
  z  <- abs(got - want) / (sqrt(2) * se)
  ok <- if (EXACT) all(abs(got - want) <= TOL + 1e-12) else all(z <= 3)
  cat(sprintf("  [%s] %-52s recomputed %s, manuscript %s%s\n",
              if (ok) "ok" else "XX", label,
              paste(sprintf(fmt, got), collapse = ", "),
              paste(sprintf(fmt, want), collapse = ", "),
              if (EXACT) "" else sprintf("  (%.1f SE)", max(z))))
  invisible(ok)
}

cat("CHECK 3 -- Section 5.5, Z-test performance\n")
chk("mean observed Type I error over 24 scenarios",
    mean(res$type1_z_observed), 0.0463, MC)
chk("range of observed Type I error",
    range(res$type1_z_observed), c(0.0406, 0.0514), MC)
chk("inflation factor vs nominal 0.025",
    mean(res$type1_z_observed) / ALPHA, 1.85, if (EXACT) 0.005 else 0.02, "%.2f")
chk("mean plug-in estimate", mean(res$type1_z_est), 0.0512, MC)
chk("mean overestimation Est - Obs",
    mean(res$type1_z_est - res$type1_z_observed), 0.0049, MC)
chk("scenarios with Est > Obs", sum(res$type1_z_est > res$type1_z_observed),
    23, 0, "%.0f")
chk_mc("monotone example p=0.4 phi=0, n1 = 40 and 100",
       c(pick(0.4, 0, 40, "type1_z_observed"), pick(0.4, 0, 100, "type1_z_observed")),
       c(0.0409, 0.0471),
       c(pick(0.4, 0, 40, "mcse_type1_z"), pick(0.4, 0, 100, "mcse_type1_z")))
cat("\n")


cat("CHECK 4 -- Section 5.5, binomial test performance\n")
chk("mean observed Type I error over 24 scenarios",
    mean(res$type1_bin_observed), 0.0334, MC)
chk("range of observed Type I error",
    range(res$type1_bin_observed), c(0.0293, 0.0366), MC)
chk("inflation factor vs nominal 0.025",
    mean(res$type1_bin_observed) / ALPHA, 1.34, if (EXACT) 0.005 else 0.02, "%.2f")
chk("mean plug-in estimate", mean(res$type1_bin_est), 0.0416, MC)
chk("mean overestimation Est - Obs",
    mean(res$type1_bin_est - res$type1_bin_observed), 0.0081, MC)
chk("scenarios with Est > Obs", sum(res$type1_bin_est > res$type1_bin_observed),
    24, 0, "%.0f")
chk_mc("monotone example p=0.4 phi=0, n1 = 40 and 100",
       c(pick(0.4, 0, 40, "type1_bin_observed"), pick(0.4, 0, 100, "type1_bin_observed")),
       c(0.0297, 0.0340),
       c(pick(0.4, 0, 40, "mcse_type1_bin"), pick(0.4, 0, 100, "mcse_type1_bin")))
cat("\n")

cat("CHECK 5 -- Section 5.5, both plug-ins grow more conservative with n_1\n")
gap_z <- pick(0.3, 0, 40, "type1_z_est") - pick(0.3, 0, 40, "type1_z_observed")
gap_z100 <- pick(0.3, 0, 100, "type1_z_est") - pick(0.3, 0, 100, "type1_z_observed")
cat(sprintf("  [--] %-52s %.3f then %.3f\n", "Z-test gap at p = 0.3, n1 = 40 and 100", gap_z, gap_z100))
gap_b <- pick(0.3, 0, 40, "type1_bin_est") - pick(0.3, 0, 40, "type1_bin_observed")
gap_b100 <- pick(0.3, 0, 100, "type1_bin_est") - pick(0.3, 0, 100, "type1_bin_observed")
cat(sprintf("  [--] %-52s %.3f then %.3f\n",
            "binomial gap at p = 0.3, n1 = 40 and 100", gap_b, gap_b100))
mono <- all(sapply(split(res, list(res$p, res$phi)), function(g) {
  o <- order(g$n1)
  all(diff((g$type1_z_est - g$type1_z_observed)[o]) > 0) }))
cat(sprintf("  [%s] %-52s\n", if (mono) "ok" else "XX",
            "Z gap widens monotonically in n_1 in all 6 (p, phi) cells"))
cat("\n")

cat("CHECK 6 -- Section 5.5, discreteness does not explain the binomial plug-in\n")
## The plug-in of Eq. (45) is itself a binomial tail at the same k_c, so the
## rejection region is identical for the estimate and for the truth.  What that
## means arithmetically: the Observed binomial rate and its plug-in differ only
## through the success probability, p_0 versus p_0 + Delta p.
cat(sprintf("  [--] %-52s %s\n", "k_c by p (n = 200, alpha = 0.025)",
            paste(sprintf("p=%.1f: %d", P_GRID,
                          sapply(P_GRID, function(pp) binom_crit(N_TOTAL, pp, ALPHA))),
                  collapse = "; ")))
cat(sprintf("  [--] %-52s %s\n", "attained size of the binomial test at p_0 (no bias)",
            paste(sprintf("%.4f",
                          sapply(P_GRID, function(pp)
                            pbinom(binom_crit(N_TOTAL, pp, ALPHA), N_TOTAL, pp,
                                   lower.tail = FALSE))), collapse = ", ")))
cat(sprintf("       the binomial test is conservative before any selection bias enters,\n"))
cat(sprintf("       which is why its inflation factor (1.34x) is below the Z-test's (1.85x)\n"))
cat("\n")

cat("CHECK 7 -- Section 5.5, phi has negligible effect on the Type I error HERE\n")
d <- sapply(P_GRID, function(pp) sapply(N1_GRID, function(nn)
  abs(res$type1_z_observed[res$p == pp & res$phi == 0 & res$n1 == nn] -
      res$type1_z_observed[res$p == pp & res$phi == -0.3 & res$n1 == nn])))
cat(sprintf("  [--] %-52s %.5f\n",
            "largest |Obs(phi=0) - Obs(phi=-0.3)| for the Z-test", max(d)))
cat(sprintf("       (Monte Carlo SE of such a difference is about %.5f)\n",
            sqrt(2) * mean(res$mcse_type1_z)))
cat("\n")

cat("CHECK 8 -- Supplement S7, the Z-test's discrete rejection region and its plug-in\n")
## The Z-test plug-in equals the nominal 0.025 at zero bias, but the Z-test
## rejects on a lattice of N + 1 values of the pooled rate, so its size without
## selection is not 0.025.  Where the selection bias is small, that excess is
## larger than the plug-in's overstatement.
z_size <- sapply(P_GRID, function(pp) {
  x <- 0:N_TOTAL
  sum(dbinom(x[(x / N_TOTAL - pp) / sqrt(pp * (1 - pp) / N_TOTAL) > qnorm(1 - ALPHA)], N_TOTAL, pp))
})
chk("Z-test size without selection at p = 0.3, 0.4, 0.5", round(z_size, 3),
    c(0.028, 0.026, 0.028), 1e-9, "%.3f")
cat(sprintf("  [--] %-52s %s\n", "the same, to 4 decimals", paste(sprintf("%.4f", z_size), collapse = ", ")))
below <- res[round(res$type1_z_est, 4) < round(res$type1_z_observed, 4), ]
ok8 <- nrow(below) == 1 && below$p == 0.5 && below$phi == 0 && below$n1 == 40 &&
  abs(round(below$type1_z_observed, 4) - round(below$type1_z_est, 4) - 0.0002) < 1e-9
cat(sprintf("  [%s] %-52s %s\n", if (!EXACT) "--" else if (ok8) "ok" else "XX",
            "one Z Est < Obs: p = 0.5, phi = 0, n1 = 40, by 0.0002",
            paste(sprintf("p = %.1f, phi = %.1f, n1 = %d, by %.4f", below$p, below$phi, below$n1,
                          round(below$type1_z_observed, 4) - round(below$type1_z_est, 4)),
                  collapse = "; ")))
cat("\n")

cat(strrep("=", 100), "\n")
cat(sprintf("Table 7: %d disagreements with the manuscript (nsim = %s).\n",
            diffs, format(NSIM, big.mark = ",", scientific = FALSE)))
cat(strrep("=", 100), "\n")

if (nzchar(Sys.getenv("DOSEOPT_CSV"))) {
  f <- file.path(Sys.getenv("DOSEOPT_CSV"), "table07_recomputed.csv")
  write.csv(res, f, row.names = FALSE); cat("wrote", f, "\n")
}
