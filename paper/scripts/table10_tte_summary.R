# =============================================================================
# table10_tte_summary.R
#
# SUPPORTS: Supplementary Table S4 (\label{tab:S-tte_summary}) and Table 8
#           (\label{tab:tte_summary}), which repeats its binary and log-rank
#           rows, and the time-to-event statements of Section 5.5.4 and the
#           Discussion.
#
# Table S4 has two kinds of row:
#   * the four TTE rows, each a mean over the 12 scenarios of Table S3 at one
#     rho_c, together with the ratio to the nominal alpha;
#   * two binary reference rows, means over the 12 phi = 0 scenarios of Table 7,
#     which do not depend on rho_c at all and are repeated across the columns.
# Both are recomputed here, from the two shared engines.
#
# The binary rows run at 10^6 replications (they are cheap).  The TTE rows use
# the same 10^6 default, scenarios and seeds as table08_type1_tte.R (Table S3),
# and reuse its saved simulations from scripts/cache/ when every input matches.
#   DOSEOPT_NSIM=20000 Rscript scripts/table10_tte_summary.R   # quick check
#
#   Rscript scripts/table10_tte_summary.R      # ~1 minute after table08_type1_tte.R
# =============================================================================


# --- Load the shared scripts up front ----------------------------------------
# dose_opt_core.R       : the formulas
# tte_simulation.R      : the TTE engine, shared with table08_type1_tte.R
# null_case_simulation.R: the binary engine, shared with the scripts for
#                         Tables 6 and 7 and Section 5.5
.this_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  m <- grep("^--file=", a)
  if (length(m)) return(dirname(normalizePath(sub("^--file=", "", a[m[1]]))))
  if (!is.null(sys.frames()[[1]]$ofile))
    return(dirname(normalizePath(sys.frames()[[1]]$ofile)))
  getwd()
}
CORE <- file.path(.this_dir(), "dose_opt_core.R")
TTER <- file.path(.this_dir(), "tte_simulation.R")
SIMR <- file.path(.this_dir(), "null_case_simulation.R")
source(CORE); source(TTER); source(SIMR)
cat("Loaded", basename(CORE), "- version", DOSE_OPT_CORE_VERSION, "\n")
cat("Loaded", basename(TTER), "\n")
cat("Loaded", basename(SIMR), "\n\n")


# =============================================================================
# DESIGN PARAMETERS  (table note: means over the 12 scenarios at phi = 0)
# =============================================================================

P_GRID    <- c(0.3, 0.4, 0.5)
Q_NULL    <- 0.8
PHI       <- 0.0
RHO_C     <- c(0.7, 0.3, 0.0)
N1_GRID   <- c(40, 60, 80, 100)
N_TOTAL   <- 200
U_SCORES  <- c(1, 0.8, 0.2, 0)
LAMBDA_U  <- 0

LAMBDA_0  <- 0.1
ENTRY_MAX <- 52
ADMIN_CEN <- 76
TAU       <- 24
ALPHA     <- 0.025

NSIM_TTE  <- tte_nsim_from_env(1e6)
EXACT     <- NSIM_TTE == 1e6         # the manuscript's run: same seeds, same values
NSIM_BIN  <- 1e6                  # the binary rows cost almost nothing
SEED0     <- 20260815

CFG <- tte_config(q_null = Q_NULL, phi = PHI, u = U_SCORES,
                  lambda_u = LAMBDA_U, n_total = N_TOTAL,
                  lambda_0 = LAMBDA_0, entry_max = ENTRY_MAX,
                  admin_cen = ADMIN_CEN, tau = TAU, alpha = ALPHA)


# =============================================================================
# PUBLISHED VALUES  (mean, factor) at rho_c = 0.7, 0.3, 0: Supplementary
# Table S4; Table 8 repeats the binary rows and the log-rank (score) row.
# =============================================================================
# Rows are named after the statistic: "Two-sample log-rank" holds the LIKELIHOOD
# RATIO test (row "Two-sample likelihood ratio" of Table S4) and "Two-sample Cox
# score" the log-rank test (row "Two-sample log-rank (score)").  From this
# script's run at the default 10^6 replications (EXACT below).
PUB <- rbind(
  "Binary Z-test (reference)"   = c(0.0463, 1.85, 0.0463, 1.85, 0.0463, 1.85),
  "Binary binomial (reference)" = c(0.0334, 1.34, 0.0334, 1.34, 0.0334, 1.34),
  "Landmark Z-test"             = c(0.0309, 1.24, 0.0272, 1.09, 0.0245, 0.98),
  "One-sample exponential"      = c(0.0295, 1.18, 0.0248, 0.99, 0.0214, 0.86),
  "Two-sample log-rank"         = c(0.0322, 1.29, 0.0281, 1.12, 0.0253, 1.01),
  "Two-sample Cox score"        = c(0.0325, 1.30, 0.0284, 1.13, 0.0255, 1.02))
PUB_RHO_TX <- c(0.53, 0.22, 0.00)


# =============================================================================
# 1.  THE BINARY REFERENCE ROWS  (12 scenarios at phi = 0)
# =============================================================================

cat(sprintf("Simulating the 12 binary scenarios at %s replications ...\n",
            format(NSIM_BIN, big.mark = ",", scientific = FALSE)))
bgrid <- expand.grid(n1 = N1_GRID, p = P_GRID)
bgrid <- bgrid[order(match(bgrid$p, P_GRID), bgrid$n1), ]
t0 <- Sys.time()
bin <- do.call(rbind, lapply(seq_len(nrow(bgrid)), function(i) {
  simulate_null_binary(p = bgrid$p[i], q = Q_NULL, phi = PHI, u = U_SCORES,
                       n1 = bgrid$n1[i], n2 = N_TOTAL - bgrid$n1[i],
                       lambda_u = LAMBDA_U, nsim = NSIM_BIN,
                       seed = SEED0 + i, alpha = ALPHA)
}))
cat(sprintf("done in %.1f s\n\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))


# =============================================================================
# 2.  THE TTE ROWS  (12 scenarios at each rho_c)
# =============================================================================

tgrid <- expand.grid(n1 = N1_GRID, p = P_GRID, rho_c = RHO_C)
tgrid <- tgrid[order(match(tgrid$rho_c, RHO_C), match(tgrid$p, P_GRID), tgrid$n1), ]

cat(sprintf("Simulating %d TTE scenarios at %s replications each on %d worker(s) ...\n",
            nrow(tgrid), format(NSIM_TTE, big.mark = ",", scientific = FALSE),
            min(doseopt_cores(), nrow(tgrid))))
t0  <- Sys.time()
## Same scenarios, configuration and seeds as table08_type1_tte.R, so its
## cached run is reused (tte_scenarios() checks that every input matches).
tte <- tte_scenarios(tgrid, CFG, seeds = SEED0 + seq_len(nrow(tgrid)), nsim = NSIM_TTE,
                     chunk = 2000, sources = c(CORE, TTER),
                     cache = file.path(.this_dir(), "cache", "tte_tables_8_10.rds"))
cat(sprintf("done in %.1f s\n\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))


# =============================================================================
# 3.  ASSEMBLE THE TABLE
# =============================================================================

by_rho <- function(col) sapply(RHO_C, function(r) mean(tte[[col]][tte$rho_c == r]))
## The binary rows do not depend on rho_c; the manuscript repeats one value
## across the three columns and attributes the small differences it shows to
## Monte Carlo variability between the runs.
bin_row <- function(col) rep(mean(bin[[col]]), 3)

GOT <- rbind(
  "Binary Z-test (reference)"   = bin_row("type1_z_observed"),
  "Binary binomial (reference)" = bin_row("type1_bin_observed"),
  "Landmark Z-test"             = by_rho("lm_obs"),
  "One-sample exponential"      = by_rho("ex_obs"),
  "Two-sample log-rank"         = by_rho("lrt_obs"),    # likelihood ratio test
  "Two-sample Cox score"        = by_rho("score_obs"))  # log-rank (score) test

cat(strrep("=", 96), "\n")
cat("TABLE S4 -- recomputed.  Manuscript values in brackets.\n")
cat(strrep("=", 96), "\n")
cat(sprintf("%-28s %-21s %-21s %-21s\n", "Test",
            "     rho_c = 0.7", "     rho_c = 0.3", "     rho_c = 0"))
cat(sprintf("%-28s %-21s %-21s %-21s\n", "",
            "Mean  Factor  [ms.]", "Mean  Factor  [ms.]", "Mean  Factor  [ms.]"))
cat(strrep("-", 96), "\n")
for (i in seq_len(nrow(GOT))) {
  cells <- sapply(1:3, function(k) sprintf("%.4f %5.2fx [%.4f]",
                                           GOT[i, k], GOT[i, k] / ALPHA,
                                           PUB[i, 2 * k - 1]))
  cat(sprintf("%-28s %-21s %-21s %-21s\n", rownames(GOT)[i],
              cells[1], cells[2], cells[3]))
}
cat(strrep("-", 96), "\n")
cat(sprintf("%-28s %-21s %-21s %-21s\n", "rho_TX (realised Pearson)",
            sprintf("%.3f          [%.2f]", by_rho("rho_TX")[1], PUB_RHO_TX[1]),
            sprintf("%.3f          [%.2f]", by_rho("rho_TX")[2], PUB_RHO_TX[2]),
            sprintf("%.3f          [%.2f]", by_rho("rho_TX")[3], PUB_RHO_TX[3])))
cat(strrep("=", 96), "\n\n")


# =============================================================================
# 4.  COMPARISON
# =============================================================================

## SE of a 12-scenario mean.  The binary rows are far more precise than the TTE
## rows because they run at 10^6 replications and involve no Cox fit.
se_tte <- sqrt(mean(GOT[3:6, ]) * (1 - mean(GOT[3:6, ])) / NSIM_TTE) / sqrt(12)
se_bin <- mean(bin$mcse_type1_z) / sqrt(12)

cat("CHECK 1 -- every mean of Table S4 against the manuscript\n")
bad <- 0L
for (i in seq_len(nrow(GOT))) for (k in 1:3) {
  se  <- if (i <= 2) se_bin else se_tte
  d   <- abs(GOT[i, k] - PUB[i, 2 * k - 1])
  ok  <- if (EXACT) d <= 5e-5 + 1e-12 else d <= 3 * sqrt(se^2 + (PUB[i, 2 * k - 1] * (1 - PUB[i, 2 * k - 1]) / 1e6) / 12)
  if (!ok) {
    bad <- bad + 1L
    cat(sprintf("  MISMATCH  %-28s rho_c = %.1f : recomputed %.4f, manuscript %.4f\n",
                rownames(GOT)[i], RHO_C[k], GOT[i, k], PUB[i, 2 * k - 1]))
  }
}
cat(sprintf("  [%s] %d of %d means agree %s\n", if (bad == 0) "ok" else "XX", 18 - bad, 18,
            if (EXACT) "to the printed 4 decimals" else
              sprintf("within 3 SE (SE of a 12-scenario mean: %.5f binary, %.5f TTE)", se_bin, se_tte)))
cat("\n")

cat("CHECK 2 -- inflation factors (Table 8, Table S4, Section 5.5)\n")
for (i in seq_len(nrow(GOT))) {
  f <- GOT[i, ] / ALPHA
  cat(sprintf("  %-28s %5.2fx %5.2fx %5.2fx   [ms. %5.2fx %5.2fx %5.2fx]\n",
              rownames(GOT)[i], f[1], f[2], f[3],
              PUB[i, 2], PUB[i, 4], PUB[i, 6]))
}
cat("\n")

cat("CHECK 3 -- the time-to-event claims of Section 5.5, Supplement S3 and the Discussion\n")
## Specific figures are checked at the default nsim; at other nsim they are shown.
chk <- function(label, ok, detail)
  cat(sprintf("  [%s] %-56s %s\n", if (!EXACT) "--" else if (ok) "ok" else "XX", label, detail))
f0 <- GOT[, 3] / ALPHA           # rho_c = 0
f3 <- GOT[, 2] / ALPHA
f7 <- GOT[, 1] / ALPHA
TOLF <- if (EXACT) 0.005 else 0.06
chk("log-rank holds its size at rho_c = 0 (1.02x)", abs(f0[6] - 1.02) <= TOLF, sprintf("%.2fx", f0[6]))
chk("log-rank 1.13x at rho_c = 0.3 and 1.30x at 0.7", abs(f3[6] - 1.13) <= TOLF && abs(f7[6] - 1.30) <= TOLF,
    sprintf("%.2fx, %.2fx", f3[6], f7[6]))
chk("landmark holds its size at rho_c = 0 (0.98x)", abs(f0[3] - 0.98) <= TOLF, sprintf("%.2fx", f0[3]))
chk("one-sample exponential below nominal at rho_c = 0 (0.86x)", abs(f0[4] - 0.86) <= TOLF, sprintf("%.2fx", f0[4]))
chk("one-sample at or below nominal on average for rho_c <= 0.3", all(c(f0[4], f3[4]) <= 1 + 1e-9),
    sprintf("%.2fx, %.2fx", f0[4], f3[4]))
chk("TTE inflation well below the binary Z-test's (1.85x)", max(f7[3:6]) < f7[1],
    sprintf("largest TTE %.2fx against binary Z %.2fx", max(f7[3:6]), f7[1]))
cat("\n")

cat("CHECK 3b -- the time scale of the simulations (Section 5.1, Supplement S3, Limitations)\n")
## Deterministic consequences of LAMBDA_0, ENTRY_MAX, ADMIN_CEN and TAU.
chk3b <- function(label, ok, detail)
  cat(sprintf("  [%s] %-56s %s\n", if (ok) "ok" else "XX", label, detail))
cens <- 1 - CFG$expected_D / N_TOTAL
chk3b("median survival 6.9 weeks", round(log(2) / LAMBDA_0, 1) == 6.9, sprintf("%.2f weeks", log(2) / LAMBDA_0))
chk3b("every patient followed for at least 24 weeks", CFG$min_followup >= 24 && CFG$min_followup >= TAU,
      sprintf("%g weeks (tau = %g)", CFG$min_followup, TAU))
chk3b("1.7% of patients censored", round(100 * cens, 1) == 1.7, sprintf("%.2f%%", 100 * cens))
chk3b("24-week landmark survival 0.09", round(CFG$S0, 2) == 0.09, sprintf("%.4f", CFG$S0))
cat("\n")

cat("CHECK 4 -- the binary rows do not depend on rho_c (table notes)\n")
## They come from one binary simulation, so they are constant across the three
## columns here and in the manuscript.
cat(sprintf("  [%s] %-50s %.4f and %.4f\n",
            if (max(PUB[1, c(1, 3, 5)]) == min(PUB[1, c(1, 3, 5)]) &&
                max(PUB[2, c(1, 3, 5)]) == min(PUB[2, c(1, 3, 5)])) "ok" else "XX",
            "manuscript binary rows equal across rho_c", PUB[1, 1], PUB[2, 1]))
cat("\n")

cat("CHECK 5 -- the binary reference rows on the 12 phi = 0 scenarios\n")
## Section 5.5 quotes 1.85x and 1.34x over all 24 scenarios of Table 7
## (scripts/table09_test_summary.R); the 12 with phi = 0 give the same factors.
cat(sprintf("  [--] %-50s %.4f\n", "binary Z inflation on the 12 phi = 0 scenarios",
            mean(bin$type1_z_observed) / ALPHA))
cat(sprintf("  [--] %-50s %.4f\n", "binary binomial inflation on the same 12",
            mean(bin$type1_bin_observed) / ALPHA))
cat("\n")

cat(strrep("=", 96), "\n")
cat(sprintf("Table S4 recomputed: binary rows at nsim = %s, TTE rows at nsim = %s.\n",
            format(NSIM_BIN, big.mark = ",", scientific = FALSE),
            format(NSIM_TTE, big.mark = ",", scientific = FALSE)))
cat(strrep("=", 96), "\n")
