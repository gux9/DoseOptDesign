# =============================================================================
# fig_type1_fraction.R
#
# SUPPORTS: Equation (43) (\label{eq:shift_fraction}), Figure 4
#           (\label{fig:type1_fraction}) and Section 5.5.4 ("Dependence on
#           the Total Sample Size and Accuracy of the Plug-ins") of the paper.
#
# WHAT THIS SCRIPT DOES
#   Type I error of the pooled confirmatory tests under the null, for total
#   sample sizes N = n_1 + n_2 in {200, 400, 600} and Stage 1 fractions
#   n_1 / N in {0.1, ..., 0.5}:
#     - Z-test and exact binomial test on the pooled response rate
#       (null_case_simulation.R, the engine of Tables 6-7);
#     - two-sample log-rank test at rho_c = 0.7 (tte_simulation.R, the engine
#       of the TTE tables).
#   Other settings as in Tables 6 and 8:
#   p = 0.4, q = 0.8, phi = 0, u = (1, 0.8, 0.2, 0), lambda_u = 0.
#
#   Checks: (i) the design-value Z-test plug-in is the same for every N at a
#   given fraction (Eq. 43); (ii) N = 200, n_1 = 40 and 80
#   reproduce Table 7 within Monte Carlo error.
#
# Output: figures/fig_type1_fraction.pdf and tables/fig_type1_fraction.csv
# (the plotted values; DOSEOPT_REPLOT=1 redraws the figure from it).  10^6 binary and
# 10^6 time-to-event replications per scenario, the latter in parallel: about
# 1.5 CPU-hours, so about 25 minutes on 4 cores.  DOSEOPT_NSIM overrides both.
#
#   Rscript scripts/fig_type1_fraction.R
# =============================================================================

.this_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  m <- grep("^--file=", a)
  if (length(m)) return(dirname(normalizePath(sub("^--file=", "", a[m[1]]))))
  if (!is.null(sys.frames()[[1]]$ofile))
    return(dirname(normalizePath(sys.frames()[[1]]$ofile)))
  getwd()
}
source(file.path(.this_dir(), "dose_opt_core.R"))
source(file.path(.this_dir(), "null_case_simulation.R"))
source(file.path(.this_dir(), "tte_simulation.R"))
source(file.path(.this_dir(), "plot_style.R"))


# =============================================================================
# DESIGN PARAMETERS
# =============================================================================

P0        <- 0.4
Q_NULL    <- 0.8
PHI       <- 0
U_SCORES  <- c(1, 0.8, 0.2, 0)
LAMBDA_U  <- 0
ALPHA     <- 0.025
N_TOTALS  <- c(200, 400, 600)
FRACTIONS <- c(0.1, 0.2, 0.3, 0.4, 0.5)
RHO_C     <- 0.7
LAMBDA_0  <- 0.1; ENTRY_MAX <- 52; ADMIN_CEN <- 76; TAU <- 24
NSIM_BIN  <- nsim_from_env(1e6)
NSIM_TTE  <- tte_nsim_from_env(1e6)
SEED0     <- 20261121
OUT_PDF   <- repo_path("figures", "fig_type1_fraction.pdf")
OUT_CSV   <- repo_path("tables", "fig_type1_fraction.csv")   # data behind the figure
REPLOT    <- nzchar(Sys.getenv("DOSEOPT_REPLOT")) && file.exists(OUT_CSV)

## Table 7, p = 0.4, phi = 0, N = 200
PUBLISHED <- data.frame(n1 = c(40, 80), z = c(0.0409, 0.0454), bin = c(0.0297, 0.0328))


# =============================================================================
# SIMULATION
# =============================================================================

## DOSEOPT_REPLOT=1 redraws the figure from OUT_CSV without simulating.
grid <- expand.grid(frac = FRACTIONS, N = N_TOTALS)
grid$n1 <- round(grid$frac * grid$N)
res <- vector("list", nrow(grid))
t0 <- Sys.time()
if (REPLOT) cat("DOSEOPT_REPLOT set: reading", OUT_CSV, "\n")
for (i in seq_len(nrow(grid))[!REPLOT]) {
  n1 <- grid$n1[i]; N <- grid$N[i]
  b <- simulate_null_binary(P0, Q_NULL, PHI, U_SCORES, n1, N - n1, LAMBDA_U,
                            nsim = NSIM_BIN, seed = SEED0 + i, alpha = ALPHA)
  res[[i]] <- data.frame(grid[i, ],
                         z_obs = b$type1_z_observed, z_plugin = b$type1_z_design,
                         bin_obs = b$type1_bin_observed, bin_plugin = b$type1_bin_design)
  cat(sprintf("  [%2d/%d] binary  N = %3d  n1 = %3d  (%.0f s elapsed)\n", i, nrow(grid), N, n1,
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
if (REPLOT) {
  res <- read.csv(OUT_CSV)
} else {
  ## The log-rank scenarios run in parallel, with the same seeds as before, so
  ## the result does not depend on the number of workers.
  cfgs <- lapply(grid$N, function(N)
    tte_config(q_null = Q_NULL, phi = PHI, u = U_SCORES, lambda_u = LAMBDA_U,
               n_total = N, lambda_0 = LAMBDA_0, entry_max = ENTRY_MAX,
               admin_cen = ADMIN_CEN, tau = TAU, alpha = ALPHA))
  cat(sprintf("  log-rank: %d scenarios at %s replications on %d worker(s) ...\n",
              nrow(grid), format(NSIM_TTE, big.mark = ",", scientific = FALSE),
              min(doseopt_cores(), nrow(grid))))
  s <- tte_scenarios(data.frame(p = P0, rho_c = RHO_C, n1 = grid$n1), cfgs,
                     seeds = SEED0 + 100 + seq_len(nrow(grid)), nsim = NSIM_TTE,
                     sources = file.path(.this_dir(), c("dose_opt_core.R", "tte_simulation.R")))
  res <- do.call(rbind, res)
  res$lr_obs <- s$score_obs; res$lr_plugin <- s$cox_est
  cat(sprintf("  done in %.0f s\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
if (!REPLOT) {
  dir.create(dirname(OUT_CSV), showWarnings = FALSE, recursive = TRUE)
  write.csv(res, OUT_CSV, row.names = FALSE)
}

cat("\nType I error (observed; plug-in in parentheses)\n")
cat(sprintf("%5s %5s %5s %17s %17s %17s\n", "N", "n1", "n1/N", "Z-test", "binomial", "log-rank"))
for (i in seq_len(nrow(res))) with(res[i, ],
  cat(sprintf("%5d %5d %5.2f   %.4f (%.4f)   %.4f (%.4f)   %.4f (%.4f)\n",
              N, n1, frac, z_obs, z_plugin, bin_obs, bin_plugin, lr_obs, lr_plugin)))

spread <- tapply(res$z_plugin, res$frac, function(x) diff(range(x)))
cat(sprintf("\n  [%s] Z-test plug-in identical across N at each fraction (max spread %.1e)\n",
            if (max(spread) < 1e-12) "ok" else "XX", max(spread)))
mcse <- function(x, n) sqrt(x * (1 - x) / n)
for (j in seq_len(nrow(PUBLISHED))) {
  r <- res[res$N == 200 & res$n1 == PUBLISHED$n1[j], ]
  dz <- (r$z_obs - PUBLISHED$z[j]) / (sqrt(2) * mcse(r$z_obs, NSIM_BIN))
  db <- (r$bin_obs - PUBLISHED$bin[j]) / (sqrt(2) * mcse(r$bin_obs, NSIM_BIN))
  cat(sprintf("  [%s] N = 200, n1 = %d vs Table 7: Z %.4f vs %.4f, binomial %.4f vs %.4f (%.1f, %.1f SE)\n",
              if (abs(dz) < 3 && abs(db) < 3) "ok" else "XX", PUBLISHED$n1[j],
              r$z_obs, PUBLISHED$z[j], r$bin_obs, PUBLISHED$bin[j], dz, db))
}
for (f in FRACTIONS) {
  r <- res[res$frac == f, ]
  cat(sprintf("  n1/N = %.1f: range over N  Z %.4f-%.4f, binomial %.4f-%.4f, log-rank %.4f-%.4f\n",
              f, min(r$z_obs), max(r$z_obs), min(r$bin_obs), max(r$bin_obs),
              min(r$lr_obs), max(r$lr_obs)))
}


# =============================================================================
# FIGURE
# =============================================================================

## Design-value Z-test plug-in as a function of the fraction alone (Eq. 43)
pv   <- calc_pi(P0, Q_NULL, PHI)
kfac <- cov_XU(pv, U_SCORES) /
  (sqrt(utility_moments(pv, U_SCORES)$sigma2) * sqrt(base::pi * P0 * (1 - P0)))
f_fine <- seq(min(FRACTIONS), max(FRACTIONS), by = 0.005)
z_curve <- 1 - pnorm(qnorm(1 - ALPHA) - sqrt(f_fine) * kfac)

panels <- list(list(col = "z_obs",   title = "Z-test, pooled response rate"),
               list(col = "bin_obs", title = "Exact binomial test, pooled response rate"),
               list(col = "lr_obs",  title = expression("Log-rank test, " * rho[c] == 0.7)))
yr <- c(0.02, max(res[, c("z_obs", "bin_obs", "lr_obs")], z_curve) * 1.03)

fig_device(OUT_PDF, width = 7.0, height = 2.9)
layout(matrix(c(1, 2, 3, 4, 4, 4), 2, byrow = TRUE), heights = c(1, 0.15))
for (k in seq_along(panels)) {
  fig_par(mar = c(3.1, if (k == 1) 3.6 else 2.2, 1.8, 0.6))
  plot(NA, xlim = c(0.05, 0.55), ylim = yr, axes = FALSE, xlab = "", ylab = "",
       xaxs = "i")
  fig_grid(x = FRACTIONS, y = pretty(yr))
  abline(h = ALPHA, col = STYLE$muted, lty = 3)
  if (k == 1) lines(f_fine, z_curve, col = STYLE$ink2, lwd = 1)
  for (j in seq_along(N_TOTALS)) {
    r <- res[res$N == N_TOTALS[j], ]
    lines(r$frac, r[[panels[[k]]$col]], col = STYLE$series[j], lty = STYLE$lty[j], lwd = 1.6)
    points(r$frac, r[[panels[[k]]$col]], col = STYLE$series[j], pch = STYLE$pch[j], cex = 0.9)
  }
  axis(1, at = FRACTIONS, labels = sprintf("%.1f", FRACTIONS))
  axis(2, at = pretty(yr), labels = if (k == 1) sprintf("%.3f", pretty(yr)) else FALSE)
  title(xlab = expression("Stage 1 fraction, " * n[1] / (n[1] + n[2])))
  if (k == 1) title(ylab = "Type I error")
  title(main = panels[[k]]$title, line = 0.6)
  box(col = STYLE$axis)
}
par(mar = c(0, 0, 0, 0)); plot.new()
legend("center", horiz = TRUE, bty = "n", cex = 0.9, text.col = STYLE$ink,
       legend = c(sprintf("N = %d", N_TOTALS), "Z-test plug-in", "nominal 0.025"),
       col = c(STYLE$series, STYLE$ink2, STYLE$muted),
       lty = c(STYLE$lty, 1, 3), lwd = c(1.6, 1.6, 1.6, 1, 1),
       pch = c(STYLE$pch, NA, NA), seg.len = 2.2, x.intersp = 0.5,
       text.width = c(0.08, 0.08, 0.08, 0.12, 0.12))
invisible(dev.off())
cat("\nwrote", OUT_PDF, "\n")
