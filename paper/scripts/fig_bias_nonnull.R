# =============================================================================
# fig_bias_nonnull.R
#
# SUPPORTS: Equation (32) (\label{eq:bias_nonnull}), Figure 2
#           (\label{fig:bias_nonnull}) and the numbers of Section 4.2
#           ("Bias When the Doses Differ") of the paper.
#
# WHAT THIS SCRIPT DOES
#   The bias of the selected dose's response rate, measured against that
#   dose's own true rate, E[phat_sel - p_J], for the base-case design
#   (p = 0.3, q = 0.5, delta = 0.10, d = 0.15, phi = 0, targets 0.8, exact
#   n = 46, lambda_u = 0), along two paths away from the null:
#     efficacy: Dose L = (p - t, q), Dose H = (p, q),      t >= 0
#     safety:   Dose L = (p, q),     Dose H = (p, q - s),  s >= 0
#   The analytical value is Proposition 1(a) with n_2 = 0.  Monte Carlo
#   (outcome counts per arm, as in null_case_simulation.R) checks it at
#   selected points, including the five values quoted in Section 4.2.
#
# Output: figures/fig_bias_nonnull.pdf.  Runtime about 10 seconds at the default
# 10^6 replications per point (override with DOSEOPT_NSIM).
#
#   Rscript scripts/fig_bias_nonnull.R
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
source(file.path(.this_dir(), "plot_style.R"))


# =============================================================================
# DESIGN PARAMETERS
# =============================================================================

P <- 0.3; Q <- 0.5; DELTA <- 0.10; D_SAFE <- 0.15; PHI <- 0
ALPHA    <- 0.8
LAMBDA_U <- 0
U        <- calc_utility(DELTA / D_SAFE)                     # (1, 0.6, 0.4, 0)
N1       <- design_exact(scenario_moments(P, Q, DELTA, D_SAFE, PHI, U),
                         ALPHA, ALPHA, U)$n                   # 46
T_CURVE  <- seq(0, 0.20, by = 0.0025)          # efficacy path, p_H - p_L
S_CURVE  <- seq(0, 0.30, by = 0.0025)          # safety path,   q_L - q_H
T_MC     <- c(0, 0.025, 0.05, 0.075, 0.10, 0.15)
S_MC     <- c(0.0375, 0.075, 0.1125, 0.15, 0.225)
NSIM     <- {v <- Sys.getenv("DOSEOPT_NSIM"); if (nzchar(v)) as.numeric(v) else 1e6}
SEED0    <- 20261121
OUT_PDF  <- repo_path("figures", "fig_bias_nonnull.pdf")


# =============================================================================
# ANALYTICAL BIAS  (Proposition 1(a) with n_2 = 0)
# =============================================================================

#' E[phat_sel - p_J] and the standardized utility difference Delta mu / omega.
bias_nonnull <- function(pL, qL, pH, qH) {
  piL <- calc_pi(pL, qL, PHI); piH <- calc_pi(pH, qH, PHI)
  mL  <- utility_moments(piL, U); mH <- utility_moments(piH, U)
  omega <- sqrt((mL$sigma2 + mH$sigma2) / N1)
  dmu   <- mH$mu - mL$mu
  c(bias = (cov_XU(piH, U) + cov_XU(piL, U)) / (N1 * omega) *
          dnorm((LAMBDA_U - dmu) / omega),
    z = dmu / omega)
}

#' Monte Carlo estimate of E[phat_sel - p_J] and its standard error.
mc_bias <- function(pL, qL, pH, qH, nsim, seed, chunk = 1e5) {
  draw <- function(m, p, q) {
    pv  <- calc_pi(p, q, PHI)
    nX  <- rbinom(m, N1, p)
    n11 <- rbinom(m, nX, pv[1] / (pv[1] + pv[2]))
    n01 <- rbinom(m, N1 - nX, pv[3] / (pv[3] + pv[4]))
    cbind(n11, n10 = nX - n11, n01 = n01, n00 = N1 - nX - n01)
  }
  set.seed(seed)
  s1 <- s2 <- 0; done <- 0
  while (done < nsim) {
    m <- min(chunk, nsim - done)
    A <- draw(m, pL, qL); B <- draw(m, pH, qH)
    take_H <- as.vector((B %*% U - A %*% U) / N1) > LAMBDA_U
    p_sel  <- ifelse(take_H, B[, "n11"] + B[, "n10"], A[, "n11"] + A[, "n10"]) / N1
    err    <- p_sel - ifelse(take_H, pH, pL)
    s1 <- s1 + sum(err); s2 <- s2 + sum(err^2); done <- done + m
  }
  mean <- s1 / nsim
  c(mc = mean, se = sqrt((s2 / nsim - mean^2) / nsim))
}

eff  <- t(sapply(T_CURVE, function(t) bias_nonnull(P - t, Q, P, Q)))
saf  <- t(sapply(S_CURVE, function(s) bias_nonnull(P, Q, P, Q - s)))

mc_pts <- rbind(
  data.frame(path = "efficacy", step = T_MC,
             t(sapply(seq_along(T_MC), function(i) {
               t <- T_MC[i]
               c(bias_nonnull(P - t, Q, P, Q), mc_bias(P - t, Q, P, Q, NSIM, SEED0 + i))
             }))),
  data.frame(path = "safety", step = S_MC,
             t(sapply(seq_along(S_MC), function(i) {
               s <- S_MC[i]
               c(bias_nonnull(P, Q, P, Q - s), mc_bias(P, Q, P, Q - s, NSIM, SEED0 + 100 + i))
             }))))

cat(sprintf("Base-case design: u = (%s), n_1 = %d, lambda_u = %g, nsim = %s per point\n\n",
            paste(U, collapse = ", "), N1, LAMBDA_U,
            format(NSIM, big.mark = ",", scientific = FALSE)))
cat(sprintf("%-9s %7s %9s %9s %9s %8s %6s\n",
            "path", "step", "dmu/omega", "formula", "MC", "MC se", "z"))
for (i in seq_len(nrow(mc_pts))) with(mc_pts[i, ],
  cat(sprintf("%-9s %7.4f %+9.3f %9.5f %9.5f %8.5f %+6.1f\n",
              path, step, z, bias, mc, se, (mc - bias) / se)))
cat("\nSection 4.2 values (formula, rounded):\n")
q42 <- c(null = bias_nonnull(P, Q, P, Q)[["bias"]],
         `half S_H (dp = 0.05)`   = bias_nonnull(P - 0.05, Q, P, Q)[["bias"]],
         `S_H (dp = 0.10)`        = bias_nonnull(P - DELTA, Q, P, Q)[["bias"]],
         `half S_L (dq = 0.075)`  = bias_nonnull(P, Q, P, Q - D_SAFE / 2)[["bias"]],
         `S_L (dq = 0.15)`        = bias_nonnull(P, Q, P, Q - D_SAFE)[["bias"]])
for (k in names(q42)) cat(sprintf("  %-24s %.3f  (%.0f%% of the null value)\n",
                                  k, q42[[k]], 100 * q42[[k]] / q42[["null"]]))


# =============================================================================
# FIGURE
# =============================================================================

fig_device(OUT_PDF, width = 4.6, height = 3.2)
fig_par(mar = c(3.3, 4.6, 0.8, 0.8))
xr <- c(0, max(eff[, "z"], -saf[, "z"]))
yr <- c(0, max(eff[, "bias"], saf[, "bias"]) * 1.05)
plot(NA, xlim = xr, ylim = yr, axes = FALSE, xlab = "", ylab = "", xaxs = "i")
fig_grid(x = seq(0, 2, 0.5), y = pretty(yr))
lines(eff[, "z"], eff[, "bias"], col = STYLE$series[1], lty = STYLE$lty[1], lwd = 2)
lines(-saf[, "z"], saf[, "bias"], col = STYLE$series[2], lty = STYLE$lty[2], lwd = 2)
e <- mc_pts$path == "efficacy"
points(mc_pts$z[e], mc_pts$mc[e], pch = STYLE$pch[1], col = STYLE$series[1], cex = 1.1)
points(-mc_pts$z[!e], mc_pts$mc[!e], pch = STYLE$pch[2], col = STYLE$series[2], cex = 1.1)
## the two design scenarios, on their own curves
sh <- bias_nonnull(P - DELTA, Q, P, Q); sl <- bias_nonnull(P, Q, P, Q - D_SAFE)
points(c(sh[["z"]], -sl[["z"]]), c(sh[["bias"]], sl[["bias"]]), pch = 21, bg = "white",
       col = STYLE$ink, cex = 1.3)
text(sh[["z"]], sh[["bias"]], expression(S[H]), pos = 1, offset = 0.6, col = STYLE$ink, cex = 0.9)
text(-sl[["z"]], sl[["bias"]], expression(S[L]), pos = 3, offset = 0.6, col = STYLE$ink, cex = 0.9)
axis(1, at = seq(0, 2, 0.5)); axis(2, at = pretty(yr))
title(xlab = expression("Standardized true utility difference, " *
                          group("|", mu[H] - mu[L], "|") / omega))
title(ylab = expression("Bias, " * E * group("[", hat(p)[sel] - p[J], "]")), line = 2.9)
legend("topright", bty = "n", cex = 0.85, text.col = STYLE$ink, inset = c(0.01, 0.02),
       legend = c("Dose H better in efficacy", "Dose L better in safety",
                  "lines: formula; points: simulation"),
       col = c(STYLE$series[1:2], NA), lty = c(STYLE$lty[1:2], NA), lwd = c(2, 2, NA),
       pch = c(STYLE$pch[1:2], NA), seg.len = 2.4)
box(col = STYLE$axis)
invisible(dev.off())
cat("\nwrote", OUT_PDF, "\n")
