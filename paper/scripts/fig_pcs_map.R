# =============================================================================
# fig_pcs_map.R
#
# SUPPORTS: Figure 3 (\label{fig:pcs_map}) of the paper and the
#           paragraph "True differences other than the design scenarios"
#           (Section 5.3).
#
# WHAT THIS SCRIPT DOES
#   For three exact designs of Table 4 it computes, by
#   exact multinomial enumeration, the probability of selecting Dose H when
#   Dose L sits at the planning values (p, q) and Dose H at (p + dp, q + dq),
#   over a grid of (dp, dq).  No simulation.
#
#   Checks: (i) the exact designs reproduce n of Table 4;
#   (ii) the map at (dp, dq) = (0, -d) equals PCS_L of the design;
#   (iii) PCS_H recomputed with Dose L at (p - delta, q) equals the design's.
#
# Output: figures/fig_pcs_map.pdf and the numbers quoted in Section 5.3.
# Runtime about 30 seconds.
#
#   Rscript scripts/fig_pcs_map.R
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

DESIGNS <- data.frame(p = c(0.3, 0.3, 0.5), q = c(0.5, 0.5, 0.7),
                      delta = c(0.10, 0.15, 0.10), d = 0.15, phi = 0,
                      n_table = c(46, 33, 52))
ALPHA   <- 0.8                               # alpha_L = alpha_H
DP      <- seq(-0.20, 0.20, by = 0.01)       # p_H - p_L
DQ      <- seq(-0.30, 0.20, by = 0.01)       # q_H - q_L
DEN     <- 10
OUT_PDF <- repo_path("figures", "fig_pcs_map.pdf")


# =============================================================================
# EXACT PROBABILITY OF SELECTING DOSE H
# =============================================================================

#' Pr(Ubar_H - Ubar_L > lambda_u) for any pair of outcome distributions.
#' Same lattice and tie convention as attained_pcs() in dose_opt_core.R.
prob_select_H <- function(pmf_L, pi_H, u_int, n, lambda_u, den) {
  max_S <- n * max(u_int)
  cdf   <- cumsum(pmf_diff(pmf_L, pmf_S(pi_H, u_int, n)))
  cut   <- floor(lambda_u * den * n + 1e-9)
  1 - cdf[cut + max_S + 1L]
}

maps <- vector("list", nrow(DESIGNS))
cat(sprintf("%-28s %4s %4s %9s %9s %9s %9s\n", "design", "n", "tab",
            "PCS_L", "map", "PCS_H", "recomp"))
for (k in seq_len(nrow(DESIGNS))) with(DESIGNS[k, ], {
  u  <- calc_utility(delta / d)
  sm <- scenario_moments(p, q, delta, d, phi, u)
  de <- design_exact(sm, ALPHA, ALPHA, u, den = DEN)
  u_int <- round(u * DEN)

  pmf_L <- pmf_S(calc_pi(p, q, phi), u_int, de$n)
  P <- outer(DP, DQ, Vectorize(function(a, b)
         prob_select_H(pmf_L, calc_pi(p + a, q + b, phi), u_int, de$n,
                       de$lambda_u, DEN)))

  ## Checks (ii) and (iii)
  at_SL <- 1 - P[which.min(abs(DP)), which.min(abs(DQ + d))]
  pmf_L_SH <- pmf_S(calc_pi(p - delta, q, phi), u_int, de$n)
  re_SH <- prob_select_H(pmf_L_SH, calc_pi(p, q, phi), u_int, de$n,
                         de$lambda_u, DEN)
  cat(sprintf("%-28s %4d %4d %9.4f %9.4f %9.4f %9.4f  [%s]\n",
              sprintf("p=%.1f q=%.1f delta=%.2f", p, q, delta),
              de$n, n_table, de$PCS_L, at_SL, de$PCS_H, re_SH,
              if (de$n == n_table && abs(at_SL - de$PCS_L) < 1e-12 &&
                  abs(re_SH - de$PCS_H) < 1e-12) "ok" else "XX"))

  ## Correct-selection probability against the true utility difference
  dU   <- outer(DP, DQ, function(a, b) u[2] * a + u[3] * b)
  pcs  <- ifelse(dU > 0, P, 1 - P)
  dsg  <- delta / (1 + delta / d)                  # design utility difference
  far  <- abs(dU) >= dsg - 1e-12
  line <- abs(dU) < 1e-12
  maps[[k]] <<- list(P = P, u = u, n = de$n, lambda_u = de$lambda_u,
                     p = p, q = q, delta = delta, d = d,
                     min_pcs_far = min(pcs[far]), design_diff = dsg,
                     on_line = range(P[line]))
})

cat("\nSection 5.3 numbers\n")
for (m in maps)
  cat(sprintf(paste0("  p=%.1f q=%.1f delta=%.2f n=%d: PCS >= %.3f wherever ",
                     "|true utility difference| >= %.3f; Pr(select H) on the ",
                     "equal-utility line %.3f-%.3f\n"),
              m$p, m$q, m$delta, m$n, m$min_pcs_far, m$design_diff,
              m$on_line[1], m$on_line[2]))


# =============================================================================
# FIGURE
# =============================================================================

#' Bilinear interpolation of z on the grid (x, y) at the grid (xo, yo).
#' Used only to draw the shaded regions without visible cell edges.
bilinear <- function(x, y, z, xo, yo) {
  i <- findInterval(xo, x, all.inside = TRUE); j <- findInterval(yo, y, all.inside = TRUE)
  tx <- (xo - x[i]) / (x[i + 1] - x[i]); ty <- (yo - y[j]) / (y[j + 1] - y[j])
  (1 - tx) %o% (1 - ty) * z[i, j] + tx %o% (1 - ty) * z[i + 1, j] +
    (1 - tx) %o% ty * z[i, j + 1] + tx %o% ty * z[i + 1, j + 1]
}


## The select-L shading is darker than the select-H shading, so the two regions
## also differ in grayscale (luminance about 0.74, 0.84 and 0.94 for L, H, neither).
fills <- c(tint(STYLE$pole_low, 0.45), STYLE$neutral, tint(STYLE$pole_high, 0.30))
fig_device(OUT_PDF, width = 7.0, height = 3.2, pointsize = 10)
layout(matrix(c(1, 2, 3, 4, 4, 4), 2, byrow = TRUE), heights = c(1, 0.16))
for (k in seq_along(maps)) {
  m <- maps[[k]]
  fig_par(mar = c(3.1, 3.4, 1.9, 0.6))
  xo <- seq(min(DP), max(DP), length.out = 801)
  yo <- seq(min(DQ), max(DQ), length.out = 1001)
  Pf <- bilinear(DP, DQ, m$P, xo, yo)
  cls <- 1 + (Pf > 1 - ALPHA) + (Pf >= ALPHA)
  image(xo, yo, cls, col = fills, breaks = c(0.5, 1.5, 2.5, 3.5), axes = FALSE,
        useRaster = TRUE, xlab = expression("Difference in response rate, " * p[H] - p[L]),
        ylab = if (k == 1) expression("Difference in no-AE rate, " * q[H] - q[L]) else "")
  axis(1, at = seq(-0.2, 0.2, 0.1), labels = sprintf("%.1f", seq(-0.2, 0.2, 0.1)))
  axis(2, at = seq(-0.3, 0.2, 0.1), labels = sprintf("%.1f", seq(-0.3, 0.2, 0.1)))
  contour(DP, DQ, m$P, levels = seq(0.1, 0.9, 0.1), add = TRUE,
          col = STYLE$muted, lwd = 0.6, labcex = 0.7, drawlabels = TRUE)
  abline(a = 0, b = -m$u[2] / m$u[3], lty = 2, col = STYLE$ink, lwd = 1)
  points(c(0, m$delta), c(-m$d, 0), pch = 21, bg = "white", col = STYLE$ink, cex = 1.1)
  text(0, -m$d, expression(S[L]), pos = 4, col = STYLE$ink, cex = 0.9)
  text(m$delta, 0, expression(S[H]), pos = 3, col = STYLE$ink, cex = 0.9)
  box(col = STYLE$axis)
  title(main = bquote(p == .(m$p) * ", " ~ q == .(m$q) * ", " ~
                        delta == .(sprintf("%.2f", m$delta)) * ", " ~ n == .(m$n)),
        line = 0.6)
}
par(mar = c(0, 0, 0, 0)); plot.new()
legend("center", horiz = TRUE, bty = "n", cex = 1, text.col = STYLE$ink,
       legend = c(as.expression(bquote(Pr("select L") >= .(ALPHA))), "neither",
                  as.expression(bquote(Pr("select H") >= .(ALPHA))),
                  "equal true utility"),
       fill = c(fills, NA), border = c(rep(STYLE$axis, 3), NA),
       lty = c(NA, NA, NA, 2), col = c(NA, NA, NA, STYLE$ink),
       x.intersp = 0.5, seg.len = 1.8, text.width = c(0.16, 0.08, 0.16, 0.16))
invisible(dev.off())
cat("\nwrote", OUT_PDF, "\n")
