# =============================================================================
# table04_phi_sensitivity.R
#
# SUPPORTS: Table 5 of the paper
#           \label{tab:phi_sensitivity}
#           "Sensitivity of the exact sample size calculation to a misspecified
#            efficacy-safety correlation"
#           and the statements about it in Section 5.3.
#
# WHAT THIS SCRIPT DOES
#   Each row of the table is a design built at an ASSUMED correlation and then
#   evaluated at a TRUE correlation that may differ.  Concretely:
#     1. compute the exact minimal (n, lambda_u) at the assumed phi;
#     2. hold that (n, lambda_u) fixed, rebuild the four outcome vectors at the
#        true phi, and enumerate the exact PCS the design then attains.
#   The utility scores are unchanged by phi -- they come from r = delta/d only
#   -- so the design is genuinely the same design, evaluated in a world whose
#   correlation is not the one it was sized for.
#
# Deterministic: exact multinomial enumeration, no simulation, no seed.
# Runtime a few seconds.
#
#   Rscript scripts/table04_phi_sensitivity.R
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
# DESIGN PARAMETERS  (table note: d = 0.15, alpha_L = alpha_H = 0.8)
# =============================================================================

P_GRID    <- c(0.3, 0.5)          # response rate p
Q_FIXED   <- 0.5                  # no-AE rate q
DELTA     <- c(0.10, 0.15)        # efficacy margin
D_SAFE    <- 0.15                 # safety margin
ALPHA     <- 0.8                  # alpha_L = alpha_H
PHI_ASSUM <- c(-0.2, 0.0, 0.2)    # correlation the design is BUILT at
PHI_TRUE  <- c(-0.2, 0.0, 0.2)    # correlation the design is EVALUATED at

DEN   <- 10
N_MAX <- 500


# =============================================================================
# PUBLISHED VALUES  (Table 5)
# =============================================================================
# n, then (PCS_L, PCS_H) at true phi = -0.2, 0.0, +0.2
PUBLISHED <- read.table(header = TRUE, text = "
p    q   delta phi_assumed  n   L_m2  H_m2   L_00  H_00   L_p2  H_p2
0.3 0.5  0.10  -0.2        38  0.815 0.803  0.791 0.778  0.771 0.758
0.3 0.5  0.10   0.0        46  0.837 0.828  0.812 0.802  0.791 0.782
0.3 0.5  0.10   0.2        54  0.855 0.849  0.830 0.823  0.809 0.801
0.3 0.5  0.15  -0.2        28  0.853 0.803  0.826 0.778  0.804 0.758
0.3 0.5  0.15   0.0        33  0.869 0.827  0.842 0.801  0.820 0.781
0.3 0.5  0.15   0.2        38  0.882 0.848  0.856 0.822  0.834 0.800
0.5 0.5  0.10  -0.2        45  0.819 0.802  0.795 0.778  0.776 0.759
0.5 0.5  0.10   0.0        54  0.840 0.825  0.815 0.801  0.795 0.781
0.5 0.5  0.10   0.2        64  0.859 0.847  0.834 0.822  0.814 0.802
0.5 0.5  0.15  -0.2        31  0.852 0.801  0.825 0.775  0.803 0.755
0.5 0.5  0.15   0.0        38  0.872 0.830  0.845 0.803  0.823 0.782
0.5 0.5  0.15   0.2        44  0.887 0.851  0.860 0.824  0.838 0.802
")

TOL_PCS <- 5e-4


# =============================================================================
# 1.  RECOMPUTE THE TABLE
# =============================================================================

one_row <- function(p, q, delta, phi_assumed) {
  u  <- calc_utility(delta / D_SAFE)          # depends on r = delta/d only
  sm <- scenario_moments(p, q, delta, D_SAFE, phi_assumed, u)
  ex <- design_exact(sm, ALPHA, ALPHA, u, den = DEN, n_min = 2L, n_max = N_MAX)

  out <- data.frame(p = p, q = q, delta = delta, phi_assumed = phi_assumed,
                    n = ex$n, lambda_u = ex$lambda_u)
  for (pt in PHI_TRUE) {
    smt <- scenario_moments(p, q, delta, D_SAFE, pt, u)   # SAME design, new world
    a   <- attained_pcs(smt$pi_L_SL, smt$pi_H_SL, smt$pi_L_SH, smt$pi_H_SH,
                        u, ex$n, ex$lambda_u, den = DEN)
    tag <- c("-0.2" = "m2", "0" = "00", "0.2" = "p2")[[as.character(pt)]]
    out[[paste0("L_", tag)]] <- a$PCS_L
    out[[paste0("H_", tag)]] <- a$PCS_H
  }
  out
}

grid <- expand.grid(phi_assumed = PHI_ASSUM, delta = DELTA, p = P_GRID)
res  <- do.call(rbind, Map(one_row, grid$p, rep(Q_FIXED, nrow(grid)),
                           grid$delta, grid$phi_assumed))

cat(strrep("=", 92), "\n")
cat("TABLE 4 -- recomputed.  Values below the 0.8 target are marked *\n")
cat(strrep("=", 92), "\n")
cat(sprintf("%4s %4s %6s %9s %5s | %-15s %-15s %-15s\n",
            "p", "q", "delta", "assumed", "n",
            "true phi = -0.2", "true phi = 0.0", "true phi = +0.2"))
cat(strrep("-", 92), "\n")
mark <- function(x) sprintf("%.3f%s", x, if (x < ALPHA - 1e-12) "*" else " ")
for (i in seq_len(nrow(res))) with(res[i, ], cat(sprintf(
  "%4.1f %4.1f %6.2f %9.1f %5d | %s,%s  %s,%s  %s,%s\n",
  p, q, delta, phi_assumed, n,
  mark(L_m2), mark(H_m2), mark(L_00), mark(H_00), mark(L_p2), mark(H_p2))))
cat(strrep("=", 92), "\n\n")


# =============================================================================
# 2.  COMPARE AGAINST THE PUBLISHED TABLE
# =============================================================================

key <- function(df) sprintf("%.1f|%.2f|%.1f", df$p, df$delta, df$phi_assumed)
pub <- PUBLISHED[match(key(res), key(PUBLISHED)), ]
stopifnot(!any(is.na(pub$n)))

diffs <- 0L
report <- function(label, got, want, tol) {
  bad <- which(abs(got - want) > tol)
  for (i in bad) {
    diffs <<- diffs + 1L
    cat(sprintf("  MISMATCH %-6s p=%.1f delta=%.2f assumed phi=%+.1f : recomputed %.4f, manuscript %.4f\n",
                label, res$p[i], res$delta[i], res$phi_assumed[i], got[i], want[i]))
  }
  cat(sprintf("  %-6s %2d/%2d agree (max |diff| = %.5f)\n",
              label, nrow(res) - length(bad), nrow(res), max(abs(got - want))))
}

cat("CHECK 1 -- every cell of Table 5 against the manuscript\n")
report("n",    res$n,    pub$n,    0)
for (tag in c("m2", "00", "p2")) {
  report(paste0("L_", tag), res[[paste0("L_", tag)]], pub[[paste0("L_", tag)]], TOL_PCS)
  report(paste0("H_", tag), res[[paste0("H_", tag)]], pub[[paste0("H_", tag)]], TOL_PCS)
}
cat(sprintf("\n  => %d disagreements over %d cells\n\n", diffs, 7 * nrow(res)))


# =============================================================================
# 3.  THE CLAIMS MADE ABOUT THIS TABLE IN SECTION 5.3
# =============================================================================

chk <- function(label, got, want, tol = 5e-4, fmt = "%.4f") {
  ok <- all(abs(got - want) <= tol)
  cat(sprintf("  [%s] %-56s recomputed %s, manuscript %s\n",
              if (ok) "ok" else "XX", label,
              paste(sprintf(fmt, got), collapse = ", "),
              paste(sprintf(fmt, want), collapse = ", ")))
  invisible(ok)
}

cat("CHECK 2 -- the diagonal meets both targets by construction\n")
diag_L <- c(res$L_m2[res$phi_assumed == -0.2], res$L_00[res$phi_assumed == 0.0],
            res$L_p2[res$phi_assumed ==  0.2])
diag_H <- c(res$H_m2[res$phi_assumed == -0.2], res$H_00[res$phi_assumed == 0.0],
            res$H_p2[res$phi_assumed ==  0.2])
cat(sprintf("  [%s] %-56s %d of %d\n",
            if (all(diag_L >= ALPHA - 1e-12 & diag_H >= ALPHA - 1e-12)) "ok" else "XX",
            "diagonal entries at or above the 0.8 target",
            sum(diag_L >= ALPHA - 1e-12 & diag_H >= ALPHA - 1e-12), length(diag_L)))
cat("\n")

cat("CHECK 3 -- every entry above the diagonal falls below target\n")
## "Above the diagonal" = true phi exceeds the assumed phi.
above <- rbind(
  data.frame(gap = 0.2, L = res$L_00[res$phi_assumed == -0.2], H = res$H_00[res$phi_assumed == -0.2]),
  data.frame(gap = 0.4, L = res$L_p2[res$phi_assumed == -0.2], H = res$H_p2[res$phi_assumed == -0.2]),
  data.frame(gap = 0.2, L = res$L_p2[res$phi_assumed ==  0.0], H = res$H_p2[res$phi_assumed ==  0.0]))
cat(sprintf("  [%s] %-56s %d of %d PCS_H entries\n",
            if (all(above$H < ALPHA)) "ok" else "XX",
            "PCS_H below 0.8 whenever true phi > assumed phi",
            sum(above$H < ALPHA), nrow(above)))
cat("\n")

cat("CHECK 4 -- Section 5.3, the size of the cost of under-assuming phi\n")
## Cost = attained PCS_H at true phi minus PCS_H on the diagonal of the same
## true phi (i.e. what a correctly-sized design would have delivered).
cost <- function(gap) {
  if (gap == 0.2) {
    c(res$H_00[res$phi_assumed == -0.2] - res$H_00[res$phi_assumed == 0.0],
      res$H_p2[res$phi_assumed ==  0.0] - res$H_p2[res$phi_assumed == 0.2])
  } else {
    res$H_p2[res$phi_assumed == -0.2] - res$H_p2[res$phi_assumed == 0.2]
  }
}
chk("mean PCS_H loss from under-assuming phi by 0.2", -mean(cost(0.2)), 0.020, 5e-3)
chk("mean PCS_H loss from under-assuming phi by 0.4", -mean(cost(0.4)), 0.045, 5e-3)
cat(sprintf("  [--] %-56s %.4f to %.4f (gap 0.2), %.4f to %.4f (gap 0.4)\n",
            "  ranges", -max(cost(0.2)), -min(cost(0.2)),
            -max(cost(0.4)), -min(cost(0.4))))
cat("\n")

cat("CHECK 5 -- Section 5.3, the price of over-assuming phi\n")
## "Over-assuming phi costs 5--10 patients per arm for each increment of 0.2"
steps <- unlist(lapply(split(res, list(res$p, res$delta)),
                       function(g) diff(g$n[order(g$phi_assumed)])))
chk("extra patients per arm per +0.2 in assumed phi", range(steps), c(5, 10), 0, "%.0f")
cat(sprintf("  [--] %-56s %s\n", "  all increments",
            paste(steps, collapse = ", ")))
cat("\n")

cat("CHECK 6 -- Section 5.3, phi does not change which dose is preferred\n")
## By Eq. (17), mu = u_2 p + u_3 q does not involve phi, so Delta mu is the same
## in every column while v(S) is not.  That is the whole mechanism of the table.
for (dl in DELTA) {
  u  <- calc_utility(dl / D_SAFE)
  dm <- sapply(PHI_TRUE, function(ph) {
    s <- scenario_moments(0.3, Q_FIXED, dl, D_SAFE, ph, u); c(s$dmu_L, s$dmu_H) })
  vv <- sapply(PHI_TRUE, function(ph) {
    s <- scenario_moments(0.3, Q_FIXED, dl, D_SAFE, ph, u); c(s$v_L, s$v_H) })
  cat(sprintf("  [%s] delta = %.2f : Delta mu = (%+.3f, %+.3f) at every phi; v(S_H) = %.4f, %.4f, %.4f\n",
              if (max(apply(dm, 1, function(z) diff(range(z)))) < 1e-12) "ok" else "XX",
              dl, dm[1, 1], dm[2, 1], vv[2, 1], vv[2, 2], vv[2, 3]))
}
cat("\n")

cat(strrep("=", 92), "\n")
cat(sprintf("Table 5: %d disagreements with the manuscript.\n", diffs))
cat(strrep("=", 92), "\n")
