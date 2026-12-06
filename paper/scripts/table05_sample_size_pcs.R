# =============================================================================
# table05_sample_size_pcs.R
#
# SUPPORTS: Table 4 (\label{tab:sample_size}) and Supplementary Table S2
#           (\label{tab:S-rose}) of the paper, and the numerical statements
#           about the same 48 designs in Section 5.2 (PCS ranges, the
#           simulation check, the discreteness explanation) and Supplementary
#           Sections S2 (ROSE special case, efficiency decomposition) and S5.
#           Checks marked "not stated in the paper" are further properties of
#           these designs.
#
# The script names do not follow the paper's table numbers; README.md lists
# the table or figure each script produces.
#
# WHAT THIS SCRIPT DOES
#   1. Recomputes all four blocks of the table -- utility approximate, utility
#      exact, ROSE approximate, ROSE exact -- from the design parameters alone.
#   2. Compares every recomputed cell against the value printed in the paper
#      and reports any disagreement.
#   3. Re-derives the numerical claims made about the table in the text.
#
# Everything here is deterministic: exact multinomial enumeration, no
# simulation, no seed.  Runtime is about a minute.
#
#   Rscript scripts/table05_sample_size_pcs.R
# =============================================================================


# --- Load the shared engine up front -----------------------------------------
# All formulas used below live in dose_opt_core.R.  It is loaded before any
# design parameter is set, so nothing in this script can quietly redefine it.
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
# DESIGN PARAMETERS  (Section 5.1.2 of the manuscript)
# =============================================================================
# Change anything in this block and the whole script follows; the published
# values below are then reported as differences rather than as failures.

ALPHA   <- c(0.7, 0.8)        # alpha_L = alpha_H, target PCS
P_GRID  <- c(0.3, 0.5)        # response rate p
Q_GRID  <- c(0.5, 0.7)        # no-AE rate q
DELTA   <- c(0.10, 0.15)      # efficacy margin
D_SAFE  <- 0.15               # safety margin d (fixed)
PHI     <- c(-0.2, 0.0, 0.2)  # efficacy-safety correlation

DEN     <- 10                 # integer lattice denominator for the utility
                              # scores; u = (1, .6, .4, 0) and (1, .5, .5, 0)
                              # are both exact at den = 10
N_MAX   <- 500                # upper limit of the exact search

# Utility scores are the margin-based ones, u = (1, 1/(1+r), r/(1+r), 0) with
# r = delta / d:  (1, .6, .4, 0) at delta = 0.10 and (1, .5, .5, 0) at 0.15.
# ROSE is the special case u = (1, 1, 0, 0), for which den is forced to 1.


# =============================================================================
# PUBLISHED VALUES  (Table 4 and Supplementary Table S2)
# =============================================================================
# Columns: alpha p q delta d phi | n PCS_L PCS_H (util approx)
#                                | n PCS_L PCS_H (util exact)
#                                | n PCS_L PCS_H (ROSE approx)
#                                | n PCS_L PCS_H (ROSE exact)
PUBLISHED <- read.table(header = TRUE, text = "
alpha p q delta d phi ua_n ua_L ua_H ue_n ue_L ue_H ra_n ra_L ra_H re_n re_L re_H
  0.7 0.3 0.5 0.10 0.15 -0.2  14 0.720 0.683  17 0.736 0.705  44 0.720 0.682  47 0.713 0.702
  0.7 0.3 0.5 0.10 0.15 0.0  17 0.715 0.686  20 0.729 0.703  44 0.720 0.682  47 0.713 0.702
  0.7 0.3 0.5 0.10 0.15 0.2  21 0.716 0.692  23 0.724 0.702  44 0.720 0.682  47 0.713 0.702
  0.7 0.3 0.7 0.10 0.15 -0.2  14 0.722 0.688  16 0.732 0.703  44 0.720 0.682  47 0.713 0.702
  0.7 0.3 0.7 0.10 0.15 0.0  17 0.717 0.691  19 0.726 0.703  44 0.720 0.682  47 0.713 0.702
  0.7 0.3 0.7 0.10 0.15 0.2  20 0.713 0.693  22 0.721 0.703  44 0.720 0.682  47 0.713 0.702
  0.7 0.3 0.5 0.15 0.15 -0.2  9 0.768 0.635  15 0.800 0.709  19 0.703 0.704  19 0.703 0.704
  0.7 0.3 0.5 0.15 0.15 0.0  11 0.754 0.648  17 0.783 0.707  19 0.703 0.704  19 0.703 0.704
  0.7 0.3 0.5 0.15 0.15 0.2  13 0.744 0.656  19 0.771 0.705  19 0.703 0.704  19 0.703 0.704
  0.7 0.3 0.7 0.15 0.15 -0.2  8 0.765 0.625  14 0.797 0.709  19 0.703 0.704  19 0.703 0.704
  0.7 0.3 0.7 0.15 0.15 0.0  10 0.751 0.642  16 0.781 0.708  19 0.703 0.704  19 0.703 0.704
  0.7 0.3 0.7 0.15 0.15 0.2  12 0.742 0.654  18 0.769 0.707  19 0.703 0.704  19 0.703 0.704
  0.7 0.5 0.5 0.10 0.15 -0.2  16 0.718 0.681  20 0.737 0.705  55 0.683 0.719  65 0.730 0.703
  0.7 0.5 0.5 0.10 0.15 0.0  20 0.717 0.687  23 0.729 0.701  55 0.683 0.719  65 0.730 0.703
  0.7 0.5 0.5 0.10 0.15 0.2  24 0.716 0.690  27 0.726 0.702  55 0.683 0.719  65 0.730 0.703
  0.7 0.5 0.7 0.10 0.15 -0.2  16 0.719 0.685  19 0.734 0.703  55 0.683 0.719  65 0.730 0.703
  0.7 0.5 0.7 0.10 0.15 0.0  19 0.714 0.686  22 0.726 0.701  55 0.683 0.719  65 0.730 0.703
  0.7 0.5 0.7 0.10 0.15 0.2  23 0.713 0.691  26 0.724 0.704  55 0.683 0.719  65 0.730 0.703
  0.7 0.5 0.5 0.15 0.15 -0.2  10 0.764 0.641  16 0.794 0.705  24 0.667 0.734  30 0.741 0.703
  0.7 0.5 0.5 0.15 0.15 0.0  12 0.749 0.649  18 0.777 0.701  24 0.667 0.734  30 0.741 0.703
  0.7 0.5 0.5 0.15 0.15 0.2  15 0.744 0.662  21 0.769 0.704  24 0.667 0.734  30 0.741 0.703
  0.7 0.5 0.7 0.15 0.15 -0.2  10 0.766 0.647  15 0.792 0.704  24 0.667 0.734  30 0.741 0.703
  0.7 0.5 0.7 0.15 0.15 0.0  12 0.752 0.655  17 0.775 0.701  24 0.667 0.734  30 0.741 0.703
  0.7 0.5 0.7 0.15 0.15 0.2  14 0.742 0.661  20 0.767 0.706  24 0.667 0.734  30 0.741 0.703
  0.8 0.3 0.5 0.10 0.15 -0.2  36 0.810 0.796  38 0.815 0.803  112 0.789 0.812  122 0.818 0.802
  0.8 0.3 0.5 0.10 0.15 0.0  44 0.807 0.796  46 0.812 0.802  112 0.789 0.812  122 0.818 0.802
  0.8 0.3 0.5 0.10 0.15 0.2  52 0.805 0.797  54 0.809 0.801  112 0.789 0.812  122 0.818 0.802
  0.8 0.3 0.7 0.10 0.15 -0.2  34 0.805 0.795  36 0.811 0.803  112 0.789 0.812  122 0.818 0.802
  0.8 0.3 0.7 0.10 0.15 0.0  42 0.803 0.798  43 0.806 0.801  112 0.789 0.812  122 0.818 0.802
  0.8 0.3 0.7 0.10 0.15 0.2  50 0.802 0.800  51 0.804 0.802  112 0.789 0.812  122 0.818 0.802
  0.8 0.3 0.5 0.15 0.15 -0.2  22 0.831 0.767  28 0.853 0.803  48 0.782 0.822  54 0.828 0.801
  0.8 0.3 0.5 0.15 0.15 0.0  28 0.826 0.778  33 0.842 0.801  48 0.782 0.822  54 0.828 0.801
  0.8 0.3 0.5 0.15 0.15 0.2  33 0.820 0.781  38 0.834 0.800  48 0.782 0.822  54 0.828 0.801
  0.8 0.3 0.7 0.15 0.15 -0.2  21 0.830 0.771  26 0.849 0.804  48 0.782 0.822  54 0.828 0.801
  0.8 0.3 0.7 0.15 0.15 0.0  26 0.822 0.779  31 0.838 0.804  48 0.782 0.822  54 0.828 0.801
  0.8 0.3 0.7 0.15 0.15 0.2  31 0.816 0.783  35 0.828 0.801  48 0.782 0.822  54 0.828 0.801
  0.8 0.5 0.5 0.10 0.15 -0.2  42 0.811 0.793  45 0.819 0.802  141 0.814 0.787  147 0.809 0.802
  0.8 0.5 0.5 0.10 0.15 0.0  51 0.809 0.793  54 0.815 0.801  141 0.814 0.787  147 0.809 0.802
  0.8 0.5 0.5 0.10 0.15 0.2  60 0.807 0.794  64 0.814 0.802  141 0.814 0.787  147 0.809 0.802
  0.8 0.5 0.7 0.10 0.15 -0.2  41 0.810 0.795  43 0.815 0.801  141 0.814 0.787  147 0.809 0.802
  0.8 0.5 0.7 0.10 0.15 0.0  49 0.806 0.794  52 0.812 0.802  141 0.814 0.787  147 0.809 0.802
  0.8 0.5 0.7 0.10 0.15 0.2  58 0.805 0.796  60 0.809 0.800  141 0.814 0.787  147 0.809 0.802
  0.8 0.5 0.5 0.15 0.15 -0.2  25 0.832 0.769  31 0.852 0.801  62 0.790 0.811  69 0.825 0.801
  0.8 0.5 0.5 0.15 0.15 0.0  31 0.825 0.775  38 0.845 0.803  62 0.790 0.811  69 0.825 0.801
  0.8 0.5 0.5 0.15 0.15 0.2  37 0.821 0.778  44 0.838 0.802  62 0.790 0.811  69 0.825 0.801
  0.8 0.5 0.7 0.15 0.15 -0.2  24 0.831 0.773  29 0.848 0.801  62 0.790 0.811  69 0.825 0.801
  0.8 0.5 0.7 0.15 0.15 0.0  30 0.825 0.780  35 0.840 0.802  62 0.790 0.811  69 0.825 0.801
  0.8 0.5 0.7 0.15 0.15 0.2  36 0.821 0.785  41 0.834 0.803  62 0.790 0.811  69 0.825 0.801
")

TOL_PCS <- 5e-4   # the table prints 3 decimals, so this is the rounding width


# =============================================================================
# 1.  RECOMPUTE THE TABLE
# =============================================================================

one_design <- function(alpha, p, q, delta, d, phi) {
  u  <- calc_utility(delta / d)
  sm <- scenario_moments(p, q, delta, d, phi, u)

  ## --- utility, normal approximation (Eqs. 24-25) ---------------------------
  ap  <- design_approx(sm, alpha, alpha)
  ## The manuscript reports, in the two approximate blocks, the EXACT probabilities the
  ## approximate design attains -- not the nominal ones, which equal the target
  ## by construction.
  apx <- attained_pcs(sm$pi_L_SL, sm$pi_H_SL, sm$pi_L_SH, sm$pi_H_SH,
                      u, ap$n, ap$lambda_u, den = DEN)

  ## --- utility, exact multinomial (Eqs. 26-28) ------------------------------
  ex  <- design_exact(sm, alpha, alpha, u, den = DEN, n_min = 2L, n_max = N_MAX)

  ## --- ROSE, u = (1, 1, 0, 0): safety drops out, den = 1 --------------------
  ur  <- c(1, 1, 0, 0)
  smr <- scenario_moments_rose(p, delta)
  apr <- design_approx(smr, alpha, alpha)
  apxr <- attained_pcs(smr$pi_L_SL, smr$pi_H_SL, smr$pi_L_SH, smr$pi_H_SH,
                       ur, apr$n, apr$lambda_u, den = 1)
  exr <- design_exact(smr, alpha, alpha, ur, den = 1, n_min = 2L, n_max = N_MAX)

  data.frame(alpha = alpha, p = p, q = q, delta = delta, d = d, phi = phi,
             ua_n = ap$n,  ua_L = apx$PCS_L,  ua_H = apx$PCS_H,
             ua_lam = ap$lambda_u,
             ue_n = ex$n,  ue_L = ex$PCS_L,   ue_H = ex$PCS_H,
             ue_lam = ex$lambda_u,
             ra_n = apr$n, ra_L = apxr$PCS_L, ra_H = apxr$PCS_H,
             ra_lam = apr$lambda_u,
             re_n = exr$n, re_L = exr$PCS_L,  re_H = exr$PCS_H,
             re_lam = exr$lambda_u,
             v_L = sm$v_L, v_H = sm$v_H,
             dmu_L = sm$dmu_L, dmu_H = sm$dmu_H)
}

grid <- expand.grid(phi = PHI, q = Q_GRID, delta = DELTA, p = P_GRID,
                    alpha = ALPHA)               # row order of the printed table
grid <- grid[, c("alpha", "p", "delta", "q", "phi")]

cat("Recomputing", nrow(grid), "designs (exact search from n = 2 upward) ...\n")
t0  <- Sys.time()
res <- do.call(rbind, Map(one_design,
                          grid$alpha, grid$p, grid$q, grid$delta,
                          rep(D_SAFE, nrow(grid)), grid$phi))
cat(sprintf("done in %.1f s\n\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))

cat(strrep("=", 112), "\n")
cat("TABLE 5 -- recomputed\n")
cat(strrep("=", 112), "\n")
cat(sprintf("%5s %4s %4s %5s %5s | %4s %6s %6s | %4s %6s %6s | %4s %6s %6s | %4s %6s %6s\n",
            "aL/aH", "p", "q", "delta", "phi",
            "n", "PCS_L", "PCS_H", "n", "PCS_L", "PCS_H",
            "n", "PCS_L", "PCS_H", "n", "PCS_L", "PCS_H"))
cat(sprintf("%5s %4s %4s %5s %5s | %-20s | %-20s | %-20s | %-20s\n",
            "", "", "", "", "", "   Util. Approx.", "   Util. Exact",
            "   ROSE Approx.", "   ROSE Exact"))
cat(strrep("-", 112), "\n")
for (i in seq_len(nrow(res))) with(res[i, ], cat(sprintf(
  "%5.1f %4.1f %4.1f %5.2f %5.1f | %4d %6.3f %6.3f | %4d %6.3f %6.3f | %4d %6.3f %6.3f | %4d %6.3f %6.3f\n",
  alpha, p, q, delta, phi,
  ua_n, ua_L, ua_H, ue_n, ue_L, ue_H, ra_n, ra_L, ra_H, re_n, re_L, re_H)))
cat(strrep("=", 112), "\n\n")


# =============================================================================
# 2.  COMPARE AGAINST THE PUBLISHED TABLE
# =============================================================================

key <- function(df) sprintf("%.1f|%.1f|%.1f|%.2f|%.1f",
                            df$alpha, df$p, df$q, df$delta, df$phi)
pub <- PUBLISHED[match(key(res), key(PUBLISHED)), ]
stopifnot(!any(is.na(pub$ua_n)))

diffs <- 0L
report <- function(label, got, want, tol) {
  bad <- which(abs(got - want) > tol)
  for (i in bad) {
    diffs <<- diffs + 1L
    cat(sprintf("  MISMATCH  %-8s  alpha=%.1f p=%.1f q=%.1f delta=%.2f phi=%+.1f : recomputed %.4f, manuscript %.4f\n",
                label, res$alpha[i], res$p[i], res$q[i], res$delta[i],
                res$phi[i], got[i], want[i]))
  }
  cat(sprintf("  %-10s %2d/%2d agree (max |diff| = %.5f)\n",
              label, nrow(res) - length(bad), nrow(res), max(abs(got - want))))
}

cat("CHECK 1 -- every cell of Table 4 and Table S2 against the manuscript\n")
report("util n",    res$ua_n, pub$ua_n, 0)
report("util PCS_L", res$ua_L, pub$ua_L, TOL_PCS)
report("util PCS_H", res$ua_H, pub$ua_H, TOL_PCS)
report("exact n",   res$ue_n, pub$ue_n, 0)
report("exact PCS_L", res$ue_L, pub$ue_L, TOL_PCS)
report("exact PCS_H", res$ue_H, pub$ue_H, TOL_PCS)
report("ROSE ap n", res$ra_n, pub$ra_n, 0)
report("ROSE ap PCS_L", res$ra_L, pub$ra_L, TOL_PCS)
report("ROSE ap PCS_H", res$ra_H, pub$ra_H, TOL_PCS)
report("ROSE ex n", res$re_n, pub$re_n, 0)
report("ROSE ex PCS_L", res$re_L, pub$re_L, TOL_PCS)
report("ROSE ex PCS_H", res$re_H, pub$re_H, TOL_PCS)
cat(sprintf("\n  => %d disagreements over %d cells\n\n", diffs, 12 * nrow(res)))


# =============================================================================
# 3.  THE NUMERICAL CLAIMS MADE ABOUT THIS TABLE IN THE TEXT
# =============================================================================

chk <- function(label, got, want, tol = 5e-4, fmt = "%.4f") {
  ok <- all(abs(got - want) <= tol)
  cat(sprintf("  [%s] %-58s recomputed %s, expected %s\n",
              if (ok) "ok" else "XX", label,
              paste(sprintf(fmt, got), collapse = ", "),
              paste(sprintf(fmt, want), collapse = ", ")))
  invisible(ok)
}

cat("CHECK 2 -- Supplement S2, ROSE design as a special case\n")
## p_H = 0.4, delta = 0.15 (so p_L = 0.25 under S_H), alpha_L = alpha_H = 0.8.
## Supplementary Section S2 gives v(S_L) = 0.48, v(S_H) = 0.4275, n = 58 and
## lambda_u = 0.0777, matching Table 1 of Wang et al. (2025).
smr <- scenario_moments_rose(p = 0.40, delta = 0.15)
apr <- design_approx(smr, 0.8, 0.8)
chk("v(S_L)",                     smr$v_L,      0.48,   1e-6)
chk("v(S_H)",                     smr$v_H,      0.4275, 1e-6)
chk("n per arm",                  apr$n,        58,     0,    "%.0f")
## Eq. (25) is evaluated at the rounded-up n = 58.
chk("lambda_u* at n = 58",        apr$lambda_u, 0.0777, 5e-5, "%.4f")
cat("\n")

cat("CHECK 3 -- Section 5.2, attained PCS of the exact method\n")
e70 <- res[res$alpha == 0.7, ]; e80 <- res[res$alpha == 0.8, ]
chk("exact PCS_L range at target 0.70", range(e70$ue_L), c(0.721, 0.800), 5e-4)
chk("exact PCS_H range at target 0.70", range(e70$ue_H), c(0.701, 0.709), 5e-4)
chk("exact PCS_L range at target 0.80", range(e80$ue_L), c(0.804, 0.853), 5e-4)
chk("exact PCS_H range at target 0.80", range(e80$ue_H), c(0.800, 0.804), 5e-4)
cat(sprintf("  [--] %-58s %d of %d\n",
            "exact designs meeting BOTH targets",
            sum(res$ue_L >= res$alpha - 1e-9 & res$ue_H >= res$alpha - 1e-9),
            nrow(res)))
## Not stated in the paper: the smallest exact margin over target, taken over
## the 48 utility designs and the 8 distinct ROSE exact designs.
rose_ex <- unique(res[, c("alpha", "re_L", "re_H")])
margins <- c(res$ue_L - res$alpha, res$ue_H - res$alpha,
             rose_ex$re_L - rose_ex$alpha, rose_ex$re_H - rose_ex$alpha)
chk("smallest exact margin over target, 48 utility + 8 ROSE designs",
    min(margins), 0.0004, 5e-5, "%.5f")
cat("\n")

cat("CHECK 3b -- Section 5.2, simulation check of the exact PCS\n")
## Each of the 48 exact designs is simulated under S_L and S_H.  An arm's
## outcome counts are drawn as nX ~ Bin(n, p), then n11 | nX and n01 | nX,
## which reproduces the multinomial, and the integer utility totals are
## compared with the design's cut point exactly as attained_pcs() does.
NSIM_PCS <- {v <- Sys.getenv("DOSEOPT_NSIM"); if (nzchar(v)) as.numeric(v) else 1e6}
pcs_sim_one <- local({
  res <- res; DEN <- DEN
  select_H <- function(piL, piH, ui, n, cut, nsim, seed, chunk = 2e5) {
    set.seed(seed)
    total <- function(m, pv) {
      nX  <- rbinom(m, n, pv[1] + pv[2])
      n11 <- rbinom(m, nX, pv[1] / (pv[1] + pv[2]))
      n01 <- rbinom(m, n - nX, pv[3] / (pv[3] + pv[4]))
      ui[1] * n11 + ui[2] * (nX - n11) + ui[3] * n01 + ui[4] * (n - nX - n01)
    }
    hits <- 0; done <- 0
    while (done < nsim) {
      m <- min(chunk, nsim - done)
      hits <- hits + sum(total(m, piH) - total(m, piL) > cut)
      done <- done + m
    }
    hits / nsim
  }
  function(i, nsim) {
    u  <- calc_utility(res$delta[i] / res$d[i]); ui <- round(u * DEN)
    sm <- scenario_moments(res$p[i], res$q[i], res$delta[i], res$d[i], res$phi[i], u)
    n  <- res$ue_n[i]; cut <- floor(res$ue_lam[i] * DEN * n + 1e-9)
    c(L = 1 - select_H(sm$pi_L_SL, sm$pi_H_SL, ui, n, cut, nsim, 20261123 + i),
      H =     select_H(sm$pi_L_SH, sm$pi_H_SH, ui, n, cut, nsim, 20261123 + 1000 + i))
  }
})
t0  <- Sys.time()
sim <- do.call(rbind, par_lapply(seq_len(nrow(res)), function(i) pcs_sim_one(i, NSIM_PCS),
                                 sources = CORE, export = c("pcs_sim_one", "NSIM_PCS")))
se  <- sqrt(sim * (1 - sim) / NSIM_PCS)
z   <- (sim - cbind(res$ue_L, res$ue_H)) / se
below <- sum((res$alpha - sim) / se > 1)
cat(sprintf("  [--] %-58s %s per scenario, %.0f s on %d worker(s)\n", "simulated trials",
            format(NSIM_PCS, big.mark = ",", scientific = FALSE),
            as.numeric(difftime(Sys.time(), t0, units = "secs")), min(doseopt_cores(), nrow(res))))
cat(sprintf("  [%s] %-58s %.2f\n", if (max(abs(z)) < 4) "ok" else "XX",
            "largest |simulated - exact PCS| in Monte Carlo SEs (96)", max(abs(z))))
cat(sprintf("  [--] %-58s %.4f\n", "largest |simulated - exact PCS|",
            max(abs(sim - cbind(res$ue_L, res$ue_H)))))
cat(sprintf("  [--] %-58s %d of %d\n", "estimates more than one MC SE below the target",
            below, length(sim)))
cat("\n")

cat("CHECK 4 -- Section 5.2, optimism of the normal approximation\n")
## The attained PCS_H falls below target in all 48 scenarios.  In one, at
## alpha = 0.8, p = 0.3, q = 0.7, delta = 0.10, phi = +0.2, its exact value
## is 0.79956, printed as 0.800.
below <- res$ua_H < res$alpha - 1e-12
chk("scenarios with attained PCS_H below target (of 48)",
    sum(below), 48, 0, "%.0f")
brd <- res[below & round(res$ua_H, 3) >= res$alpha, ]
if (nrow(brd))
  for (i in seq_len(nrow(brd))) with(brd[i, ], cat(sprintf(
    "       borderline: alpha=%.1f p=%.1f q=%.1f delta=%.2f phi=%+.1f -> PCS_H = %.5f (prints as %.3f)\n",
    alpha, p, q, delta, phi, ua_H, ua_H)))
a10 <- res[res$delta == 0.10, ]; a15 <- res[res$delta == 0.15, ]
chk("approx n range, delta = 0.10",       range(a10$ua_n),  c(14, 60),      0, "%.0f")
chk("approx PCS_H range, delta = 0.10",   range(a10$ua_H),  c(0.681, 0.800), 5e-4)
chk("smallest approx n, delta = d = 0.15", min(a15$ua_n),   8,              0, "%.0f")
chk("smallest approx PCS_H, delta = 0.15", min(a15$ua_H),   0.625,          5e-4)
chk("smallest ROSE approx attained PCS",  min(res$ra_L, res$ra_H), 0.667,   5e-4)
cat("\n")

cat("CHECK 5 -- Section 5.2, price of the exact method\n")
inc <- res$ue_n / res$ua_n - 1
chk("increment range, all 48 designs", range(inc), c(0.02, 0.75), 5e-3, "%.4f")
chk("median increment",                median(inc), 0.17,          5e-3, "%.4f")
## Not stated in the paper: the ROSE increment where n exceeds 100 per arm,
## i.e. the two ROSE designs at alpha = 0.8 with delta = 0.10.  Over all four
## ROSE designs at alpha = 0.8 the range is wider.
rose80 <- unique(res[res$alpha == 0.8, c("ra_n", "re_n")])
big    <- rose80[rose80$ra_n > 100, ]
chk("ROSE increment at alpha = 0.8, n > 100 per arm",
    range(big$re_n / big$ra_n - 1), c(0.04, 0.09), 5e-3, "%.4f")
cat(sprintf("  [--] %-58s %.1f%% to %.1f%%\n",
            "  (all four ROSE designs at alpha = 0.8, for reference)",
            100 * min(rose80$re_n / rose80$ra_n - 1),
            100 * max(rose80$re_n / rose80$ra_n - 1)))
cat("\n")

cat("CHECK 6 -- Section 5.2, the lattice explanation of the shortfall\n")
## When delta = d the utility takes the values {0, 1/2, 1}, so Ubar_H - Ubar_L
## lives on a lattice of spacing 1/(2n).  The claim is that lambda_u* ~ 0.003
## then falls inside the first cell, making the design behave as lambda_u = 0.
w <- res[res$delta == 0.15 & res$alpha == 0.7, ]
cat(sprintf("  [--] %-58s %.4f to %.4f\n", "approx lambda_u* when delta = d = 0.15",
            min(w$ua_lam), max(w$ua_lam)))
cat(sprintf("  [--] %-58s %.4f to %.4f\n", "first lattice cell 1/(2n) for those designs",
            min(1 / (2 * w$ua_n)), max(1 / (2 * w$ua_n))))
cat(sprintf("  [%s] %-58s\n",
            if (all(w$ua_lam < 1 / (2 * w$ua_n))) "ok" else "XX",
            "lambda_u* inside the first lattice cell in all of them"))
## Supplementary Section S5: lambda_u = 0 attains the reported PCS in all 48
## utility designs.  design_exact() reports the midpoint of the feasible range
## of integer cut points, which is 0 in 32 designs and 2 in the other 16 -- but
## in those 16 delta = d, so u_int = (10, 5, 5, 0) and S_H - S_L is a multiple
## of 5.  Every cut point in {0, 1, 2, 3, 4} then defines the same event, so
## lambda_u = 0 is optimal in all 48 and attains exactly the same PCS.  What is
## checked here is that equivalence, not the arbitrary midpoint.
pcs_at_zero <- t(mapply(function(i) {
  u  <- calc_utility(res$delta[i] / res$d[i])
  sm <- scenario_moments(res$p[i], res$q[i], res$delta[i], res$d[i], res$phi[i], u)
  a  <- attained_pcs(sm$pi_L_SL, sm$pi_H_SL, sm$pi_L_SH, sm$pi_H_SH,
                     u, res$ue_n[i], 0, den = DEN)
  c(a$PCS_L, a$PCS_H)
}, seq_len(nrow(res))))
same <- abs(pcs_at_zero[, 1] - res$ue_L) < 1e-12 &
        abs(pcs_at_zero[, 2] - res$ue_H) < 1e-12
cat(sprintf("  [%s] %-58s %d of %d\n",
            if (all(same)) "ok" else "XX",
            "lambda_u = 0 attains the exact design's PCS (Sec. S5)",
            sum(same), nrow(res)))
cat(sprintf("  [--] %-58s %d of %d (rest report the equivalent cut 2/(10n))\n",
            "  midpoint convention happens to return lambda_u = 0 in",
            sum(res$ue_lam == 0), nrow(res)))
cat("\n")

cat("CHECK 6b -- Section 5.2, ties and the continuity correction\n")
## Section 5.2: Ubar_H - Ubar_L lies on a lattice of spacing 1/(5n) for
## delta = 0.10 and 1/(2n) for delta = d; lambda_u* falls inside the first
## lattice cell in all 48 designs, so a tie (Ubar_H = Ubar_L) selects Dose L;
## lambda_u* puts PCS_H exactly on its target; ties have probability 0.01-0.16
## under S_H.  Not stated in the paper: the normal approximation evaluated at
## the midpoint of the first lattice cell matches the exact PCS to within 0.002.
gcd <- function(a, b) if (b == 0) a else gcd(b, a %% b)
lat <- t(sapply(seq_len(nrow(res)), function(i) {
  u    <- calc_utility(res$delta[i] / res$d[i])
  sm   <- scenario_moments(res$p[i], res$q[i], res$delta[i], res$d[i], res$phi[i], u)
  ap   <- design_approx(sm, res$alpha[i], res$alpha[i])
  ui   <- round(u * DEN); step <- Reduce(gcd, ui[ui > 0]); n <- res$ua_n[i]
  pH   <- pmf_diff(pmf_S(sm$pi_L_SH, ui, n), pmf_S(sm$pi_H_SH, ui, n))
  cell <- step / (DEN * n)
  c(cell = cell, spacing = 1 / (cell * n), tie_H = pH[n * max(ui) + 1L],
    nom_H = ap$PCS_H_nominal - res$alpha[i],
    cc_L = pnorm((cell / 2 - sm$dmu_L) / sqrt(sm$v_L / n)),
    cc_H = 1 - pnorm((cell / 2 - sm$dmu_H) / sqrt(sm$v_H / n)))
}))
chk("lattice spacing times n, delta = 0.10 and delta = d",
    c(unique(round(lat[res$delta == 0.10, "spacing"], 9)), unique(round(lat[res$delta == 0.15, "spacing"], 9))),
    c(5, 2), 1e-9, "%.0f")
cat(sprintf("  [%s] %-58s %d of %d\n",
            if (all(res$ua_lam > 0 & res$ua_lam < lat[, "cell"])) "ok" else "XX",
            "lambda_u* inside the first lattice cell", sum(res$ua_lam > 0 & res$ua_lam < lat[, "cell"]), nrow(res)))
chk("max |nominal PCS_H - target| at (n, lambda_u*)", max(abs(lat[, "nom_H"])), 0, 1e-12, "%.1e")
chk("tie probability under S_H, range over 48 designs", range(lat[, "tie_H"]), c(0.01, 0.16), 5e-3, "%.3f")
cc_err <- max(abs(lat[, "cc_L"] - res$ua_L), abs(lat[, "cc_H"] - res$ua_H))
cat(sprintf("  [%s] %-58s recomputed %.4f, expected: within 0.002\n",
            if (cc_err <= 0.002) "ok" else "XX", "max |normal at cell midpoint - exact attained PCS|", cc_err))
cat("\n")

cat("CHECK 6c -- randomized ties (not stated in the paper)\n")
## Selecting either dose with probability 1/2 when the
## difference equals the threshold would reduce the exact n by 1-7 per arm when
## delta = d and by 0-4 when delta = 0.10.  The search allows every lattice cut,
## deterministic (a tie selects L, as now) or randomized at the cut point, and
## starts at n = 2 for the reason given in design_exact().
exact_n_random <- function(sm, u, alpha) {
  ui <- round(u * DEN); step <- Reduce(gcd, ui[ui > 0])
  for (n in 2:N_MAX) {
    max_S <- n * max(ui); off <- max_S + 1L; k <- seq(-max_S, max_S)
    pL <- pmf_diff(pmf_S(sm$pi_L_SL, ui, n), pmf_S(sm$pi_H_SL, ui, n)); cL <- cumsum(pL)
    pH <- pmf_diff(pmf_S(sm$pi_L_SH, ui, n), pmf_S(sm$pi_H_SH, ui, n)); cH <- cumsum(pH)
    j  <- k[k %% step == 0] + off
    ok <- (cL[j] >= alpha - 1e-12 & 1 - cH[j] >= alpha - 1e-12) |
          (cL[j] - pL[j] / 2 >= alpha - 1e-12 & 1 - cH[j] + pH[j] / 2 >= alpha - 1e-12)
    if (any(ok)) return(n)
  }
  NA_integer_
}
n_rand <- sapply(seq_len(nrow(res)), function(i) {
  u <- calc_utility(res$delta[i] / res$d[i])
  exact_n_random(scenario_moments(res$p[i], res$q[i], res$delta[i], res$d[i], res$phi[i], u), u, res$alpha[i])
})
saved <- res$ue_n - n_rand
chk("exact n saved per arm by randomized ties, delta = d", range(saved[res$delta == 0.15]), c(1, 7), 0, "%.0f")
chk("exact n saved per arm by randomized ties, delta = 0.10", range(saved[res$delta == 0.10]), c(0, 4), 0, "%.0f")
cat("\n")

cat("CHECK 7 -- Supplement S2, decomposition of the utility-vs-ROSE efficiency gain\n")
## At p = 0.3, q = 0.5, delta = 0.10, phi = 0, alpha = 0.8.
r0 <- res[res$alpha == 0.8 & res$p == 0.3 & res$q == 0.5 &
            res$delta == 0.10 & res$phi == 0, ]
sm0  <- scenario_moments(0.3, 0.5, 0.10, D_SAFE, 0, calc_utility(0.10 / D_SAFE))
smr0 <- scenario_moments_rose(0.3, 0.10)
f_u <- (sqrt(sm0$v_L)  + sqrt(sm0$v_H))^2
f_r <- (sqrt(smr0$v_L) + sqrt(smr0$v_H))^2
sep_u <- sm0$dmu_H - sm0$dmu_L
sep_r <- smr0$dmu_H - smr0$dmu_L
chk("variance factor, utility",        f_u, 0.881, 5e-4, "%.3f")
chk("variance factor, ROSE",           f_r, 1.578, 5e-4, "%.3f")
chk("variance reduction",              1 - f_u / f_r, 0.44, 5e-3, "%.3f")
chk("separation, utility (2 delta/(1+r))", sep_u, 0.12, 1e-9, "%.3f")
chk("separation, ROSE (delta)",        sep_r, 0.10, 1e-9, "%.3f")
chk("separation reduction",            1 - (sep_r / sep_u)^2, 0.31, 5e-3, "%.3f")
chk("product of the two factors",      (f_u / f_r) * (sep_r / sep_u)^2, 0.388, 5e-4, "%.3f")
chk("ratio of approximate n (44/112)", r0$ua_n / r0$ra_n, 0.393, 5e-4, "%.3f")
chk("ratio of exact n (46/122)",       r0$ue_n / r0$re_n, 0.377, 5e-4, "%.3f")
cat(sprintf("  [--] %-58s %d and %d (approx), %d and %d (exact)\n",
            "the four sample sizes quoted", r0$ua_n, r0$ra_n, r0$ue_n, r0$re_n))
cat("\n")

cat("CHECK 8 -- no cushion for patient attrition (not stated in the paper)\n")
## Same design: p = 0.3, q = 0.5, delta = 0.10, phi = 0, alpha = 0.8, n = 46,
## exact lambda_u = 0.  Losing 2 evaluable patients per arm, then 15%.
u0 <- calc_utility(0.10 / D_SAFE)
att_at <- function(n) attained_pcs(sm0$pi_L_SL, sm0$pi_H_SL,
                                   sm0$pi_L_SH, sm0$pi_H_SH,
                                   u0, n, 0, den = DEN)$PCS_H
n0 <- r0$ue_n
chk("PCS_H at n = 46",             att_at(n0),               0.802, 5e-4)
chk("PCS_H at n = 44 (2 lost)",    att_at(n0 - 2),           0.796, 5e-4)
chk(sprintf("PCS_H at n = %d (15%% lost)", floor(n0 * 0.85)),
    att_at(floor(n0 * 0.85)),                                0.781, 5e-4)
cat("\n")

cat("CHECK 9 -- Section 5.2, effects of the design inputs on sample size\n")
chk("exact n at p=.3 q=.5 d=.10 phi=0 a=.8 vs delta=.15",
    c(r0$ue_n,
      res$ue_n[res$alpha == .8 & res$p == .3 & res$q == .5 &
                 res$delta == .15 & res$phi == 0]),
    c(46, 33), 0, "%.0f")
chk("exact n at phi = -0.2 and +0.2 (p=.3, delta=.10, a=.8, q=.5)",
    res$ue_n[res$alpha == .8 & res$p == .3 & res$q == .5 &
               res$delta == .10 & res$phi %in% c(-0.2, 0.2)],
    c(38, 54), 0, "%.0f")
cat(sprintf("  [--] %-58s %d-%d vs ROSE %d (%.0f%%-%.0f%% fewer)\n",
            "utility exact n across phi vs ROSE, p=.3 q=.5 d=.10 a=.8",
            min(res$ue_n[res$alpha == .8 & res$p == .3 & res$q == .5 & res$delta == .10]),
            max(res$ue_n[res$alpha == .8 & res$p == .3 & res$q == .5 & res$delta == .10]),
            r0$re_n,
            100 * (1 - max(res$ue_n[res$alpha == .8 & res$p == .3 & res$q == .5 &
                                      res$delta == .10]) / r0$re_n),
            100 * (1 - min(res$ue_n[res$alpha == .8 & res$p == .3 & res$q == .5 &
                                      res$delta == .10]) / r0$re_n)))
cat("\n")

cat(strrep("=", 112), "\n")
cat(sprintf("Tables 4 and S2: %d disagreements with the paper.\n", diffs))
cat(strrep("=", 112), "\n")

if (!is.null(Sys.getenv("DOSEOPT_CSV")) && nzchar(Sys.getenv("DOSEOPT_CSV"))) {
  f <- file.path(Sys.getenv("DOSEOPT_CSV"), "table05_recomputed.csv")
  write.csv(res, f, row.names = FALSE)
  cat("wrote", f, "\n")
}
