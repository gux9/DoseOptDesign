# =============================================================================
# tableS6_eta_sample_size.R
#
# SUPPORTS: Equation (11) (\label{eq:utility_eta}), the paragraphs "Scores
#           with an interaction" and "Effect on the sample size" of Appendix
#           A.4.3, and Supplementary Table S5 and Section S6 of the paper.
#
# WHAT THIS SCRIPT DOES
#   For the alpha_L = alpha_H = 0.8 settings of Table 4 and an
#   interaction eta in {-0.2, 0, 0.2}:
#     1. utility scores from Eq. (11):
#          u_2 = (1 - eta) / (1 + r),  u_3 = r (1 - eta) / (1 + r),  r = delta/d,
#        which depend on the margins and eta only, not on p, q or phi;
#     2. the utility advantage of the correct dose in each scenario, and the
#        check that their difference is eta (delta s_H - d s_L) (Appendix A.4.3);
#     3. the approximate sample size (Eq. 24), the exact minimal
#        sample size with its threshold (Eq. 28), and the exact
#        minimal sample size with the threshold fixed at lambda_u = 0.  The
#        searched thresholds are not restricted in sign: with an interaction
#        lambda_u^* and the exact threshold can be negative (Section 3.3.2).
#   Checks: at eta = 0 the exact n reproduces Table 4, with the
#   searched threshold and with lambda_u = 0; the examples of Section 2.3.
#
# Output: tables/tableS6_eta_sample_size.tex.  Runtime about 3 minutes.
#
#   Rscript scripts/tableS6_eta_sample_size.R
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
source(file.path(.this_dir(), "plot_style.R"))     # for repo_path()


# =============================================================================
# DESIGN PARAMETERS
# =============================================================================

SETTINGS <- expand.grid(phi = c(-0.2, 0, 0.2), delta = c(0.10, 0.15),
                        q = c(0.5, 0.7), p = c(0.3, 0.5))[, 4:1]
D_SAFE <- 0.15
ALPHA  <- 0.8
ETA    <- c(-0.2, 0, 0.2)
DEN    <- 100
OUT_TEX <- repo_path("tables", "tableS6_eta_sample_size.tex")

## Exact n of Table 4 at alpha = 0.8, in the order of SETTINGS
N_TABLE <- c(38, 46, 54, 28, 33, 38, 36, 43, 51, 26, 31, 35,
             45, 54, 64, 31, 38, 44, 43, 52, 60, 29, 35, 41)


# =============================================================================
# SCORES WITH AN INTERACTION  (Eq. utility_eta)
# =============================================================================

#' Scores from the margins and eta: u_2 delta = u_3 d gives u_3/u_2 = r, and
#' the total is u_2 + u_3 = 1 - eta.  Rounded to 10 decimals only to remove
#' floating-point noise before the integer lattice.
scores_eta <- function(delta, d, eta) {
  r <- delta / d
  u2 <- (1 - eta) / (1 + r)
  c(1, round(u2, 10), round(r * u2, 10), 0)
}

#' Shares s_H and s_L of Appendix A.4.3: the fraction of the response-rate
#' difference in S_H made up of patients free of the adverse event, and the
#' fraction of the no-AE-rate difference in S_L made up of responders.
shares <- function(p, q, delta, d, phi) {
  pi1 <- function(pp, qq) calc_pi(pp, qq, phi)[1]
  c(s_H = (pi1(p, q) - pi1(p - delta, q)) / delta,
    s_L = (pi1(p, q) - pi1(p, q - d)) / d)
}

#' Minimal exact n with the threshold fixed at lambda_u = lambda_int/(den n);
#' lambda_int = 0 is lambda_u = 0, where a tie selects Dose L.
design_exact_fixed <- function(sm, alpha_L, alpha_H, u, den, lambda_int = 0L,
                               n_min = 2L, n_max = 500L) {
  u_int <- round(u * den)
  stopifnot(max(abs(u * den - u_int)) < 1e-9)
  for (n in seq.int(n_min, n_max)) {
    max_S <- n * max(u_int); idx <- lambda_int + max_S + 1L
    PCS_L <- cumsum(pmf_diff(pmf_S(sm$pi_L_SL, u_int, n), pmf_S(sm$pi_H_SL, u_int, n)))[idx]
    PCS_H <- 1 - cumsum(pmf_diff(pmf_S(sm$pi_L_SH, u_int, n), pmf_S(sm$pi_H_SH, u_int, n)))[idx]
    if (PCS_L >= alpha_L && PCS_H >= alpha_H)
      return(list(n = n, PCS_L = PCS_L, PCS_H = PCS_H))
  }
  stop(sprintf("no feasible n in [%d, %d]", n_min, n_max))
}

rows <- list(); t0 <- Sys.time()
for (i in seq_len(nrow(SETTINGS))) for (eta in ETA) with(SETTINGS[i, ], {
  u  <- scores_eta(delta, D_SAFE, eta)
  sm <- scenario_moments(p, q, delta, D_SAFE, phi, u)
  s  <- shares(p, q, delta, D_SAFE, phi)
  a  <- design_approx(sm, ALPHA, ALPHA)
  e  <- design_exact(sm, ALPHA, ALPHA, u, den = DEN)
  e0 <- design_exact_fixed(sm, ALPHA, ALPHA, u, den = DEN)
  rows[[length(rows) + 1]] <<- data.frame(
    p, q, delta, phi, eta, u2 = u[2], u3 = u[3],
    adv_H = sm$dmu_H, adv_L = -sm$dmu_L,
    gap_formula = eta * (delta * s[["s_H"]] - D_SAFE * s[["s_L"]]),
    n_approx = a$n, lambda_approx = a$lambda_u,
    n_exact = e$n, lambda_exact = e$lambda_u, PCS_L = e$PCS_L, PCS_H = e$PCS_H,
    n_exact0 = e0$n, PCS_L0 = e0$PCS_L, PCS_H0 = e0$PCS_H,
    n_table = if (eta == 0) N_TABLE[i] else NA)
})
res <- do.call(rbind, rows)
cat(sprintf("computed %d designs in %.0f s\n\n", nrow(res),
            as.numeric(difftime(Sys.time(), t0, units = "secs"))))

cat(sprintf("%4s %4s %5s %5s %5s %5s %5s %6s %6s %5s %6s %8s %6s %6s %7s %7s\n",
            "p", "q", "delta", "phi", "eta", "u2", "u3", "adv_H", "adv_L",
            "n_apx", "n_ex", "lam_ex", "n_ex0", "n_tab", "PCS_L", "PCS_H"))
for (k in seq_len(nrow(res))) with(res[k, ],
  cat(sprintf("%4.1f %4.1f %5.2f %+5.1f %+5.1f %5.2f %5.2f %6.4f %6.4f %5d %6d %+8.4f %6d %6s %7.4f %7.4f\n",
              p, q, delta, phi, eta, u2, u3, adv_H, adv_L, n_approx, n_exact,
              lambda_exact, n_exact0, ifelse(is.na(n_table), "", n_table), PCS_L, PCS_H)))


# =============================================================================
# CHECKS AND NUMBERS QUOTED IN THE TEXT
# =============================================================================

ok <- function(x) if (isTRUE(x)) "ok" else "XX"
z  <- res[res$eta == 0, ]
cat(sprintf("\n  [%s] eta = 0 reproduces the exact n of Table 4 in %d of %d settings\n",
            ok(all(z$n_exact == z$n_table)), sum(z$n_exact == z$n_table), nrow(z)))
cat(sprintf("  [%s] eta = 0 with lambda_u = 0 reproduces it in %d of %d settings\n",
            ok(all(z$n_exact0 == z$n_table)), sum(z$n_exact0 == z$n_table), nrow(z)))
cat(sprintf("  [%s] eta = 0: the two advantages are equal, max |gap| %.1e\n",
            ok(max(abs(z$adv_H - z$adv_L)) < 1e-12), max(abs(z$adv_H - z$adv_L))))
cat(sprintf("  [%s] advantage gap equals eta (delta s_H - d s_L): max |error| %.1e\n",
            ok(max(abs(res$adv_H - res$adv_L - res$gap_formula)) < 1e-12),
            max(abs(res$adv_H - res$adv_L - res$gap_formula))))
cat(sprintf("  [%s] the correct dose has the higher mean utility in every scenario\n",
            ok(all(res$adv_H > 0 & res$adv_L > 0))))
cat(sprintf("  [%s] eta = 0: no threshold is negative (approximate and exact)\n",
            ok(all(z$lambda_approx >= 0 & z$lambda_exact >= 0))))
cat(sprintf("  [%s] every exact design attains both targets, with the searched threshold and with lambda_u = 0\n",
            ok(all(res$PCS_L >= ALPHA & res$PCS_H >= ALPHA &
                   res$PCS_L0 >= ALPHA & res$PCS_H0 >= ALPHA))))

## Examples of Section 2.3 (delta = 0.10, d = 0.15, so r = 2/3): u_2 delta =
## u_3 d and u_2 + u_3 = 1 - eta, solved directly
ex_u <- function(eta) {
  A <- rbind(c(0.10, -0.15), c(1, 1))
  c(1, solve(A, c(0, 1 - eta)), 0)
}
ex_ok <- sapply(c(0, 0.2, -0.2), function(e) isTRUE(all.equal(ex_u(e), scores_eta(0.10, 0.15, e))))
cat(sprintf("  [%s] eta = 0: u = (%s);  eta = 0.2: u = (%s);  eta = -0.2: u = (%s)\n",
            ok(all(ex_ok)),
            paste(sprintf("%.2f", ex_u(0)), collapse = ", "),
            paste(sprintf("%.2f", ex_u(0.2)), collapse = ", "),
            paste(sprintf("%.2f", ex_u(-0.2)), collapse = ", ")))
r_ex <- 0.10 / 0.15
cat(sprintf("  [--] admissible range for r = 2/3: %.2f <= eta <= 1\n", -min(r_ex, 1 / r_ex)))

## Advantages in the example of Section 2.3 (p = 0.3, q = 0.5, phi = 0, eta = 0.2)
x <- res[res$p == 0.3 & res$q == 0.5 & res$delta == 0.10 & res$phi == 0 & res$eta == 0.2, ]
cat(sprintf("  [--] example p = 0.3, q = 0.5, delta = 0.10, phi = 0, eta = 0.2: advantage %.4f in S_H, %.4f in S_L\n",
            x$adv_H, x$adv_L))

## Size of the advantage gap
nz  <- res[res$eta != 0, ]
rat <- pmax(nz$adv_H, nz$adv_L) / pmin(nz$adv_H, nz$adv_L)
k   <- which.max(rat)
cat(sprintf("  [--] eta = +/-0.2: larger advantage exceeds the smaller by up to %.0f%% (p = %.1f, q = %.1f, delta = %.2f, phi = %+.1f, eta = %+.1f: %.4f in S_H, %.4f in S_L)\n",
            100 * (rat[k] - 1), nz$p[k], nz$q[k], nz$delta[k], nz$phi[k], nz$eta[k],
            nz$adv_H[k], nz$adv_L[k]))
cat(sprintf("  [--] settings with equal advantages at eta = +/-0.2: %d of %d\n",
            sum(abs(nz$adv_H - nz$adv_L) < 1e-12), nrow(nz)))

## Changes in n from eta = 0
w <- reshape(res[, c("p", "q", "delta", "phi", "eta", "n_approx", "n_exact", "n_exact0")],
             idvar = c("p", "q", "delta", "phi"), timevar = "eta", direction = "wide")
chg <- function(v) {
  d <- c(w[[paste0(v, ".-0.2")]], w[[paste0(v, ".0.2")]]) - rep(w[[paste0(v, ".0")]], 2)
  sprintf("%+d to %+d", min(d), max(d))
}
cat(sprintf("  [--] change in n from eta = 0 to eta = +/-0.2 (per arm): approximate %s, exact %s, exact at lambda_u = 0 %s\n",
            chg("n_approx"), chg("n_exact"), chg("n_exact0")))
for (e in c(-0.2, 0.2)) {
  d_e  <- w[[sprintf("n_exact.%s", e)]] - w$n_exact.0
  d_e0 <- w[[sprintf("n_exact0.%s", e)]] - w$n_exact0.0
  cat(sprintf("  [--] eta = %+.1f: exact n changes %+d to %+d; at lambda_u = 0, %+d to %+d\n",
              e, min(d_e), max(d_e), min(d_e0), max(d_e0)))
}
cat(sprintf("  [--] exact n at lambda_u = 0 minus exact n with the searched threshold, eta = +/-0.2: %d to %d\n",
            min(nz$n_exact0 - nz$n_exact), max(nz$n_exact0 - nz$n_exact)))
cat(sprintf("  [--] threshold lambda_u^* (Eq. 25): %.4f to %.4f at eta = 0; %.4f to %.4f at eta = +/-0.2, negative in %d of %d\n",
            min(z$lambda_approx), max(z$lambda_approx),
            min(nz$lambda_approx), max(nz$lambda_approx),
            sum(nz$lambda_approx < 0), nrow(nz)))
neg <- nz$lambda_exact < 0
cat(sprintf("  [--] exact threshold chosen by the search: negative in %d of %d designs with eta = +/-0.2, with n below n at lambda_u = 0 in %d of them\n",
            sum(neg), nrow(nz), sum(nz$n_exact[neg] < nz$n_exact0[neg])))
cat(sprintf("  [--] exact n minus approximate n: up to %d at eta = 0, up to %d at eta = +/-0.2; largest at eta = 0 when delta = d: %d\n",
            max(z$n_exact - z$n_approx), max(nz$n_exact - nz$n_approx),
            max((z$n_exact - z$n_approx)[z$delta == D_SAFE])))
n0_ref <- z$n_exact0[match(paste(nz$p, nz$q, nz$delta, nz$phi),
                           paste(z$p, z$q, z$delta, z$phi))]
k0 <- which.max(nz$n_exact0 - n0_ref)
cat(sprintf("  [--] largest increase at lambda_u = 0: p = %.1f, q = %.1f, delta = %.2f, phi = %+.1f, eta = %+.1f, n %d -> %d\n",
            nz$p[k0], nz$q[k0], nz$delta[k0], nz$phi[k0], nz$eta[k0], n0_ref[k0], nz$n_exact0[k0]))


# =============================================================================
# LATEX TABLE  (Supplementary Section S6)
# =============================================================================

fmt_cell <- function(r) sprintf("%d & %d & %d", r$n_approx, r$n_exact, r$n_exact0)
lines <- character(0)
for (i in seq_len(nrow(SETTINGS))) with(SETTINGS[i, ], {
  r <- res[res$p == p & res$q == q & res$delta == delta & res$phi == phi, ]
  cells <- sapply(ETA, function(e) fmt_cell(r[abs(r$eta - e) < 1e-12, ]))
  lines <<- c(lines, sprintf("%.1f & %.1f & %.2f & $%s$ & %s \\\\", p, q, delta,
                             sprintf("%.1f", phi), paste(cells, collapse = " & ")))
})
sc <- function(delta) paste(sapply(ETA, function(e) {
  u <- scores_eta(delta, D_SAFE, e); sprintf("$(%.2f, %.2f)$", u[2], u[3])
}), collapse = ", ")
tex <- c(
  "\\begin{table}[ht]", "\\centering", "\\small",
  "\\begin{threeparttable}",
  "\\caption{Sample sizes with an interaction $\\eta$, $\\alpha_L = \\alpha_H = 0.8$}",
  "\\label{tab:S-eta}",
  "\\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}}ccccccccccccc@{}}",
  "\\toprule",
  " & & & & \\multicolumn{3}{c}{$\\eta = -0.2$} & \\multicolumn{3}{c}{$\\eta = 0$} & \\multicolumn{3}{c}{$\\eta = 0.2$} \\\\",
  "\\cmidrule(lr){5-7}\\cmidrule(lr){8-10}\\cmidrule(lr){11-13}",
  "$p$ & $q$ & $\\delta$ & $\\phi$ & $n_{\\mathrm{A}}$ & $n_{\\mathrm{E}}$ & $n_{\\mathrm{E},0}$ & $n_{\\mathrm{A}}$ & $n_{\\mathrm{E}}$ & $n_{\\mathrm{E},0}$ & $n_{\\mathrm{A}}$ & $n_{\\mathrm{E}}$ & $n_{\\mathrm{E},0}$ \\\\",
  "\\midrule", lines, "\\bottomrule", "\\end{tabular*}",
  "\\begin{tablenotes}[flushleft]", "\\small",
  paste0("\\item $d = 0.15$. Scores $(u_2, u_3)$ from Equation~\\eqref{M-eq:utility_eta} for ",
         "$\\eta = -0.2, 0, 0.2$: ", sc(0.10), " when $\\delta = 0.10$; ", sc(0.15),
         " when $\\delta = 0.15$. $n_{\\mathrm{A}}$: normal approximation, Equation~",
         "\\eqref{M-eq:sample_size}; $n_{\\mathrm{E}}$: exact calculation with the threshold ",
         "chosen by the search, which can be negative; $n_{\\mathrm{E},0}$: exact calculation with ",
         "$\\lambda_u = 0$. Both exact ",
         "designs attain both targets in every row. At $\\eta = 0$ both exact $n$ equal ",
         "Table~\\ref{M-tab:sample_size}."),
  "\\end{tablenotes}", "\\end{threeparttable}", "\\end{table}")
dir.create(dirname(OUT_TEX), showWarnings = FALSE, recursive = TRUE)
writeLines(tex, OUT_TEX)
cat("\nwrote", OUT_TEX, "\n")

## The Supplement carries this table inline, between BEGIN and END markers, so
## that its source is self-contained.  Check that the pasted copy is current;
## line endings are ignored, and the check is skipped when the Supplement is
## not in the folder above scripts/.
sup_file <- repo_path("Utility_Score_V13_Supplement.tex")
if (!file.exists(sup_file)) {
  cat("  [--] Utility_Score_V13_Supplement.tex not found above scripts/; comparison with the pasted copy skipped\n")
} else {
  sup  <- sub("\r$", "", readLines(sup_file, encoding = "UTF-8", warn = FALSE))
  b    <- grep("^%% BEGIN tables/tableS6_eta_sample_size.tex", sup)
  e    <- grep("^%% END tables/tableS6_eta_sample_size.tex", sup)
  same <- length(b) == 1 && length(e) == 1 &&
          identical(sup[(b + 1):(e - 1)], sub("\r$", "", readLines(OUT_TEX, warn = FALSE)))
  cat(sprintf("  [%s] %s\n", if (same) "ok" else "XX",
              "the copy pasted into Utility_Score_V13_Supplement.tex matches this output"))
}
