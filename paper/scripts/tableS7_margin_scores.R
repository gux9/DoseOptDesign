# =============================================================================
# tableS7_margin_scores.R
#
# SUPPORTS: Supplementary Table S6 and Section S7 of the paper, and the
#           statement about them in Section 5.4.  Reruns the simulation of
#           Tables 6 and 7 at the margin-based utility scores used in the
#           sample size study, u = (1, 0.6, 0.4, 0) (r = 2/3) and
#           u = (1, 0.5, 0.5, 0) (r = 1), instead of (1, 0.8, 0.2, 0).
#
# WHAT THIS SCRIPT DOES
#   Same grid and engine as Tables 6-7 (null_case_simulation.R): p in
#   {0.3, 0.4, 0.5}, q = 0.8, phi in {0, -0.3}, n_1 in {40, 60, 80, 100},
#   n_1 + n_2 = 200, lambda_u = 0, 10^6 replications.  Reports the bias and
#   Type I error, observed and plug-in, and how much phi moves the bias now
#   that safety carries more weight.
#
# Output: tables/tableS7_margin_scores.tex.  Runtime about 1.5 minutes.
#
#   Rscript scripts/tableS7_margin_scores.R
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
source(file.path(.this_dir(), "plot_style.R"))     # for repo_path()


# =============================================================================
# DESIGN PARAMETERS
# =============================================================================

SCORES   <- list(`2/3` = c(1, 0.6, 0.4, 0), `1` = c(1, 0.5, 0.5, 0))
P_GRID   <- c(0.3, 0.4, 0.5)
Q_NULL   <- 0.8
PHI_GRID <- c(0, -0.3)
N1_GRID  <- c(40, 60, 80, 100)
N_TOTAL  <- 200
LAMBDA_U <- 0
ALPHA    <- 0.025
NSIM     <- nsim_from_env(1e6)
SEED0    <- 20261121
OUT_TEX  <- repo_path("tables", "tableS7_margin_scores.tex")


# =============================================================================
# SIMULATION
# =============================================================================

grid <- expand.grid(n1 = N1_GRID, p = P_GRID, phi = PHI_GRID, r = names(SCORES),
                    stringsAsFactors = FALSE)
t0 <- Sys.time()
res <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) with(grid[i, ], {
  s <- simulate_null_binary(p, Q_NULL, phi, SCORES[[r]], n1, N_TOTAL - n1, LAMBDA_U,
                            nsim = NSIM, seed = SEED0 + i, alpha = ALPHA)
  data.frame(r, p, phi, n1,
             bias_obs = s$bias_observed, bias_est = s$bias_est, bias_design = s$bias_design,
             z_obs = s$type1_z_observed, z_est = s$type1_z_est,
             bin_obs = s$type1_bin_observed, bin_est = s$type1_bin_est)
})))
cat(sprintf("simulated %d scenarios at nsim = %s in %.0f s\n\n", nrow(res),
            format(NSIM, big.mark = ",", scientific = FALSE),
            as.numeric(difftime(Sys.time(), t0, units = "secs"))))

cat(sprintf("%4s %4s %5s %4s %9s %9s %8s %8s %8s %8s\n", "r", "p", "phi", "n1",
            "bias obs", "bias est", "Z obs", "Z est", "bin obs", "bin est"))
for (i in seq_len(nrow(res))) with(res[i, ],
  cat(sprintf("%4s %4.1f %+5.1f %4d %9.5f %9.5f %8.4f %8.4f %8.4f %8.4f\n",
              r, p, phi, n1, bias_obs, bias_est, z_obs, z_est, bin_obs, bin_est)))

cat("\nSummary by utility scores\n")
for (rr in names(SCORES)) {
  d <- res[res$r == rr, ]
  a <- d[d$phi == 0, ]; b <- d[d$phi == -0.3, ]
  rel <- (a$bias_obs - b$bias_obs) / b$bias_obs
  cat(sprintf(paste0("  r = %-3s  bias: max |obs - est| %.5f, mean %.5f;  phi = 0 vs -0.3: bias higher by %.0f%%-%.0f%% at phi = 0\n",
                     "           Z: mean obs %.4f (%.2fx), plug-in conservative in %d of %d;  ",
                     "binomial: mean obs %.4f (%.2fx), conservative in %d of %d\n"),
              rr, max(abs(d$bias_obs - d$bias_est)), mean(abs(d$bias_obs - d$bias_est)),
              100 * min(rel), 100 * max(rel),
              mean(d$z_obs), mean(d$z_obs) / ALPHA, sum(d$z_est > d$z_obs), nrow(d),
              mean(d$bin_obs), mean(d$bin_obs) / ALPHA, sum(d$bin_est > d$bin_obs), nrow(d)))
}


# =============================================================================
# CLAIMS OF SECTIONS 5.4 AND 5.5 ABOUT THESE SCORES
# =============================================================================
## Checked at the default nsim (the manuscript's run); shown as [--] otherwise.
EXACT <- NSIM == 1e6
claim <- function(label, ok, detail)
  cat(sprintf("  [%s] %-60s %s\n", if (!EXACT) "--" else if (ok) "ok" else "XX", label, detail))
r4 <- function(x) round(x, 4)                 # the values as printed in Table S6
cat("\nCHECK -- Section 5.4: bias at the margin-based scores\n")
for (rr in names(SCORES)) {
  d <- res[res$r == rr, ]; a <- d[d$phi == 0, ]; b <- d[d$phi == -0.3, ]
  rel <- round(100 * (a$bias_obs - b$bias_obs) / b$bias_obs)
  want <- if (rr == "2/3") c(3, 5) else c(10, 14)
  claim(sprintf("r = %s: moving phi from -0.3 to 0 raises the bias by %d%%-%d%%", rr, want[1], want[2]),
        min(rel) == want[1] && max(rel) == want[2], sprintf("%d%%-%d%%", min(rel), max(rel)))
}
mx <- max(abs(res$bias_obs - res$bias_est))
claim("Eq. (30) matches the simulated bias to within 0.0004", mx <= 4e-4, sprintf("max %.5f", mx))

cat("\nCHECK -- Section 5.5 and Supplement S7: the plug-ins at the margin-based scores\n")
claim("binomial plug-in above the simulated rate in all 48", all(res$bin_est > res$bin_obs),
      sprintf("%d of %d", sum(res$bin_est > res$bin_obs), nrow(res)))
lo  <- res[r4(res$z_est) < r4(res$z_obs), ]
gap <- r4(lo$z_obs) - r4(lo$z_est)
claim("Z-test plug-in below the simulated rate in 11 of 48", nrow(lo) == 11,
      sprintf("%d of %d", nrow(lo), nrow(res)))
claim("  all of them at p = 0.3 or 0.5", all(lo$p %in% c(0.3, 0.5)),
      paste(sort(unique(sprintf("%.1f", lo$p))), collapse = ", "))
g40 <- gap[lo$n1 == 40]; g60 <- gap[lo$n1 == 60]
claim("  by 0.0009-0.0019 in 8 at n1 = 40, at most 0.0005 in 3 at n1 = 60",
      length(g40) == 8 && abs(min(g40) - 0.0009) < 1e-9 && abs(max(g40) - 0.0019) < 1e-9 &&
        length(g60) == 3 && abs(max(g60) - 0.0005) < 1e-9 && all(lo$n1 <= 60),
      sprintf("%d at n1 = 40 (%.4f-%.4f), %d at n1 = 60 (max %.4f), none above",
              length(g40), min(g40), max(g40), length(g60), max(g60)))


# =============================================================================
# LATEX TABLE  (Supplementary Section S7)
# =============================================================================

body <- character(0)
for (rr in names(SCORES)) {
  d <- res[res$r == rr, ]
  body <- c(body, sprintf("\\multicolumn{9}{l}{\\textit{$\\mathbf{u} = (%s)$, $r = %s$}} \\\\",
                          paste(SCORES[[rr]], collapse = ", "), rr))
  for (i in seq_len(nrow(d))) with(d[i, ],
    body <<- c(body, sprintf("%.1f & $%.1f$ & %d & %.5f & %.5f & %.4f & %.4f & %.4f & %.4f \\\\",
                             p, phi, n1, bias_obs, bias_est, z_obs, z_est, bin_obs, bin_est)))
  if (rr != tail(names(SCORES), 1)) body <- c(body, "\\midrule")
}
## A longtable, so the 48 rows can break across pages (one float would not fit).
hdr <- c(
  " & & & \\multicolumn{2}{c}{Combined bias} & \\multicolumn{2}{c}{Z-test} & \\multicolumn{2}{c}{Binomial test} \\\\",
  "\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}\\cmidrule(lr){8-9}",
  "$p$ & $\\phi$ & $n_1$ & Observed & Est & Observed & Est & Observed & Est \\\\")
tex <- c(
  "{\\small",
  "\\setlength\\LTleft{0pt}\\setlength\\LTright{0pt}\\setlength\\LTcapwidth{\\textwidth}",
  "\\begin{longtable}{@{\\extracolsep{\\fill}}ccccccccc@{}}",
  "\\caption{Selection-induced bias and Type~I error at the margin-based utility scores}",
  "\\label{tab:S-margin} \\\\",
  "\\toprule", hdr, "\\midrule", "\\endfirsthead",
  "\\multicolumn{9}{@{}l}{\\textit{Table~\\thetable, continued}} \\\\",
  "\\toprule", hdr, "\\midrule", "\\endhead",
  "\\bottomrule", "\\endlastfoot",
  body,
  "\\end{longtable}",
  "\\par\\vspace{-0.5\\baselineskip}",
  paste0("\\noindent Settings as in Tables~\\ref{M-tab:bias_results} and~\\ref{M-tab:type1_results} ",
         "($q = 0.8$, $\\lambda_u = 0$, $n_1 + n_2 = 200$, $10^6$ replications, one-sided $\\alpha = 0.025$), ",
         "with the margin-based utility scores of the sample size study."),
  "\\par}")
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
  b    <- grep("^%% BEGIN tables/tableS7_margin_scores.tex", sup)
  e    <- grep("^%% END tables/tableS7_margin_scores.tex", sup)
  same <- length(b) == 1 && length(e) == 1 &&
          identical(sup[(b + 1):(e - 1)], sub("\r$", "", readLines(OUT_TEX, warn = FALSE)))
  cat(sprintf("  [%s] %s\n", if (same) "ok" else "XX",
              "the copy pasted into Utility_Score_V13_Supplement.tex matches this output"))
}
