# =============================================================================
# table08_type1_tte.R
#
# SUPPORTS: Supplementary Table S3
#           \label{tab:S-tte_type1}
#           "Type I error of four confirmatory time-to-event tests by
#            efficacy--survival correlation"
#           and the simulation results of Supplementary Section S3.4.
#           Table 8 and Section 5.5.4 summarise the same scenarios.
#
# -----------------------------------------------------------------------------
# SIMULATION SIZE -- READ THIS BEFORE COMPARING NUMBERS
#
# The manuscript uses 10^6 replications per scenario, giving a Monte Carlo
# standard error of about 0.00017 on a 0.03 rate, and so does the default
# below.  Each replication fits a two-group Cox model on 400 patients, so the
# 36 scenarios run in parallel (tte_scenarios(), doseopt_cores() workers) and
# are saved in scripts/cache/ for table10_tte_summary.R, which uses the same
# ones.  A default run reproduces the published values to the printed
# 4 decimals.
#
# For a quick check of the code:
#   DOSEOPT_NSIM=20000 Rscript scripts/table08_type1_tte.R
#
# Runtime is linear in nsim: about 2.3 CPU-hours at 10^6, so about 35 minutes
# on 4 cores and under 10 minutes on 24.
#
#   Rscript scripts/table08_type1_tte.R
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
# dose_opt_core.R  : the formulas (Eqs. 14-16, 30-31)
# tte_simulation.R : the TTE Monte Carlo engine, shared with
#                    table10_tte_summary.R.  It also
#                    holds cox_two_group(), the closed-form two-group Cox fit
#                    that removes any dependence on the `survival` package.
CORE <- file.path(.this_dir(), "dose_opt_core.R")
TTER <- file.path(.this_dir(), "tte_simulation.R")
source(CORE); source(TTER)
cat("Loaded", basename(CORE), "- version", DOSE_OPT_CORE_VERSION, "\n")
cat("Loaded", basename(TTER), "\n\n")


# =============================================================================
# DESIGN PARAMETERS  (Section 5.1.2 and the note to Table S3)
# =============================================================================

P_GRID    <- c(0.3, 0.4, 0.5)      # null response rate p_L = p_H = p
Q_NULL    <- 0.8                   # null no-AE rate
PHI       <- 0.0                   # efficacy-safety correlation
RHO_C     <- c(0.7, 0.3, 0.0)      # Gaussian copula parameter, efficacy-survival
N1_GRID   <- c(40, 60, 80, 100)    # Stage 1 patients PER ARM
N_TOTAL   <- 200                   # n_1 + n_2
U_SCORES  <- c(1, 0.8, 0.2, 0)
LAMBDA_U  <- 0

LAMBDA_0  <- 0.1                   # null hazard, per week
ENTRY_MAX <- 52                    # uniform accrual over [0, 52] weeks
ADMIN_CEN <- 76                    # administrative censoring, calendar week 76
TAU       <- 24                    # landmark time, weeks
ALPHA     <- 0.025                 # one-sided nominal level

NSIM      <- tte_nsim_from_env(1e6)
EXACT     <- NSIM == 1e6             # the manuscript's run: same seeds, same values
CHUNK     <- 2000
SEED0     <- 20260815

CFG <- tte_config(q_null = Q_NULL, phi = PHI, u = U_SCORES,
                  lambda_u = LAMBDA_U, n_total = N_TOTAL,
                  lambda_0 = LAMBDA_0, entry_max = ENTRY_MAX,
                  admin_cen = ADMIN_CEN, tau = TAU, alpha = ALPHA)


# =============================================================================
# PUBLISHED VALUES  (Supplementary Table S3, \label{tab:S-tte_type1})
# =============================================================================
# lr = likelihood ratio test, cx = log-rank (score) test; both from one Cox fit
# and sharing one plug-in.  These are the values this script produced at the
# default 10^6 replications, so a default run reproduces them to the printed
# 4 decimals (EXACT below).
PUBLISHED <- read.table(header = TRUE, text = "
p   rho_c n1  n_total lm_obs lm_est ex_obs ex_est lr_obs lr_est cx_obs cx_est
0.3 0.7  40 200 0.0301 0.0311 0.0276 0.0335 0.0307 0.0308 0.0310 0.0308
0.3 0.7  60 200 0.0314 0.0326 0.0292 0.0357 0.0319 0.0322 0.0322 0.0322
0.3 0.7  80 200 0.0323 0.0338 0.0306 0.0376 0.0328 0.0334 0.0330 0.0334
0.3 0.7 100 200 0.0331 0.0350 0.0316 0.0393 0.0338 0.0345 0.0341 0.0345
0.4 0.7  40 200 0.0294 0.0303 0.0278 0.0332 0.0303 0.0306 0.0306 0.0306
0.4 0.7  60 200 0.0305 0.0316 0.0292 0.0353 0.0322 0.0320 0.0325 0.0320
0.4 0.7  80 200 0.0315 0.0327 0.0305 0.0372 0.0328 0.0332 0.0331 0.0332
0.4 0.7 100 200 0.0324 0.0337 0.0314 0.0389 0.0340 0.0342 0.0343 0.0342
0.5 0.7  40 200 0.0287 0.0295 0.0274 0.0327 0.0305 0.0302 0.0308 0.0302
0.5 0.7  60 200 0.0294 0.0305 0.0287 0.0346 0.0320 0.0315 0.0323 0.0315
0.5 0.7  80 200 0.0304 0.0315 0.0297 0.0364 0.0321 0.0327 0.0324 0.0327
0.5 0.7 100 200 0.0313 0.0323 0.0308 0.0380 0.0334 0.0337 0.0338 0.0337
0.3 0.3  40 200 0.0265 0.0273 0.0241 0.0282 0.0276 0.0272 0.0279 0.0272
0.3 0.3  60 200 0.0269 0.0278 0.0245 0.0290 0.0278 0.0277 0.0280 0.0277
0.3 0.3  80 200 0.0273 0.0282 0.0249 0.0296 0.0282 0.0282 0.0285 0.0282
0.3 0.3 100 200 0.0278 0.0286 0.0254 0.0302 0.0287 0.0286 0.0290 0.0286
0.4 0.3  40 200 0.0264 0.0272 0.0238 0.0282 0.0273 0.0272 0.0275 0.0272
0.4 0.3  60 200 0.0270 0.0277 0.0246 0.0290 0.0279 0.0278 0.0282 0.0278
0.4 0.3  80 200 0.0274 0.0281 0.0253 0.0296 0.0284 0.0282 0.0287 0.0282
0.4 0.3 100 200 0.0278 0.0285 0.0258 0.0302 0.0286 0.0286 0.0289 0.0286
0.5 0.3  40 200 0.0266 0.0271 0.0241 0.0281 0.0274 0.0272 0.0277 0.0272
0.5 0.3  60 200 0.0270 0.0276 0.0246 0.0289 0.0281 0.0277 0.0284 0.0277
0.5 0.3  80 200 0.0273 0.0280 0.0253 0.0295 0.0283 0.0281 0.0286 0.0281
0.5 0.3 100 200 0.0280 0.0283 0.0258 0.0301 0.0288 0.0285 0.0291 0.0285
0.3 0.0  40 200 0.0246 0.0251 0.0213 0.0251 0.0254 0.0250 0.0256 0.0250
0.3 0.0  60 200 0.0249 0.0251 0.0215 0.0251 0.0254 0.0250 0.0256 0.0250
0.3 0.0  80 200 0.0246 0.0251 0.0214 0.0251 0.0252 0.0250 0.0254 0.0250
0.3 0.0 100 200 0.0247 0.0251 0.0214 0.0251 0.0250 0.0250 0.0253 0.0250
0.4 0.0  40 200 0.0246 0.0251 0.0214 0.0251 0.0252 0.0250 0.0254 0.0250
0.4 0.0  60 200 0.0245 0.0251 0.0214 0.0251 0.0258 0.0250 0.0260 0.0250
0.4 0.0  80 200 0.0243 0.0251 0.0214 0.0251 0.0254 0.0250 0.0257 0.0250
0.4 0.0 100 200 0.0244 0.0251 0.0212 0.0251 0.0251 0.0250 0.0253 0.0250
0.5 0.0  40 200 0.0244 0.0251 0.0214 0.0251 0.0251 0.0250 0.0253 0.0250
0.5 0.0  60 200 0.0247 0.0251 0.0216 0.0251 0.0253 0.0250 0.0255 0.0250
0.5 0.0  80 200 0.0243 0.0251 0.0213 0.0251 0.0254 0.0250 0.0257 0.0250
0.5 0.0 100 200 0.0245 0.0251 0.0213 0.0251 0.0251 0.0250 0.0254 0.0250
")


# =============================================================================
# CHECK 0 -- the closed-form Cox fit against survival::coxph, if available
# =============================================================================

if (requireNamespace("survival", quietly = TRUE)) {
  set.seed(1)
  n <- 400; z <- rep(0:1, each = n / 2)
  Tt <- rexp(n, LAMBDA_0); Cc <- ADMIN_CEN - runif(n, 0, ENTRY_MAX)
  V <- pmin(Tt, Cc); nu <- as.numeric(Tt <= Cc)
  mine <- cox_two_group(V, nu, z)
  f <- survival::coxph(survival::Surv(V, nu) ~ z); s <- summary(f)
  cat("CHECK 0 -- closed-form Cox vs survival::coxph on one 400-patient replication\n")
  cat(sprintf("  beta      %.10f  vs  %.10f\n", mine[["beta"]], unname(coef(f))))
  cat(sprintf("  score^2   %.8f  vs  %.8f\n", mine[["score"]]^2, unname(s$sctest["test"])))
  cat(sprintf("  LRT       %.8f  vs  %.8f\n", mine[["lrt"]],     unname(s$logtest["test"])))
  ## summary.coxph rounds waldtest to two decimals, so compare beta/se directly.
  cat(sprintf("  Wald Z    %.8f  vs  %.8f\n", mine[["wald"]],
              unname(coef(f) / sqrt(vcov(f)[1, 1]))))
  cat("\n")
} else {
  cat("CHECK 0 skipped: package 'survival' is not installed.\n",
      "  (It is used only to verify cox_two_group(); nothing else needs it.)\n\n")
}


# =============================================================================
# 1.  RUN THE 36 SCENARIOS
# =============================================================================

grid <- expand.grid(n1 = N1_GRID, p = P_GRID, rho_c = RHO_C)
grid <- grid[order(match(grid$rho_c, RHO_C), match(grid$p, P_GRID), grid$n1), ]

cat(sprintf("Simulating %d scenarios at %s replications each on %d worker(s) ...\n",
            nrow(grid), format(NSIM, big.mark = ",", scientific = FALSE),
            min(doseopt_cores(), nrow(grid))))
t0  <- Sys.time()
res <- tte_scenarios(grid, CFG, seeds = SEED0 + seq_len(nrow(grid)), nsim = NSIM,
                     chunk = CHUNK, sources = c(CORE, TTER),
                     cache = file.path(.this_dir(), "cache", "tte_tables_8_10.rds"))
cat(sprintf("done in %.1f s\n\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))

MCSE <- function(x) sqrt(x * (1 - x) / NSIM)

cat(strrep("=", 104), "\n")
cat("TABLE S3 -- recomputed\n")
cat(strrep("=", 104), "\n")
cat(sprintf("%4s %6s %4s %6s | %6s %6s | %6s %6s | %6s %6s %6s | %6s\n",
            "p", "rho_c", "n1", "n1+n2", "Obs", "Est", "Obs", "Est",
            "score", "LRT", "Wald", "Est"))
cat(sprintf("%4s %6s %4s %6s | %-13s | %-13s | %-20s | %s\n", "", "", "", "",
            " Landmark Z", " One-sample Exp", "   Two-sample (observed)", "two-sample"))
cat(strrep("-", 104), "\n")
for (i in seq_len(nrow(res))) with(res[i, ], cat(sprintf(
  "%4.1f %6.1f %4d %6d | %6.4f %6.4f | %6.4f %6.4f | %6.4f %6.4f %6.4f | %6.4f\n",
  p, rho_c, n1, n_total, lm_obs, lm_est, ex_obs, ex_est,
  score_obs, lrt_obs, wald_obs, cox_est)))
cat(strrep("=", 104), "\n\n")


# =============================================================================
# 2.  COMPARE AGAINST SUPPLEMENTARY TABLE S3
# =============================================================================

key <- function(df) sprintf("%.1f|%.1f|%d", df$p, df$rho_c, as.integer(df$n1))
pub <- PUBLISHED[match(key(res), key(PUBLISHED)), ]
stopifnot(!any(is.na(pub$lm_obs)))

cat("CHECK 1 -- Observed columns of Table S3\n")
## At the default 10^6 replications this run reproduces the manuscript to the
## printed 4 decimals.  At any other nsim the manuscript's value is an
## independent estimate, and agreement is asserted at 3 SE of the difference.
report_mc <- function(label, got, want) {
  d  <- abs(got - want)
  se <- sqrt(MCSE(got)^2 + want * (1 - want) / 1e6)
  ok <- if (EXACT) all(d <= 5e-5 + 1e-12) else all(d <= 3 * se)
  cat(sprintf("  [%s] %-24s max |diff| = %.5f; %s\n", if (ok) "ok" else "XX", label, max(d),
              if (EXACT) "agree to the printed 4 decimals" else
                sprintf("%d/%d within 3 SE (largest %.1f SE)", sum(d <= 3 * se), length(d), max(d / se))))
  invisible(ok)
}
report_mc("Landmark Z",       res$lm_obs,    pub$lm_obs)
report_mc("One-sample",       res$ex_obs,    pub$ex_obs)
report_mc("Likelihood ratio", res$lrt_obs,   pub$lr_obs)
report_mc("Log-rank (score)", res$score_obs, pub$cx_obs)
cat(sprintf("  Monte Carlo SE of one entry here: %.5f (at nsim = %s)\n",
            mean(MCSE(res$lm_obs)), format(NSIM, big.mark = ",", scientific = FALSE)))
cat("\n")

cat("CHECK 1b -- Supplement S3: the score test rejects slightly more often than the LRT\n")
## Both come from one Cox fit, so the two decisions are compared on the SAME
## replications: only the replications where they disagree contribute, and the
## paired difference has a far smaller standard error than two separate rates.
d_sc <- sum(res$sc_only * res$nsim)      # sc_only is stored as a rate
d_lt <- sum(res$lt_only * res$nsim)
N    <- sum(res$nsim)
pd   <- (d_sc - d_lt) / N
cat(sprintf("  [%s] %-46s recomputed %+.5f, manuscript +0.0003\n",
            if (!EXACT) "--" else if (abs(pd - 0.0003) <= 5e-5) "ok" else "XX", "mean score minus LRT rejection rate", pd))
cat(sprintf("       over %s replications: score alone %d times, LRT alone %d times\n",
            format(N, big.mark = ",", scientific = FALSE), round(d_sc), round(d_lt)))
cat("\n")

cat("CHECK 2 -- Est columns (plug-ins; Monte Carlo only through the Stage 1 moments)\n")
rep_est <- function(label, got, want) {
  d <- abs(got - want); tol <- if (EXACT) 5e-5 + 1e-12 else 5e-4
  cat(sprintf("  [%s] %-24s max |diff| = %.5f (tolerance %.5f)\n",
              if (all(d <= tol)) "ok" else "XX", label, max(d), tol))
}
rep_est("Landmark Z",       res$lm_est,  pub$lm_est)
rep_est("One-sample",       res$ex_est,  pub$ex_est)
rep_est("Likelihood ratio", res$cox_est, pub$lr_est)
rep_est("Log-rank (score)", res$cox_est, pub$cx_est)
cat(sprintf("  [%s] %-46s\n", if (all(pub$lr_est == pub$cx_est)) "ok" else "XX",
            "the two Cox columns share one plug-in (table note)"))
cat("\n")


# =============================================================================
# 3.  THE CLAIMS OF SUPPLEMENT S3, SECTION 5.5 AND TABLE S4
# =============================================================================

by_rho <- function(col) sapply(RHO_C, function(r) mean(res[[col]][res$rho_c == r]))
chk <- function(label, got, want, tol, fmt = "%.4f") {
  ok <- all(abs(got - want) <= tol)
  cat(sprintf("  [%s] %-46s recomputed %s, manuscript %s\n",
              if (ok) "ok" else "XX", label,
              paste(sprintf(fmt, got), collapse = ", "),
              paste(sprintf(fmt, want), collapse = ", ")))
  invisible(ok)
}
MC <- if (EXACT) 5e-5 + 1e-12 else 3 * sqrt(mean(MCSE(res$lm_obs))^2 / 12 + 1e-8)   # 3 SE of a 12-scenario mean

cat("CHECK 3 -- Table S4, mean observed Type I error by rho_c (0.7, 0.3, 0)\n")
chk("Landmark Z-test",        by_rho("lm_obs"),    c(0.0309, 0.0272, 0.0245), MC)
chk("One-sample exponential", by_rho("ex_obs"),    c(0.0295, 0.0248, 0.0214), MC)
chk("Likelihood ratio",       by_rho("lrt_obs"),   c(0.0322, 0.0281, 0.0253), MC)
chk("Log-rank (score)",       by_rho("score_obs"), c(0.0325, 0.0284, 0.0255), MC)
cat(if (EXACT) "       (to the printed 4 decimals)\n" else sprintf("       (tolerance %.5f = 3 SE of a 12-scenario mean at this nsim)\n", MC))
cat("\n")

cat("CHECK 4 -- Table S4 and Section 5.5, inflation factors relative to alpha = 0.025\n")
TOLF <- if (EXACT) 0.005 else 0.06
chk("Landmark Z",       by_rho("lm_obs")    / ALPHA, c(1.24, 1.09, 0.98), TOLF, "%.2f")
chk("One-sample",       by_rho("ex_obs")    / ALPHA, c(1.18, 0.99, 0.86), TOLF, "%.2f")
chk("Likelihood ratio", by_rho("lrt_obs")   / ALPHA, c(1.29, 1.12, 1.01), TOLF, "%.2f")
chk("Log-rank (score)", by_rho("score_obs") / ALPHA, c(1.30, 1.13, 1.02), TOLF, "%.2f")
cat("\n")

cat("CHECK 5 -- Supplement S3 and Section 5.5, direction and size of the plug-in error\n")
## The text summarises Table S3, so these use its entries rounded to 4 decimals.
## The specific figures are checked at the default nsim; elsewhere they are shown.
r4    <- function(col) round(res[[col]], 4)
by_r  <- function(x) sapply(RHO_C, function(r) mean(x[res$rho_c == r]))
stat  <- function(ok) if (!EXACT) "--" else if (ok) "ok" else "XX"
g_lm  <- r4("lm_est") - r4("lm_obs")
g_ex  <- r4("ex_est") - r4("ex_obs")
g_lr  <- abs(r4("cox_est") - r4("score_obs"))
ex3   <- max(r4("ex_obs")[res$rho_c == 0.3])
cat(sprintf("  [%s] %-58s %d of %d\n", stat(all(g_lm > 0)),
            "landmark plug-in above Observed in every scenario", sum(g_lm > 0), length(g_lm)))
cat(sprintf("  [%s] %-58s %s; max %.4f\n",
            stat(abs(min(by_r(g_lm)) - 0.0006) < 5e-5 && abs(max(by_r(g_lm)) - 0.0012) < 5e-5 &&
                 abs(max(g_lm) - 0.0019) < 1e-9),
            "landmark gap 0.0006-0.0012 on average, at most 0.0019",
            paste(sprintf("%.4f", by_r(g_lm)), collapse = ", "), max(g_lm)))
cat(sprintf("  [%s] %-58s %s\n",
            stat(abs(min(by_r(g_ex)) - 0.0037) < 5e-5 && abs(max(by_r(g_ex)) - 0.0065) < 5e-5),
            "one-sample mean overestimation 0.0037-0.0065",
            paste(sprintf("%.4f", by_r(g_ex)), collapse = ", ")))
cat(sprintf("  [%s] %-58s %.4f\n", stat(abs(ex3 - 0.0258) < 1e-9),
            "one-sample at rho_c = 0.3: single scenarios up to 0.0258", ex3))
cat(sprintf("  [%s] %-58s %.4f\n", stat(max(g_lr) <= 0.001 + 1e-9),
            "log-rank plug-in within 0.001 in every scenario (5.5)", max(g_lr)))
cat("\n")

cat("CHECK 6 -- table notes and Section 5.1, realised Pearson correlation rho_TX\n")
chk("rho_TX at rho_c = 0.7, 0.3, 0", by_rho("rho_TX"), c(0.53, 0.22, 0.00), if (EXACT) 0.005 else 0.02, "%.3f")
cat(sprintf("       (positive T means longer survival, so the sign convention here\n"))
cat(sprintf("        makes rho_TX positive when responders survive longer)\n"))
cat("\n")

cat("CHECK 7 -- why the one-sample exponential runs below nominal at rho_c = 0\n")
## Supplement S3 attributes this to the convexity of 1/x, not to selection.
## The check: with no selection at all (a single arm of 200), the same test
## still runs below alpha.
## 10^6 replications (NSIM), in chunks of 20,000 to keep memory small.
set.seed(99)
m_chunk <- 20000; n_rej <- 0; s_log <- 0; done <- 0
while (done < NSIM) {
  m  <- min(m_chunk, NSIM - done)
  CT <- gen_control(N_TOTAL, m, CFG)
  D  <- colSums(CT$nu); Tt <- colSums(CT$V)
  Z  <- (log(D / Tt) - log(LAMBDA_0)) * sqrt(D)
  n_rej <- n_rej + sum(pnorm(Z) <= ALPHA)
  s_log <- s_log + sum(log(D / Tt) - log(LAMBDA_0))
  done  <- done + m
}
cat(sprintf("  [--] %-46s %.4f (%.2fx nominal; nsim = %s)\n",
            "size with NO selection, 200 patients", n_rej / NSIM,
            n_rej / NSIM / ALPHA, format(NSIM, big.mark = ",", scientific = FALSE)))
cat(sprintf("  [--] %-46s %.4f\n", "mean of log(lambda_hat) - log(lambda_0)",
            s_log / NSIM))
cat("       a positive mean confirms the upward (Jensen) shift of lambda_hat, which\n")
cat("       moves probability mass out of the lower rejection tail\n")
cat("\n")

cat("CHECK 8 -- monotone increase with n_1\n")
## The claim is about the underlying inflation, which at nsim below 10^6 is
## smaller than the Monte Carlo noise on a single cell.  The plug-in columns,
## which are far less noisy, are the informative check; the observed columns
## are reported for completeness.
cat(sprintf("  %-20s %s\n", "strictly monotone in n_1, of the 3 p-values at each rho_c:",
            ""))
for (r in RHO_C) {
  s <- res[res$rho_c == r, ]
  f <- function(cl) 100 * mean(sapply(split(s, s$p),
                                      function(g) all(diff(g[[cl]][order(g$n1)]) > 0)))
  cat(sprintf("       rho_c = %.1f  observed: landmark %3.0f%% one-sample %3.0f%% LRT %3.0f%% score %3.0f%%   |  plug-in: landmark %3.0f%% two-sample %3.0f%%\n",
              r, f("lm_obs"), f("ex_obs"), f("lrt_obs"), f("score_obs"),
              f("lm_est"), f("cox_est")))
}
cat("\n")

cat(strrep("=", 104), "\n")
cat(sprintf("Table S3 recomputed at nsim = %s per scenario.\n",
            format(NSIM, big.mark = ",", scientific = FALSE)))
cat(strrep("=", 104), "\n")

if (nzchar(Sys.getenv("DOSEOPT_CSV"))) {
  f <- file.path(Sys.getenv("DOSEOPT_CSV"), "table08_recomputed.csv")
  write.csv(res, f, row.names = FALSE); cat("wrote", f, "\n")
}
