# =============================================================================
# tte_simulation.R
#
# The Monte Carlo engine shared by
#   scripts/table08_type1_tte.R   (Supplementary Table S3)
#   scripts/table10_tte_summary.R (Table 8 and Supplementary Table S4)
#   scripts/fig_type1_fraction.R  (the log-rank panel of Figure 4)
#
# Table S4 summarises Table S3, so both need the same simulation.  It lives
# here and each table script loads it up front, after dose_opt_core.R.  Loading
# it has no side effects: it only defines functions, and every design constant
# arrives as an argument rather than as a global, so the parameter block at the
# top of the calling script is the single place a reader has to look.
#
# Requires dose_opt_core.R to have been sourced first (for calc_pi).
#
# -----------------------------------------------------------------------------
# WHY THERE IS NO DEPENDENCE ON `survival`
#
# The two-sample analysis is a Cox model with one binary covariate and no tied
# event times (all times are continuous).  The risk set at each event is then
# summarised by the two group sizes still at risk, the partial likelihood is
# available in closed form, and the score, Wald and likelihood ratio statistics
# follow directly -- see cox_two_group().  It agrees with survival::coxph() to
# machine precision (table08 verifies that when the package is installed) and
# is about twenty times faster, which is what makes these scripts runnable.
# =============================================================================


# -----------------------------------------------------------------------------
# CONFIGURATION
# -----------------------------------------------------------------------------

#' Bundle the TTE design constants.  Every function below takes this object,
#' so nothing here reads a global.
tte_config <- function(q_null, phi, u, lambda_u, n_total,
                       lambda_0, entry_max, admin_cen, tau, alpha) {
  cfg <- list(q_null = q_null, phi = phi, u = u, lambda_u = lambda_u,
              n_total = n_total, lambda_0 = lambda_0, entry_max = entry_max,
              admin_cen = admin_cen, tau = tau, alpha = alpha)
  ## Null landmark survival and the standard error the landmark test uses.
  cfg$S0    <- exp(-lambda_0 * tau)
  cfg$se_S0 <- sqrt(cfg$S0 * (1 - cfg$S0) / n_total)
  cfg$z_crit <- qnorm(1 - alpha)
  ## Expected events in an arm of n_total under the null.  With uniform accrual
  ## on [0, entry_max] and administrative censoring at admin_cen,
  ##   Pr(event) = 1 - exp(-lam*admin) (exp(lam*entry) - 1) / (lam*entry).
  cfg$expected_D <- n_total *
    (1 - exp(-lambda_0 * admin_cen) *
       (exp(lambda_0 * entry_max) - 1) / (lambda_0 * entry_max))
  ## Follow-up is at least admin_cen - entry_max for every patient.  When that
  ## is >= tau the landmark indicator 1{T > tau} is always observed and the
  ## landmark analysis needs no censoring adjustment; the scripts rely on it.
  cfg$min_followup <- admin_cen - entry_max
  cfg
}


# -----------------------------------------------------------------------------
# TWO-GROUP COX MODEL IN CLOSED FORM  (no ties, one binary covariate)
# -----------------------------------------------------------------------------
#
# Order the n observations by time.  At the i-th ordered time the risk set is
# {i, ..., n}; write a_i and b_i for the number of group-1 and group-0 members
# in it.  The Breslow partial log-likelihood over the event times is
#
#     l(beta) = sum_{events} [ beta * z_i - log(b_i + a_i e^beta) ],
#
# so the score, the information and the MLE all follow without ever forming a
# risk-set matrix.  With no ties Breslow and Efron coincide, and the score
# statistic at beta = 0 is exactly the log-rank statistic -- which is why a
# column headed "log-rank" and a column headed "Cox score" cannot hold two
# different numbers.
cox_two_group <- function(time, status, z) {
  o  <- order(time)
  z  <- z[o]; st <- status[o]
  n  <- length(time)
  a  <- rev(cumsum(rev(z)))       # group-1 members still at risk
  b  <- (n:1) - a                 # group-0 members still at risk
  ev <- st == 1
  ze <- z[ev]; a <- a[ev]; b <- b[ev]
  if (!length(ze)) return(c(beta = 0, score = 0, wald = 0, lrt = 0))

  ll <- function(bt) sum(bt * ze - log(b + a * exp(bt)))

  beta <- 0
  for (k in 1:50) {                              # Newton-Raphson
    e   <- exp(beta); den <- b + a * e
    U   <- sum(ze - a * e / den)
    I   <- sum(a * b * e / den^2)
    if (!is.finite(I) || I <= 0) break
    step <- U / I
    beta <- beta + step
    if (abs(step) < 1e-11) break
  }
  p0 <- a / (a + b)
  I0 <- sum(a * b / (a + b)^2)
  e  <- exp(beta); Ih <- sum(a * b * e / (b + a * e)^2)
  c(beta  = beta,
    score = sum(ze - p0) / sqrt(I0),             # = log-rank Z
    wald  = beta * sqrt(Ih),
    lrt   = 2 * (ll(beta) - ll(0)))
}


# -----------------------------------------------------------------------------
# DATA GENERATION  (Section 5.1.1 of the manuscript)
# -----------------------------------------------------------------------------
#
# Step 1: (efficacy, survival) from a Gaussian copula with parameter rho_c, by
#         the inverse-CDF construction -- X = qbinom(Phi(Z1), 1, p) and
#         T = qexp(Phi(Z2), lambda_0) for (Z1, Z2) bivariate normal with
#         correlation rho_c.  This is the same law as
#         copula::rMvdc(normalCopula(rho_c), margins = c("binom", "exp")),
#         which is what DoseOptDesign calls.
# Step 2: safety conditional on the SAME X, using P(Y=1 | X=x) from Eq. (14), so
#         the marginals (p, q) and the correlation phi hold exactly whatever
#         rho_c is.
# Step 3: uniform accrual on [0, entry_max], administrative censoring at
#         admin_cen, giving follow-up C = admin_cen - entry, observed time
#         V = min(T, C) and event indicator nu = 1{T <= C}.
#
# Returned as n x m matrices so that a whole chunk of replications stays
# vectorised.
gen_arm <- function(n, m, p, rho_c, cfg) {
  pv  <- calc_pi(p, cfg$q_null, cfg$phi)
  pY1 <- pv[1] / (pv[1] + pv[2])
  pY0 <- pv[3] / (pv[3] + pv[4])
  N   <- n * m

  if (rho_c == 0) {
    X <- rbinom(N, 1, p)
    T <- rexp(N, rate = cfg$lambda_0)
  } else {
    Z1 <- rnorm(N)
    Z2 <- rho_c * Z1 + sqrt(1 - rho_c^2) * rnorm(N)
    X  <- as.numeric(pnorm(Z1) > 1 - p)          # = qbinom(u, 1, p)
    T  <- qexp(pnorm(Z2), rate = cfg$lambda_0)
  }
  Y <- rbinom(N, 1, ifelse(X == 1, pY1, pY0))
  C <- cfg$admin_cen - runif(N, 0, cfg$entry_max)

  list(X  = matrix(X, n, m),
       U  = matrix(cfg$u[(1 - X) * 2 + (1 - Y) + 1], n, m),
       V  = matrix(pmin(T, C), n, m),
       nu = matrix(as.numeric(T <= C), n, m),
       S  = matrix(as.numeric(T > cfg$tau), n, m))
}

#' Concurrent control arm: survival only, unaffected by selection.
gen_control <- function(n, m, cfg) {
  N <- n * m
  T <- rexp(N, rate = cfg$lambda_0)
  C <- cfg$admin_cen - runif(N, 0, cfg$entry_max)
  list(V = matrix(pmin(T, C), n, m), nu = matrix(as.numeric(T <= C), n, m))
}


# -----------------------------------------------------------------------------
# ONE SCENARIO
# -----------------------------------------------------------------------------

#' Type I error of the four TTE confirmatory tests under the null.
#'
#' @param p      null response rate, shared by both doses
#' @param rho_c  Gaussian copula parameter for efficacy-survival dependence
#' @param n1     Stage 1 patients per arm; Stage 2 gets cfg$n_total - n1
#' @param cfg    a tte_config() object
#' @param nsim   replications
#' @param seed   RNG seed
#' @param chunk  replications held in memory at once
#'
#' @return a one-row data.frame.  The two-sample columns are kept as three
#'   separate statistics (score, likelihood ratio, Wald) from the one Cox fit,
#'   because the two published two-sample columns differ systematically and the
#'   score statistic alone cannot produce both.
simulate_tte_scenario <- function(p, rho_c, n1, cfg, nsim, seed, chunk = 2000) {
  n2      <- cfg$n_total - n1
  w1      <- n1 / cfg$n_total
  arm_vec <- c(rep(1, cfg$n_total), rep(0, cfg$n_total))   # 1 = selected dose

  set.seed(seed)
  acc <- numeric(12)
  names(acc) <- c("lm_obs", "lm_est", "ex_obs", "ex_est", "score_obs",
                  "lrt_obs", "wald_obs", "cox_est", "rho_TX", "bias_Vbar",
                  "sc_only", "lt_only")
  done <- 0

  while (done < nsim) {
    m <- min(chunk, nsim - done)

    L <- gen_arm(n1, m, p, rho_c, cfg)
    H <- gen_arm(n1, m, p, rho_c, cfg)
    take_H <- (colMeans(H$U) - colMeans(L$U)) > cfg$lambda_u

    sel <- function(a, b) { out <- a; out[, take_H] <- b[, take_H]; out }
    sU  <- sel(L$U, H$U);   sV  <- sel(L$V, H$V)
    sNu <- sel(L$nu, H$nu); sS  <- sel(L$S, H$S); sX <- sel(L$X, H$X)

    S2  <- gen_arm(n2, m, p, rho_c, cfg)
    CTL <- gen_control(cfg$n_total, m, cfg)

    ## ---- Stage 1 plug-in quantities on the selected arm -------------------
    mU  <- colMeans(sU)
    s2U <- pmax(colMeans(sU^2) - mU^2, 1e-10)
    covSU <- colMeans(sS * sU) - colMeans(sS) * mU   # Cov(S(tau), U)
    covVU <- colMeans(sV * sU) - colMeans(sV) * mU   # Cov(V, U), observed scale
    ev_frac <- colMeans(sNu)

    ## Supplementary Eq. (S1): Theorem 1 with A = S(tau); Eq. (A13): with A = V.
    ## lambda_u = 0 in every published scenario, so the exponential factor of
    ## Eq. (30) is carried explicitly rather than assumed to be one.
    atten  <- exp(-(cfg$lambda_u^2 * n1) / (4 * s2U))
    bias_S <- w1 * covSU / sqrt(s2U * n1) / sqrt(base::pi) * atten
    bias_V <- w1 * covVU / sqrt(s2U * n1) / sqrt(base::pi) * atten

    ## ---- Landmark Z-test, Supplementary Eqs. (S1)-(S3) -------------------
    rate_comb <- (colSums(sS) + colSums(S2$S)) / cfg$n_total
    Z_lm      <- (rate_comb - cfg$S0) / cfg$se_S0
    lm_rej    <- pnorm(Z_lm, lower.tail = FALSE) < cfg$alpha
    lm_est    <- 1 - pnorm(cfg$z_crit - bias_S / cfg$se_S0)

    ## ---- One-sample exponential test, Supplementary Eqs. (S4)-(S5) -------
    D    <- colSums(sNu) + colSums(S2$nu)
    Ttot <- colSums(sV)  + colSums(S2$V)
    Z_ex <- (log(D / Ttot) - log(cfg$lambda_0)) * sqrt(D)
    ex_rej <- pnorm(Z_ex) <= cfg$alpha
    ## Bias(log lambda_hat)_comb = -lambda_0 * Bias(Vbar)_comb, Supplementary Eq. (S4)
    ex_est <- pnorm(-cfg$z_crit - (-cfg$lambda_0 * bias_V) * sqrt(cfg$expected_D))

    ## ---- Two-sample Cox, Eqs. (47)-(51) -----------------------------------
    trt_V  <- rbind(sV,  S2$V)
    trt_nu <- rbind(sNu, S2$nu)
    sc <- lt <- wd <- logical(m)
    for (j in seq_len(m)) {
      f <- cox_two_group(c(trt_V[, j], CTL$V[, j]),
                         c(trt_nu[, j], CTL$nu[, j]), arm_vec)
      sc[j] <- pnorm(f[["score"]]) <= cfg$alpha                 # = log-rank
      lt[j] <- pnorm(sign(f[["beta"]]) * sqrt(max(f[["lrt"]], 0))) <= cfg$alpha
      wd[j] <- pnorm(f[["wald"]]) <= cfg$alpha
    }
    ## Bias(beta)_comb = -lambda_0 w1 Bias(Vbar); the Z shift multiplies it by
    ## sqrt(D_total/4), with D_total projected from the Stage 1 event fraction
    ## as 2 (n1 + n2) Pr(event).
    D_total <- 2 * cfg$n_total * ev_frac
    cox_est <- pnorm(-cfg$z_crit -
                       (-cfg$lambda_0 * bias_V) * sqrt(D_total / 4))

    ## ---- realised Pearson correlation between response and survival -------
    allX <- rbind(sX, S2$X); allV <- rbind(sV, S2$V)
    pX <- colMeans(allX); mV <- colMeans(allV)
    vV <- pmax(colMeans(allV^2) - mV^2, 1e-10)
    rTX <- (colMeans(allX * allV) - pX * mV) /
      sqrt(pmax(pX * (1 - pX), 1e-10) * vV)

    acc <- acc + c(sum(lm_rej), sum(lm_est), sum(ex_rej), sum(ex_est),
                   sum(sc), sum(lt), sum(wd), sum(cox_est),
                   sum(rTX), sum(bias_V / w1),
                   sum(sc & !lt), sum(lt & !sc))   # paired discordances
    done <- done + m
  }

  a <- acc / nsim
  data.frame(p = p, rho_c = rho_c, n1 = n1, n_total = cfg$n_total, nsim = nsim,
             lm_obs    = a[["lm_obs"]],  lm_est = a[["lm_est"]],
             ex_obs    = a[["ex_obs"]],  ex_est = a[["ex_est"]],
             score_obs = a[["score_obs"]],   # score statistic = log-rank
             lrt_obs   = a[["lrt_obs"]],     # likelihood ratio
             wald_obs  = a[["wald_obs"]],
             cox_est   = a[["cox_est"]],     # one plug-in serves all three
             sc_only   = a[["sc_only"]], lt_only = a[["lt_only"]],
             rho_TX    = a[["rho_TX"]],
             bias_Vbar_stage1 = a[["bias_Vbar"]],
             row.names = NULL)
}


#' Replications requested by the caller, defaulting to the manuscript's 10^6.
#' Override with DOSEOPT_NSIM.
tte_nsim_from_env <- function(default = 1e6) {
  v <- Sys.getenv("DOSEOPT_NSIM")
  if (nzchar(v)) as.numeric(v) else default
}


#' Change this when simulate_tte_scenario() changes, so that cached results
#' from the old engine are not reused.
TTE_ENGINE_VERSION <- "2026-11-23"

#' simulate_tte_scenario() for every row of `grid` (columns p, rho_c, n1), row
#' i with seed seeds[i], on doseopt_cores() workers (par_lapply() in
#' dose_opt_core.R).  The rows come back in order and are identical to those of
#' a sequential loop.  `cfgs` is one tte_config() or a list with one per row;
#' `sources` are the files a Windows worker loads: dose_opt_core.R, then this
#' file.
#'
#' With `cache` set to a file name, the result is saved there together with
#' everything that determines it, and a later call with the same inputs reads
#' it back instead of simulating: Tables S3 and S4 come from the same 36
#' scenarios.  DOSEOPT_NOCACHE=1 ignores the cache.
tte_scenarios <- function(grid, cfgs, seeds, nsim, chunk = 2000,
                          sources = character(0), cache = NULL) {
  if (!is.null(cfgs$n_total)) cfgs <- rep(list(cfgs), nrow(grid))
  g   <- data.frame(p = grid$p, rho_c = grid$rho_c, n1 = grid$n1)
  key <- list(grid = g, cfgs = cfgs, seeds = as.numeric(seeds), nsim = nsim,
              chunk = chunk, engine = TTE_ENGINE_VERSION)
  use_cache <- !is.null(cache) && !nzchar(Sys.getenv("DOSEOPT_NOCACHE"))
  if (use_cache && file.exists(cache)) {
    hit <- readRDS(cache)
    if (identical(hit$key, key)) {
      cat("  reusing", nrow(hit$res), "simulated scenarios from", cache, "\n")
      return(hit$res)
    }
  }
  rows <- par_lapply(seq_len(nrow(g)), function(i)
    simulate_tte_scenario(g$p[i], g$rho_c[i], g$n1[i], cfg = cfgs[[i]],
                          nsim = nsim, seed = seeds[i], chunk = chunk),
    sources = sources)
  res <- do.call(rbind, rows)
  if (use_cache) {
    dir.create(dirname(cache), showWarnings = FALSE, recursive = TRUE)
    saveRDS(list(key = key, res = res), cache)
  }
  res
}
