# =============================================================================
# run_all.R -- regenerate every table, figure and check behind the manuscript
#
# In RStudio: open this file and click "Source" (Ctrl+Shift+S).
# From a terminal, in the folder above scripts/:  Rscript scripts/run_all.R
#
# Each script runs in its own R process (Rscript), so the scripts cannot
# interfere with one another or with your RStudio session. The console output
# of each goes to scripts/logs/<script>.log, and a summary is printed at the end:
# minutes taken and the number of [ok] and [XX] check lines in each log.
#
# Every simulation uses 10^6 replications by default. The time-to-event
# scenarios and the PCS simulation run on several cores; the results do not
# depend on the number of cores, because every scenario has its own seed.
# Expected time with 10^6 replications: about 30 minutes on a 24-core laptop,
# about 1.5 hours on 4 cores, and several hours on a single core.
# =============================================================================

## ---- Settings --------------------------------------------------------------

NSIM  <- NA   # replications for every simulation; NA = the scripts' default, 10^6.
              # NSIM <- 2e4 checks the whole pipeline in a few minutes (the
              # [XX] lines that compare against the manuscript then flag
              # Monte Carlo differences, as expected).
CORES <- NA   # worker processes; NA = all physical cores but one.

SCRIPTS <- c(
  "table04_phi_sensitivity",    # Table 5: PCS when phi is misspecified (exact)
  "table05_sample_size_pcs",    # Table 4: exact and approximate designs, PCS simulation check
  "table06_selection_bias",     # Table 6: bias, 10^6
  "table07_type1_binary",       # Table 7: Type I error, binary tests, 10^6
  "table08_type1_tte",          # Supplementary Table S3: time-to-event tests, 10^6
  "table09_test_summary",       # summary of Table 7 (Section 5.5)
  "table10_tte_summary",        # Table 8 and Table S4; reuses the table08 simulations
  "appendixA3_least_favorable", # Appendix A.3 (Proposition 1) checks
  "fig1_workflow",              # Figure 1
  "fig_bias_nonnull",           # Figure 2, 10^6 per point
  "fig_pcs_map",                # Figure 3 (exact)
  "fig_type1_fraction",         # Figure 4, 10^6 binary and time-to-event
  "tableS6_eta_sample_size",    # Supplementary Table S5 (exact)
  "tableS7_margin_scores"       # Supplementary Table S6, 10^6
)


## ---- Run -------------------------------------------------------------------

## The folder holding this file, whether it is sourced in RStudio or run with
## Rscript.
.scripts_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  m <- grep("^--file=", a)
  if (length(m)) return(dirname(normalizePath(sub("^--file=", "", a[m[1]]))))
  for (i in rev(seq_len(sys.nframe()))) {
    f <- sys.frame(i)$ofile
    if (!is.null(f)) return(dirname(normalizePath(f)))
  }
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    f <- rstudioapi::getSourceEditorContext()$path
    if (nzchar(f) && basename(f) == "run_all.R") return(dirname(normalizePath(f)))
  }
  for (d in c("scripts", "."))
    if (file.exists(file.path(d, "run_all.R"))) return(normalizePath(d))
  stop("Cannot find the scripts folder: setwd() to the repository root and source again.")
}

run_all <- function(scripts = SCRIPTS, nsim = NSIM, cores = CORES) {
  dir  <- .scripts_dir()
  logs <- file.path(dir, "logs")
  dir.create(logs, showWarnings = FALSE)
  rscript <- file.path(R.home("bin"),
                       if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")

  ## The scripts read their settings from environment variables, which the
  ## child processes inherit; the previous values are restored at the end.
  old <- Sys.getenv(c("DOSEOPT_NSIM", "DOSEOPT_CORES"), unset = NA)
  on.exit({
    for (v in names(old)) if (is.na(old[[v]])) Sys.unsetenv(v) else
      do.call(Sys.setenv, setNames(list(old[[v]]), v))
  }, add = TRUE)
  if (!is.na(nsim))  Sys.setenv(DOSEOPT_NSIM  = format(nsim, scientific = FALSE))
  if (!is.na(cores)) Sys.setenv(DOSEOPT_CORES = as.integer(cores))

  cat(sprintf("Running %d scripts from %s\n", length(scripts), dir))
  cat(sprintf("Replications: %s.  Worker processes: %s.  Logs: %s\n\n",
              if (!is.na(nsim)) format(nsim, big.mark = ",", scientific = FALSE) else
                if (nzchar(Sys.getenv("DOSEOPT_NSIM"))) Sys.getenv("DOSEOPT_NSIM") else "10^6 (script defaults)",
              if (!is.na(cores)) cores else if (nzchar(Sys.getenv("DOSEOPT_CORES")))
                Sys.getenv("DOSEOPT_CORES") else "all physical cores but one", logs))

  out <- data.frame(script = scripts, status = NA_integer_, minutes = NA_real_,
                    ok = NA_integer_, flagged = NA_integer_)
  t_all <- Sys.time()
  for (k in seq_along(scripts)) {
    s   <- scripts[k]
    log <- file.path(logs, paste0(s, ".log"))
    cat(sprintf("[%2d/%d] %-28s ", k, length(scripts), s)); flush.console()
    t0 <- Sys.time()
    st <- system2(rscript, shQuote(file.path(dir, paste0(s, ".R"))), stdout = log, stderr = log)
    lines <- if (file.exists(log)) readLines(log, warn = FALSE) else character(0)
    out[k, -1] <- list(st, as.numeric(difftime(Sys.time(), t0, units = "mins")),
                       sum(grepl("\\[ok\\]", lines)), sum(grepl("\\[XX\\]", lines)))
    cat(sprintf("%s  %5.1f min   [ok] %3d   [XX] %d\n",
                if (isTRUE(st == 0)) "done  " else "FAILED", out$minutes[k],
                out$ok[k], out$flagged[k]))
    flush.console()
  }

  cat(sprintf("\nFinished in %.1f minutes. ", as.numeric(difftime(Sys.time(), t_all, units = "mins"))))
  failed <- out$script[is.na(out$status) | out$status != 0L]
  if (length(failed)) cat("FAILED:", paste(failed, collapse = ", "), "-- see their logs.\n") else
    cat("All scripts completed.\n")
  if (sum(out$flagged) > 0)
    cat(sprintf("%d check line(s) flagged [XX]; search the logs for \"[XX]\".\n", sum(out$flagged)))
  invisible(out)
}

results <- run_all()
