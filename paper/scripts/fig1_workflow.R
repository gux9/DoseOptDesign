# =============================================================================
# fig1_workflow.R
#
# SUPPORTS: Figure 1 (\label{fig:workflow}) of the paper.
#
# A diagram, not an analysis: where the randomized dose optimization study sits
# between the work that identifies the candidate doses and the registration
# trial, and what each part of the framework contributes.
#
# Output: figures/fig1_workflow.pdf.  Runtime under a second.
#
#   Rscript scripts/fig1_workflow.R
# =============================================================================

.this_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  m <- grep("^--file=", a)
  if (length(m)) return(dirname(normalizePath(sub("^--file=", "", a[m[1]]))))
  if (!is.null(sys.frames()[[1]]$ofile))
    return(dirname(normalizePath(sys.frames()[[1]]$ofile)))
  getwd()
}
source(file.path(.this_dir(), "plot_style.R"))

OUT_PDF <- repo_path("figures", "fig1_workflow.pdf")

BOXES <- list(
  list(x = c(0.00, 0.21), title = "Earlier development",
       lines = c("PK/PD and", "exposure-response models", "",
                 "Phase 1 escalation", "and expansion cohorts"),
       accent = FALSE),
  list(x = c(0.30, 0.70), title = "Randomized dose optimization study",
       lines = c("Inputs elicited from the clinical team",
                 "Utility scores from the margins (and interaction)",
                 "Exact sample size for the target PCS",
                 "Select the dose with the higher mean utility"),
       accent = TRUE),
  list(x = c(0.79, 1.00), title = "Registration trial",
       lines = c("Planning value corrected", "for selection bias", "",
                 "If the stages are pooled:", "bound on Type I error"),
       accent = FALSE))
ARROWS <- list(list(from = 0.21, to = 0.30, label = "two candidate\ndoses"),
               list(from = 0.70, to = 0.79, label = "selected\ndose"))

fig_device(OUT_PDF, width = 7.0, height = 2.1)
par(mar = c(0.2, 0.2, 0.2, 0.2))
plot.new(); plot.window(c(0, 1), c(0, 1), xaxs = "i", yaxs = "i")
for (b in BOXES) {
  rect(b$x[1], 0.06, b$x[2], 0.94, border = if (b$accent) STYLE$series[1] else STYLE$axis,
       lwd = if (b$accent) 1.6 else 1, col = if (b$accent) tint(STYLE$series[1], 0.06) else "white")
  xm <- mean(b$x)
  text(xm, 0.83, b$title, font = 2, col = STYLE$ink, cex = 0.95)
  y <- seq(0.66, by = -0.105, length.out = length(b$lines))
  if (b$accent)
    points(rep(b$x[1] + 0.02, length(b$lines)), y, pch = 16, cex = 0.45, col = STYLE$series[1])
  text(if (b$accent) b$x[1] + 0.033 else xm, y, b$lines, adj = if (b$accent) c(0, 0.5) else c(0.5, 0.5),
       col = STYLE$ink2, cex = 0.85)
}
for (a in ARROWS) {
  arrows(a$from + 0.008, 0.5, a$to - 0.008, 0.5, length = 0.07, col = STYLE$ink2, lwd = 1.2)
  text(mean(c(a$from, a$to)), 0.36, a$label, col = STYLE$ink2, cex = 0.75)
}
invisible(dev.off())
cat("wrote", OUT_PDF, "\n")
