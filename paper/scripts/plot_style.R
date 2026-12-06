# =============================================================================
# plot_style.R
#
# Colours, device and axis defaults shared by the figure scripts
# (fig*.R).  Base graphics only.  Sourcing this file only defines objects.
#
# Colours follow a validated palette:
#   - series:   categorical slots 1-3 in fixed order (blue, orange, aqua); the
#               three pass colour-vision-deficiency checks for all pairs.  Aqua
#               is below 3:1 contrast on white, so every series also carries a
#               marker shape and a line type and is named in a legend.
#   - poles:    blue <-> red diverging pair with a grey neutral midpoint.
#   - ink:      primary, secondary and muted text; recessive grid and axes.
# =============================================================================

STYLE <- list(
  ink      = "#0b0b0b",   # titles, labels
  ink2     = "#52514e",   # axis tick labels, secondary text
  muted    = "#898781",   # reference lines, contour lines
  grid     = "#e1e0d9",   # hairline grid
  axis     = "#c3c2b7",   # axis lines and box
  series   = c("#2a78d6", "#eb6834", "#1baf7a"),
  pch      = c(16, 17, 15),
  lty      = c(1, 2, 4),
  pole_low  = "#2a78d6",
  pole_high = "#e34948",
  neutral   = "#f0efec"
)

#' Mix a colour with white: f = 0 gives white, f = 1 the colour itself.
tint <- function(col, f) {
  m <- grDevices::col2rgb(col) / 255
  grDevices::rgb(t(1 - f * (1 - m)))
}

#' Open a PDF device for a figure, creating the directory if needed.
#' pointsize is the base font size; cex values are relative to it.
fig_device <- function(path, width, height, pointsize = 9) {
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  grDevices::pdf(path, width = width, height = height, family = "Helvetica",
                 pointsize = pointsize, useDingbats = FALSE)
}

#' Base-graphics defaults for one panel.
fig_par <- function(mar = c(3.3, 3.6, 1.8, 0.6)) {
  graphics::par(mar = mar, mgp = c(2.0, 0.45, 0), tcl = -0.25, las = 1,
                col.axis = STYLE$ink2, col.lab = STYLE$ink, col.main = STYLE$ink,
                fg = STYLE$axis, font.main = 1, cex.main = 1, cex.axis = 0.9)
}

#' Hairline grid at the given positions, drawn under the data.
fig_grid <- function(x = NULL, y = NULL) {
  graphics::abline(v = x, h = y, col = STYLE$grid, lwd = 0.6)
}

#' Repository directory for figures and table fragments.
repo_path <- function(...) file.path(dirname(.this_dir()), ...)
