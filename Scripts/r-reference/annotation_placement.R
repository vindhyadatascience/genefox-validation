# RNABrowser-pal.14 reference: the R behaviors the annotation mirroring relies on.
#
# The remaining script emitters (CorrelationScriptEmitter, DifferentialExpressionScriptEmitter,
# PCAScriptEmitter, ImportedExpressionHeatmapScriptEmitter) place the reader's annotations
# through FoxAnnotationRScript in DRAWN coordinates. For the imported heatmap the engine's
# cell grid has rows growing DOWN the page (displayed row i's centre at y = i), while the
# emitter's base image() plot grows y UP. The shared plan
# (FoxFigureAnnotationLayer.scriptPlan, yDownward) mirrors every y within the grid, so a mark
# the engine drew at displayed row i must land on the emitter's y = rows + 1 - i. This script
# records R 4.6.1's own answer to the two facts that mirroring assumes:
#
#   1. in the emitter's image() geometry, displayed row 1 sits at the TOP of the plot:
#      its user y (rows + 1 - 1 = rows) is a LARGER device height (grconvertY, inches from
#      the bottom) than displayed row rows' (y = 1);
#   2. text() adj vjust leans the text ABOVE the anchor for v < 0.5 and BELOW for v > 0.5,
#      independent of the data coordinates: the text's top edge sits at
#      y + (1 - v) * strheight, so v = -0.4 leans above (top 1.4 h above the anchor) and
#      v = 1.4 leans below (top 0.4 h below the anchor).
#
# Run: Rscript --vanilla annotation_placement.R   (base R only)
# Output: annotation_placement.out.txt; session: annotation_placement.sessionInfo.txt

source("Scripts/r-reference/_common.R")
set_meta(method = "annotation_placement", r_call = "graphics::image() + graphics::grconvertY() + graphics::strheight()")

pdf(tempfile(fileext = ".pdf"), width = 4, height = 4)

rows <- 5
columns <- 3
values <- matrix(1:(rows * columns), nrow = rows, ncol = columns, byrow = TRUE)
# The emitter's own geometry (ImportedExpressionHeatmapScriptEmitter): the display-order
# matrix flipped before image(), so displayed row 1 is plot_values' last row.
plot_values <- values[rows:1, , drop = FALSE]
image(x = seq_len(columns), y = seq_len(rows), z = t(plot_values),
      col = c("white", "gray90"), axes = FALSE, xlab = "", ylab = "")

# Fact 1: displayed row 1 (user y = rows) is ABOVE displayed row rows (user y = 1).
y_top_row_inches <- graphics::grconvertY(rows, "user", "inches")
y_bottom_row_inches <- graphics::grconvertY(1, "user", "inches")
cat(sprintf("displayed row 1 (y = %d) device height: %.3f in\n", rows, y_top_row_inches))
cat(sprintf("displayed row %d (y = 1) device height: %.3f in\n", rows, y_bottom_row_inches))
stopifnot(y_top_row_inches > y_bottom_row_inches)
stopifnot(abs(par("usr")[3] - 0.5) < 1e-9, abs(par("usr")[4] - (rows + 0.5)) < 1e-9)
cat("fact 1 ok: displayed row 1 draws at the top of the image() plot\n")

W <- "Scripts/r-reference/annotation_placement.R"
check_text(paste0(W, ":39"), "row 1 device height > row N device height",
           as.character(y_top_row_inches > y_bottom_row_inches), "TRUE")
check(paste0(W, ":40"), "par('usr')[3] lower grid bound", par("usr")[3], "0.5", tol = 1e-9, kind = "lt")
check(paste0(W, ":40"), "par('usr')[4] upper grid bound", par("usr")[4], as.character(rows + 0.5), tol = 1e-9, kind = "lt")

# Fact 2: the plan's leaning constants, measured in R's own geometry.
plot(NA, xlim = c(0, 2), ylim = c(0, 2), xlab = "", ylab = "")
h <- strheight("lg", cex = 1)
anchor <- 1.0
top_above <- anchor + (1.0 - (-0.4)) * h   # vjust -0.4, the y-line label's lean
top_below <- anchor + (1.0 - 1.4) * h      # vjust 1.4, the arrow label's lean
cat(sprintf("strheight(lg) cex 1: %.3f\n", h))
cat(sprintf("vjust -0.4 text top: %.3f (above the anchor %.3f)\n", top_above, anchor))
cat(sprintf("vjust 1.4 text top: %.3f (below the anchor %.3f)\n", top_below, anchor))
stopifnot(top_above > anchor, top_below < anchor)
cat("fact 2 ok: vjust -0.4 leans above the anchor, vjust 1.4 below it\n")

check_text(paste0(W, ":52"), "vjust -0.4 leans above anchor", as.character(top_above > anchor), "TRUE")
check_text(paste0(W, ":52"), "vjust 1.4 leans below anchor", as.character(top_below < anchor), "TRUE")

dev.off()
cat("annotation_placement_ok\n")
report()
