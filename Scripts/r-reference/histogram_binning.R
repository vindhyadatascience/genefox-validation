# R reference for HistogramBinning (RNABrowser-dq78.3): equal-width half-open bins [lo, hi)
# with closed top bin, integer unit-centred bins, and fixed-range [low, high] bins.
# Pinned by FoxKit/Tests/FoxCoreTests/RValidationCoverageGapsTests.swift.
source("Scripts/r-reference/_common.R")
set_meta(method = "histogram_binning", r_call = "graphics::hist(x, breaks = ..., right = FALSE, include.lowest = TRUE, plot = FALSE)")

F <- "FoxKit/Tests/FoxCoreTests/RValidationCoverageGapsTests.swift"

xh <- c(0.0, 0.5, 1.0, 2.1, 2.9, 3.0, 5.0, 7.5, 9.9, 10.0)
h5 <- hist(xh, breaks = seq(0, 10, length.out = 6), right = FALSE, include.lowest = TRUE, plot = FALSE)
check_text(paste0(F, ":102"), "continuous 5-bin counts", paste(h5$counts, collapse = ","), "3,3,1,1,2")
check_text(paste0(F, ":103"), "continuous 5-bin lower bounds", paste(h5$breaks[1:5], collapse = ","), "0,2,4,6,8")
check(paste0(F, ":104"), "continuous 5-bin upper bound", h5$breaks[6], "10.0", kind = "exact")

xi <- c(0, 0, 1, 2, 2, 2, 4)
hi <- hist(xi, breaks = seq(-0.5, 4.5, by = 1), right = FALSE, include.lowest = TRUE, plot = FALSE)
check_text(paste0(F, ":108"), "integer unit-centred counts", paste(hi$counts, collapse = ","), "2,1,3,0,1")
check(paste0(F, ":109"), "integer unit lower bound", hi$breaks[1], "-0.5", kind = "exact")
check(paste0(F, ":110"), "integer unit upper bound", hi$breaks[length(hi$breaks)], "4.5", kind = "exact")

hf <- hist(xh[xh >= 2 & xh <= 8], breaks = seq(2, 8, length.out = 4), right = FALSE, include.lowest = TRUE, plot = FALSE)
check_text(paste0(F, ":113"), "fixed-range [2,8] 3-bin counts", paste(hf$counts, collapse = ","), "3,1,1")

report()
