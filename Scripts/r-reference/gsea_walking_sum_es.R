# R reference for GSEA walking-sum Enrichment Score (ES) and size-scaled ES (RNABrowser-dq78.3).
#
# IMPORTANT: GeneSetEnrichment.enrichmentScore computes the descriptive Subramanian et al. (2005)
# weighted (p = 1) walking-sum Enrichment Score (ES) and sizeScaledES = ES / sqrt(matched).
# It is explicitly ES (not permutation-normalized NES).
# Pinned by FoxKit/Tests/FoxCoreTests/RValidationCoverageGapsTests.swift.
source("Scripts/r-reference/_common.R")
set_meta(method = "gsea_walking_sum_es", r_call = "Subramanian 2005 weighted (p = 1) walking-sum ES (descriptive ES, not NES)")

syms <- paste0("G", sprintf("%02d", 1:12))
scores <- c(4.5, 3.2, 2.8, 1.9, 1.1, 0.4, -0.3, -1.2, -2.0, -2.7, -3.5, -4.1)

walking_es <- function(syms, scores, set) {
  hits <- syms %in% set
  nh <- sum(hits)
  n <- length(syms)
  nr <- sum(abs(scores[hits]))
  miss <- 1 / (n - nh)
  step <- ifelse(hits, abs(scores) / nr, -miss)
  rs <- cumsum(step)
  idx <- which.max(abs(rs))
  es <- rs[idx]
  le <- if (es < 0) syms[idx:n][hits[idx:n]] else syms[1:idx][hits[1:idx]]
  list(es = es, peak0 = idx - 1L, scaled = es / sqrt(nh), le = paste(le, collapse = ","))
}

F <- "FoxKit/Tests/FoxCoreTests/RValidationCoverageGapsTests.swift"
up <- walking_es(syms, scores, c("G01", "G02", "G04", "G06"))
down <- walking_es(syms, scores, c("G08", "G10", "G11", "G12"))
mixed <- walking_es(syms, scores, c("G02", "G05", "G09", "G11"))

check(paste0(F, ":36"), "UpSet walking-sum ES", up$es, "0.83499999999999996", tol = 1e-12)
check(paste0(F, ":37"), "UpSet peakIndex (0-based)", up$peak0, "3", kind = "exact")
check(paste0(F, ":38"), "UpSet ES/sqrt(matched)", up$scaled, "0.41749999999999998", tol = 1e-12)
check_text(paste0(F, ":39"), "UpSet leadingEdge", up$le, "G01,G02,G04")

check(paste0(F, ":42"), "DownSet walking-sum ES", down$es, "-0.89565217391304353", tol = 1e-12)
check(paste0(F, ":43"), "DownSet peakIndex (0-based)", down$peak0, "8", kind = "exact")
check(paste0(F, ":44"), "DownSet ES/sqrt(matched)", down$scaled, "-0.44782608695652176", tol = 1e-12)
check_text(paste0(F, ":45"), "DownSet leadingEdge", down$le, "G10,G11,G12")

check(paste0(F, ":48"), "MixedSet walking-sum ES", mixed$es, "-0.31122448979591838", tol = 1e-12)
check(paste0(F, ":49"), "MixedSet peakIndex (0-based)", mixed$peak0, "7", kind = "exact")
check(paste0(F, ":50"), "MixedSet ES/sqrt(matched)", mixed$scaled, "-0.15561224489795919", tol = 1e-12)
check_text(paste0(F, ":51"), "MixedSet leadingEdge", mixed$le, "G09,G11")

report()
