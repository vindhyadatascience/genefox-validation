# R reference for HeatmapNormalize (RNABrowser-dq78.3): per-row Bessel (n-1) z-score with
# NA preserved and zero-variance rows set to 0, plus nearest-rank type-1 percentile colorRange
# clipping (98th percentile of |z| for z-scored; 2nd/98th centred at zero for raw).
# Pinned by FoxKit/Tests/FoxCoreTests/RValidationCoverageGapsTests.swift.
source("Scripts/r-reference/_common.R")
set_meta(method = "heatmap_normalization_clip", r_call = "t(scale(t(M))) + quantile(..., type = 1)")

M <- rbind(
  c(1.0, 2.0, 3.0, 4.0, 10.0),
  c(5.0, 5.0, 5.0, 5.0, 5.0),
  c(2.0, NA, 6.0, 10.0, 14.0),
  c(-4.0, -1.0, 0.0, 2.0, 8.0)
)
Z <- M
for (i in seq_len(nrow(M))) {
  v <- M[i, ]; fin <- is.finite(v)
  s <- sd(v[fin])
  if (is.na(s) || s == 0) Z[i, fin] <- 0 else Z[i, fin] <- (v[fin] - mean(v[fin])) / s
}

F <- "FoxKit/Tests/FoxCoreTests/RValidationCoverageGapsTests.swift"
row1_pins <- c("-0.84852813742385702", "-0.56568542494923801", "-0.28284271247461901", "0.0", "1.697056274847714")
for (j in 1:5) check(paste0(F, ":127"), sprintf("Z[1,%d]", j), Z[1, j], row1_pins[j], tol = 1e-12)
for (j in 1:5) check(paste0(F, ":129"), sprintf("Z[2,%d] constant row", j), Z[2, j], "0.0", kind = "exact")
check(paste0(F, ":130"), "Z[3,2] NA preserved", Z[3, 2], "NA", kind = "exact")
check(paste0(F, ":131"), "Z[3,1]", Z[3, 1], "-1.1618950038622251", tol = 1e-12)
check(paste0(F, ":132"), "Z[3,3]", Z[3, 3], "-0.3872983346207417", tol = 1e-12)
check(paste0(F, ":133"), "Z[3,4]", Z[3, 4], "0.3872983346207417", tol = 1e-12)
check(paste0(F, ":134"), "Z[3,5]", Z[3, 5], "1.1618950038622251", tol = 1e-12)
check(paste0(F, ":135"), "Z[4,1]", Z[4, 1], "-1.1180339887498949", tol = 1e-12)
check(paste0(F, ":136"), "Z[4,5]", Z[4, 5], "1.5652475842498528", tol = 1e-12)

cap <- unname(quantile(abs(Z[is.finite(Z)]), 0.98, type = 1))
check(paste0(F, ":139"), "z colorRange low (-q98)", -cap, "-1.697056274847714", tol = 1e-12)
check(paste0(F, ":140"), "z colorRange high (+q98)", cap, "1.697056274847714", tol = 1e-12)

rq <- unname(quantile(M[is.finite(M)], c(0.02, 0.98), type = 1))
reach <- max(-rq[1], rq[2])
check(paste0(F, ":143"), "raw colorRange low (centred)", -reach, "-14.0", tol = 1e-12)
check(paste0(F, ":144"), "raw colorRange high (centred)", reach, "14.0", tol = 1e-12)

report()
