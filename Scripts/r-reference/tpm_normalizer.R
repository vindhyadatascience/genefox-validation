# R reference for TPMNormalizer.computeTPMTestKernel (RNABrowser-dq78.3):
#   RPK = counts / (length_bp / 1000); TPM = RPK / (colSums(RPK) / 1e6).
# Pinned by FoxKit/Tests/FoxCoreTests/RValidationCoverageGapsTests.swift.
source("Scripts/r-reference/_common.R")
set_meta(method = "tpm_normalizer", r_call = "rpk <- counts / (lengths_bp / 1000); sweep(rpk, 2, colSums(rpk)/1e6, '/')")

counts <- matrix(
  c(100, 400, 0, 50, 200, 1000, 50, 150),
  nrow = 4,
  dimnames = list(c("A", "B", "C", "D"), c("S1", "S2"))
)
lens_bp <- c(1000, 2000, 500, 4000)
rpk <- counts / (lens_bp / 1000)
tpm <- sweep(rpk, 2, colSums(rpk) / 1e6, "/")

F <- "FoxKit/Tests/FoxCoreTests/RValidationCoverageGapsTests.swift"
pins <- list(
  A = c("320000.0", "238805.97014925373"),
  B = c("640000.0", "597014.92537313432"),
  C = c("0.0", "119402.98507462686"),
  D = c("40000.0", "44776.119402985074")
)
for (g in names(pins)) {
  for (j in 1:2) {
    check(paste0(F, ":92"), sprintf("TPM %s S%d", g, j), tpm[g, j], pins[[g]][j], tol = 1e-12, kind = "relmax1")
  }
}

report()
