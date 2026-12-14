# R reference for FoxCore PCA (FoxKit/Sources/FoxCore/Analyses/PCA/PCA.swift).
# Pinned by FoxKit/Tests/FoxCoreTests/RAgreementPCATests.swift.  (RNABrowser-3an)
#
# Run (pinned container, repo root mounted at /work):
#   docker run --rm --platform linux/amd64 -v "$PWD":/work -w /work rocker/r-ver:4.6.1 \
#     Rscript Scripts/r-reference/pca_prcomp.R > Scripts/r-reference/pca_prcomp.out.txt
#
# FoxCore's contract (PCA.swift) mapped onto prcomp:
#   * input is genes x samples; samples are the observations  -> prcomp(t(X))
#   * every gene is mean-centred                               -> center = TRUE
#   * scaleToUnitVariance divides by the Bessel (n-1) SD       -> scale. = TRUE/FALSE
#   * logTransform is log2(x + 1) applied before centring      -> prcomp(t(log2(X + 1)))
#   * topVariableGenes keeps the N genes with the largest (n-1) variance, ties to the
#     lower row index, then restores source row order           -> X[sort(top), ]
#   * scores  = sqrt(lambda) * v, lambda an eigenvalue of Xc'Xc (not divided by n-1)
#                                                             -> prcomp(...)$x
#   * loadings = Xc v / sqrt(lambda) (unit-norm gene vectors)  -> prcomp(...)$rotation
#   * varianceExplained[k] = lambda_k / trace(Xc'Xc)           -> sdev^2 / sum(sdev^2)
# Signs: prcomp's are LAPACK-arbitrary. FoxCore orients each component so the gene with
# the largest |loading| (ties: earliest row) is positive. This script prints prcomp's raw
# output and, separately, the sign that maps prcomp onto FoxCore's rule.

source("Scripts/r-reference/_common.R")
set_meta(method = "pca_prcomp", r_call = "prcomp(t(X), center = TRUE, scale. = TRUE|FALSE)")
f <- function(x) paste(format(x, digits = 17), collapse = ", ")

# 6 genes x 8 samples. Every value is a multiple of 0.25 so the Float input FoxCore takes
# ([[Float]]) represents it exactly; the Swift test uses these literals verbatim.
X <- rbind(
  c( 2.00,  3.50,  1.25,  4.00,  5.50,  2.75,  6.00,  3.00),
  c(10.00,  9.50, 11.25,  8.00,  7.50, 12.00,  6.25,  9.00),
  c( 0.50,  0.75,  0.25,  1.50,  2.00,  0.50,  2.25,  1.00),
  c( 5.00,  4.50,  6.00,  5.25,  3.50,  5.75,  4.00,  6.50),
  c( 1.00,  2.50,  1.75,  0.25,  3.00,  2.00,  1.50,  0.75),
  c( 7.25,  6.00,  8.50,  7.00,  5.00,  9.25,  4.75,  6.75)
)
K <- 3  # FoxCore Options.maxComponents used by the test

foxSign <- function(rot) {
  apply(rot, 2, function(v) { a <- which.max(abs(v)); if (v[a] < 0) -1 else 1 })
}

pca_report <- function(label, M, scale) {
  p <- prcomp(t(M), center = TRUE, scale. = scale)
  ve <- p$sdev^2 / sum(p$sdev^2)
  sg <- foxSign(p$rotation[, 1:K, drop = FALSE])
  cat("## ", label, " prcomp(t(X), center = TRUE, scale. = ", scale, ")\n", sep = "")
  cat("genes_used = ", nrow(M), "\n", sep = "")
  cat("variance_explained[1:", K, "] = ", f(ve[1:K]), "\n", sep = "")
  cat("variance_explained_all = ", f(ve), "\n", sep = "")
  cat("prcomp_to_foxcore_sign[1:", K, "] = ", f(sg), "\n", sep = "")
  for (k in 1:K) cat("scores_PC", k, " (prcomp$x[,", k, "]) = ", f(p$x[, k]), "\n", sep = "")
  for (k in 1:K) cat("loadings_PC", k, " (prcomp$rotation[,", k, "]) = ", f(p$rotation[, k]), "\n", sep = "")
  cat("\n")
  list(ve = ve[1:K], signs = sg, scores = p$x[, 1:K, drop = FALSE], loadings = p$rotation[, 1:K, drop = FALSE])
}

res <- list()
res[["covariance"]] <- pca_report("covariance", X, FALSE)
res[["correlation"]] <- pca_report("correlation", X, TRUE)
res[["log2p1"]] <- pca_report("log2p1_covariance", log2(X + 1), FALSE)

# topVariableGenes = 4: rank by (n-1) variance, ties to the lower row, keep source order.
v <- apply(X, 1, var)
top <- sort(order(-v, seq_along(v))[1:4])
cat("## top4 gene variances = ", f(v), "\n", sep = "")
cat("## top4 rows kept (1-based) = ", paste(top, collapse = ", "), "\n", sep = "")
res[["top4"]] <- pca_report("top4_covariance", X[top, ], FALSE)

# Compare against the pinned literals in RAgreementPCATests.swift.
P <- "FoxKit/Tests/FoxCoreTests/RAgreementPCATests.swift"
swift <- paste(read_pinned_source(P, "pca_prcomp"), collapse = "\n")
extract_nums <- function(s) {
  m <- gregexpr("-?[0-9]+\\.[0-9]+(?:[eE][+-]?[0-9]+)?", s, perl = TRUE)
  regmatches(s, m)[[1]]
}
chunks <- strsplit(swift, "varianceExplained:", fixed = TRUE)[[1]]
check_text(paste0(P, ":224"), "top4 retained rows (0-based)", paste(top - 1L, collapse = ", "), "0, 1, 3, 5")
for (lbl in c("covariance", "correlation", "log2p1", "top4")) {
  hit <- chunks[grepl(paste0('label:\\s*"', lbl, '"'), chunks, perl = TRUE)]
  stopifnot(length(hit) == 1)
  pat <- paste0('(?s)^\\s*\\[([^\\]]+)\\],\\s*foxSigns:\\s*\\[([^\\]]+)\\],\\s*scores:\\s*\\[(.*?)\\],\\s*loadings:\\s*\\[(.*?)\\],\\s*label:\\s*"', lbl, '"')
  mm <- regexec(pat, hit[1], perl = TRUE)
  caps <- regmatches(hit[1], mm)[[1]]
  stopifnot(length(caps) == 5)
  ve_lits <- extract_nums(caps[2])
  sg_lits <- extract_nums(caps[3])
  sc_lits <- extract_nums(caps[4])
  ld_lits <- extract_nums(caps[5])
  r <- res[[lbl]]
  stopifnot(length(ve_lits) == K, length(sg_lits) == K,
            length(sc_lits) == K * nrow(r$scores), length(ld_lits) == K * nrow(r$loadings))
  for (k in 1:K) {
    check(P, sprintf("%s varianceExplained[%d]", lbl, k), r$ve[k], ve_lits[k], tol = 1e-9)
    # prcomp sign is LAPACK-arbitrary, so compare oriented scores/loadings (sign * vec) against swift (foxSign * literal).
    fox_s_lit <- as.numeric(sg_lits[k])
    sc_off <- (k - 1L) * nrow(r$scores)
    for (j in seq_len(nrow(r$scores))) {
      check(P, sprintf("%s PC%d score[%d] (oriented)", lbl, k, j),
            r$signs[k] * r$scores[j, k], sprintf("%.17g", fox_s_lit * as.numeric(sc_lits[sc_off + j])), tol = 1e-9)
    }
    ld_off <- (k - 1L) * nrow(r$loadings)
    for (j in seq_len(nrow(r$loadings))) {
      check(P, sprintf("%s PC%d loading[%d] (oriented)", lbl, k, j),
            r$signs[k] * r$loadings[j, k], sprintf("%.17g", fox_s_lit * as.numeric(ld_lits[ld_off + j])), tol = 1e-9)
    }
  }
}

report()
