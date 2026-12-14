# R reference for FoxCore HierarchicalClustering (UPGMA leaf order) and MatrixSeriation
# (FoxKit/Sources/FoxCore/Statistics/HierarchicalClustering.swift, MatrixSeriation.swift).
# Pinned by FoxKit/Tests/FoxCoreTests/RAgreementClusteringTests.swift.  (RNABrowser-3an)
#
# Run (pinned container, repo root mounted at /work):
#   docker run --rm --platform linux/amd64 -v "$PWD":/work -w /work rocker/r-ver:4.6.1 \
#     Rscript Scripts/r-reference/hclust.R > Scripts/r-reference/hclust.out.txt
#
# FoxCore's HierarchicalClustering.leafOrder:
#   * distance  = sqrt(mean over pairwise-complete dims of (a_i - b_i)^2), i.e. Euclidean
#                 divided by sqrt(#overlapping dims). With no missing values that is
#                 dist(X) / sqrt(p). With missing values, R's dist() rescales the sum of
#                 squares by p / #used, so dist(X) / sqrt(p) is STILL identical.
#   * linkage   = UPGMA (size-weighted average)            -> hclust(method = "average")
#   * algorithm = nearest-neighbour chain (same tree as the global-minimum scan when the
#                 distances are tie-free; this script checks the fixtures are).
#   * leaf order: at every merge the cluster whose smallest leaf index is lower goes
#                 first; no optimal leaf ordering. hclust's $order instead follows its
#                 merge-matrix convention (singleton before cluster, earlier cluster first).
#                 Both are rotations of the same dendrogram; this script prints both, plus
#                 the order FoxCore's rule produces when applied to R's own merge tree.
#   * FoxCore does NOT expose merge heights, so heights are printed for the record only.
# FoxCore's MatrixSeriation.principalOrder is NOT a dendrogram order: it sorts items by
# their projection on the first principal direction of the column-centred matrix (24
# fixed power iterations). Reference: order(prcomp(X)$x[, 1]), up to reversal.

source("Scripts/r-reference/_common.R")
set_meta(method = "hclust", r_call = "hclust(dist(X)/sqrt(ncol(X)), method = 'average') + order(prcomp(M)$x[, 1])")
f <- function(x) paste(format(x, digits = 17), collapse = ", ")
i0 <- function(x) paste(x - 1L, collapse = ", ")  # 0-based, as FoxCore reports

# 8 items x 4 features (rows are the profiles being clustered).
X <- rbind(
  c(1.00, 2.00, 3.00, 4.00),
  c(1.50, 2.50, 2.75, 4.50),
  c(6.00, 5.50, 1.00, 0.50),
  c(5.25, 6.00, 1.50, 1.25),
  c(3.00, 3.25, 3.50, 2.00),
  c(9.00, 1.00, 7.50, 3.00),
  c(8.50, 1.75, 6.25, 2.50),
  c(2.25, 4.00, 2.00, 3.75)
)
XNA <- X
XNA[2, 3] <- NA
XNA[7, 1] <- NA

foxRuleOrder <- function(merge) {
  cl <- list()
  side <- function(v) if (v < 0) (-v) else cl[[v]]
  for (i in seq_len(nrow(merge))) {
    a <- side(merge[i, 1]); b <- side(merge[i, 2])
    cl[[i]] <- if (min(a) < min(b)) c(a, b) else c(b, a)
  }
  cl[[nrow(merge)]]
}

clusterReport <- function(label, M) {
  d <- dist(M) / sqrt(ncol(M))
  hc <- hclust(d, method = "average")
  dv <- as.vector(d)
  cat("## ", label, ": hclust(dist(X) / sqrt(", ncol(M), "), method = \"average\")\n", sep = "")
  cat("distances_tie_free = ", length(unique(dv)) == length(dv), "\n", sep = "")
  cat("heights_tie_free = ", length(unique(hc$height)) == length(hc$height), "\n", sep = "")
  cat("dist_lower_triangle = ", f(dv), "\n", sep = "")
  cat("merge_left = ", paste(hc$merge[, 1], collapse = ", "), "\n", sep = "")
  cat("merge_right = ", paste(hc$merge[, 2], collapse = ", "), "\n", sep = "")
  cat("height = ", f(hc$height), "\n", sep = "")
  # Each merge's leaf set, 0-based, for a rule-independent topology check.
  for (i in seq_len(nrow(hc$merge))) {
    leaves <- sort(unlist(lapply(hc$merge[i, ], function(v) if (v < 0) -v else NULL)))
    cl <- function(v) { if (v < 0) return(-v); r <- integer(0)
      stack <- v; while (length(stack)) { s <- stack[1]; stack <- stack[-1]
        for (w in hc$merge[s, ]) if (w < 0) r <- c(r, -w) else stack <- c(stack, w) }; r }
    set <- sort(c(cl(hc$merge[i, 1]), cl(hc$merge[i, 2])))
    cat("cluster_", i, " (0-based leaves) = ", i0(set), "\n", sep = "")
  }
  cat("hclust_order (0-based) = ", i0(hc$order), "\n", sep = "")
  cat("foxcore_rule_on_R_tree (0-based) = ", i0(foxRuleOrder(hc$merge)), "\n", sep = "")
  cat("\n")
  list(hc_order = i0(hc$order), fox_order = i0(foxRuleOrder(hc$merge)))
}

c_complete <- clusterReport("complete", X)
c_missing <- clusterReport("missing X[2,3], X[7,1]", XNA)

seriationReport <- function(label, M) {
  p <- prcomp(M, center = TRUE, scale. = FALSE)
  pc1 <- p$x[, 1]
  cat("## seriation ", label, ": order(prcomp(M)$x[, 1])\n", sep = "")
  cat("lambda2_over_lambda1 = ", f(p$sdev[2]^2 / p$sdev[1]^2), "\n", sep = "")
  cat("pc1_scores = ", f(pc1), "\n", sep = "")
  cat("min_gap_between_sorted_pc1 = ", f(min(diff(sort(pc1)))), "\n", sep = "")
  cat("pc1_order (0-based) = ", i0(order(pc1)), "\n", sep = "")
  cat("pc1_order_reversed (0-based) = ", i0(rev(order(pc1))), "\n", sep = "")
  cat("\n")
  list(fwd = i0(order(pc1)), rev = i0(rev(order(pc1))))
}
s_rows <- seriationReport("rows (principalOrder)", X)
s_cols <- seriationReport("columns (principalOrderOfColumns)", t(X))

H <- "FoxKit/Tests/FoxCoreTests/RAgreementClusteringTests.swift"
check_text(paste0(H, ":66"), "complete hclust_order (0-based)", c_complete$hc_order, "5, 6, 2, 3, 4, 7, 0, 1")
check_text(paste0(H, ":68"), "complete foxcore_rule_on_R_tree", c_complete$fox_order, "0, 1, 7, 4, 2, 3, 5, 6")
check_text(paste0(H, ":66"), "missing hclust_order (0-based)", c_missing$hc_order, "5, 6, 2, 3, 4, 7, 0, 1")
check_text(paste0(H, ":68"), "missing foxcore_rule_on_R_tree", c_missing$fox_order, "0, 1, 7, 4, 2, 3, 5, 6")
check_text(paste0(H, ":138"), "seriation rows matches forward or reversed",
           as.character(s_rows$fwd == "7, 0, 1, 4, 3, 2, 6, 5" || s_rows$rev == "7, 0, 1, 4, 3, 2, 6, 5"), "TRUE")
check_text(paste0(H, ":149"), "seriation cols matches forward or reversed",
           as.character(s_cols$fwd == "0, 2, 1, 3" || s_cols$rev == "0, 2, 1, 3"), "TRUE")

report()
