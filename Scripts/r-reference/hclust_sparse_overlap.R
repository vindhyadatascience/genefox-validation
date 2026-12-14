# RNABrowser-hpbh / F33: sparse overlaps expose an unnormalized-distance regression.
source("Scripts/r-reference/_common.R")
E <- "FoxKit/Tests/FoxCoreTests/RAgreementClusteringTests.swift:sparseOverlapNormalizationMatchesRTree"
X <- matrix(c(0,0,-3.5,NA,3,3), nrow=3, byrow=TRUE)
D <- dist(X) / sqrt(ncol(X))
fit <- hclust(D, method="average")
fox_rotation <- function(fit) {
  walk <- function(node) {
    if (node < 0) return(-node - 1L)
    left <- walk(fit$merge[node,1]); right <- walk(fit$merge[node,2])
    if (min(left) > min(right)) { temporary <- left; left <- right; right <- temporary }
    c(left,right)
  }
  walk(nrow(fit$merge))
}
section("Pairwise-complete RMS distance and average linkage")
show("distance matrix", as.matrix(D))
show("R merge matrix", fit$merge)
show("R heights", fit$height)
show("R order,0-based", fit$order - 1L)
order <- fox_rotation(fit)
show("FoxCore rotation of R tree,0-based", order)
for (index in seq_along(order)) check(E, paste("leaf", index), order[index], c("0","2","1")[index], kind="exact")
# Counterfactual actual Euclidean distance without overlap normalization.
raw <- matrix(0,3,3)
for (i in 1:2) for (j in (i+1):3) {
  finite <- is.finite(X[i,]) & is.finite(X[j,])
  raw[i,j] <- raw[j,i] <- sqrt(sum((X[i,finite] - X[j,finite])^2))
}
wrong <- fox_rotation(hclust(as.dist(raw),method="average"))
section("Counterfactual unnormalized Euclidean selects the wrong tree")
show("unnormalized distance matrix", raw)
show("counterfactual FoxCore rotation", wrong)
stopifnot(identical(as.integer(order), c(0L,2L,1L)), identical(as.integer(wrong), c(0L,1L,2L)))
stopifnot(report() == 0)
