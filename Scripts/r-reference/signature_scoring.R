# Gene-signature scoring: the five FoxCore estimators (SignatureScoringMethod) vs base R.
#
# Fixture: LB11mSignatureFixture -- four signature genes G1..G4 over eight baseline tumours
# (sample 6 lacks G2), plus a six-gene background B1..B6 for the within-sample transcriptome
# rank. Every estimator scores the COMPLETE samples only (1, 2, 3, 4, 5, 7, 8; sample 6 is
# unscored). Per-gene statistics are over those seven samples.
#
# Estimators and their R equivalents (SignatureScoringMethod's own descriptions):
#   meanRaw        "Mean log2(TPM+1)":  colMeans(G)
#   meanZScore     "Mean Z-score":      Z = (x - mean(x)) / sd(x) per gene (sd: n - 1
#                                       denominator, R's sd), then colMeans(Z)
#   standardizedZSum "Z-sum/sqrt(n)":   colSums(Z) / sqrt(4)
#   ssGSEA         "Mean expression rank" (legacy case token; NOT Barbie et al. 2009 ssGSEA):
#                                       per gene (rank(x, ties.method = "average") - 0.5) / n,
#                                       n = 7 samples, then colMeans
#   withinSampleTranscriptomeRank:      per SAMPLE, rank the 10-gene universe (4 targets +
#                                       6 background; ties averaged), (rank - 0.5) / 10, then
#                                       the mean over the four targets
#
# Run (from the repo root):
#   docker run --rm --platform linux/amd64 -v "$PWD":/work:ro -w /work rocker/r-ver:4.6.1 \
#     Rscript Scripts/r-reference/signature_scoring.R
source("Scripts/r-reference/_common.R")
R <- "FoxKit/Tests/FoxCoreTests/SignatureRunnerTests.swift"

# Copied verbatim from LB11mSignatureFixture.matrix and .background (rows = genes).
G <- rbind(
  G1 = c(5.0, 6.5, 4.0, 7.2, 5.5, 6.0, 3.8, 6.5),
  G2 = c(2.0, 2.5, 1.0, 3.5, 2.2, NA,  1.5, 3.0),
  G3 = c(8.1, 7.9, 8.4, 9.0, 7.5, 8.2, 8.8, 7.0),
  G4 = c(0.5, 1.5, 0.0, 2.5, 1.0, 0.8, 0.3, 2.0))
B <- rbind(
  B1 = c(5.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0),
  B2 = c(9.0, 9.5, 9.1, 9.9, 9.2, 9.3, 9.4, 9.6),
  B3 = c(3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 1.0, 2.0),
  B4 = c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8),
  B5 = c(6.0, 6.5, 6.5, 6.5, 6.0, 6.0, 6.0, 6.0),
  B6 = c(4.4, 4.4, 4.4, 4.4, 4.4, 4.4, 4.4, 4.4))
complete <- c(1, 2, 3, 4, 5, 7, 8)
Gc <- G[, complete]; n <- ncol(Gc)

mean_raw <- colMeans(Gc)
Z <- t(apply(Gc, 1, function(x) (x - mean(x)) / sd(x)))
mean_z <- colMeans(Z)
z_sum <- colSums(Z) / sqrt(nrow(Gc))
rank_mean <- colMeans(t(apply(Gc, 1, function(x) (rank(x, ties.method = "average") - 0.5) / n)))
U <- rbind(G, B)[, complete]
tx_rank <- apply(U, 2, function(col) mean(((rank(col, ties.method = "average") - 0.5) / nrow(U))[1:4]))

lit <- list(
  list("meanRaw (colMeans)", mean_raw, 387, c("3.8999999999999999", "4.5999999999999996",
       "3.3500000000000001", "5.5499999999999998", "4.0499999999999998", "3.6000000000000005", "4.625")),
  list("meanZScore", mean_z, 393, c("-0.33236476697346573", "0.2996452725153555",
       "-0.84493129945689693", "1.3848289223815597", "-0.25551978878147696", "-0.514395220475375",
       "0.26273688079030066")),
  list("standardizedZSum", z_sum, 399, c("-0.66472953394693146", "0.599290545030711",
       "-1.6898625989137939", "2.7696578447631195", "-0.51103957756295393", "-1.02879044095075",
       "0.52547376158060133")),
  list("ssGSEA token (rank mean)", rank_mean, 405, c("0.3928571428571429", "0.5892857142857143",
       "0.25", "0.9285714285714286", "0.42857142857142855", "0.3214285714285714", "0.5892857142857143")),
  list("transcriptome rank", tx_rank, 417, c("0.46249999999999997", "0.53749999999999998",
       "0.40000000000000002", "0.52500000000000002", "0.45000000000000001", "0.42499999999999999", "0.5")))

for (m in lit) {
  section(m[[1]])
  show("scores, samples 1 2 3 4 5 7 8", m[[2]])
  for (j in seq_along(m[[4]])) {
    # Literals 1-4 are on the first line of each array, 5-7 on the next.
    line <- m[[3]] + if (j <= 4) 0 else 1
    check(paste0(R, ":", line), sprintf("%s, sample %d", m[[1]], complete[j]),
          unname(m[[2]][j]), m[[4]][j], 1e-12)
  }
}

report()
