# R reference for FoxCore correlation statistics:
#   CorrelationStats.pearson / CorrelationStats.spearman (FoxKit/Sources/FoxCore/Statistics/CorrelationStats.swift)
#   GeneCorrelation.pValue(r:n:)                         (FoxKit/Sources/FoxCore/Analyses/Expression/GeneCorrelation.swift)
# Pinned by FoxKit/Tests/FoxCoreTests/RAgreementCorrelationTests.swift.  (RNABrowser-3an)
#
# Run (pinned container, repo root mounted at /work):
#   docker run --rm --platform linux/amd64 -v "$PWD":/work -w /work rocker/r-ver:4.6.1 \
#     Rscript Scripts/r-reference/cor_test.R > Scripts/r-reference/cor_test.out.txt
#
# FoxCore's Pearson p is the exact two-sided Student-t probability on n - 2 df, evaluated
# as I_(1-r^2)((n-2)/2, 1/2)  ->  cor.test(x, y, method = "pearson")$p.value.
# FoxCore's Spearman is Pearson on tie-averaged ranks -> cor.test(..., method = "spearman")
# $estimate. FoxCore computes NO Spearman p-value anywhere (CorrelationSummary reports rho,
# rho^2 and n only), so R's default Spearman p (exact = NULL: exact AS 89 / Edgeworth for
# n <= 1290 without ties, t-approximation with ties) and the exact = FALSE t-approximation
# are printed for the record only. The Spearman p FoxCore now has
# (CorrelationStats.spearmanTest, RNABrowser-327) is pinned by spearman_test.R instead.

source("Scripts/r-reference/_common.R")
set_meta(method = "cor_test", r_call = "cor.test(x, y, method = 'pearson'|'spearman') + quantile(type = 7)")
f <- function(x) paste(format(x, digits = 17), collapse = ", ")

x1 <- c(1.5, 2.25, 3.0, 4.75, 5.5, 6.0, 7.25, 8.5, 9.0, 10.75)
y1 <- c(2.1, 1.9, 3.7, 4.4, 4.0, 6.8, 6.1, 8.9, 7.7, 10.2)     # strong, positive
y2 <- c(5.0, 3.2, 6.1, 2.8, 7.4, 4.9, 3.3, 6.6, 5.2, 4.1)      # weak
x4 <- c(1.0, 2.0, 3.5, 4.0)                                     # n = 4: 2 df
y4 <- c(2.5, 2.0, 4.5, 3.75)
x3 <- c(0, 0, 0, 1.5, 2, 2, 3.5, 4, 5, 6)                       # ties for Spearman
y3 <- c(0.2, 0, 1.1, 0, 2.4, 1.9, 3.3, 2.0, 4.8, 4.1)

pearson <- function(label, x, y) {
  ct <- cor.test(x, y, method = "pearson")
  cat("## pearson ", label, " n = ", length(x), "\n", sep = "")
  cat("r = ", f(unname(ct$estimate)), "\n", sep = "")
  cat("t = ", f(unname(ct$statistic)), ", df = ", unname(ct$parameter), "\n", sep = "")
  cat("p = ", f(ct$p.value), "\n\n", sep = "")
  ct
}
spearman <- function(label, x, y) {
  ties <- any(duplicated(x)) || any(duplicated(y))
  d <- suppressWarnings(cor.test(x, y, method = "spearman"))
  a <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
  cat("## spearman ", label, " n = ", length(x), " ties = ", ties, "\n", sep = "")
  cat("rho = ", f(unname(d$estimate)), "\n", sep = "")
  cat("S = ", f(unname(d$statistic)), "\n", sep = "")
  cat("p_default(exact=NULL; ", if (ties) "ties -> t-approx" else "exact/AS 89", ") = ",
      f(d$p.value), "\n", sep = "")
  cat("p_exact_FALSE(t-approx) = ", f(a$p.value), "\n\n", sep = "")
  d
}

p_x1y1 <- pearson("x1,y1", x1, y1)
p_x1y2 <- pearson("x1,y2", x1, y2)
p_x4y4 <- pearson("x4,y4", x4, y4)
p_x3y3 <- pearson("x3,y3", x3, y3)
s_x1y1 <- spearman("x1,y1", x1, y1)
s_x1y2 <- spearman("x1,y2", x1, y2)
s_x3y3 <- spearman("x3,y3", x3, y3)

C <- "FoxKit/Tests/FoxCoreTests/RAgreementCorrelationTests.swift"
check(paste0(C, ":72"), "pearson x1,y1 r", unname(p_x1y1$estimate), "0.95997163504111416", tol = 1e-13)
check(paste0(C, ":72"), "pearson x1,y1 p", p_x1y1$p.value, "1.0701240466855866e-05", tol = 1e-10, kind = "rel")
check(paste0(C, ":73"), "pearson x1,y2 r", unname(p_x1y2$estimate), "0.07079831658038066", tol = 1e-13)
check(paste0(C, ":73"), "pearson x1,y2 p", p_x1y2$p.value, "0.84590262790308124", tol = 1e-10, kind = "rel")
check(paste0(C, ":74"), "pearson x4,y4 r", unname(p_x4y4$estimate), "0.80062254136731492", tol = 1e-13)
check(paste0(C, ":74"), "pearson x4,y4 p", p_x4y4$p.value, "0.19937745863268502", tol = 1e-10, kind = "rel")
check(paste0(C, ":75"), "pearson x3,y3 r", unname(p_x3y3$estimate), "0.8829500582151889", tol = 1e-13)
check(paste0(C, ":75"), "pearson x3,y3 p", p_x3y3$p.value, "0.00071140855137265485", tol = 1e-10, kind = "rel")
check(paste0(C, ":124"), "spearman x3,y3 rho", unname(s_x3y3$estimate), "0.8704367070474508", tol = 1e-13)

# ---------------------------------------------------------------------------------------
# Backing for literals that EXISTING FoxCore/Locus tests already pin without a script.
# Each block names the test; the test literal is compared here and the result printed.
# ---------------------------------------------------------------------------------------
check_existing <- function(where, label, value, literal, tol = 1e-12, kind = "abs") {
  cat(label, " = ", f(value), "  | test literal ", literal,
      "  | |diff| = ", format(abs(value - as.numeric(literal)), digits = 3), "\n", sep = "")
  check(where, label, value, literal, tol = tol, kind = kind)
}

cat("## existing: FoxKit/Tests/FoxCoreTests/SpearmanTests.swift agreesWithRToTwelvePlaces\n")
S <- "FoxKit/Tests/FoxCoreTests/SpearmanTests.swift"
check_existing(S, "rho(c(1,2,3,4,100), c(3,1,4,2,100))",
      cor(c(1, 2, 3, 4, 100), c(3, 1, 4, 2, 100), method = "spearman"), "0.49999999999999989")
check_existing(S, "rho(c(5,3,9,1,7,7,2), c(2,8,1,9,4,4,6))",
      cor(c(5, 3, 9, 1, 7, 7, 2), c(2, 8, 1, 9, 4, 4, 6), method = "spearman"), "-0.85454545454545461")
check_existing(S, "rho(c(10,20,20,40,50,60), c(1,5,3,9,2,8))",
      cor(c(10, 20, 20, 40, 50, 60), c(1, 5, 3, 9, 2, 8), method = "spearman"), "0.52179393208720359")
cat("\n")

cat("## existing: FoxKit/Tests/FoxCoreTests/XenaCorrelationPipelineTests.swift chunksShareOnePatientLevelBHFamily\n")
X <- "FoxKit/Tests/FoxCoreTests/XenaCorrelationPipelineTests.swift"
xs <- c(2, 2:12); ys <- (1:12 * 7) %% 13
xc <- cor.test(xs, ys, method = "pearson")
check_existing(X, "r  cor.test(c(2,2:12), (1:12*7)%%13)", unname(xc$estimate), "0.38080405471033052")
check_existing(X, "p  cor.test(c(2,2:12), (1:12*7)%%13)", xc$p.value, "0.22199827304343167")
check_existing(X, "q  p.adjust(c(p, 0), \"BH\")[1]", p.adjust(c(xc$p.value, 0), "BH")[1], "0.22199827304343167")
cat("\n")

cat("## existing: Tests/LocusTests/CorrelationScriptEmitterTests.swift matchesRExactPath\n")
E <- "Tests/LocusTests/CorrelationScriptEmitterTests.swift"
rr <- c(0.82, -0.75, 0.10, 0.42); nn <- c(40, 40, 40, 40)
lit <- c("9.58883666161027e-11", "2.53878393311893e-08", "5.39253380254470e-01", "6.97323241952912e-03")
for (i in seq_along(rr)) {
  tt <- rr[i] * sqrt((nn[i] - 2) / (1 - rr[i]^2))
  check_existing(E, paste0("p  2*pt(-|t|, ", nn[i] - 2, ") for r = ", rr[i]), 2 * pt(-abs(tt), nn[i] - 2), lit[i], tol = 1e-10, kind = "rel")
}
cat("\n")

cat("## existing: FoxKit/Tests/FoxCoreTests/GTExExportTests.swift quantile(x, c(.25,.5,.75), type = 7)\n")
G <- "FoxKit/Tests/FoxCoreTests/GTExExportTests.swift"
gt <- list(
  stomach  = list(x = c(9.0, 5.5, 7.75, 6.25, 8.75, 6.75, 7.0, 8.5, 7.5, 8.0), lit = c("6.8125", "7.625", "8.375")),
  lung     = list(x = c(6.25, 4.75, 8.0, 5.25, 7.5, 5.75, 6.0, 7.25, 6.5, 6.75, 7.0), lit = c("5.875", "6.5", "7.125")),
  pancreas = list(x = c(-3.0, -4.0, -2.25, -3.5, -1.5, -3.25, -2.75, -3.0, -2.5, -2.0), lit = c("-3.1875", "-2.875", "-2.3125"))
)
qnames <- c("Q1", "median", "Q3")
for (nm in names(gt)) {
  q <- unname(quantile(gt[[nm]]$x, c(.25, .5, .75), type = 7))
  cat(nm, " Q1, median, Q3 = ", f(q), "  | test literals ", paste(gt[[nm]]$lit, collapse = ", "),
      "  | identical = ", identical(q, as.numeric(gt[[nm]]$lit)), "\n", sep = "")
  for (k in 1:3) check(G, paste(nm, qnames[k]), q[k], gt[[nm]]$lit[k], kind = "exact")
}
cat("\n")

report()
