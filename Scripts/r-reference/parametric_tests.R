# R reference for FoxCore's parametric group tests and p-value adjustment (RNABrowser-drjp):
# Statistics.welchTTest / studentTTest (t.test), Statistics.oneWayANOVA (aov), the pairwise
# t-tests behind parametric significance brackets (pairwise.t.test, pooled and Welch), and
# PValueAdjustment.adjust (p.adjust "holm", "bonferroni", "BH").
# Pinned by FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift.
#
# Run (pinned container, repo root mounted read-only; base stats only, nothing installed):
#   docker run --rm --platform linux/amd64 -v "$PWD":/work:ro -w /work rocker/r-ver:4.6.1 \
#     Rscript Scripts/r-reference/parametric_tests.R > Scripts/r-reference/parametric_tests.out.txt
#
# Prints R's values to 17 significant digits. The Swift tests pin exactly these, copied verbatim
# from the recorded run (parametric_tests.out.txt, rocker/r-ver:4.6.1 on the Mac Pro, 2026-10-11).
# One value is deliberately not pinned: aov's F for zero within-group variance is rounding
# noise from the QR fit (1.8e31); FoxCore returns F = Inf, p = 0, and the test says why.

source("Scripts/r-reference/_common.R")
f <- function(x) paste(format(x, digits = 17), collapse = ", ")
try_value <- function(label, expr) {
  r <- tryCatch(expr, error = function(e) paste0("ERROR: ", conditionMessage(e)),
                warning = function(w) paste0("WARNING: ", conditionMessage(w)))
  cat(label, ": ", if (is.character(r)) r else f(r), "\n", sep = "")
}
two <- function(label, a, b) {
  cat("## ", label, "\n", sep = "")
  w <- t.test(a, b)
  cat("welch t = ", f(unname(w$statistic)), "; df = ", f(unname(w$parameter)),
      "; p = ", f(w$p.value), "; mean diff = ", f(unname(w$estimate[1] - w$estimate[2])), "\n", sep = "")
  s <- t.test(a, b, var.equal = TRUE)
  cat("student t = ", f(unname(s$statistic)), "; df = ", f(unname(s$parameter)),
      "; p = ", f(s$p.value), "\n\n", sep = "")
}

# Two-sample t: near-equal variances, then very unequal variances and sizes.
a <- c(5.1, 4.9, 6.2, 5.8, 6.0, 5.5, 5.3)
b <- c(6.8, 7.1, 6.4, 7.9, 6.6, 7.3)
two("t.test(a, b) and t.test(a, b, var.equal = TRUE)", a, b)
c1 <- c(1.2, 3.8, 0.4, 5.9, 2.2)
d1 <- c(2.0, 2.1, 1.9, 2.2, 2.05, 1.95, 2.0, 2.1)
two("t.test(c1, d1) and t.test(c1, d1, var.equal = TRUE)", c1, d1)
# A far tail: p near 1e-12 and below.
e1 <- c(10.0, 10.2, 9.9, 10.1, 10.3, 9.8, 10.05, 10.15)
e2 <- c(12.0, 12.1, 11.9, 12.2, 12.05, 11.95, 12.0, 12.15)
two("t.test(e1, e2) and t.test(e1, e2, var.equal = TRUE)", e1, e2)
# Two values each: the smallest t.test accepts.
two("t.test(c(1, 2), c(3, 5)) and var.equal", c(1, 2), c(3, 5))

cat("## where t.test refuses\n")
try_value("t.test(c(1), c(2, 3))", t.test(c(1), c(2, 3))$p.value)
try_value("t.test(c(4, 4, 4), c(4, 4, 4))", t.test(c(4, 4, 4), c(4, 4, 4))$p.value)
try_value("t.test(c(4, 4, 4), c(5, 5, 5))", t.test(c(4, 4, 4), c(5, 5, 5))$p.value)
try_value("t.test(c(4, 4, 4), c(5, 5, 5), var.equal = TRUE)", t.test(c(4, 4, 4), c(5, 5, 5), var.equal = TRUE)$p.value)
cat("\n")

# One-way ANOVA and pairwise t over four unequal groups (the Dunn fixture's groups).
groups <- list(
  A = c(1.2, 3.4, 2.2, 5.0, 2.2),
  B = c(4.1, 6.3, 5.0, 7.7, 6.3, 5.5),
  C = c(8.0, 9.1, 7.7, 10.2),
  D = c(2.2, 3.0, 4.1, 1.0, 6.0, 3.4)
)
x <- unlist(groups, use.names = FALSE)
g <- factor(rep(names(groups), lengths(groups)), levels = names(groups))
s <- summary(aov(x ~ g))[[1]]
cat("## summary(aov(x ~ g))\n")
cat("F = ", f(s[["F value"]][1]), "; df1 = ", s[["Df"]][1], "; df2 = ", s[["Df"]][2],
    "; p = ", f(s[["Pr(>F)"]][1]), "\n\n", sep = "")

pairs <- function(label, pool) {
  for (m in c("none", "holm", "bonferroni", "BH")) {
    pt <- pairwise.t.test(x, g, pool.sd = pool, p.adjust.method = m)$p.value
    cat("## pairwise.t.test(x, g, pool.sd = ", pool, ", p.adjust.method = \"", m, "\")\n", sep = "")
    for (j in seq_len(ncol(pt))) for (i in seq_len(nrow(pt))) {
      if (!is.na(pt[i, j])) cat(colnames(pt)[j], "-", rownames(pt)[i], ": ", f(pt[i, j]), "\n", sep = "")
    }
    cat("\n")
  }
}
pairs("pooled", TRUE)
pairs("welch", FALSE)

# Three groups, one with zero spread inside every group: R's F and p.
z <- c(1, 1, 1, 2, 2, 2, 3, 3, 3)
gz <- factor(rep(c("P", "Q", "R"), each = 3))
cat("## summary(aov(z ~ gz)), zero within-group variance\n")
try_value("F", summary(aov(z ~ gz))[[1]][["F value"]][1])
try_value("p", summary(aov(z ~ gz))[[1]][["Pr(>F)"]][1])
cat("\n")

# p.adjust: ties, an NA (kept in place, not counted in n), and values the cap at 1 meets.
p <- c(0.01, 0.04, 0.03, NA, 0.005, 0.2, 0.04, 0.9)
for (m in c("holm", "bonferroni", "BH")) {
  cat("## p.adjust(p, \"", m, "\")\n", f(p.adjust(p, m)), "\n", sep = "")
}
q <- c(0.5, 0.3, 0.8, 0.02, 0.6)
for (m in c("holm", "bonferroni", "BH")) {
  cat("## p.adjust(q, \"", m, "\")\n", f(p.adjust(q, m)), "\n", sep = "")
}
cat("## p.adjust(numeric(0), \"holm\")\n", length(p.adjust(numeric(0), "holm")), "\n", sep = "")
cat("## p.adjust(c(NA, 0.02), \"holm\")\n", f(p.adjust(c(NA, 0.02), "holm")), "\n\n", sep = "")

# Each literal ParametricTestsRAgreementTests pins, verbatim, against R under the test's own
# relative tolerance (|swift - literal| <= tol * |literal|).
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:43", 'a v b welch t', t.test(a, b)$statistic[[1]], "-5.1551481493862195", 1e-12, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:43", 'a v b welch df', t.test(a, b)$parameter[[1]], "10.147927702585692", 1e-12, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:43", 'a v b welch p', t.test(a, b)$p.value, "0.00040860686385874566", 1e-12, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:44", 'a v b mean diff', unname(diff(rev(t.test(a, b)$estimate))), "-1.4738095238095239", 1e-12, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:46", 'a v b student t', t.test(a, b, var.equal = TRUE)$statistic[[1]], "-5.2085062813360645", 1e-12, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:46", 'a v b student df', t.test(a, b, var.equal = TRUE)$parameter[[1]], "11.0", 1e-12, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:46", 'a v b student p', t.test(a, b, var.equal = TRUE)$p.value, "0.00029062687390845037", 1e-12, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:49", 'c1 v d1 welch t', t.test(c1, d1)$statistic[[1]], "0.67505869425835008", 1e-12, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:49", 'c1 v d1 welch df', t.test(c1, d1)$parameter[[1]], "4.0094692774762581", 1e-12, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:49", 'c1 v d1 welch p', t.test(c1, d1)$p.value, "0.53656613983262724", 1e-12, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:51", 'c1 v d1 student t', t.test(c1, d1, var.equal = TRUE)$statistic[[1]], "0.87724257792171245", 1e-12, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:51", 'c1 v d1 student df', t.test(c1, d1, var.equal = TRUE)$parameter[[1]], "11.0", 1e-12, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:51", 'c1 v d1 student p', t.test(c1, d1, var.equal = TRUE)$p.value, "0.39910902087293487", 1e-12, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:54", '2 v 2 welch t', t.test(c(1, 2), c(3, 5))$statistic[[1]], "-2.2360679774997898", 1e-12, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:54", '2 v 2 welch df', t.test(c(1, 2), c(3, 5))$parameter[[1]], "1.470588235294118", 1e-12, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:54", '2 v 2 welch p', t.test(c(1, 2), c(3, 5))$p.value, "0.19872738893452607", 1e-12, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:54", '2 v 2 student t', t.test(c(1, 2), c(3, 5), var.equal = TRUE)$statistic[[1]], "-2.2360679774997898", 1e-12, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:56", '2 v 2 student df', t.test(c(1, 2), c(3, 5), var.equal = TRUE)$parameter[[1]], "2.0", 1e-12, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:56", '2 v 2 student p', t.test(c(1, 2), c(3, 5), var.equal = TRUE)$p.value, "0.1548457452714834", 1e-12, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:63", 'e1 v e2 welch t', t.test(e1, e2)$statistic[[1]], "-29.306660367232954", 1e-9, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:63", 'e1 v e2 welch df', t.test(e1, e2)$parameter[[1]], "11.764640883977895", 1e-9, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:63", 'e1 v e2 welch p', t.test(e1, e2)$p.value, "2.3139570646340447e-12", 1e-9, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:63", 'e1 v e2 student t', t.test(e1, e2, var.equal = TRUE)$statistic[[1]], "-29.306660367232954", 1e-9, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:65", 'e1 v e2 student df', t.test(e1, e2, var.equal = TRUE)$parameter[[1]], "14.0", 1e-9, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:65", 'e1 v e2 student p', t.test(e1, e2, var.equal = TRUE)$p.value, "5.7598364527128425e-14", 1e-9, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:85", 'aov F', summary(aov(x ~ g))[[1]][["F value"]][1], "16.69888332691567", 1e-12, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:86", 'aov p', summary(aov(x ~ g))[[1]][["Pr(>F)"]][1], "2.5798105935198137e-05", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:124", 'pairwise pool.sd=TRUE none A-B', pairwise.t.test(x, g, pool.sd = TRUE, p.adjust.method = "none")$p.value[1, 1], "0.0028000192420084662", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:124", 'pairwise pool.sd=TRUE none A-C', pairwise.t.test(x, g, pool.sd = TRUE, p.adjust.method = "none")$p.value[2, 1], "9.4193409949103436e-06", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:124", 'pairwise pool.sd=TRUE none A-D', pairwise.t.test(x, g, pool.sd = TRUE, p.adjust.method = "none")$p.value[3, 1], "0.5832637440974171", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:125", 'pairwise pool.sd=TRUE none B-C', pairwise.t.test(x, g, pool.sd = TRUE, p.adjust.method = "none")$p.value[2, 2], "0.0054301812971004016", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:125", 'pairwise pool.sd=TRUE none B-D', pairwise.t.test(x, g, pool.sd = TRUE, p.adjust.method = "none")$p.value[3, 2], "0.0068698704775037363", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:125", 'pairwise pool.sd=TRUE none C-D', pairwise.t.test(x, g, pool.sd = TRUE, p.adjust.method = "none")$p.value[3, 3], "1.6336050098647796e-05", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:128", 'pairwise pool.sd=TRUE holm A-B', pairwise.t.test(x, g, pool.sd = TRUE, p.adjust.method = "holm")$p.value[1, 1], "0.011200076968033865", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:128", 'pairwise pool.sd=TRUE holm A-C', pairwise.t.test(x, g, pool.sd = TRUE, p.adjust.method = "holm")$p.value[2, 1], "5.6516045969462062e-05", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:128", 'pairwise pool.sd=TRUE holm A-D', pairwise.t.test(x, g, pool.sd = TRUE, p.adjust.method = "holm")$p.value[3, 1], "0.5832637440974171", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:129", 'pairwise pool.sd=TRUE holm B-C', pairwise.t.test(x, g, pool.sd = TRUE, p.adjust.method = "holm")$p.value[2, 2], "0.016290543891301204", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:129", 'pairwise pool.sd=TRUE holm B-D', pairwise.t.test(x, g, pool.sd = TRUE, p.adjust.method = "holm")$p.value[3, 2], "0.016290543891301204", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:129", 'pairwise pool.sd=TRUE holm C-D', pairwise.t.test(x, g, pool.sd = TRUE, p.adjust.method = "holm")$p.value[3, 3], "8.1680250493238975e-05", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:131", 'pairwise pool.sd=TRUE bonferroni A-B', pairwise.t.test(x, g, pool.sd = TRUE, p.adjust.method = "bonferroni")$p.value[1, 1], "0.016800115452050797", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:131", 'pairwise pool.sd=TRUE bonferroni A-C', pairwise.t.test(x, g, pool.sd = TRUE, p.adjust.method = "bonferroni")$p.value[2, 1], "5.6516045969462062e-05", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:131", 'pairwise pool.sd=TRUE bonferroni A-D', pairwise.t.test(x, g, pool.sd = TRUE, p.adjust.method = "bonferroni")$p.value[3, 1], "1.0", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:132", 'pairwise pool.sd=TRUE bonferroni B-C', pairwise.t.test(x, g, pool.sd = TRUE, p.adjust.method = "bonferroni")$p.value[2, 2], "0.032581087782602408", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:132", 'pairwise pool.sd=TRUE bonferroni B-D', pairwise.t.test(x, g, pool.sd = TRUE, p.adjust.method = "bonferroni")$p.value[3, 2], "0.041219222865022415", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:132", 'pairwise pool.sd=TRUE bonferroni C-D', pairwise.t.test(x, g, pool.sd = TRUE, p.adjust.method = "bonferroni")$p.value[3, 3], "9.8016300591886781e-05", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:134", 'pairwise pool.sd=TRUE BH A-B', pairwise.t.test(x, g, pool.sd = TRUE, p.adjust.method = "BH")$p.value[1, 1], "0.0056000384840169323", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:134", 'pairwise pool.sd=TRUE BH A-C', pairwise.t.test(x, g, pool.sd = TRUE, p.adjust.method = "BH")$p.value[2, 1], "4.9008150295943391e-05", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:134", 'pairwise pool.sd=TRUE BH A-D', pairwise.t.test(x, g, pool.sd = TRUE, p.adjust.method = "BH")$p.value[3, 1], "0.5832637440974171", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:135", 'pairwise pool.sd=TRUE BH B-C', pairwise.t.test(x, g, pool.sd = TRUE, p.adjust.method = "BH")$p.value[2, 2], "0.008145271945650602", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:135", 'pairwise pool.sd=TRUE BH B-D', pairwise.t.test(x, g, pool.sd = TRUE, p.adjust.method = "BH")$p.value[3, 2], "0.0082438445730044826", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:135", 'pairwise pool.sd=TRUE BH C-D', pairwise.t.test(x, g, pool.sd = TRUE, p.adjust.method = "BH")$p.value[3, 3], "4.9008150295943391e-05", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:141", 'pairwise pool.sd=FALSE none A-B', pairwise.t.test(x, g, pool.sd = FALSE, p.adjust.method = "none")$p.value[1, 1], "0.0064848982992035788", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:141", 'pairwise pool.sd=FALSE none A-C', pairwise.t.test(x, g, pool.sd = FALSE, p.adjust.method = "none")$p.value[2, 1], "0.0002358628079263314", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:141", 'pairwise pool.sd=FALSE none A-D', pairwise.t.test(x, g, pool.sd = FALSE, p.adjust.method = "none")$p.value[3, 1], "0.624265622790251", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:142", 'pairwise pool.sd=FALSE none B-C', pairwise.t.test(x, g, pool.sd = FALSE, p.adjust.method = "none")$p.value[2, 2], "0.0063141858864895917", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:142", 'pairwise pool.sd=FALSE none B-D', pairwise.t.test(x, g, pool.sd = FALSE, p.adjust.method = "none")$p.value[3, 2], "0.016178458629068776", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:142", 'pairwise pool.sd=FALSE none C-D', pairwise.t.test(x, g, pool.sd = FALSE, p.adjust.method = "none")$p.value[3, 3], "0.00029937932096915897", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:145", 'pairwise pool.sd=FALSE holm A-B', pairwise.t.test(x, g, pool.sd = FALSE, p.adjust.method = "holm")$p.value[1, 1], "0.025256743545958367", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:145", 'pairwise pool.sd=FALSE holm A-C', pairwise.t.test(x, g, pool.sd = FALSE, p.adjust.method = "holm")$p.value[2, 1], "0.0014151768475579884", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:145", 'pairwise pool.sd=FALSE holm A-D', pairwise.t.test(x, g, pool.sd = FALSE, p.adjust.method = "holm")$p.value[3, 1], "0.624265622790251", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:145", 'pairwise pool.sd=FALSE holm B-C', pairwise.t.test(x, g, pool.sd = FALSE, p.adjust.method = "holm")$p.value[2, 2], "0.025256743545958367", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:146", 'pairwise pool.sd=FALSE holm B-D', pairwise.t.test(x, g, pool.sd = FALSE, p.adjust.method = "holm")$p.value[3, 2], "0.032356917258137552", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:146", 'pairwise pool.sd=FALSE holm C-D', pairwise.t.test(x, g, pool.sd = FALSE, p.adjust.method = "holm")$p.value[3, 3], "0.0014968966048457949", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:148", 'pairwise pool.sd=FALSE bonferroni A-B', pairwise.t.test(x, g, pool.sd = FALSE, p.adjust.method = "bonferroni")$p.value[1, 1], "0.038909389795221475", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:148", 'pairwise pool.sd=FALSE bonferroni A-C', pairwise.t.test(x, g, pool.sd = FALSE, p.adjust.method = "bonferroni")$p.value[2, 1], "0.0014151768475579884", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:148", 'pairwise pool.sd=FALSE bonferroni A-D', pairwise.t.test(x, g, pool.sd = FALSE, p.adjust.method = "bonferroni")$p.value[3, 1], "1.0", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:149", 'pairwise pool.sd=FALSE bonferroni B-C', pairwise.t.test(x, g, pool.sd = FALSE, p.adjust.method = "bonferroni")$p.value[2, 2], "0.037885115318937554", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:149", 'pairwise pool.sd=FALSE bonferroni B-D', pairwise.t.test(x, g, pool.sd = FALSE, p.adjust.method = "bonferroni")$p.value[3, 2], "0.097070751774412656", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:149", 'pairwise pool.sd=FALSE bonferroni C-D', pairwise.t.test(x, g, pool.sd = FALSE, p.adjust.method = "bonferroni")$p.value[3, 3], "0.0017962759258149537", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:151", 'pairwise pool.sd=FALSE BH A-B', pairwise.t.test(x, g, pool.sd = FALSE, p.adjust.method = "BH")$p.value[1, 1], "0.0097273474488053686", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:151", 'pairwise pool.sd=FALSE BH A-C', pairwise.t.test(x, g, pool.sd = FALSE, p.adjust.method = "BH")$p.value[2, 1], "0.00089813796290747687", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:151", 'pairwise pool.sd=FALSE BH A-D', pairwise.t.test(x, g, pool.sd = FALSE, p.adjust.method = "BH")$p.value[3, 1], "0.624265622790251", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:151", 'pairwise pool.sd=FALSE BH B-C', pairwise.t.test(x, g, pool.sd = FALSE, p.adjust.method = "BH")$p.value[2, 2], "0.0097273474488053686", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:152", 'pairwise pool.sd=FALSE BH B-D', pairwise.t.test(x, g, pool.sd = FALSE, p.adjust.method = "BH")$p.value[3, 2], "0.019414150354882531", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:152", 'pairwise pool.sd=FALSE BH C-D', pairwise.t.test(x, g, pool.sd = FALSE, p.adjust.method = "BH")$p.value[3, 3], "0.00089813796290747687", 1e-10, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:185", 'p.adjust(p, "holm")[1]', p.adjust(p, "holm")[1], "0.059999999999999998", 1e-14, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:185", 'p.adjust(p, "holm")[2]', p.adjust(p, "holm")[2], "0.160000000000000003", 1e-14, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:185", 'p.adjust(p, "holm")[3]', p.adjust(p, "holm")[3], "0.149999999999999994", 1e-14, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:186", 'p.adjust(p, "holm")[5]', p.adjust(p, "holm")[5], "0.035000000000000003", 1e-14, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:186", 'p.adjust(p, "holm")[6]', p.adjust(p, "holm")[6], "0.400000000000000022", 1e-14, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:186", 'p.adjust(p, "holm")[7]', p.adjust(p, "holm")[7], "0.160000000000000003", 1e-14, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:186", 'p.adjust(p, "holm")[8]', p.adjust(p, "holm")[8], "0.900000000000000022", 1e-14, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:188", 'p.adjust(p, "bonferroni")[1]', p.adjust(p, "bonferroni")[1], "0.070000000000000007", 1e-14, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:188", 'p.adjust(p, "bonferroni")[2]', p.adjust(p, "bonferroni")[2], "0.280000000000000027", 1e-14, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:188", 'p.adjust(p, "bonferroni")[3]', p.adjust(p, "bonferroni")[3], "0.209999999999999992", 1e-14, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:189", 'p.adjust(p, "bonferroni")[5]', p.adjust(p, "bonferroni")[5], "0.035000000000000003", 1e-14, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:189", 'p.adjust(p, "bonferroni")[6]', p.adjust(p, "bonferroni")[6], "1.0", 1e-14, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:189", 'p.adjust(p, "bonferroni")[7]', p.adjust(p, "bonferroni")[7], "0.280000000000000027", 1e-14, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:189", 'p.adjust(p, "bonferroni")[8]', p.adjust(p, "bonferroni")[8], "1.0", 1e-14, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:189", 'p.adjust(p, "BH")[1]', p.adjust(p, "BH")[1], "0.035000000000000003", 1e-14, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:191", 'p.adjust(p, "BH")[2]', p.adjust(p, "BH")[2], "0.055999999999999994", 1e-14, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:191", 'p.adjust(p, "BH")[3]', p.adjust(p, "BH")[3], "0.055999999999999994", 1e-14, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:191", 'p.adjust(p, "BH")[5]', p.adjust(p, "BH")[5], "0.035000000000000003", 1e-14, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:192", 'p.adjust(p, "BH")[6]', p.adjust(p, "BH")[6], "0.233333333333333365", 1e-14, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:192", 'p.adjust(p, "BH")[7]', p.adjust(p, "BH")[7], "0.055999999999999994", 1e-14, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:192", 'p.adjust(p, "BH")[8]', p.adjust(p, "BH")[8], "0.900000000000000022", 1e-14, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:194", 'p.adjust(q, "holm")[1]', p.adjust(q, "holm")[1], "1.0", 1e-14, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:194", 'p.adjust(q, "holm")[2]', p.adjust(q, "holm")[2], "1.0", 1e-14, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:194", 'p.adjust(q, "holm")[3]', p.adjust(q, "holm")[3], "1.0", 1e-14, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:194", 'p.adjust(q, "holm")[4]', p.adjust(q, "holm")[4], "0.10000000000000001", 1e-14, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:194", 'p.adjust(q, "holm")[5]', p.adjust(q, "holm")[5], "1.0", 1e-14, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:194", 'p.adjust(q, "bonferroni")[1]', p.adjust(q, "bonferroni")[1], "1.0", 1e-14, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:194", 'p.adjust(q, "bonferroni")[2]', p.adjust(q, "bonferroni")[2], "1.0", 1e-14, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:194", 'p.adjust(q, "bonferroni")[3]', p.adjust(q, "bonferroni")[3], "1.0", 1e-14, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:194", 'p.adjust(q, "bonferroni")[4]', p.adjust(q, "bonferroni")[4], "0.10000000000000001", 1e-14, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:194", 'p.adjust(q, "bonferroni")[5]', p.adjust(q, "bonferroni")[5], "1.0", 1e-14, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:197", 'p.adjust(q, "BH")[1]', p.adjust(q, "BH")[1], "0.75", 1e-14, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:197", 'p.adjust(q, "BH")[2]', p.adjust(q, "BH")[2], "0.75", 1e-14, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:197", 'p.adjust(q, "BH")[3]', p.adjust(q, "BH")[3], "0.80000000000000004", 1e-14, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:197", 'p.adjust(q, "BH")[4]', p.adjust(q, "BH")[4], "0.10000000000000001", 1e-14, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:197", 'p.adjust(q, "BH")[5]', p.adjust(q, "BH")[5], "0.75", 1e-14, "rel")
check("FoxKit/Tests/FoxCoreTests/ParametricTestsRAgreementTests.swift:198", 'p.adjust(c(NA, 0.02), "holm")[2]', p.adjust(c(NA, 0.02), "holm")[2], "0.02", 1e-14, "rel")

report()
