# Single-pair Pearson correlation test vs stats::cor.test (RNABrowser-327.3 PEARSON-INFERENCE).
#
# R call: cor.test(x, y, method = "pearson")  (alternative = "two.sided", conf.level = 0.95)
#   statistic t = sqrt(n - 2) r / sqrt(1 - r^2); parameter df = n - 2;
#   p.value = 2 * min(pt(t, df), pt(t, df, lower.tail = FALSE));
#   conf.int = tanh(atanh(r) -/+ qnorm(0.975) / sqrt(n - 3)), ONLY when n > 3 (NULL below).
# GeneFox: CorrelationStats.pearsonTest(r:n:) via CorrelationSummary.pairs, the p as the
#   regularized incomplete beta I_{1 - r^2}((n - 2) / 2, 1 / 2) (the same quantity).
#
# Run (from the repo root):
#   docker run --rm --platform linux/amd64 -v "$PWD":/work:ro -w /work rocker/r-ver:4.6.1 \
#     Rscript Scripts/r-reference/pearson_cor_test.R
source("Scripts/r-reference/_common.R")

ct <- function(x, y) {
  t <- cor.test(x, y, method = "pearson")
  print(t)
  list(r = unname(t$estimate), t = unname(t$statistic), df = unname(t$parameter), p = t$p.value,
       ci = t$conf.int)
}
P <- "FoxKit/Tests/FoxCoreTests/PearsonInferenceTests.swift"
rel <- function(line, what, value, literal, tol) check(paste0(P, ":", line), what, value, literal, tol, "rel")
abs_ <- function(line, what, value, literal, tol) check(paste0(P, ":", line), what, value, literal, tol)

## ---------------------------------------------------------------------------------------
section("Ten pairs, strong positive r (PearsonInferenceFixture.tenX / tenY)")
a <- ct(c(1.2, 2.3, 2.9, 4.1, 5.0, 6.2, 7.1, 7.9, 9.3, 10.4), c(2.1, 2.0, 3.8, 3.5, 5.9, 5.1, 7.7, 6.4, 9.9, 8.8))
abs_(37, "r", a$r, "0.94408502587967247", 1e-12)
rel(38, "t", a$t, "8.0990561732542705", 1e-10)
check(paste0(P, ":39"), "df (== 8)", a$df, "8.0", kind = "exact")
rel(40, "p", a$p, "3.9962066076536503e-05", 1e-9)
abs_(41, "95% CI low", a$ci[1], "0.77533240388964386", 1e-12)
abs_(42, "95% CI high", a$ci[2], "0.98701131073995552", 1e-12)
# The correlates CSV cells for the same r and n (fixed decimals).
check(paste0(P, ":129"), "CSV t (4 places)", as.numeric(sprintf("%.4f", a$t)), "8.0991", kind = "exact")
check(paste0(P, ":130"), "CSV df", a$df, "8", kind = "exact")
check(paste0(P, ":131"), "CSV CI low (4 places)", as.numeric(sprintf("%.4f", a$ci[1])), "0.7753", kind = "exact")
check(paste0(P, ":132"), "CSV CI high (4 places)", as.numeric(sprintf("%.4f", a$ci[2])), "0.9870", kind = "exact")

## ---------------------------------------------------------------------------------------
section("Three pairs: no conf.int (R returns none when n < 4)")
b <- ct(c(1, 2, 3), c(2, 1, 4))
abs_(52, "r", b$r, "0.65465367070797709", 1e-12)
rel(53, "t", b$t, "0.86602540378443849", 1e-10)
check(paste0(P, ":54"), "df (== 1)", b$df, "1.0", kind = "exact")
rel(55, "p", b$p, "0.54562894834299014", 1e-9)
check(paste0(P, ":56"), "conf.int is NULL (nil)", as.numeric(is.null(b$ci)), "1", kind = "exact")

## ---------------------------------------------------------------------------------------
section("Four pairs: the first n with an interval")
c4 <- ct(c(1, 2, 3, 4), c(1.5, 1.1, 3.9, 3.2))
rel(66, "t", c4$t, "1.65920990332999696", 1e-10)
check(paste0(P, ":67"), "df (== 2)", c4$df, "2.0", kind = "exact")
rel(68, "p", c4$p, "0.23894077964264079", 1e-9)
abs_(69, "95% CI low", c4$ci[1], "-0.74482789643294856", 1e-12)
abs_(70, "95% CI high", c4$ci[2], "0.99462998408631786", 1e-12)

## ---------------------------------------------------------------------------------------
section("Twelve pairs, negative r, interval crossing 0")
d <- ct(c(0.3, -1.2, 0.8, 2.2, -0.4, 1.1, 0.0, -2.1, 1.7, 0.5, -0.9, 2.6),
        c(1.0, 0.4, -0.3, 0.2, 1.4, -0.8, 0.9, 0.1, -1.1, 0.6, 0.3, -0.5))
abs_(77, "r", d$r, "-0.48288706143251869", 1e-12)
rel(78, "t", d$t, "-1.74380865520903416", 1e-10)
check(paste0(P, ":79"), "df (== 10)", d$df, "10.0", kind = "exact")
rel(80, "p", d$p, "0.11179452686589347", 1e-9)
abs_(81, "95% CI low", d$ci[1], "-0.82747171808989950", 1e-12)
abs_(82, "95% CI high", d$ci[2], "0.12590716650152520", 1e-12)

## ---------------------------------------------------------------------------------------
section("A perfect line (shown, not pinned: R's own r rounds to 1 - 2e-16 here)")
e <- ct(c(1, 2, 3, 4, 5), c(2, 4, 6, 8, 10))
show("r, t, p, CI", c(e$r, e$t, e$p, e$ci))

report()
