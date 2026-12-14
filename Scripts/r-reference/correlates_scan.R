# Genome-wide correlates scan vs stats::cor.test and p.adjust (RNABrowser-327.14).
#
# R calls, one per non-seed feature, then one over the tested family:
#   cor.test(seed, gene, method = "pearson")   # alternative = "two.sided", conf.level = 0.95
#     cor.test drops incomplete pairs itself, so n = complete pairs and parameter df = n - 2;
#     statistic t = sqrt(df) r / sqrt(1 - r^2); p.value = 2 * min(pt(t, df), pt(t, df, lower = FALSE));
#     conf.int = tanh(atanh(r) -/+ qnorm(0.975) / sqrt(n - 3)) (only when n > 3).
#   p.adjust(p, method = "BH") over every feature GeneFox tested.
# GeneFox: GeneCorrelation.geoComputation (the resident twin of curatedComputation; same Pearson,
#   p, BH and ranking at the same floor), then CuratedCorrelationDraft.csvRows through
#   GeneCorrelationExportRows.
#
# Since RNABrowser-4z82.7 the exported reproduction script's own cor.test-from-r lines are
# copied below and checked against cor.test on the raw values (the last section).
#
# Two departures from cor.test, both stated in ReportFigureMetadata.correlatedGeneScanMethod:
#   - the family floor: GeneFox tests a feature only with >= 5 complete pairs (GEO / curated;
#     10 for TCGA). FOUR below has 4 pairs: cor.test answers (shown), GeneFox leaves it out of
#     the family, so the BH below runs over the four tested features only;
#   - a p below 1e-300 is reported as 1e-300 (not exercised here).
# A feature with no variance (FLAT) gets NA from cor.test and is not tested by GeneFox either.
#
# Run (from the repo root):
#   docker run --rm --platform linux/amd64 -v "$PWD":/work:ro -w /work rocker/r-ver:4.6.1 \
#     Rscript Scripts/r-reference/correlates_scan.R
source("Scripts/r-reference/_common.R")

P <- "FoxKit/Tests/FoxCoreTests/CorrelatesCompletenessTests.swift"
abs_ <- function(line, what, value, literal, tol) check(paste0(P, ":", line), what, value, literal, tol)
rel <- function(line, what, value, literal, tol) check(paste0(P, ":", line), what, value, literal, tol, "rel")
exact <- function(line, what, value, literal) check(paste0(P, ":", line), what, value, literal, kind = "exact")

# CorrelatesScanFixture, verbatim (NA where the Swift fixture has Float.nan).
seed <- c(0.5, 1.25, 2.0, 2.75, 3.5, 3.25, 4.75, 5.5, 6.0, 7.25, 7.5, 8.75)
genes <- list(
  UP   = c(1.0, 1.5, 2.75, 2.5, 4.25, 3.75, 5.0, 6.25, 5.75, 7.0, 8.5, 8.0),
  DOWN = c(9.0, 8.25, NA, 7.0, 6.75, 6.0, NA, 4.5, 4.25, 2.5, 2.75, 1.0),
  WEAK = c(3.0, 1.0, 4.0, 1.5, 5.0, 2.25, 6.5, 2.0, 3.5, 5.75, 0.75, 4.5),
  FIVE = c(NA, 2.0, NA, 3.5, NA, 2.5, NA, 4.0, NA, NA, NA, 6.25),
  FOUR = c(1.0, NA, NA, 2.0, NA, NA, 3.0, NA, NA, 4.5, NA, NA),
  FLAT = rep(3.0, 12)
)

ct <- function(name) {
  y <- genes[[name]]
  n <- sum(complete.cases(seed, y))
  t <- suppressWarnings(cor.test(seed, y, method = "pearson"))
  list(r = unname(t$estimate), n = n, t = unname(t$statistic), df = unname(t$parameter),
       p = t$p.value, ci = t$conf.int)
}

## ---------------------------------------------------------------------------------------
section("cor.test for every feature (FOUR and FLAT shown, not tested by GeneFox)")
res <- lapply(names(genes), ct)
names(res) <- names(genes)
for (k in names(res)) {
  x <- res[[k]]
  show(paste(k, "r, n, t, df, p, CI"), c(x$r, x$n, x$t, x$df, x$p, x$ci))
}

tested <- c("UP", "DOWN", "WEAK", "FIVE")   # >= 5 complete pairs and non-zero variance
p <- vapply(tested, function(k) res[[k]]$p, numeric(1))
q <- p.adjust(p, method = "BH")
show("BH q (UP, DOWN, WEAK, FIVE)", q)
show("rank by |r|", tested[order(-abs(vapply(tested, function(k) res[[k]]$r, numeric(1))))])

section("The scan: r, n, p and BH q per tested feature")
abs_(76, "UP r", res$UP$r, "0.97959297569480019", 1e-12)
exact(77, "UP n (== 12)", res$UP$n, "12")
rel(78, "UP p", p[["UP"]], "2.6935199653943346e-08", 1e-9)
rel(79, "UP q", q[["UP"]], "5.3870399307886692e-08", 1e-9)
abs_(81, "DOWN r", res$DOWN$r, "-0.99306865410865652", 1e-12)
exact(82, "DOWN n (== 10)", res$DOWN$n, "10")
rel(83, "DOWN p", p[["DOWN"]], "1.0014550315395859e-08", 1e-9)
rel(84, "DOWN q", q[["DOWN"]], "4.0058201261583436e-08", 1e-9)
abs_(86, "WEAK r", res$WEAK$r, "0.25088014771153427", 1e-12)
exact(87, "WEAK n (== 12)", res$WEAK$n, "12")
rel(88, "WEAK p", p[["WEAK"]], "0.43156443008093626", 1e-9)
rel(89, "WEAK q", q[["WEAK"]], "0.43156443008093626", 1e-9)
abs_(91, "FIVE r", res$FIVE$r, "0.95614749288393652", 1e-12)
exact(92, "FIVE n (== 5)", res$FIVE$n, "5")
rel(93, "FIVE p", p[["FIVE"]], "0.01095085352642422", 1e-9)
rel(94, "FIVE q", q[["FIVE"]], "0.014601138035232293", 1e-9)

## ---------------------------------------------------------------------------------------
section("The CSV cells (r, t, CI to 4 places; p and q to 6 significant digits)")
f4 <- function(x) as.numeric(sprintf("%.4f", x))
s6 <- function(x) signif(x, 6)
exact(118, "DOWN pearson_r", f4(res$DOWN$r), "-0.9931")
exact(119, "DOWN p_value", s6(p[["DOWN"]]), "1.00146e-8")
exact(120, "DOWN q_value", s6(q[["DOWN"]]), "4.00582e-8")
exact(121, "DOWN n", res$DOWN$n, "10")
exact(122, "DOWN t_statistic", f4(res$DOWN$t), "-23.8976")
exact(123, "DOWN df", res$DOWN$df, "8")
exact(124, "DOWN ci95_low", f4(res$DOWN$ci[1]), "-0.9984")
exact(125, "DOWN ci95_high", f4(res$DOWN$ci[2]), "-0.9699")
exact(131, "FIVE pearson_r", f4(res$FIVE$r), "0.9561")
exact(132, "FIVE p_value", s6(p[["FIVE"]]), "0.0109509")
exact(133, "FIVE q_value", s6(q[["FIVE"]]), "0.0146011")
exact(134, "FIVE n", res$FIVE$n, "5")
exact(135, "FIVE t_statistic", f4(res$FIVE$t), "5.6544")
exact(136, "FIVE df", res$FIVE$df, "3")
exact(137, "FIVE ci95_low", f4(res$FIVE$ci[1]), "0.4723")
exact(138, "FIVE ci95_high", f4(res$FIVE$ci[2]), "0.9972")
exact(141, "WEAK p_value", s6(p[["WEAK"]]), "0.431564")
exact(142, "WEAK q_value", s6(q[["WEAK"]]), "0.431564")
exact(143, "WEAK t_statistic", f4(res$WEAK$t), "0.8196")
exact(144, "WEAK ci95_low", f4(res$WEAK$ci[1]), "-0.3774")
exact(145, "WEAK ci95_high", f4(res$WEAK$ci[2]), "0.7210")
exact(156, "DOWN on-screen r (3 places)", as.numeric(sprintf("%.3f", res$DOWN$r)), "-0.993")

## ---------------------------------------------------------------------------------------
section("The reproduction script's cor.test-from-r (RNABrowser-4z82.7), copied VERBATIM")
# CorrelationScriptEmitter.corTestFromRLines and .perRowTestLines, pinned line for line by
# CorrelationReproductionTests.pinnedLines. The scan keeps no raw values, so the exported
# script tests each row from r and n; here the same lines run on cor.test's own r and n, and
# must give exactly what cor.test gives on the raw values.
genefox_cor_test_from_r <- function(r, n, conf_level = 0.95) {
  df <- n - 2
  t_stat <- sqrt(df) * r / sqrt(1 - r^2)
  p <- 2 * min(pt(t_stat, df), pt(t_stat, df, lower.tail = FALSE))
  ci <- c(NA_real_, NA_real_)
  if (n > 3) {
    z <- atanh(r)
    sigma <- 1 / sqrt(n - 3)
    ci <- tanh(z + c(-1, 1) * sigma * qnorm((1 + conf_level) / 2))
  }
  c(t_statistic = t_stat, df = df, p_value = p,
    pearson_r_ci95_low = ci[1], pearson_r_ci95_high = ci[2])
}
gene <- tested
r <- vapply(tested, function(k) res[[k]]$r, numeric(1))
n <- vapply(tested, function(k) res[[k]]$n, numeric(1))
genefox_na_test <- c(t_statistic = NA_real_, df = NA_real_, p_value = NA_real_,
  pearson_r_ci95_low = NA_real_, pearson_r_ci95_high = NA_real_)
tests <- t(vapply(seq_along(r), function(i) {
  tryCatch(
    genefox_cor_test_from_r(r[i], n[i]),
    error = function(error) {
      message("cor.test statistic unavailable for ", gene[i], ": ",
        conditionMessage(error))
      genefox_na_test
    }
  )
}, genefox_na_test))
rownames(tests) <- tested
for (k in tested) {
  x <- res[[k]]
  d <- max(abs(c(tests[k, "t_statistic"] - x$t, tests[k, "df"] - x$df,
                 tests[k, "p_value"] - x$p,
                 tests[k, "pearson_r_ci95_low"] - x$ci[1],
                 tests[k, "pearson_r_ci95_high"] - x$ci[2])) /
           pmax(1, abs(c(x$t, x$df, x$p, x$ci))))
  show(paste(k, "largest relative |script - cor.test|"), d)
  check(paste0("Scripts/r-reference/correlates_scan.R (", k, ")"),
        paste(k, "script vs cor.test, rel max1"), d, "0", 1e-14)
}
show("script q vs p.adjust(cor.test p)",
     max(abs(p.adjust(pmax(tests[, "p_value"], 1e-300), "BH") - q[tested]) / q[tested]))
# The emitted function's t, df and CI against the literals GeneFox's pearsonTest is held to.
R2 <- "FoxKit/Tests/FoxCoreTests/CorrelationReproductionTests.swift"
rel2 <- function(line, what, value, literal, tol) check(paste0(R2, ":", line), what, value, literal, tol, "rel")
abs2 <- function(line, what, value, literal, tol) check(paste0(R2, ":", line), what, value, literal, tol)
rel2(52, "DOWN t (script)", tests["DOWN", "t_statistic"], "-23.897603540068474", 1e-10)
check(paste0(R2, ":53"), "DOWN df (== 8)", tests["DOWN", "df"], "8.0", kind = "exact")
abs2(54, "DOWN CI low (script)", tests["DOWN", "pearson_r_ci95_low"], "-0.99842044667528418", 1e-12)
abs2(55, "DOWN CI high (script)", tests["DOWN", "pearson_r_ci95_high"], "-0.96985758619758744", 1e-12)
rel2(57, "FIVE t (script)", tests["FIVE", "t_statistic"], "5.6544127283021934", 1e-10)
check(paste0(R2, ":58"), "FIVE df (== 3)", tests["FIVE", "df"], "3.0", kind = "exact")
abs2(59, "FIVE CI low (script)", tests["FIVE", "pearson_r_ci95_low"], "0.47231537144836261", 1e-12)
abs2(60, "FIVE CI high (script)", tests["FIVE", "pearson_r_ci95_high"], "0.99719951329544709", 1e-12)
rel2(62, "UP t (script)", tests["UP", "t_statistic"], "15.412314742499886", 1e-10)
abs2(63, "UP CI low (script)", tests["UP", "pearson_r_ci95_low"], "0.92663792964641156", 1e-12)
abs2(64, "UP CI high (script)", tests["UP", "pearson_r_ci95_high"], "0.99443383961084564", 1e-12)
abs2(54, "DOWN CI low (cor.test)", res$DOWN$ci[1], "-0.99842044667528418", 1e-12)
abs2(59, "FIVE CI low (cor.test)", res$FIVE$ci[1], "0.47231537144836261", 1e-12)

report()
