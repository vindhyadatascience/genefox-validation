# R reference for FoxCore's studentized range distribution and Tukey HSD (RNABrowser-gfra,
# re-pinned under RNABrowser-h1o6): StudentizedRange.ptukey, StudentizedRange.lgammafn and
# ParametricTests.tukeyHSD (stats::TukeyHSD on aov), behind the Tukey HSD significance brackets.
# R is run as a black box; its printed values are the oracle.
# Pinned by FoxKit/Tests/FoxCoreTests/StudentizedRangeRAgreementTests.swift (and the Tukey p in
# BracketMethodTests.swift, the same values). FoxCore's ptukey is pinned to true values
# elsewhere (StudentizedRangeTruthTests); R's ptukey is accurate to about 1e-9 for df >= 3 and
# 1e-4 at df = 2, so the Swift tests compare GeneFox with these literals at 1e-8 (1e-4 below
# df = 3). This script checks R against its own literals at 1e-12.
#
# Run (pinned container, repo root mounted read-only; base stats only, nothing installed):
#   docker run --rm --platform linux/amd64 -v "$PWD":/work:ro -w /work rocker/r-ver:4.6.1 \
#     Rscript Scripts/r-reference/tukey_hsd.R > Scripts/r-reference/tukey_hsd.out.txt
#
# The literals were printed to 17 digits by R 4.6.1 on aarch64 macOS (CRAN build). The x86_64
# container's R differs from it by up to 4.5e-13 in p (at df = 25000), so here R is compared
# with its own literals to an absolute 1e-12. The grid is read from the Swift test file itself,
# between its R-GRID markers, so the rows compared here are exactly the rows the test pins.

source("Scripts/r-reference/_common.R")
test_file <- "FoxKit/Tests/FoxCoreTests/StudentizedRangeRAgreementTests.swift"
test_lines <- read_pinned_source(test_file, "tukey_hsd")
line_of <- function(literal) {
  hit <- grep(literal, test_lines, fixed = TRUE)
  paste0(test_file, ":", if (length(hit)) hit[1] else "?")
}

# ptukey over the grid: "q nmeans df nranges lower upper" per row.
begin <- grep("// R-GRID BEGIN", test_lines, fixed = TRUE)
end <- grep("// R-GRID END", test_lines, fixed = TRUE)
rows <- test_lines[(begin + 1):(end - 1)]
cat("## ptukey grid: ", length(rows), " rows\n", sep = "")
for (k in seq_along(rows)) {
  text <- gsub('^ *"|",? *$', "", rows[k])
  fields <- strsplit(text, " ", fixed = TRUE)[[1]]
  v <- as.numeric(fields)
  where <- paste0(test_file, ":", begin + k)
  call <- sprintf("ptukey(%s, %s, %s, %s)", fields[1], fields[2], fields[3], fields[4])
  check(where, call, ptukey(v[1], v[2], v[3], v[4]), fields[5], 1e-12, "abs")
  check(where, paste0(call, " upper"), ptukey(v[1], v[2], v[3], v[4], lower.tail = FALSE),
        fields[6], 1e-12, "abs")
}

# ptukey's early returns.
cat("## ptukey edges\n")
cat("ptukey(NaN, 3, 10) = ", ptukey(NaN, 3, 10), "\n", sep = "")
cat("ptukey(0, 3, 10) = ", ptukey(0, 3, 10), "; upper(-1) = ", ptukey(-1, 3, 10, lower.tail = FALSE), "\n", sep = "")
cat("ptukey(2, 3, 1.5) = ", suppressWarnings(ptukey(2, 3, 1.5)), "; ptukey(2, 1, 10) = ",
    suppressWarnings(ptukey(2, 1, 10)), "; ptukey(2, 3, 10, 0.5) = ", suppressWarnings(ptukey(2, 3, 10, 0.5)), "\n", sep = "")
cat("ptukey(Inf, 3, 10) = ", ptukey(Inf, 3, 10), "; upper = ", ptukey(Inf, 3, 10, lower.tail = FALSE), "\n\n", sep = "")

# lgamma at each branch lgammafn takes for x > 0.
lg <- list(c("1.0", "0.0"), c("1.5", "-0.12078223763524518"), c("2.5", "0.28468287047291918"),
           c("7.3", "7.1478925230222492"), c("10.0", "12.801827480081469"),
           c("10.5", "13.940625219403763"), c("123.4", "469.33609744219063"),
           c("12500.0", "105414.75124436813"), c("5e6", "72124735.558456168"),
           c("1e18", "4.044653167389282304e19"), c("0.25", "1.2880225246980774"),
           c("1e-310", "713.80137882815416"))
for (p in lg) check(line_of(p[2]), paste0("lgamma(", p[1], ")"), lgamma(as.numeric(p[1])), p[2], 1e-14, "relmax1")

# TukeyHSD(aov(x ~ g))$g: diff and p adj, rows in R's order (B-A, C-A, ..., C-B, ...).
fixtures <- list(
  two = list(c(5.1, 4.9, 6.2, 5.8, 6.0, 5.5, 5.3), c(6.8, 7.1, 6.4, 7.9, 6.6, 7.3)),
  three = list(c(1, 2, 3, 4, 5, 6, 7, 8), c(1.5, 2.5, 3.5, 4.5, 5.5, 6.5, 7.5, 8.5),
               c(11, 12, 13, 14, 15, 16, 17, 18)),
  four = list(c(1.2, 3.4, 2.2, 5.0, 2.2), c(4.1, 6.3, 5.0, 7.7, 6.3, 5.5), c(8.0, 9.1, 7.7, 10.2),
              c(2.2, 3.0, 4.1, 1.0, 6.0, 3.4)),
  five = list(c(10.1, 9.8, 11.2, 10.4), c(10.9, 11.5, 10.2, 11.8, 12.0, 11.1, 10.7), c(9.0, 9.4, 8.7),
              c(12.5, 13.1, 12.2, 12.9, 13.4), c(10.0, 10.6, 9.9, 10.3, 10.8, 10.1, 9.7, 10.5, 10.2)),
  six = list(c(3.2), c(4.8, 5.1, 4.4), c(2.9, 3.6, 3.1, 3.3, 2.7, 3.0), c(6.1, 5.7),
             c(3.9, 4.2, 4.0, 4.6, 3.8), c(7.4, 6.9, 7.8, 7.1))
)
literals <- list(
  two = list(mse = "0.25867965367965362", diff = c("1.473809523809523"), p = c("0.00029062687395720044")),
  three = list(mse = "6.0000000000000044",
               diff = c("0.49999999999999911", "9.9999999999999982", "9.5"),
               p = c("0.91260360421734776", "1.7325839873905124e-07", "3.9286884545575163e-07")),
  four = list(mse = "2.036862745098039",
              diff = c("3.0166666666666671", "5.9499999999999993", "0.48333333333333295",
                       "2.9333333333333318", "-2.5333333333333341", "-5.4666666666666659"),
              p = c("0.013483069191703168", "5.1104486462283383e-05", "0.9427117551896621",
                    "0.025301296659981376", "0.031571069472881796", "8.8155453920824023e-05")),
  five = list(mse = "0.24680227743271249",
              diff = c("0.7964285714285726", "-1.341666666666665", "2.4450000000000021", "-0.14166666666666394",
                       "-2.1380952380952376", "1.6485714285714295", "-0.93809523809523654",
                       "3.7866666666666671", "1.2000000000000011", "-2.586666666666666"),
              p = c("0.11229323009513459", "0.013763729804934566", "1.7110286160137989e-06", "0.98894132585036232",
                    "2.1137534886528364e-05", "8.1699039708671428e-05", "0.0084187261128638724",
                    "3.2393515647655136e-09", "0.01124436364652448", "2.6193252233852604e-08")),
  six = list(mse = "0.11244444444444425",
             diff = c("1.566666666666662", "-0.10000000000000409", "2.6999999999999957", "0.89999999999999503",
                      "4.0999999999999952", "-1.6666666666666661", "1.1333333333333337", "-0.66666666666666696",
                      "2.5333333333333332", "2.7999999999999998", "0.99999999999999911", "4.1999999999999993",
                      "-1.8000000000000007", "1.3999999999999995", "3.2000000000000002"),
             p = c("0.011047948488569381", "0.99973263376368404", "0.00010694179310166696", "0.20049366558555348",
                   "1.9528816397329507e-07", "5.0016083260828736e-05", "0.021319061450706611", "0.12798598535813055",
                   "7.3517190646299468e-07", "4.7511237410979845e-07", "0.0020697313602079381",
                   "6.7543415305237886e-11", "0.00014020786136303975", "0.0025179613504777709",
                   "5.3315363235384439e-09"))
)
for (nm in names(fixtures)) {
  g <- fixtures[[nm]]
  x <- unlist(g)
  grp <- factor(rep(LETTERS[seq_along(g)], lengths(g)))
  fit <- aov(x ~ grp)
  t <- TukeyHSD(fit)$grp
  mse <- sum(fit$residuals^2) / fit$df.residual
  cat("## TukeyHSD ", nm, ": df.residual = ", fit$df.residual, "; MSE = ", format(mse, digits = 17), "\n", sep = "")
  print(t, digits = 17)
  lit <- literals[[nm]]
  check(line_of(lit$mse), paste0(nm, " MSE"), mse, lit$mse, 1e-12, "relmax1")
  for (i in seq_len(nrow(t))) {
    check(line_of(lit$diff[i]), paste0(nm, " ", rownames(t)[i], " diff"), t[i, "diff"], lit$diff[i], 1e-12, "relmax1")
    check(line_of(lit$p[i]), paste0(nm, " ", rownames(t)[i], " p adj"), t[i, "p adj"], lit$p[i], 1e-12, "abs")
  }
}
# Two groups: TukeyHSD's p adj is the pooled t-test's to integration accuracy.
cat("\n## two groups: pooled t.test p = ",
    format(t.test(fixtures$two[[1]], fixtures$two[[2]], var.equal = TRUE)$p.value, digits = 17), "\n", sep = "")
# droplevels: an empty level left out gives the three-group result.
x <- unlist(fixtures$three)
grp <- factor(rep(c("A", "C", "D"), lengths(fixtures$three)), levels = c("A", "B", "C", "D", "E"))
cat("## three with empty levels B and E, after droplevels:\n")
print(TukeyHSD(aov(x ~ droplevels(grp)))[[1]], digits = 17)
# df.residual 1: ptukey is NaN.
cat("## df.residual 1: p adj = ", paste(suppressWarnings(TukeyHSD(aov(c(1, 2, 3, 4) ~ factor(c("A", "A", "B", "C"))))[[1]][, "p adj"]), collapse = ", "), "\n", sep = "")

report()
