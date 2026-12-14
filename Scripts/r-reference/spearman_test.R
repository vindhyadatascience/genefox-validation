# R reference for FoxCore's Spearman test:
#   CorrelationStats.spearmanTest(x:y:)  (FoxKit/Sources/FoxCore/Statistics/SpearmanTest.swift)
# Pinned by FoxKit/Tests/FoxCoreTests/RAgreementSpearmanPValueTests.swift.  (RNABrowser-327)
#
# Run (pinned container, repo root mounted at /work):
#   docker run --rm --platform linux/amd64 -v "$PWD":/work -w /work rocker/r-ver:4.6.1 \
#     Rscript Scripts/r-reference/spearman_test.R > Scripts/r-reference/spearman_test.out.txt
#
# Every p is cor.test(x, y, method = "spearman") with R's defaults (two.sided, exact = NULL,
# continuity = FALSE). The "method" column restates cor.test.default's own branch choice
# (stats:::cor.test.default, R 4.6.1):
#   ties (min(length(unique(x)), length(unique(y))) < n)  -> asymptotic t, df = n - 2
#   no ties, n <= 1290, n <= 9   -> C_pRho (prho.c, AS 89), exact permutation count
#   no ties, n <= 1290, n >= 10  -> C_pRho (prho.c, AS 89), Edgeworth series
#   no ties, n >  1290           -> asymptotic t, df = n - 2
# Generated fixtures use y_i = (a * i) mod m with m prime > n, so y has no ties.

source("Scripts/r-reference/_common.R")
set_meta(method = "spearman_test", r_call = "cor.test(x, y, method = 'spearman')")
f <- function(x) format(x, digits = 17)

S_FILE <- "FoxKit/Tests/FoxCoreTests/RAgreementSpearmanPValueTests.swift"
swift_text <- paste(read_pinned_source(S_FILE, "spearman_test"), collapse = "\n")

compare_pinned <- function(label, n, rho, q, pval, method, ties) {
  pat <- paste0('(?s)check\\("', gsub("\\+", "\\\\+", label), '",.*?rho:\\s*([^,\\s]+),\\s*s:\\s*([^,\\s]+),\\s*p:\\s*([^,\\s]+),\\s*method:\\s*SpearmanTestMethod\\.([A-Za-z]+),\\s*ties:\\s*(true|false)')
  m <- regexec(pat, swift_text, perl = TRUE)
  caps <- regmatches(swift_text, m)[[1]]
  if (length(caps) != 6) return(invisible(NULL))
  rho_lit <- caps[2]; s_lit <- caps[3]; p_lit <- caps[4]; m_lit <- caps[5]; t_lit <- caps[6]
  check(S_FILE, paste(label, "rho"), rho, rho_lit, tol = 1e-13)
  check(S_FILE, paste(label, "S"), q, s_lit, tol = 1e-13 * (n^3 - n) / 6)
  if (method == "exact") {
    check(S_FILE, paste(label, "p"), pval, p_lit, tol = 1e-15)
  } else if (as.numeric(p_lit) == 0) {
    check(S_FILE, paste(label, "p"), pval, p_lit, kind = "exact")
  } else if (method == "edgeworth") {
    check(S_FILE, paste(label, "p"), pval, p_lit, tol = 1e-12, kind = "rel")
  } else {
    check(S_FILE, paste(label, "p"), pval, p_lit, tol = 1e-10, kind = "rel")
  }
  check_text(S_FILE, paste(label, "method"), method, m_lit)
  check_text(S_FILE, paste(label, "ties"), tolower(as.character(ties)), t_lit)
}

fixture <- function(label, x, y) {
  n <- length(x)
  ties <- min(length(unique(x)), length(unique(y))) < n
  ct <- suppressWarnings(cor.test(x, y, method = "spearman"))
  method <- if (ties || n > 1290) "asymptoticT" else if (n <= 9) "exact" else "edgeworth"
  q <- unname(ct$statistic)
  rho <- unname(ct$estimate)
  cat("## ", label, " n = ", n, " ties = ", ties, " method = ", method, "\n", sep = "")
  cat("rho = ", f(rho), "\n", sep = "")
  cat("S = ", f(q), "  round(S) = ", f(round(q)), "  mean S = ", f((n^3 - n) / 6), "\n", sep = "")
  cat("p = ", f(ct$p.value), "\n\n", sep = "")
  compare_pinned(label, n, rho, q, ct$p.value, method, ties)
}
gen <- function(n, a, m) (a * seq_len(n)) %% m

# Exact enumeration (n <= 9, no ties)
fixture("n3", c(1, 2, 3), c(1, 3, 2))
fixture("n4", c(1, 2, 3, 4), c(2, 1, 4, 3))
fixture("n4_rho0", c(1, 2, 3, 4), c(2, 4, 1, 3))
fixture("n5_rho+1", c(0.5, 1.5, 2.25, 3.0, 9.0), c(10, 20, 30, 40, 50))
fixture("n6_rho-1", c(1, 2, 3, 4, 5, 6), c(6.5, 5.5, 4.5, 3.5, 2.5, 1.5))
fixture("n7", c(1.2, 3.4, 2.2, 5.1, 4.4, 6.0, 7.7), c(2.0, 2.9, 1.5, 4.8, 5.5, 4.1, 6.3))
fixture("n8_negative", c(3, 1, 4, 1.5, 5, 9, 2, 6), c(5, 8, 2, 7, 3, 1, 6, 4))
fixture("n9", c(9.1, 2.3, 5.5, 7.7, 1.0, 3.3, 8.8, 6.6, 4.4), c(8.0, 3.0, 4.0, 9.0, 2.0, 1.0, 7.0, 5.0, 6.0))
# Edgeworth (10 <= n <= 1290, no ties)
x1 <- c(1.5, 2.25, 3.0, 4.75, 5.5, 6.0, 7.25, 8.5, 9.0, 10.75)
fixture("n10_x1y1_clamped", x1, c(2.1, 1.9, 3.7, 4.4, 4.0, 6.8, 6.1, 8.9, 7.7, 10.2))
fixture("n10_x1y2", x1, c(5.0, 3.2, 6.1, 2.8, 7.4, 4.9, 3.3, 6.6, 5.2, 4.1))
fixture("n10_rho-1", 1:10, 10:1)
fixture("n12", 1:12, c(2, 4, 1, 3, 6, 8, 5, 7, 10, 12, 9, 11))
fixture("n12_b", 1:12, c(5, 1, 9, 2, 7, 3, 11, 4, 12, 6, 10, 8))
fixture("n15", 1:15, gen(15, 4, 17))
fixture("n20", 1:20, gen(20, 11, 23))
fixture("n20_rho-1", 1:20, gen(20, 22, 23))
fixture("n30", 1:30, gen(30, 7, 31))
fixture("n30_negative", 1:30, gen(30, 30, 31))
fixture("n200", 1:200, gen(200, 3, 211))
fixture("n1290_boundary_clamped", 1:1290, gen(1290, 2, 1291))
fixture("n1290_boundary", 1:1290, gen(1290, 10, 1291))
# Asymptotic t: no ties but n > 1290
fixture("n1291_above_boundary", 1:1291, gen(1291, 10, 1297))
# Asymptotic t: ties
fixture("n10_ties_x3y3", c(0, 0, 0, 1.5, 2, 2, 3.5, 4, 5, 6),
        c(0.2, 0, 1.1, 0, 2.4, 1.9, 3.3, 2.0, 4.8, 4.1))
fixture("n5_ties_rho+1", c(1, 1, 2, 3, 4), c(1, 1, 2, 3, 4))
fixture("n6_ties_y_only", c(1, 2, 3, 4, 5, 6), c(1, 3, 3, 2, 6, 5))
fixture("n50_ties", 1:50, gen(50, 7, 53) %/% 3)

# For the record: R accepts n = 2 (it stops only for n < 2); FoxCore refuses n < 3.
fixture("n2_record_only", c(1, 2), c(1, 2))

report()
