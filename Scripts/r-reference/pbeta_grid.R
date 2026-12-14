# R reference for FoxCore's regularized incomplete beta and the Student t / F tails
# (RNABrowser-h1o6, stage 2): FoxGammaBeta.incompleteBeta, studentTCDF, fCDF.
# Pinned by FoxKit/Tests/FoxCoreTests/IncompleteBetaRGridTests.swift.
#
# Run (pinned container, repo root mounted at /work):
#   docker run --rm --platform linux/amd64 -v "$PWD":/work -w /work rocker/r-ver:4.6.1 \
#     Rscript Scripts/r-reference/pbeta_grid.R > Scripts/r-reference/pbeta_grid.out.txt
#
# Every value is printed with %.17g. Both tails are printed because the tests compare each
# tail on its own: lower = pbeta(x, a, b), upper = pbeta(x, a, b, lower.tail = FALSE).
source("Scripts/r-reference/_common.R")
set_meta(method = "pbeta_grid", r_call = "pbeta() + pt() + pf() + pchisq()")
set.seed(20261013)

fmt <- function(v) sprintf("%.17g", v)

B_FILE <- "FoxKit/Tests/FoxCoreTests/IncompleteBetaRGridTests.swift"
swift_text <- paste(read_pinned_source(B_FILE, "pbeta_grid"), collapse = "\n")
extract_array <- function(var_name) {
  pat <- paste0("static let ", var_name, ": \\[Double\\] = \\[([^\\]]+)\\]")
  caps <- regmatches(swift_text, regexec(pat, swift_text, perl = TRUE))[[1]]
  stopifnot(length(caps) == 2)
  m <- gregexpr("-?[0-9]+\\.[0-9]+(?:[eE][+-]?[0-9]+)?", caps[2], perl = TRUE)
  regmatches(caps[2], m)[[1]]
}

beta_lits <- extract_array("betaRows")
cat("# pbeta: x a b lower upper\n")
n <- 60
a <- exp(runif(n, log(0.1), log(1e5)))
b <- exp(runif(n, log(0.1), log(1e5)))
mu <- a / (a + b)
sd <- sqrt(a * b / ((a + b)^2 * (a + b + 1)))
x <- pmin(pmax(mu + runif(n, -3, 3) * sd, 1e-6), 1 - 1e-6)
stopifnot(length(beta_lits) == n * 5L)
for (i in seq_len(n)) {
  lo <- pbeta(x[i], a[i], b[i])
  hi <- pbeta(x[i], a[i], b[i], lower.tail = FALSE)
  cat(sprintf("pbeta %s %s %s %s %s\n", fmt(x[i]), fmt(a[i]), fmt(b[i]), fmt(lo), fmt(hi)))
  off <- (i - 1L) * 5L
  check(B_FILE, sprintf("pbeta[%d] lower", i), lo, beta_lits[off + 4L], tol = 1e-12, kind = "rel")
  check(B_FILE, sprintf("pbeta[%d] upper", i), hi, beta_lits[off + 5L], tol = 1e-12, kind = "rel")
}

t_lits <- extract_array("tRows")
cat("# pt: t df lower upper\n")
tdf <- c(1, 2.5, 3, 7, 30, 1000, 1e5, 1e7)
tt <- c(-29.3, -4, -2, -0.5, 0.25, 1.5, 2.5, 4, 9)
ti <- 0L
for (d in tdf) for (t in tt) {
  ti <- ti + 1L
  lo <- pt(t, d)
  hi <- pt(t, d, lower.tail = FALSE)
  cat(sprintf("pt %s %s %s %s\n", fmt(t), fmt(d), fmt(lo), fmt(hi)))
  off <- (ti - 1L) * 4L
  check(B_FILE, sprintf("pt(t=%g,df=%g) lower", t, d), lo, t_lits[off + 3L], tol = 1e-12, kind = "rel")
  check(B_FILE, sprintf("pt(t=%g,df=%g) upper", t, d), hi, t_lits[off + 4L], tol = 1e-12, kind = "rel")
}

f_lits <- extract_array("fRows")
cat("# pf: f d1 d2 lower upper\n")
fd <- data.frame(d1 = c(1, 3, 3, 10, 1000, 2, 5),
                 d2 = c(14, 14, 1e6, 50, 1e6, 3, 1e4))
ff <- c(0.05, 0.5, 2, 20, 1e3)
fi <- 0L
for (k in seq_len(nrow(fd))) for (f in ff) {
  fi <- fi + 1L
  lo <- pf(f, fd$d1[k], fd$d2[k])
  hi <- pf(f, fd$d1[k], fd$d2[k], lower.tail = FALSE)
  cat(sprintf("pf %s %s %s %s %s\n", fmt(f), fmt(fd$d1[k]), fmt(fd$d2[k]), fmt(lo), fmt(hi)))
  off <- (fi - 1L) * 5L
  check(B_FILE, sprintf("pf(%g,%g,%g) lower", f, fd$d1[k], fd$d2[k]), lo, f_lits[off + 4L], tol = 1e-12, kind = "rel")
  check(B_FILE, sprintf("pf(%g,%g,%g) upper", f, fd$d1[k], fd$d2[k]), hi, f_lits[off + 5L], tol = 1e-12, kind = "rel")
}

# The F limit with an infinite denominator df is the chi-square tail: pf(f, d1, Inf) = pchisq(d1 f, d1).
chi_lits <- extract_array("chiSquareRows")
cat("# pchisq: x df upper\n")
ci <- 0L
for (d in c(1, 3, 10, 50)) for (x in c(0.5, 2, 10, 60, 200)) {
  ci <- ci + 1L
  hi <- pchisq(x, d, lower.tail = FALSE)
  cat(sprintf("pchisq %s %s %s\n", fmt(x), fmt(d), fmt(hi)))
  off <- (ci - 1L) * 3L
  check(B_FILE, sprintf("pchisq(%g,%g) upper", x, d), hi, chi_lits[off + 3L], tol = 1e-12, kind = "rel")
}

finf_lits <- extract_array("fInfinityRows")
cat("# pfinf: f d1 lower upper\n")
ii <- 0L
for (d1 in c(1, 3, 10)) for (f in ff) {
  ii <- ii + 1L
  lo <- pf(f, d1, Inf)
  hi <- pf(f, d1, Inf, lower.tail = FALSE)
  cat(sprintf("pfinf %s %s %s %s\n", fmt(f), fmt(d1), fmt(lo), fmt(hi)))
  off <- (ii - 1L) * 4L
  check(B_FILE, sprintf("pf(%g,%g,Inf) lower", f, d1), lo, finf_lits[off + 3L], tol = 1e-12, kind = "rel")
  if (as.numeric(finf_lits[off + 4L]) == 0) {
    check(B_FILE, sprintf("pf(%g,%g,Inf) upper", f, d1), hi, finf_lits[off + 4L], tol = 1e-300)
  } else {
    check(B_FILE, sprintf("pf(%g,%g,Inf) upper", f, d1), hi, finf_lits[off + 4L], tol = 1e-12, kind = "rel")
  }
}

report()
