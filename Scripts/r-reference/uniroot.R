# R reference for FoxCore's Brent / ZEROIN root finder (RNABrowser-h1o6, stage 2):
# FoxRootFinding.zeroin. Pinned by FoxKit/Tests/FoxCoreTests/FoxRootFindingTests.swift.
#
# Run (pinned container, repo root mounted at /work):
#   docker run --rm --platform linux/amd64 -v "$PWD":/work -w /work rocker/r-ver:4.6.1 \
#     Rscript Scripts/r-reference/uniroot.R > Scripts/r-reference/uniroot.out.txt
#
# uniroot() is called with maxiter = 1000 and each tolerance in turn; the root and the
# iteration count are printed with %.17g.
source("Scripts/r-reference/_common.R")
set_meta(method = "uniroot", r_call = "stats::uniroot(f, interval, tol = ..., maxiter = 1000)")
fmt <- function(v) sprintf("%.17g", v)

U_FILE <- "FoxKit/Tests/FoxCoreTests/FoxRootFindingTests.swift"
swift_text <- paste(read_pinned_source(U_FILE, "uniroot"), collapse = "\n")
extract_roots <- function(var_name) {
  pat <- paste0("static let ", var_name, "Roots: \\[Double\\] = \\[([^\\]]+)\\]")
  caps <- regmatches(swift_text, regexec(pat, swift_text, perl = TRUE))[[1]]
  stopifnot(length(caps) == 2)
  toks <- trimws(strsplit(caps[2], ",")[[1]])
  toks <- toks[nzchar(toks)]
  stopifnot(length(toks) == 6)
  c(eps4 = toks[2], tol4 = toks[4], tol10 = toks[6])
}

fs <- list(
  cubic = list(f = function(x) x^3 - 2 * x - 5, lo = 2, hi = 3, libm = FALSE),
  cosine = list(f = function(x) cos(x) - x, lo = -pi, hi = pi, libm = TRUE),
  exponential = list(f = function(x) exp(x) - 10, lo = 0, hi = 5, libm = TRUE),
  tripleRoot = list(f = function(x) (x - 1/3)^3, lo = 0, hi = 1, libm = FALSE),
  normalQuantile = list(f = function(x) pnorm(x) - 0.975, lo = -10, hi = 10, libm = TRUE),
  arctangent = list(f = function(x) atan(x) - 0.3, lo = -3, hi = 7, libm = TRUE),
  oddCubic = list(f = function(x) x * (x^2 - 1) + 0.5, lo = -2, hi = 2, libm = FALSE),
  signedSqrt = list(f = function(x) sign(x - 0.123456) * sqrt(abs(x - 0.123456)), lo = -1, hi = 4, libm = FALSE)
)
tols <- c(eps4 = .Machine$double.eps^0.25, tol4 = 1e-4, tol10 = 1e-10)
cat("# uniroot: function tolerance root iterations\n")
for (name in names(fs)) {
  pinned <- extract_roots(name)
  for (tn in names(tols)) {
    r <- uniroot(fs[[name]]$f, c(fs[[name]]$lo, fs[[name]]$hi), tol = tols[[tn]], maxiter = 1000)
    cat(sprintf("uniroot %s %s %s %d\n", name, fmt(tols[[tn]]), fmt(r$root), r$iter))
    if (fs[[name]]$libm) {
      check(U_FILE, sprintf("uniroot %s %s", name, tn), r$root, pinned[[tn]], tol = 4 * .Machine$double.eps, kind = "rel")
    } else {
      check(U_FILE, sprintf("uniroot %s %s", name, tn), r$root, pinned[[tn]], tol = 1e-15, kind = "rel")
    }
  }
}
report()
