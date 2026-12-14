# What R 4.6.1's wilcox.test(..., conf.int = TRUE) does when every value is tied
# (RNABrowser-327.8 follow-up), pinned against GeneFox's HodgesLehmann.
#
# Recorded behaviour (conf.level 0.95, correct = TRUE):
#   two-sample, exact path (both groups tied or each constant): a result -- the estimate,
#     a degenerate interval [d, d] (or (-Inf, Inf) at 3 v 3), conf.level 1.
#   two-sample, asymptotic path (exact = FALSE, or a group of 50+), both groups constant:
#     ERROR "missing value where TRUE/FALSE needed" (W(d) is 0/0 so `if (f.lower <= 0)`
#     meets NA), after the warning "cannot compute confidence interval when all observations
#     are tied". GeneFox: no estimate, no interval, "interval not formable: all values tied".
#   paired, exact path, every difference zero or every difference equal: the estimate and
#     [d, d] at the exact conf.level.
#   paired, asymptotic path, same: no error -- estimate = midrange, conf.int NaN NaN,
#     conf.level 0, warning "cannot compute confidence interval when all observations are
#     zero or tied".
# The emitted scripts' tryCatch (MannWhitneyRScriptSupport, 87406db7) is reproduced at the end:
# on the erroring path it returns the test with conf.int / estimate NA and p unchanged.
#
# Run (from the repo root):
#   docker run --rm --platform linux/amd64 -v "$PWD":/work:ro -w /work rocker/r-ver:4.6.1 \
#     Rscript Scripts/r-reference/hodges_lehmann_degenerate.R
source("Scripts/r-reference/_common.R")
G <- "FoxKit/Tests/FoxCoreTests/HodgesLehmannDegenerateTests.swift"

run <- function(label, ...) {
  w <- NULL
  r <- tryCatch(withCallingHandlers(wilcox.test(..., conf.int = TRUE),
                                    warning = function(cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") }),
                error = function(e) e)
  if (inherits(r, "error")) {
    cat(sprintf("  %-40s ERROR: %s  (warnings: %s)\n", label, conditionMessage(r), paste(unique(w), collapse = "; ")))
    return(list(error = TRUE, warnings = unique(w)))
  }
  cat(sprintf("  %-40s estimate = %s [%s], conf.int = [%s, %s], level = %s, p = %s%s\n", label,
              format(unname(r$estimate)), names(r$estimate), format(r$conf.int[1]), format(r$conf.int[2]),
              format(attr(r$conf.int, "conf.level"), digits = 17), format(r$p.value, digits = 17),
              if (is.null(w)) "" else paste0("  warning: ", paste(unique(w), collapse = "; "))))
  list(error = FALSE, est = unname(r$estimate), name = names(r$estimate), lo = r$conf.int[1],
       hi = r$conf.int[2], level = attr(r$conf.int, "conf.level"), warnings = unique(w))
}
yes <- function(line, what, cond) check(paste0(G, ":", line), what, as.numeric(isTRUE(cond)), "1", kind = "exact")

section("Two-sample, one common value")
a <- run("5 v 5 all 3 (exact)", rep(3, 5), rep(3, 5))
yes(25, "exact: a result, no error", !a$error)
check(paste0(G, ":26"), "estimate", a$est, "0.0", kind = "exact")
check(paste0(G, ":27"), "conf.int low", a$lo, "0.0", kind = "exact")
check(paste0(G, ":28"), "conf.int high", a$hi, "0.0", kind = "exact")
check(paste0(G, ":29"), "conf.level", a$level, "1.0", kind = "exact")
b <- run("60 v 60 all 3 (asymptotic)", rep(3, 60), rep(3, 60))
yes(35, "asymptotic: R errors (no estimate)", b$error)
yes(40, "with the all-tied warning", identical(b$warnings, "cannot compute confidence interval when all observations are tied"))
run("5 v 5 all 3 (exact = FALSE)", rep(3, 5), rep(3, 5), exact = FALSE)

section("Two-sample, two different constants")
c1 <- run("5 x 5 v 4 x 2 (exact)", rep(5, 5), rep(2, 4))
check(paste0(G, ":46"), "estimate", c1$est, "3.0", kind = "exact")
check(paste0(G, ":47"), "conf.int low", c1$lo, "3.0", kind = "exact")
check(paste0(G, ":48"), "conf.int high", c1$hi, "3.0", kind = "exact")
check(paste0(G, ":49"), "conf.level", c1$level, "1.0", kind = "exact")
c2 <- run("3 x 5 v 3 x 2 (exact, small n)", rep(5, 3), rep(2, 3))
check(paste0(G, ":51"), "estimate", c2$est, "3.0", kind = "exact")
yes(52, "conf.int low is -Inf", c2$lo == -Inf)
yes(53, "conf.int high is Inf", c2$hi == Inf)
check(paste0(G, ":54"), "conf.level", c2$level, "1.0", kind = "exact")
c3 <- run("60 x 5 v 55 x 2 (asymptotic)", rep(5, 60), rep(2, 55))
yes(56, "asymptotic: R errors", c3$error)
c4 <- run("30 x 5 v 25 x 2 (exact = FALSE, the scan cap)", rep(5, 30), rep(2, 25), exact = FALSE)
yes(60, "exact = FALSE: R errors", c4$error)

section("Paired, every difference zero")
p1 <- run("8 pairs (exact)", rep(1, 8), rep(1, 8), paired = TRUE)
check(paste0(G, ":66"), "estimate", p1$est, "0.0", kind = "exact")
check(paste0(G, ":67"), "conf.int low", p1$lo, "0.0", kind = "exact")
check(paste0(G, ":68"), "conf.int high", p1$hi, "0.0", kind = "exact")
check(paste0(G, ":69"), "conf.level", p1$level, "0.99609375", 1e-15)
p2 <- run("60 pairs (asymptotic)", rep(1, 60), rep(1, 60), paired = TRUE)
yes(71, "asymptotic: a result, no error", !p2$error)
yes(72, "estimate named midrange", identical(p2$name, "midrange"))
check(paste0(G, ":73"), "estimate", p2$est, "0.0", kind = "exact")
yes(74, "conf.int is NaN", is.nan(p2$lo))
check(paste0(G, ":75"), "conf.level", p2$level, "0.0", kind = "exact")
yes(76, "with the zero-or-tied warning", identical(p2$warnings, "cannot compute confidence interval when all observations are zero or tied"))

section("Paired, every difference equal and non-zero")
q1 <- run("8 pairs (exact)", rep(3, 8), rep(1, 8), paired = TRUE)
check(paste0(G, ":83"), "estimate", q1$est, "2.0", kind = "exact")
check(paste0(G, ":84"), "conf.int low", q1$lo, "2.0", kind = "exact")
check(paste0(G, ":85"), "conf.int high", q1$hi, "2.0", kind = "exact")
check(paste0(G, ":86"), "conf.level", q1$level, "0.99609375", 1e-15)
q2 <- run("6 pairs (exact)", rep(3, 6), rep(1, 6), paired = TRUE)
check(paste0(G, ":88"), "conf.level", q2$level, "0.984375", 1e-15)
q3 <- run("60 pairs (asymptotic)", rep(3, 60), rep(1, 60), paired = TRUE)
yes(90, "estimate named midrange", identical(q3$name, "midrange"))
check(paste0(G, ":91"), "estimate", q3$est, "2.0", kind = "exact")
yes(92, "conf.int is NaN", is.nan(q3$hi))
check(paste0(G, ":93"), "conf.level", q3$level, "0.0", kind = "exact")
run("8 pairs (exact = FALSE)", rep(3, 8), rep(1, 8), paired = TRUE, exact = FALSE)

section("The emitted scripts' tryCatch (MannWhitneyRScriptSupport): p survives, interval NA")
use_exact <- FALSE; x <- rep(5, 30); y <- rep(2, 25)
result <- tryCatch(
  wilcox.test(x, y, exact = use_exact, correct = TRUE, conf.int = TRUE),
  error = function(e) {
    fallback <- wilcox.test(x, y, exact = use_exact, correct = TRUE)
    fallback$conf.int <- c(NA_real_, NA_real_)
    fallback$estimate <- c("difference in location" = NA_real_)
    fallback
  }
)
plain <- suppressWarnings(wilcox.test(x, y, exact = use_exact, correct = TRUE))
show("p with the fallback, p without conf.int", c(result$p.value, plain$p.value))
yes(110, "fallback p equals the test's p", identical(result$p.value, plain$p.value))
yes(111, "fallback interval is NA", all(is.na(result$conf.int)))

report()
