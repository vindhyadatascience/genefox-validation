# Black-box R 4.6.1 oracle; invokes public stats APIs, never inspects implementation code.
source("Scripts/r-reference/_common.R")
set_meta(method = "gdc_paired_tumor_normal", r_call = "wilcox.test(x, y, paired = TRUE) + t.test(x, y, paired = TRUE)")

cat(R.version.string, "\n", sep="")
fixtures <- list(
  exact = c(1,2,-3,4,5,-6,7,8),
  tied = c(1,2,2,0,-3,4,4,-1),
  small = c(1,2,2,0,-3),
  one = 2,
  boundary49 = c(seq_len(24), -seq_len(25)),
  boundary50 = c(seq_len(24), -seq_len(25), 0),
  zeros = rep(0,8),
  zeros50 = rep(0,50),
  constant = rep(2,8)
)
results <- list()
for (name in names(fixtures)) {
  x <- fixtures[[name]]; y <- rep(0,length(x))
  cat(name, "\n", sep="")
  results[[name]] <- list()
  for (method in c("wilcox", "t")) {
    ans <- tryCatch(if (method == "wilcox") wilcox.test(x,y,paired=TRUE) else t.test(x,y,paired=TRUE), error=function(e)e)
    results[[name]][[method]] <- ans
    if (inherits(ans,"error")) {cat(paste(method, conditionMessage(ans)), "\n", sep=""); next}
    number <- function(x) if (length(x)) sprintf("%.17g", unname(x)) else ""
    cat(paste(method, "statistic", number(ans$statistic), "p", number(ans$p.value), "df", number(ans$parameter), "mean", number(ans$estimate), "method", ans$method), "\n", sep="")
  }
}

# Pin the documented oracle properties (GDCTumorNormalTests.swift parses the fixture lines above).
W <- "FoxKit/Tests/FoxCoreTests/GDCTumorNormalTests.swift"
check(paste0(W, ":537"), "small wilcox V", unname(results$small$wilcox$statistic), "9", tol = 1e-12)
check(paste0(W, ":537"), "small wilcox p", results$small$wilcox$p.value, "0.625", tol = 1e-12)
check(paste0(W, ":537"), "one wilcox V", unname(results$one$wilcox$statistic), "1", tol = 1e-12)
check(paste0(W, ":537"), "one wilcox p", results$one$wilcox$p.value, "1", tol = 1e-12)
check(paste0(W, ":537"), "zeros wilcox V", unname(results$zeros$wilcox$statistic), "0", tol = 1e-12)
check(paste0(W, ":537"), "zeros wilcox p", results$zeros$wilcox$p.value, "1", tol = 1e-12)
check(paste0(W, ":545"), "constant wilcox V", unname(results$constant$wilcox$statistic), "36", tol = 1e-12)
check(paste0(W, ":545"), "constant wilcox p", results$constant$wilcox$p.value, "0.0078125", tol = 1e-12)
check_text(paste0(W, ":563"), "constant t-test refused",
           as.character(inherits(results$constant$t, "error")), "TRUE")
check_text(paste0(W, ":563"), "one t-test refused",
           as.character(inherits(results$one$t, "error")), "TRUE")

report()
