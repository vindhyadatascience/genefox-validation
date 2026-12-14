# R reference for FoxCore's p-value adjustment (RNABrowser-h1o6, stage 2): p.adjust with
# method "holm", "bonferroni" and "BH" on fixed, NA-free vectors that contain ties.
# Pinned by FoxKit/Tests/FoxCoreTests/PValueAdjustmentRAgreementTests.swift, which asserts BITWISE
# equality (every literal is printed with %.17g, which round-trips an IEEE-754 binary64 value).
#
# Run (base R only, from the repository root):
#   Rscript Scripts/r-reference/p_adjust.R > Scripts/r-reference/p_adjust.out.txt
#
# Each vector is printed as its input, then one line per method.

source("Scripts/r-reference/_common.R")
set_meta(method = "p_adjust", r_call = "p.adjust(p, method = 'holm'|'bonferroni'|'BH')")

vectors <- list(
  len1  = c(0.03),
  len2  = c(0.04, 0.04),
  len5  = c(0.02, 0.2, 0.02, 0.5, 0.001),
  len12 = c(0.001, 0.01, 0.01, 0.02, 0.03, 0.03, 0.04, 0.2, 0.5, 0.5, 0.8, 0.99)
)

methods <- c("holm", "bonferroni", "BH")
swift_keys <- c(holm = "holm", bonferroni = "bonferroni", BH = "bh")

lit <- function(x) paste(sprintf("%.17g", x), collapse = ", ")

P_FILE <- "FoxKit/Tests/FoxCoreTests/PValueAdjustmentRAgreementTests.swift"
swift_text <- paste(read_pinned_source(P_FILE, "p_adjust"), collapse = "\n")
extract_nums <- function(s) {
  m <- gregexpr("-?[0-9]+\\.[0-9]+(?:[eE][+-]?[0-9]+)?", s, perl = TRUE)
  regmatches(s, m)[[1]]
}

for (name in names(vectors)) {
  p <- vectors[[name]]
  cat("## ", name, " (n = ", length(p), ")\n", sep = "")
  cat("p = ", lit(p), "\n", sep = "")
  pat <- paste0('name:\\s*"', name, '",\\s*p:\\s*\\[[^\\]]+\\],\\s*holm:\\s*\\[([^\\]]+)\\],\\s*bonferroni:\\s*\\[([^\\]]+)\\],\\s*bh:\\s*\\[([^\\]]+)\\]')
  caps <- regmatches(swift_text, regexec(pat, swift_text, perl = TRUE))[[1]]
  stopifnot(length(caps) == 4)
  lits <- list(holm = extract_nums(caps[2]), bonferroni = extract_nums(caps[3]), BH = extract_nums(caps[4]))
  for (m in methods) {
    adj <- p.adjust(p, method = m)
    cat(m, " = ", lit(adj), "\n", sep = "")
    stopifnot(length(lits[[m]]) == length(adj))
    for (k in seq_along(adj)) {
      check(P_FILE, sprintf("%s %s[%d]", name, m, k), adj[k], lits[[m]][k], tol = 1e-15)
    }
  }
  cat("\n")
}

report()
