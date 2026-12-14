# R reference for EmpiricalCDF (RNABrowser-dq78.3): stats::ecdf on finite values (right-continuous,
# ties collapsed) and inverse CDF via quantile(..., type = 1).
# Pinned by FoxKit/Tests/FoxCoreTests/RValidationCoverageGapsTests.swift.
source("Scripts/r-reference/_common.R")
set_meta(method = "empirical_cdf", r_call = "stats::ecdf(x[is.finite(x)]) + quantile(..., type = 1)")

raw <- c(3.5, 1.0, NaN, 2.0, 2.0, Inf, 5.5, 1.0, 4.0, 2.0)
x <- raw[is.finite(raw)]
ef <- ecdf(x)
kn <- sort(unique(x))

F <- "FoxKit/Tests/FoxCoreTests/RValidationCoverageGapsTests.swift"
check(paste0(F, ":59"), "finite count", length(x), "8", kind = "exact")
exp_kn <- c("1.0", "2.0", "3.5", "4.0", "5.5")
exp_pr <- c("0.25", "0.625", "0.75", "0.875", "1.0")
for (i in seq_along(kn)) {
  check(paste0(F, ":60"), sprintf("knot[%d] value", i), kn[i], exp_kn[i], kind = "exact")
  check(paste0(F, ":61"), sprintf("knot[%d] proportion", i), ef(kn[i]), exp_pr[i], tol = 1e-12)
}

queries <- c(-1.0, 1.0, 1.5, 2.0, 3.5, 6.0)
exp_ev <- c("0.0", "0.25", "0.25", "0.625", "0.75", "1.0")
for (i in seq_along(queries)) {
  check(paste0(F, ":66"), sprintf("ecdf(%g)", queries[i]), ef(queries[i]), exp_ev[i], tol = 1e-12)
}

probs <- c(0.25, 0.5, 0.75, 1.0)
inv_lits <- c("1.0", "2.0", "3.5", "5.5")
inv_vals <- unname(quantile(x, probs = probs, type = 1))
for (i in seq_along(probs)) {
  check(paste0(F, ":70"), sprintf("invCDF(%g)", probs[i]), inv_vals[i], inv_lits[i], kind = "exact")
}

report()
