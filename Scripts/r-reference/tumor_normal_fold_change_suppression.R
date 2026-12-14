# RNABrowser-327.23 / F16: signed log-scale change versus literal TPM fold change.
# Inputs match TumorNormalFoldChangeSuppressionTests: six pairs, TPM 1 versus 0.1.
source("Scripts/r-reference/_common.R")
E <- "FoxKit/Tests/FoxCoreTests/TumorNormalFoldChangeSuppressionTests.swift"
for (pseudocount in c(1, 0.001)) {
  tumor <- rep(log2(1 + pseudocount), 6)
  normal <- rep(log2(0.1 + pseudocount), 6)
  delta <- median(tumor - normal)
  shifted <- 2^delta
  section(paste("pseudocount", pseudocount))
  show("normal log2 expression", normal[1])
  show("tumor log2 expression", tumor[1])
  show("median paired signed log-scale change", delta)
  show("2^Delta: pseudocount-shifted ratio", shifted)
  show("literal TPM ratio (1 / 0.1)", 1 / 0.1)
  if (pseudocount == 1) {
    check(paste0(E, ":gdcSuppressesExponentiatedDeltaOnScreenReportAndCSV"), "normal expression", normal[1], "0.13750352374993502", 1e-12)
    check(E, "tumor expression", tumor[1], "1.0", 1e-12)
    check(E, "paired delta", delta, "0.86249647625006498", 1e-12)
    stopifnot(sprintf("%+.4f", delta) == "+0.8625", sprintf("%+.2f", delta) == "+0.86")
  } else {
    check(paste0(E, ":toilSuppressesExponentiatedDeltaOnScreenReportAndCSV"), "normal expression", normal[1], "-3.3075728019102923", 1e-12)
    check(E, "tumor expression", tumor[1], "0.0014419741739063218", 1e-12)
    check(E, "paired delta", delta, "3.3090147760841986", 1e-12)
    stopifnot(sprintf("%+.4f", delta) == "+3.3090", sprintf("%+.2f", delta) == "+3.31")
  }
  # Independent algebra demonstrates why a 2^Delta column must not claim TPM fold change.
  stopifnot(abs(shifted - (1 + pseudocount) / (0.1 + pseudocount)) < 1e-12)
  stopifnot(abs(shifted - 1 / 0.1) > 0.01)
}
stopifnot(report() == 0)
