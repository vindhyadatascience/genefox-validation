# R reference for real-dataset TCGA-CHOL survival split + log-rank / Cox (RNABrowser-dq78.4):
#   GDCCaseClinicalLoader + SurvivalAnalysis.splitSurvival (median + tertiles all-groups & trend)
#   CoxRegression.fitTwoGroup (Breslow)
# Pinned by FoxKit/Tests/FoxCoreTests/RealDatasetEndToEndRAgreementTests.swift.
#
# Dataset: TCGA-CHOL (Cholangiocarcinoma), 35 primary tumor patients (18 deaths, 17 censored).
# Source: NCI GDC API (api.gdc.cancer.gov), Data Release 46.0 - August 10, 2026
#   (commit 8f7c2a51ab0084b216ad1b62a3fae8b945439c53), GENCODE v36 STAR - Counts tpm_unstranded.
# Fixture: Scripts/r-reference/data/tcga_chol_survival_gdc_dr46.tsv
#
# R calls:
#   quantile(x, probs = ..., type = 7)
#   survival::survfit(Surv(os_days, os_event) ~ grp)
#   survival::survdiff(Surv(os_days, os_event) ~ grp)
#   survival::coxph(Surv(os_days, os_event) ~ grp, ties = "breslow")
#
# Run (from the repo root):
#   Rscript Scripts/r-reference/real_tcga_survival_split.R
source("Scripts/r-reference/_common.R")
suppressPackageStartupMessages(library(survival))
set_meta(
  method = "real_tcga_survival_split",
  r_call = "survival::survfit + survival::survdiff + survival::coxph(ties = 'breslow') on TCGA-CHOL (GDC DR 46.0)"
)

T <- "FoxKit/Tests/FoxCoreTests/RealDatasetEndToEndRAgreementTests.swift"
df <- read.delim("Scripts/r-reference/data/tcga_chol_survival_gdc_dr46.tsv",
                 comment.char = "#", stringsAsFactors = FALSE)

section("Real TCGA-CHOL (GDC DR 46.0, n=35) median-split KM, log-rank, and Breslow Cox")
show("n_patients", nrow(df))
show("n_events", sum(df$os_event == 1))

pinned <- list(
  TP53 = list(line = 104, cut = "5.612558920315", medLow = "1939.0", medHigh = "924.0",
              chi2 = "0.561624964929368", pLR = "0.453606259493909",
              hr = "1.4457809277394", lo = "0.548352761788305", hi = "3.8119302694822", pCox = "0.456101614774626"),
  EGFR = list(line = 110, cut = "4.685194507304", medLow = "555.0", medHigh = NA_character_,
              chi2 = "4.50619067410653", pLR = "0.0337723755531541",
              hr = "0.357329417122405", lo = "0.13278432614604", hi = "0.961591748416204", pCox = "0.0415992342368279"),
  MKI67 = list(line = 116, cut = "3.709125179557", medLow = "1939.0", medHigh = "701.0",
               chi2 = "1.42837931664243", pLR = "0.232029117041815",
               hr = "1.77806735889213", lo = "0.683389813215002", hi = "4.62623742938789", pCox = "0.238134867844144"),
  ALB = list(line = 122, cut = "11.32158141194", medLow = "924.0", medHigh = "1220.0",
             chi2 = "0.0721987072275597", pLR = "0.788161959188309",
             hr = "0.87582743729711", lo = "0.332751662057638", hi = "2.30524378204173", pCox = "0.788300780827141")
)

for (g in names(pinned)) {
  p <- pinned[[g]]
  loc <- paste0(T, ":", p$line)
  x <- df[[paste0(g, "_log2_tpm1")]]
  cut <- unname(quantile(x, probs = 0.5, type = 7))
  grp <- ifelse(x > cut, 1L, 0L)
  fit <- survfit(Surv(os_days, os_event) ~ grp, data = df)
  meds <- summary(fit)$table[, "median"]
  sd <- survdiff(Surv(os_days, os_event) ~ grp, data = df)
  p_lr <- pchisq(sd$chisq, df = 1, lower.tail = FALSE)
  cx <- coxph(Surv(os_days, os_event) ~ grp, data = df, ties = "breslow")
  sc <- summary(cx)

  check(loc, paste(g, "median cut"), cut, p$cut, 1e-12)
  check(loc, paste(g, "nLow"), sum(grp == 0L), "18", kind = "exact")
  check(loc, paste(g, "nHigh"), sum(grp == 1L), "17", kind = "exact")
  check(loc, paste(g, "KM median Low (days)"), unname(meds[1]), p$medLow, 1e-9)
  if (!is.na(p$medHigh)) {
    check(loc, paste(g, "KM median High (days)"), unname(meds[2]), p$medHigh, 1e-9)
  } else {
    check_text(loc, paste(g, "KM median High not reached"), as.character(is.na(meds[2])), "TRUE")
  }
  check(loc, paste(g, "log-rank chi2"), unname(sd$chisq), p$chi2, 1e-10)
  check(loc, paste(g, "log-rank p"), p_lr, p$pLR, 1e-10)
  check(loc, paste(g, "Cox HR"), sc$conf.int[1, "exp(coef)"], p$hr, 1e-8)
  check(loc, paste(g, "Cox 95% CI low"), sc$conf.int[1, "lower .95"], p$lo, 1e-8)
  check(loc, paste(g, "Cox 95% CI high"), sc$conf.int[1, "upper .95"], p$hi, 1e-8)
  check(loc, paste(g, "Cox Wald p"), sc$coefficients[1, "Pr(>|z|)"], p$pCox, 1e-8)
}

section("Real TCGA-CHOL (GDC DR 46.0) TP53 tertiles k-group & trend log-rank")
x <- df$TP53_log2_tpm1
cuts3 <- unname(quantile(x, probs = c(1/3, 2/3), type = 7))
tgrp <- ifelse(x <= cuts3[1], 1L, ifelse(x <= cuts3[2], 2L, 3L))
sd3 <- survdiff(Surv(os_days, os_event) ~ tgrp, data = df)
p3 <- pchisq(sd3$chisq, df = 2, lower.tail = FALSE)
scores <- 1:3
d <- sd3$obs - sd3$exp
chi_trend <- (sum(scores * d)^2) / as.numeric(t(scores) %*% sd3$var %*% scores)
p_trend <- pchisq(chi_trend, df = 1, lower.tail = FALSE)

check(paste0(T, ":167"), "TP53 tertile cut 1", cuts3[1], "5.378118039499", 1e-12)
check(paste0(T, ":168"), "TP53 tertile cut 2", cuts3[2], "5.86231599001567", 1e-12)
check(paste0(T, ":172"), "TP53 tertiles chi2 (df=2)", unname(sd3$chisq), "1.11777566276419", 1e-10)
check(paste0(T, ":173"), "TP53 tertiles p (df=2)", p3, "0.571844698044573", 1e-10)
check(paste0(T, ":174"), "TP53 tertiles trend chi2", chi_trend, "0.0275584208097179", 1e-10)
check(paste0(T, ":175"), "TP53 tertiles trend p", p_trend, "0.868151212058896", 1e-10)

report()
