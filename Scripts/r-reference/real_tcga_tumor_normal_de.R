# R reference for real-dataset TCGA-CHOL Tumor vs Normal DE + BH & limma-trend (RNABrowser-dq78.4):
#   DifferentialExpression.compute / computeRun (method: .mannWhitney and .limma)
# Pinned by FoxKit/Tests/FoxCoreTests/RealDatasetEndToEndRAgreementTests.swift.
#
# Dataset: TCGA-CHOL (Cholangiocarcinoma), 35 Primary Tumor vs 9 Solid Tissue Normal open
#   GENCODE v36 STAR - Counts files (tpm_unstranded, analyzed as log2(TPM + 1)).
# Source: NCI GDC API (api.gdc.cancer.gov/data), Data Release 46.0 - August 10, 2026
#   (commit 8f7c2a51ab0084b216ad1b62a3fae8b945439c53), archive sha256
#   5c4b65c6ca092215a1773376bb4e16a98de2fb57d8c8b1499b80ba7965008731.
# Fixture: Scripts/r-reference/data/tcga_chol_tumor_normal_gdc_dr46.tsv
#
# R calls:
#   wilcox.test(tumor, normal, conf.int = TRUE) + p.adjust(p, method = "BH")
#   limma::eBayes(limma::lmFit(mat, model.matrix(~ group)), trend = TRUE) + limma::topTable(...)
#
# Run (from the repo root):
#   Rscript Scripts/r-reference/real_tcga_tumor_normal_de.R
source("Scripts/r-reference/_common.R")
suppressPackageStartupMessages(library(limma))
set_meta(
  method = "real_tcga_tumor_normal_de",
  r_call = "stats::wilcox.test + stats::p.adjust('BH') + limma::eBayes(lmFit, trend = TRUE) on TCGA-CHOL (GDC DR 46.0)"
)

T <- "FoxKit/Tests/FoxCoreTests/RealDatasetEndToEndRAgreementTests.swift"
df <- read.delim("Scripts/r-reference/data/tcga_chol_tumor_normal_gdc_dr46.tsv",
                 comment.char = "#", stringsAsFactors = FALSE)
genes <- c("ALB", "APOB", "CYP3A4", "KRT19", "EPCAM", "MKI67", "CDKN2A", "TP53", "EGFR", "MYC")
is_tumor <- df$group == "Tumor"

section("Real TCGA-CHOL (GDC DR 46.0, 35 Tumor vs 9 Normal) Mann-Whitney + BH + Hodges-Lehmann")
show("n_tumor_normal", c(sum(is_tumor), sum(!is_tumor)))

mat <- matrix(NA_real_, nrow = length(genes), ncol = nrow(df), dimnames = list(genes, df$sample_id))
mw_ps <- numeric(length(genes)); names(mw_ps) <- genes
mw_fits <- list()
for (g in genes) {
  lv <- log2(df[[g]] + 1.0)
  mat[g, ] <- lv
  xt <- lv[is_tumor]; xn <- lv[!is_tumor]
  w <- wilcox.test(xt, xn, conf.int = TRUE)
  mw_ps[g] <- w$p.value
  mw_fits[[g]] <- list(W = unname(w$statistic), p = w$p.value, lfc = mean(xt) - mean(xn), hl = unname(w$estimate))
}
mw_qs <- p.adjust(mw_ps, method = "BH")

pinned_mw <- list(
  ALB    = c(215, "0.0",   "2.821150983673e-09",   "9.40383661224334e-09", "-6.5646883483978",  "-5.24556281518324"),
  APOB   = c(216, "0.0",   "2.821150983673e-09",   "9.40383661224334e-09", "-4.31731423095466", "-3.71567013698027"),
  CYP3A4 = c(217, "4.0",   "3.3853811804076e-08",  "6.7707623608152e-08",  "-7.70915753745732", "-8.60265776992413"),
  KRT19  = c(218, "305.0", "3.89318835746874e-07", "4.86648544683593e-07", "5.9153375408048",   "6.23905959746336"),
  EPCAM  = c(219, "306.0", "2.73651645416281e-07", "4.56086075693802e-07", "5.96281343900367",  "6.33247658539944"),
  MKI67  = c(220, "315.0", "2.821150983673e-09",   "9.40383661224334e-09", "3.34582895258851",  "3.32369842614725"),
  CDKN2A = c(221, "305.0", "3.89318835746874e-07", "4.86648544683593e-07", "2.4426754701905",   "2.4009212137705"),
  TP53   = c(222, "311.0", "3.3853811804076e-08",  "6.7707623608152e-08",  "2.44976729380739",  "2.48701071539873"),
  EGFR   = c(223, "197.0", "0.261480878461504",    "0.261480878461504",    "0.228885563084151", "0.299797984759151"),
  MYC    = c(224, "246.0", "0.00870025754343753",  "0.0096669528260417",   "1.02377888603143",  "1.21546569249423")
)

for (g in genes) {
  p <- pinned_mw[[g]]
  loc <- paste0(T, ":", p[1])
  fit <- mw_fits[[g]]
  check(loc, paste(g, "MW W"), fit$W, p[2], kind = "exact")
  check(loc, paste(g, "MW p"), fit$p, p[3], 1e-12)
  check(loc, paste(g, "MW BH q"), unname(mw_qs[g]), p[4], 1e-12)
  check(loc, paste(g, "delta mean log2(TPM+1)"), fit$lfc, p[5], 1e-12)
  check(loc, paste(g, "Hodges-Lehmann shift"), fit$hl, p[6], 1e-9)
}

section("Real TCGA-CHOL (GDC DR 46.0, 35 Tumor vs 9 Normal) limma-trend empirical Bayes")
grp_num <- ifelse(is_tumor, 1, 0)
design <- model.matrix(~ grp_num)
fit_limma <- eBayes(lmFit(mat, design), trend = TRUE)
tt <- topTable(fit_limma, coef = 2, number = Inf, sort.by = "none")

pinned_limma <- list(
  ALB    = c(251, "11.3936482446037", "-5.29818595839204", "3.20752176154359e-06", "4.00940220192948e-06", "4.1901268310163"),
  APOB   = c(252, "6.34477219255729", "-5.43402730018817", "2.01983249281702e-06", "2.8854749897386e-06",  "4.64007418789576"),
  CYP3A4 = c(253, "3.93134609308392", "-8.60039382526538", "3.90015693650862e-11", "1.30005231216954e-10", "15.2684074672822"),
  KRT19  = c(254, "7.88189883698792", "8.1737257285643",   "1.63629890400096e-10", "3.27259780800192e-10", "13.8622029194794"),
  EPCAM  = c(255, "7.55006930130455", "11.1186974199115",  "1.24709157112949e-14", "1.24709157112949e-13", "23.1370507377118"),
  MKI67  = c(256, "2.99688714791954", "10.7211624017808",  "4.21747915525863e-14", "2.10873957762932e-13", "21.9495758934832"),
  CDKN2A = c(257, "2.31670918666453", "5.64812624528649",  "9.70833843675305e-07", "1.61805640612551e-06", "5.35378950124562"),
  TP53   = c(258, "5.04944140517628", "8.43007998207312",  "6.89895992318044e-11", "1.72473998079511e-10", "14.7091773053539"),
  EGFR   = c(259, "4.58787373343182", "0.585864754539196", "0.560828728230856",    "0.560828728230856",    "-6.67511507144275"),
  MYC    = c(260, "5.13345402239214", "2.27891193433731",  "0.027358397400468",    "0.0303982193338533",   "-4.3633372806915")
)

for (g in genes) {
  p <- pinned_limma[[g]]
  loc <- paste0(T, ":", p[1])
  check(loc, paste(g, "limma AveExpr"), tt[g, "AveExpr"], p[2], 1e-10)
  check(loc, paste(g, "limma moderated t"), tt[g, "t"], p[3], 1e-8)
  check(loc, paste(g, "limma P.Value"), tt[g, "P.Value"], p[4], 1e-10)
  check(loc, paste(g, "limma adj.P.Val"), tt[g, "adj.P.Val"], p[5], 1e-10)
  check(loc, paste(g, "limma B"), tt[g, "B"], p[6], 1e-8)
}

report()
