# R reference for TranscriptIsoformRunner (RNABrowser-dq78.3):
#   TOIL RSEM log2(TPM + 0.001) decode to log2(TPM + 1) via log2(pmax(1, 2^x + 0.999)),
#   GDC vial-to-TOIL sample deduplication, Tukey quartiles (type = 7), and median/expressed-fraction ranking.
# Pinned by FoxKit/Tests/FoxCoreTests/RValidationCoverageGapsTests.swift.
source("Scripts/r-reference/_common.R")
set_meta(method = "transcript_isoforms", r_call = "log2(pmax(1, 2^encoded + 0.999)) + quantile(..., type = 7)")

F <- "FoxKit/Tests/FoxCoreTests/RValidationCoverageGapsTests.swift"

gdc <- c("TCGA-XX-0001-01A", "TCGA-XX-0001-01B", "TCGA-XX-0002-01A",
         "TCGA-XX-0003-01A", "TCGA-XX-0004-01A", "TCGA-XX-0005-01A")
toil <- unique(substr(gdc, 1, 15))
check(paste0(F, ":289"), "deduplicated TOIL sample count", length(toil), "5", kind = "exact")

dec <- function(v) log2(pmax(1.0, 2^v + 0.999))
t1 <- dec(c(-9.966, 0.0, 2.5, 4.0, 5.5))
t2 <- dec(c(-9.966, -9.966, -9.966, 1.0, 3.0))
t3 <- dec(c(-9.966, -9.966, -9.966, -9.966, 6.0))

meds <- c(ENST000003 = median(t3), ENST000001 = median(t1), ENST000002 = median(t2))
fracs <- c(ENST000003 = mean(t3 > 0), ENST000001 = mean(t1 > 0), ENST000002 = mean(t2 > 0))
ord <- names(meds)[order(-meds, -fracs, names(meds))]
check_text(paste0(F, ":304"), "transcript rank order", paste(ord, collapse = ","), "ENST000001,ENST000002,ENST000003")

q1 <- unname(quantile(t1, c(0.25, 0.5, 0.75), type = 7))
check(paste0(F, ":306"), "ENST000001 Q1", q1[1], "0.99927847208254061", tol = 1e-12)
check(paste0(F, ":307"), "ENST000001 median", q1[2], "2.7346238415564046", tol = 1e-12)
check(paste0(F, ":308"), "ENST000001 Q3", q1[3], "4.0873779743400593", tol = 1e-12)
check(paste0(F, ":309"), "ENST000001 mean", mean(t1), "2.6705562677863135", tol = 1e-12)

q2 <- unname(quantile(t2, c(0.25, 0.5, 0.75), type = 7))
check(paste0(F, ":311"), "ENST000002 median", q2[2], "0.0", kind = "exact")
check(paste0(F, ":312"), "ENST000002 Q3", q2[3], "1.5844815222066533", tol = 1e-12)
check(paste0(F, ":313"), "ENST000002 mean", mean(t2), "0.95084924305875862", tol = 1e-12)

check(paste0(F, ":315"), "ENST000003 median", median(t3), "0.0", kind = "exact")
check(paste0(F, ":316"), "ENST000003 mean", mean(t3), "1.2044691235098797", tol = 1e-12)

report()
