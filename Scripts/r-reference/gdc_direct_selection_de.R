# R reference for a cohort selection's differential comparison on direct GDC (RNABrowser-2pli.2.5):
#   DifferentialExpressionRunner.runSelectionDirectGDC   (FoxKit/Sources/FoxCore/Analyses/Cohorts/)
#   DifferentialEffectThresholds.gdcLog2FPKMUQPlus1      (FoxKit/Sources/FoxCore/Analyses/Expression/)
# Pinned by FoxKit/Tests/FoxCoreTests/CohortSelectionDirectGDCTests.swift.
#
# Input: the recorded TCGA-CHOL replies (GDCDirectGroupedFixture.swift, Data Release 46.0), selection
# patient tumor compared by primary site. One observation per GDC case (GDC returns one RNA-seq
# sample's FPKM-UQ per case); a case is in a site's arm only when every one of its open RNA-seq
# samples is a patient tumor (the 8 tumor + normal cases are set aside). Values are log2(FPKM-UQ + 1)
# (GDC's own transform, pseudocount 1). The arrays are an independent reading of the recorded JSON
# (tooling/2pli-2-5-evidence-20261019/arms.py), in case-UUID order, copied verbatim.
#
# R calls: wilcox.test(liver, biliary, conf.int = TRUE) (two-sided, R's default exact rule: no
# ties, n < 50; W for the first arm; Hodges-Lehmann shift), p.adjust(c(pTP53, pEGFR), "BH"),
# mean(liver) - mean(biliary) (the effect, delta mean log2(FPKM-UQ+1)), median of the pooled arms
# (GDC's expression floor: min_median_log2_uqfpkm = 1, and the test's 3.5 floor).
#
# Run (from the repo root):
#   Rscript Scripts/r-reference/gdc_direct_selection_de.R
source("Scripts/r-reference/_common.R")
T <- "FoxKit/Tests/FoxCoreTests/CohortSelectionDirectGDCTests.swift"

liver_tp53 <- c(4.021222080291115, 1.9336104046525888, 4.783215661205273, 4.227918167798055, 3.876516946565, 2.9699332746978557, 2.9827837128798604, 4.408691483836922, 3.94413691789008, 3.8796567608630035, 2.914621924011479, 3.9742998580037336, 4.170485940449364, 3.51270728339844, 4.1057870133467915, 3.75715129068081, 4.738773240142286, 4.784090378987743, 4.845781069633465, 4.555171950969271, 4.584794176480614, 4.001838264532363, 4.8133451108158765, 4.4490991099313595)
biliary_tp53 <- c(3.7032003909951454, 4.413966351507753, 3.979604681439093)
liver_egfr <- c(3.8332038294791735, 3.3552982333479546, 3.3221300580559947, 3.6645169731243334, 4.620850293946359, 3.1471112866697992, 3.1856762872666744, 3.3044088229531066, 4.345701517689723, 3.1369296104478916, 5.306397139699803, 3.401029673623332, 4.030380223810624, 5.0076530000452895, 2.7464417646856125, 3.287058517422328, 3.500993210230004, 2.833112728839136, 2.3595211704275956, 1.064537997981948, 3.0054359199237823, 3.726700453247861, 2.366056384124695, 4.175540568849222)
biliary_egfr <- c(3.1764983111361227, 3.0935601761623377, 2.8302958943239234)

section("TP53: Liver and intrahepatic bile ducts vs Other and unspecified parts of biliary tract")
show("n", c(length(liver_tp53), length(biliary_tp53)))
show("ties", any(duplicated(c(liver_tp53, biliary_tp53))))
a <- wilcox.test(liver_tp53, biliary_tp53, conf.int = TRUE)
check(paste0(T, ":53"), "W (TP53)", unname(a$statistic), "41.0", kind = "exact")
check(paste0(T, ":54"), "p (TP53)", a$p.value, "0.74324786324786307", 1e-12)
check(paste0(T, ":56"), "effect (TP53)", mean(liver_tp53) - mean(biliary_tp53), "-0.02243914039469086", 1e-12)
check(paste0(T, ":57"), "HL estimate (TP53)", unname(a$estimate), "0.13369396568460834", 1e-9)
show("pooled median (TP53; floor 1 and 3.5 pass)", median(c(liver_tp53, biliary_tp53)))

section("EGFR")
b <- wilcox.test(liver_egfr, biliary_egfr, conf.int = TRUE)
check(paste0(T, ":58"), "W (EGFR)", unname(b$statistic), "54.0", kind = "exact")
check(paste0(T, ":59"), "p (EGFR)", b$p.value, "0.18735042735042734", 1e-12)
check(paste0(T, ":61"), "effect (EGFR)", mean(liver_egfr) - mean(biliary_egfr), "0.41349377553804878", 1e-12)
show("pooled median (EGFR; floor 1 passes, 3.5 does not)", median(c(liver_egfr, biliary_egfr)))

section("Benjamini-Hochberg over the panel")
q <- p.adjust(c(a$p.value, b$p.value), method = "BH")
show("BH q", q)
check(paste0(T, ":55"), "q (TP53)", q[1], "0.74324786324786307", 1e-12)
check(paste0(T, ":60"), "q (EGFR)", q[2], "0.37470085470085468", 1e-12)

report()
