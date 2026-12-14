# RNABrowser-jzg: choose one GTEx tissue BEFORE averaging samples within a donor.
# The same four donors also have very different fallopian-tube expression. That
# tissue must contribute nothing to an ovary comparison. Base R defaults match
# the exact Mann-Whitney path for these small, untied groups.
source("Scripts/r-reference/_common.R")
D <- "FoxKit/Tests/FoxCoreTests/DifferentialGTExTissueTests.swift"
donor <- c("D1", "D2", "D3", "D4", "D1", "D1", "D2", "D3", "D4")
tissue <- c(rep("ovary", 5), rep("fallopian tube", 4))
a <- c(5.0, 6.2, 5.9, 7.0, 6.0, 100, 101, 102, 103)
b <- c(3.0, 3.1, 2.7, 3.6, 3.5, 50, 51, 52, 53)
selected <- tissue == "ovary"
ga <- as.numeric(tapply(a[selected], donor[selected], mean))
gb <- as.numeric(tapply(b[selected], donor[selected], mean))
ta <- c(8.1, 7.4, 9.0, 6.8, 7.9)
tb <- c(3.9, 2.9, 4.1, 3.3, 3.8)
pa <- wilcox.test(ta, ga)$p.value
pb <- wilcox.test(tb, gb)$p.value
q <- p.adjust(c(pa, pb, 1), "BH")
section("Chosen ovary tissue, repeat donor averaged only within ovary; unresolved gene retained")
check(D, "GENEA p", pa, "0.031746031746031744", 1e-12, "lt")
check(D, "GENEB p", pb, "0.19047619047619047", 1e-12, "lt")
check(D, "GENEA q", q[1], "0.095238095238095233", 1e-12, "lt")
check(D, "GENEB q", q[2], "0.2857142857142857", 1e-12, "lt")
check(D, "GENEA mean difference", mean(ta)-mean(ga), "1.6899999999999995", 1e-12, "lt")
check(D, "GENEB mean difference", mean(tb)-mean(gb), "0.43749999999999956", 1e-12, "lt")
check(D, "chosen-tissue donors", length(ga), "4", 0, "exact")
# Negative control: pooling both tissues changes both effects, despite donor IDs overlapping.
stopifnot(abs((mean(ta)-mean(tapply(a, donor, mean))) - (mean(ta)-mean(ga))) > 1)
report()
