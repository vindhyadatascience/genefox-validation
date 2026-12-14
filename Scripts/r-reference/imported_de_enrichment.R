# RNABrowser-ebkd: complete 500-gene background, neutral zero effects, 2 tested sets.
# Independent R 4.6.1 calculation for ImportedDEEnrichmentTests.outputUsesSharedEngine.
source("Scripts/r-reference/_common.R")
S <- "FoxKit/Tests/FoxCoreTests/ImportedDEEnrichmentTests.swift"
N <- 500; K <- 2; k <- 1; x <- 1
fit <- fisher.test(matrix(c(x, K-x, k-x, N-K-k+x), 2), alternative = "greater")
p <- phyper(x-1, K, N-K, k, lower.tail = FALSE)
stopifnot(abs(p-fit$p.value) < 1e-14)
check(S, "expected overlap", k*K/N, "0.004", 1e-14, "lt")
check(S, "up upper-tail p", p, "0.004", 1e-14, "lt")
check(S, "direction-specific BH, absent set excluded", p.adjust(c(p,1),"BH")[1], "0.008", 1e-14, "lt")
stopifnot(is.infinite(unname(fit$estimate)))
check(S, "one-sided odds ratio lower bound", fit$conf.int[1], "13.102128095074987", 1e-8, "lt")
stopifnot(report() == 0)
