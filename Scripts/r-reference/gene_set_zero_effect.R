# RNABrowser-rj9m: zero-effect genes belong to the universe, not either foreground.
# R 4.6.1 sign(effect) * -log10(p), stats::phyper and stats::fisher.test.
source("Scripts/r-reference/_common.R")
S <- "FoxKit/Tests/FoxCoreTests/GeneSetZeroEffectTests.swift"
at <- function(line) paste0(S, ":", line)
symbol <- c("UP", "ZERO", "NEGATIVE_ZERO", "DOWN")
effect <- c(1, 0, -0, -1)
score <- sign(effect) * -log10(rep(0.01, 4))
ranked <- data.frame(symbol, score)
ranked <- ranked[order(-ranked$score, ranked$symbol), ]
stopifnot(identical(ranked$symbol, c("UP", "NEGATIVE_ZERO", "ZERO", "DOWN")))
for (i in seq_along(ranked$score)) {
    check(at(26), paste("rank score", ranked$symbol[i]), ranked$score[i],
          c("2.0", "0.0", "0.0", "-2.0")[i], kind = "exact")
}
for (direction in c("up", "down")) {
    foreground <- if (direction == "up") ranked$symbol[ranked$score > 0] else ranked$symbol[ranked$score < 0]
    N <- nrow(ranked); K <- 2; k <- length(foreground)
    x <- length(intersect(foreground, c("ZERO", "NEGATIVE_ZERO")))
    fit <- fisher.test(matrix(c(x, K-x, k-x, N-K-k+x), 2), alternative = "greater")
    p <- phyper(x-1, K, N-K, k, lower.tail = FALSE)
    stopifnot(identical(unname(fit$p.value), p))
    check(at(38), paste(direction, "universe"), N, "4", kind = "exact")
    check(at(40), paste(direction, "foreground"), k, "1", kind = "exact")
    check(at(42), paste(direction, "overlap"), x, "0", kind = "exact")
    check(at(46), paste(direction, "expected overlap"), k*K/N, "0.5", kind = "exact")
    check(at(48), paste(direction, "p"), p, "1.0", kind = "exact")
    check(at(50), paste(direction, "BH q"), p.adjust(p, "BH"), "1.0", kind = "exact")
    check(at(52), paste(direction, "conditional odds ratio"), unname(fit$estimate), "0.0", kind = "exact")
}
stopifnot(report() == 0)
