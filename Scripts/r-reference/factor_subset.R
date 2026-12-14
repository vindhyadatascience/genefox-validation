# Factor subsets (RNABrowser-et4, GF1): statistics on the retained groups only, as R computes
# them on droplevels(subset(df, g %in% keep)).
#
# GeneFox: FactorSubsetSelector.select keeps the samples whose level is kept (an NA level is
# never kept: NA %in% keep is FALSE), lists the kept levels in the data's level order, and the
# figure recomputes on those samples alone. Dropped levels are GONE, as droplevels() makes
# them, not empty placeholders: two kept levels of four are a two-group test (wilcox.test),
# three are a Kruskal-Wallis on k - 1 = 2 df, and the group counts are the kept levels'.
# (kruskal.test.default itself calls factor(g), which drops unused levels, so its df agrees
# with or without droplevels; nlevels() and table() do not, and those are what the figure's
# group count and legend read, which is why GeneFox follows droplevels.)
#
# R calls: kruskal.test(value ~ subtype); wilcox.test(value ~ subtype) (exact: n < 50, no
# ties; W for the first level); cor.test(x[keep], y[keep], method = "pearson").
#
# Run (from the repo root):
#   docker run --rm --platform linux/amd64 -v "$PWD":/work:ro -w /work rocker/r-ver:4.6.1 \
#     Rscript Scripts/r-reference/factor_subset.R
source("Scripts/r-reference/_common.R")

F <- "FoxKit/Tests/FoxCoreTests/FactorSubsetTests.swift"
at <- function(line) paste0(F, ":", line)

d <- data.frame(
  value = c(2.1, 3.4, 1.8, 2.9, 3.7, 2.5,
            4.2, 5.1, 3.9, 4.8, 5.6, 4.4, 5.3,
            6.0, 5.8, 7.1, 6.6, 6.3,
            3.1, 2.7, 4.0, 3.3, 3.6, 2.2),
  subtype = factor(rep(c("Basal", "Her2", "LumA", "LumB"), c(6, 7, 5, 6)),
                   levels = c("Basal", "Her2", "LumA", "LumB")))

section("Whole figure: four subtypes")
k4 <- kruskal.test(value ~ subtype, data = d)
show("H, df, p", c(unname(k4$statistic), unname(k4$parameter), k4$p.value))

section("Subset LumB, Basal (listed out of order): droplevels keeps Basal, LumB")
s2 <- droplevels(subset(d, subtype %in% c("LumB", "Basal")))
show("levels", levels(s2$subtype))
show("n", nrow(s2))
w <- wilcox.test(value ~ subtype, data = s2)
show("method", w$method)
show("W, p", c(unname(w$statistic), w$p.value))

section("Subset Her2, LumA, LumB: Kruskal-Wallis on 2 df")
s3 <- droplevels(subset(d, subtype %in% c("Her2", "LumA", "LumB")))
show("nlevels", nlevels(s3$subtype))
show("n", nrow(s3))
k3 <- kruskal.test(value ~ subtype, data = s3)
show("H, df, p", c(unname(k3$statistic), unname(k3$parameter), k3$p.value))
# Without droplevels the factor still reports four levels (one empty): the legend and group
# count GeneFox draws follow droplevels.
show("nlevels without droplevels", nlevels(subset(d, subtype %in% c("Her2", "LumA", "LumB"))$subtype))

section("Scatter coloured by disease state (one NA), subset control + tumor")
x <- c(1.2, 2.3, 2.9, 4.1, 5.0, 6.2, 7.1, 7.9, 9.3, 10.4, 3.3, 5.5, 8.4, 6.8, 0.7)
y <- c(2.1, 2.0, 3.8, 3.5, 5.9, 5.1, 7.7, 6.4, 9.9, 8.8, 1.2, 9.1, 2.4, 4.6, 6.1)
g <- factor(c("control", "control", "tumor", "tumor", "control", "tumor", "tumor", "control",
              "tumor", "control", "metastasis", "metastasis", "metastasis", "metastasis", NA),
            levels = c("control", "tumor", "metastasis"))
whole <- cor.test(x, y, method = "pearson")
keep <- g %in% c("control", "tumor")
show("NA kept?", keep[15])
sub <- cor.test(x[keep], y[keep], method = "pearson")
show("whole n, r", c(length(x), unname(whole$estimate)))
show("subset n, r, r^2, t, df, p", c(sum(keep), unname(sub$estimate), unname(sub$estimate)^2,
     unname(sub$statistic), unname(sub$parameter), sub$p.value))

check(at(83), "retained n (Basal + LumB)", nrow(s2), "12", kind = "exact")
check(at(88), "W (U for Basal)", unname(w$statistic), "12.0", kind = "exact")
check(at(89), "Mann-Whitney p (exact)", w$p.value, "0.39393939393939392", 1e-12, "rel")
check(at(104), "H (3 kept levels)", unname(k3$statistic), "14.607351712614872", 1e-10, "rel")
check(at(105), "df (== 2)", unname(k3$parameter), "2", kind = "exact")
check(at(106), "p (3 kept levels)", k3$p.value, "0.0006730601500519759", 1e-9, "rel")
check(at(107), "kept groups (== 3)", nlevels(s3$subtype), "3", kind = "exact")
check(at(108), "N (== 18)", nrow(s3), "18", kind = "exact")
check(at(111), "H (whole figure)", unname(k4$statistic), "19.286190476190484", 1e-10, "rel")
check(at(112), "df (whole, == 3)", unname(k4$parameter), "3", kind = "exact")
check(at(113), "p (whole figure)", k4$p.value, "0.00023856260821871744", 1e-9, "rel")
check(at(123), "retained n (control + tumor)", sum(keep), "10", kind = "exact")
check(at(128), "cor.test n", sum(keep), "10", kind = "exact")
check(at(129), "r (subset)", unname(sub$estimate), "0.94408502587967247", 1e-12)
check(at(130), "r^2 (subset)", unname(sub$estimate)^2, "0.89129653609022186", 1e-12)
check(at(131), "p (subset)", sub$p.value, "3.9962066076536503e-05", 1e-9, "rel")
check(at(134), "n (whole)", length(x), "15", kind = "exact")
check(at(135), "r (whole)", unname(whole$estimate), "0.58301261010471384", 1e-12)

report()
