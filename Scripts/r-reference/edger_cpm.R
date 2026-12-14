# R reference for GEO count normalization (CPM / log-CPM, RNABrowser-o5j2 / RNABrowser-dq78.3):
#   edgeR::cpm(y), edgeR::cpm(y, log = TRUE, prior.count = 2), and low-depth exclusion
#   (colSums(y) >= 0.1 * median(colSums(y))).
# Pinned by FoxKit/Tests/FoxCoreTests/GEOCountNormalizationTests.swift.
source("Scripts/r-reference/_common.R")
set_meta(method = "edger_cpm", r_call = "edgeR::cpm(y) + edgeR::cpm(y, log = TRUE, prior.count = 2)")
stopifnot(requireNamespace("edgeR", quietly = TRUE))
suppressMessages(library(edgeR))

y <- matrix(
  c(10, 0, 250, 1200,
     3, 7,   0,   40,
    55, 2, 900, 3100,
     0, 1,   4,    0,
   120, 30, 610, 2800),
  nrow = 4,
  dimnames = list(c("g1", "g2", "g3", "g4"), paste0("S", 1:5))
)

F <- "FoxKit/Tests/FoxCoreTests/GEOCountNormalizationTests.swift"
lib <- colSums(y)
med <- median(lib)
keep <- lib >= 0.1 * med

section("CPM: edgeR::cpm(y)")
c_raw <- cpm(y)
cpm_pins <- list(
  g1 = c("6849.3150684931506", "60000.0", "13556.81538082326915", "0.0", "33707.8651685393270"),
  g2 = c("0.0", "140000.0", "492.97510475720975", "200000.0", "8426.9662921348317"),
  g4 = c("821917.8082191781141", "800000.0", "764111.41237367514987", "0.0", "786516.8539325842867")
)
for (g in names(cpm_pins)) {
  for (j in 1:5) {
    check(paste0(F, ":92"), sprintf("cpm %s S%d", g, j), c_raw[g, j], cpm_pins[[g]][j], tol = 1e-12, kind = "relmax1")
  }
}

section("log-CPM: edgeR::cpm(y, log = TRUE, prior.count = 2)")
c_log <- cpm(y, log = TRUE, prior.count = 2)
log_pins <- list(
  g1 = c("12.952560080472985", "15.895611691547765", "13.835640574606831", "10.093625327433147", "15.083764356867061"),
  g2 = c("10.093625327433147", "17.103151660827795", "10.629862150278161", "17.614361854370788", "13.213895245860996"),
  g3 = c("17.391640802376180", "10.093625327433147", "17.763099956049462", "19.608457711240277", "17.392606901862173"),
  g4 = c("19.647399253090491", "19.608457711240277", "19.542333340266861", "10.093625327433147", "19.583969198800418")
)
for (g in names(log_pins)) {
  for (j in 1:5) {
    check(paste0(F, ":103"), sprintf("logCPM %s S%d", g, j), c_log[g, j], log_pins[[g]][j], tol = 1e-12, kind = "relmax1")
  }
}

section("Low-depth exclusion: edgeR::cpm(y[, keep], log = TRUE, prior.count = 2)")
c_kept <- cpm(y[, keep], log = TRUE, prior.count = 2)
kept_pins <- list(
  g1 = c("12.8727538806046837", "13.793507321644087", "15.066909055811822"),
  g2 = c("9.3666252120202831", "10.170504555439777", "13.147837553866903"),
  g4 = c("19.6478883830944504", "19.542764961813930", "19.584424112457263")
)
for (g in names(kept_pins)) {
  for (j in 1:3) {
    check(paste0(F, ":124"), sprintf("logCPM(keep) %s col%d", g, j), c_kept[g, j], kept_pins[[g]][j], tol = 1e-12, kind = "relmax1")
  }
}

report()
