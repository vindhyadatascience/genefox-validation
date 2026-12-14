# Kaplan-Meier median and its 95% limits: black-box oracle for the spec's section 20.5 cases.
#
# Cases follow docs/StatisticsCleanRoomSpec2026-10.md section 20.5 and section 22 item 1. The
# script prints the median, lower and upper limit of each case with %.17g (NA as NA), then the
# upper band of case 16 (the non-monotone band), so the tests can pin the rule's inputs.
#
# Run (from the repo root):
#   docker run --rm --platform linux/amd64 -v "$PWD":/work:ro -w /work rocker/r-ver:4.6.1 \
#     Rscript Scripts/r-reference/km_median_band_rule.R
source("Scripts/r-reference/_common.R")
set_meta(method = "km_median_band_rule", r_call = "quantile(survfit(Surv(time, status) ~ 1), probs = 0.5)")
suppressPackageStartupMessages(library(survival))

fmt <- function(x) if (is.na(x)) "NA" else sprintf("%.17g", x)

K_FILE <- "FoxKit/Tests/FoxCoreTests/KaplanMeierMedianCleanRoomTests.swift"
swift_lines <- read_pinned_source(K_FILE, "km_median_band_rule")
med_lines <- grep("median:\\s*[^,]+,\\s*lower:\\s*[^,]+,\\s*upper:", swift_lines)
stopifnot(length(med_lines) == 16)
parse_opt <- function(tok) if (tok == "nil") "NA" else tok

cases <- list(
  list(id = 1,  time = 1:10, status = rep(1, 10)),
  list(id = 2,  time = 1:9, status = rep(1, 9)),
  list(id = 3,  time = 1:6, status = c(1, 0, 0, 0, 0, 0)),
  list(id = 4,  time = c(2, 5), status = c(1, 0)),
  list(id = 5,  time = c(2, 5, 7, 9), status = c(1, 1, 0, 1)),
  list(id = 6,  time = c(1, 2, 3, 3, 3, 4, 5, 6), status = c(1, 1, 1, 1, 1, 1, 0, 1)),
  list(id = 7,  time = c(1, 2, 3, 3, 4, 5, 6, 7), status = c(1, 1, 1, 0, 1, 1, 0, 1)),
  list(id = 8,  time = 1:6, status = c(1, 1, 1, 1, 0, 0)),
  list(id = 9,  time = 1:3, status = rep(1, 3)),
  list(id = 10, time = c(1, 1, 2, 2), status = rep(1, 4)),
  list(id = 11, time = 1:7, status = c(1, 0, 1, 1, 0, 1, 1)),
  list(id = 12, time = 1:3, status = rep(0, 3)),
  list(id = 13, time = 4, status = 1),
  list(id = 14, time = 1:40, status = rep(1, 40)),
  list(id = 15,
       time = c(5, 11, 11, 11, 12, 13, 15, 26, 30, 31, 53, 54, 59, 60, 61, 62, 65, 65, 71, 79,
                81, 88, 92, 93, 95, 105, 107, 107, 110, 116, 118, 122, 126, 131, 132, 135,
                142, 144, 145, 147),
       status = c(rep(1, 28), 0, rep(1, 11))),
  list(id = 16,
       time = c(127, 130, 85, 113, 94, 37, 54, 233, 8, 62, 16, 62, 254, 310, 103, 30, 85, 116,
                154, 119, 97, 49, 33, 371, 87, 29, 178),
       status = c(1, 1, 1, 1, 0, 1, 1, 1, 1, 0, 0, 1, 0, 1, 1, 1, 1, 0, 1, 0, 1, 1, 0, 1, 1, 1, 1))
)

for (cs in cases) {
  fit <- survfit(Surv(cs$time, cs$status) ~ 1)
  q <- quantile(fit, probs = 0.5)
  med <- unname(q$quantile); lo <- unname(q$lower); hi <- unname(q$upper)
  cat(sprintf("case %d median %s lower %s upper %s\n", cs$id,
              fmt(med), fmt(lo), fmt(hi)))
  ln <- med_lines[cs$id]
  pat <- "median:\\s*([^,]+),\\s*lower:\\s*([^,]+),\\s*upper:\\s*([^\\)]+)\\)"
  caps <- regmatches(swift_lines[ln], regexec(pat, swift_lines[ln], perl = TRUE))[[1]]
  stopifnot(length(caps) == 4)
  w <- sprintf("%s:%d", K_FILE, ln)
  check(w, sprintf("case %d median", cs$id), med, parse_opt(trimws(caps[2])), kind = "exact")
  check(w, sprintf("case %d lower", cs$id), lo, parse_opt(trimws(caps[3])), kind = "exact")
  check(w, sprintf("case %d upper", cs$id), hi, parse_opt(trimws(caps[4])), kind = "exact")
}

# Upper band of case 16 at each distinct time (the non-monotone band of section 20.4).
fit16 <- survfit(Surv(cases[[16]]$time, cases[[16]]$status) ~ 1)
for (i in seq_along(fit16$time)) {
  cat(sprintf("case16 band time %s surv %s upper %s\n", fmt(fit16$time[i]),
              fmt(fit16$surv[i]), fmt(fit16$upper[i])))
}

report()
