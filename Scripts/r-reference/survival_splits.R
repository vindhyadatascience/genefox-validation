# Tertile / quartile (and median) expression splits for survival, vs R.
#
# Cut points: quantile(x, probs, type = 7) -- R's default type, the same quartiles the box
#   plot's DistributionSummary reports. Quartiles: probs = c(.25, .5, .75); tertiles:
#   probs = c(1/3, 2/3). The median split's cutoff is median(x) (type 7 at 0.5).
# Membership: cut(x, c(-Inf, q, Inf), right = TRUE, labels = FALSE): a value EQUAL to a cut
#   goes to the LOWER group. The median split's High arm is x > median(x).
# Tests:
#   all groups:  survdiff(Surv(t, e) ~ factor(g)) -- k-group log-rank, df = k - 1; and the
#                log-rank test for trend with scores w = 1..k:
#                U = sum(w * (obs - exp)), V = t(w) %*% var %*% w, chisq = U^2 / V (df 1),
#                z = U / sqrt(V).
#   extremes:    top group v bottom group, the middle excluded: survdiff with the top group
#                first, O-E and z for the top group; coxph(..., ties = "breslow") with
#                x = 1 for the top group.
# Fixture: 41 patients copied verbatim from SurvivalQuantileFixture (values / days / events).
#
# Run (from the repo root):
#   docker run --rm --platform linux/amd64 -v "$PWD":/work:ro -w /work rocker/r-ver:4.6.1 \
#     Rscript Scripts/r-reference/survival_splits.R
source("Scripts/r-reference/_common.R")
suppressPackageStartupMessages(library(survival))
S <- "FoxKit/Tests/FoxCoreTests/SurvivalQuantileSplitTests.swift"
at <- function(line) paste0(S, ":", line)

x <- c(3.08, 4.41, 5.52, 2.70, 5.39, 5.06, 5.17, 7.23, 2.56, 7.53, 3.51, 2.74, 3.52, 5.51,
       5.30, 4.38, 3.09, 3.70, 7.45, 5.40, 3.84, 3.12, 4.59, 1.67, 4.03, 3.52, 7.32, 7.02,
       4.86, 2.73, 6.80, 6.70, 6.46, 6.47, 4.30, 6.41, 7.60, 5.08, 3.04, 6.59, 6.57)
t <- c(1105, 3850, 153, 651, 846, 1161, 648, 912, 846, 1694, 344, 499, 348, 1873, 401, 210,
       970, 2801, 1190, 2130, 869, 914, 2120, 648, 1465, 458, 318, 1557, 600, 597, 1807, 202,
       906, 217, 783, 89, 2413, 2227, 843, 187, 616)
e <- c(1,1,0,1,0,1,1,1,1,1,1,1,0,1,1,0,0,0,0,1,0,1,1,1,1,0,1,1,1,0,1,1,1,1,1,1,1,1,0,1,1)
# The test fixture's expected memberships (SurvivalQuantileFixture.quartileGroups etc.).
quartileGroups <- c(1,2,3,1,3,2,3,4,1,4,1,1,1,3,3,2,1,2,4,3,2,1,2,1,2,1,4,4,2,1,4,4,3,3,2,3,4,3,1,4,4)
tertileGroups  <- c(1,2,3,1,2,2,2,3,1,3,1,1,1,2,2,2,1,1,3,2,1,1,2,1,2,1,3,3,2,1,3,3,3,3,2,3,3,2,1,3,3)
medianGroups   <- c(1,1,2,1,2,1,2,2,1,2,1,1,1,2,2,1,1,1,2,2,1,1,1,1,1,1,2,2,1,1,2,2,2,2,1,2,2,2,1,2,2)

split <- function(probs) {
  q <- unname(quantile(x, probs, type = 7))
  list(q = q, g = cut(x, c(-Inf, q, Inf), right = TRUE, labels = FALSE))
}
all_groups <- function(g) {
  f <- survdiff(Surv(t, e) ~ factor(g)); print(f)
  k <- length(f$n); w <- seq_len(k)
  U <- sum(w * (f$obs - f$exp)); V <- drop(t(w) %*% f$var %*% w)
  list(f = f, df = k - 1, p = pchisq(f$chisq, k - 1, lower.tail = FALSE),
       U = U, V = V, tchisq = U^2 / V, tp = pchisq(U^2 / V, 1, lower.tail = FALSE),
       tz = U / sqrt(V))
}
two_arm <- function(keep, top) {
  tt <- t[keep]; ee <- e[keep]
  f <- survdiff(Surv(tt, ee) ~ factor(top, levels = c(1, 0))); print(f)
  fit <- coxph(Surv(tt, ee) ~ top, ties = "breslow"); print(fit)
  oe <- f$obs[1] - f$exp[1]
  list(p = pchisq(f$chisq, 1, lower.tail = FALSE), oe = oe, z = oe / sqrt(f$var[1, 1]),
       beta = unname(coef(fit)), se = unname(sqrt(diag(vcov(fit)))),
       hr = exp(unname(coef(fit))))
}
p17 <- function(v) paste(format(v, digits = 17), collapse = ", ")

## ---------------------------------------------------------------------------------------
section("Median split (the unchanged path): aMedianRequestRunsTheMedianPath")
m <- median(x); high <- as.numeric(x > m)
show("cutoff", m); show("n High, n Low", c(sum(high), sum(1 - high)))
check(at(260), "median cutoff", m, "5.06", kind = "exact")
check(at(261), "High n", sum(high), "20", kind = "exact")
check(at(262), "Low n", sum(1 - high), "21", kind = "exact")
check(at(278), "arms == medianGroups (all 41)", as.numeric(all(high + 1 == medianGroups)), "1", kind = "exact")
md <- two_arm(rep(TRUE, length(x)), high)
check(at(283), "log-rank p", md$p, "0.40362708343775094", 1e-10)
check(at(284), "O-E (High)", md$oe, "2.2138537667095406", 1e-10)
check(at(285), "Breslow HR (High v Low)", md$hr, "1.3735771432892057", 1e-8)

## ---------------------------------------------------------------------------------------
section("Ties at a cut stay LOWER (tiesStayInTheLowerGroup)")
v8 <- c(1, 2, 3.52, 3.52, 5, 6, 7, 8)
q8 <- unname(quantile(v8, 1/3, type = 7)); g8 <- cut(v8, c(-Inf, q8, Inf), right = TRUE, labels = FALSE)
show("n = 8, first tertile cut", q8); show("its membership", g8)
check(at(319), "n=8 tertile cut", q8, "3.52", kind = "exact")
check(at(320), "p1..p4 in group 1", as.numeric(all(g8[1:4] == 1)), "1", kind = "exact")
check(at(334), "sortedType7Quantile(1/3)", q8, "3.52", kind = "exact")
qs <- split(c(.25, .5, .75))
check(at(328), "fixture first quartile cut", qs$q[1], "3.52", kind = "exact")
check(at(330), "patient 13 (x = 3.52) in Q1", as.numeric(qs$g[13] == 1), "1", kind = "exact")
check(at(331), "patient 26 (x = 3.52) in Q1", as.numeric(qs$g[26] == 1), "1", kind = "exact")

## ---------------------------------------------------------------------------------------
section("Quartiles, all groups (quartilesAllGroupsMatchR)")
show("cuts", qs$q); show("group sizes", as.vector(table(qs$g)))
qa <- all_groups(qs$g)
show("var matrix (row-major)", as.vector(t(qa$f$var)))
show("trend U, V, chisq, p, z", c(qa$U, qa$V, qa$tchisq, qa$tp, qa$tz))
check(at(456), "Q cut 1", qs$q[1], "3.52", kind = "exact")
check(at(456), "Q cut 2", qs$q[2], "5.0599999999999996", kind = "exact")
check(at(456), "Q cut 3", qs$q[3], "6.4699999999999998", kind = "exact")
check(at(457), "Q sizes == 12, 9, 10, 10", as.numeric(all(table(qs$g) == c(12, 9, 10, 10))), "1", kind = "exact")
check(at(462), "membership == quartileGroups", as.numeric(all(qs$g == quartileGroups)), "1", kind = "exact")
check(at(465), "observed == 7, 6, 8, 9", as.numeric(all(qa$f$obs == c(7, 6, 8, 9))), "1", kind = "exact")
check(at(466), "expected Q1", qa$f$exp[1], "4.8654504797421971", 1e-10)
check(at(467), "expected Q2", qa$f$exp[2], "10.3484032869673399", 1e-10)
check(at(468), "expected Q3", qa$f$exp[3], "6.9924909324060929", 1e-10)
check(at(469), "expected Q4", qa$f$exp[4], "7.7936553008843665", 1e-10)
check(at(470), "variance[0] = var[1,1]", qa$f$var[1, 1], "3.5088602624805212", 1e-10)
check(at(471), "variance[5] = var[2,2]", qa$f$var[2, 2], "6.0324918645202148", 1e-10)
check(at(472), "chisq (df 3)", qa$f$chisq, "3.5996422102814267", 1e-10)
check(at(473), "df", qa$df, "3", kind = "exact")
check(at(474), "p", qa$p, "0.30806694156587044", 1e-10)
check(at(475), "trend U", qa$U, "1.2856489455673783", 1e-10)
check(at(476), "trend V", qa$V, "30.510398237609632", 1e-9)
check(at(477), "trend chisq", qa$tchisq, "0.054174750469202969", 1e-10)
check(at(478), "trend p", qa$tp, "0.81595189083767239", 1e-10)
check(at(479), "trend z", qa$tz, "0.23275470020861652", 1e-10)
# overallSurvivalAgreesWithTheEventPath: the same numbers through the overall-survival path.
check(at(537), "Q sizes (OS path)", as.numeric(all(table(qs$g) == c(12, 9, 10, 10))), "1", kind = "exact")
check(at(538), "chisq (OS path)", qa$f$chisq, "3.5996422102814267", 1e-10)
check(at(539), "trend p (OS path)", qa$tp, "0.81595189083767239", 1e-10)

## ---------------------------------------------------------------------------------------
section("Quartiles, extremes: Q4 v Q1 (quartilesExtremesMatchR)")
keep <- qs$g == 4 | qs$g == 1; top <- as.numeric(qs$g[keep] == 4)
qe <- two_arm(keep, top)
check(at(488), "excluded (Q2 + Q3)", sum(!keep), "19", kind = "exact")
check(at(490), "Q4 n", sum(top), "10", kind = "exact")
check(at(491), "Q1 n", sum(1 - top), "12", kind = "exact")
check(at(493), "log-rank p", qe$p, "0.44552320664064071", 1e-10)
check(at(494), "O-E (Q4)", qe$oe, "-1.2755763972869243", 1e-10)
check(at(495), "z (Q4)", qe$z, "-0.76289971425979763", 1e-10)
check(at(496), "Breslow HR (Q4 v Q1)", qe$hr, "0.63074985785926885", 1e-8)
check(at(497), "Breslow log HR", qe$beta, "-0.46084591681292741", 1e-8)
check(at(498), "se(log HR)", qe$se, "0.60847960667484868", 1e-8)

## ---------------------------------------------------------------------------------------
section("Tertiles, all groups and extremes (tertilesMatchR)")
ts <- split(c(1/3, 2/3))
show("cuts", ts$q); show("group sizes", as.vector(table(ts$g)))
ta <- all_groups(ts$g)
show("trend U, V, chisq, p, z", c(ta$U, ta$V, ta$tchisq, ta$tp, ta$tz))
# R 4.6.1 reads this decimal string as 3.90333333333333376558, whereas the
# Swift literal and R's quantile are 3.903333333333333321491. The exact hex
# spelling avoids a false reference failure without changing the equality gate.
check(at(506), "T cut 1", ts$q[1], "3.9033333333333333", kind = "exact",
      literal_hex = "0x1.f3a06d3a06d3ap+1")
check(at(506), "T cut 2", ts$q[2], "5.5166666666666666", kind = "exact")
check(at(507), "T sizes == 14, 13, 14", as.numeric(all(table(ts$g) == c(14, 13, 14))), "1", kind = "exact")
check(at(511), "membership == tertileGroups", as.numeric(all(ts$g == tertileGroups)), "1", kind = "exact")
check(at(513), "observed == 7, 11, 12", as.numeric(all(ta$f$obs == c(7, 11, 12))), "1", kind = "exact")
check(at(514), "expected T1", ta$f$exp[1], "7.7288180344090112", 1e-10)
check(at(515), "expected T2", ta$f$exp[2], "13.7599360463160174", 1e-10)
check(at(516), "expected T3", ta$f$exp[3], "8.5112459192749785", 1e-10)
check(at(517), "chisq (df 2)", ta$f$chisq, "2.1433496691179204", 1e-10)
check(at(518), "df", ta$df, "2", kind = "exact")
check(at(519), "p", ta$p, "0.34243451571283934", 1e-10)
check(at(520), "trend U", ta$U, "4.2175721151340184", 1e-10)
check(at(521), "trend V", ta$V, "15.658932390903564", 1e-9)
check(at(522), "trend chisq", ta$tchisq, "1.1359595981581236", 1e-10)
check(at(523), "trend p", ta$tp, "0.28650770645299395", 1e-10)
keep3 <- ts$g == 3 | ts$g == 1; top3 <- as.numeric(ts$g[keep3] == 3)
te <- two_arm(keep3, top3)
check(at(526), "excluded (T2)", sum(!keep3), "13", kind = "exact")
check(at(527), "log-rank p (T3 v T1)", te$p, "0.37469284857991775", 1e-10)
check(at(528), "O-E (T3)", te$oe, "1.8697135154595781", 1e-10)
check(at(529), "Breslow HR (T3 v T1)", te$hr, "1.539062838826649", 1e-8)

report()
