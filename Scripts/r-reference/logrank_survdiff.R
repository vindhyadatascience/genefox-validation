# Log-rank (Mantel-Haenszel) test: GeneFox's two-group log-rank vs survival::survdiff.
#
# R call: survdiff(Surv(time, status) ~ group)  (rho = 0, the default: the log-rank test).
# p = pchisq(chisq, df = 1, lower.tail = FALSE) (survdiff's own asymptotic p).
# O - E is survdiff's obs - exp for the arm GeneFox calls group 1; the standardized
# statistic is z = (O - E) / sqrt(var[1, 1]).
# For the small 5 v 5 fixture GeneFox reports an EXACT conditional label-permutation p
# (choose(10, 5) = 252 <= its 20,000 ceiling, SurvivalAnalysis.maximumExactLogRankPermutations):
# every assignment of the pooled rows to a first arm of the observed size is run through
# survdiff, and p = mean(|z_perm| + 1e-12 >= |z_obs|) (GeneFox's own 1e-12 boundary; the
# same enumeration SurvivalScriptEmitter writes into exported scripts).
#
# Run (from the repo root):
#   docker run --rm --platform linux/amd64 -v "$PWD":/work:ro -w /work rocker/r-ver:4.6.1 \
#     Rscript Scripts/r-reference/logrank_survdiff.R
source("Scripts/r-reference/_common.R")
suppressPackageStartupMessages(library(survival))

two_group <- function(time, status, group, first) {
  f <- survdiff(Surv(time, status) ~ group)
  i <- match(paste0("group=", first), names(f$n))
  oe <- f$obs[i] - f$exp[i]
  list(fit = f, chisq = f$chisq, p = pchisq(f$chisq, 1, lower.tail = FALSE),
       oe = oe, z = oe / sqrt(f$var[i, i]))
}

## ---------------------------------------------------------------------------------------
section("LB11k fixture A: 16 White v 14 Asian (SurvivalRunnerTests.swift, LB11kSurvivalFixture)")
# Inputs copied verbatim from LB11kSurvivalFixture.days / .dead.
days <- c(120,700,300,1100,430,150,900,600,410,660,495,300,1300,90,550,1025,
          520,700,1450,380,1500,1900,260,820,640,1210,75,1730,455,980)
dead <- c(1,0,1,0,1,1,0,1,1,1,0,1,0,1,1,1, 0,1,0,1,1,0,1,0,1,0,1,1,0,1)
g <- factor(c(rep("White", 16), rep("Asian", 14)), levels = c("White", "Asian"))
a <- two_group(days, dead, g, "White")
print(a$fit)
show("chisq", a$chisq); show("p", a$p); show("O-E (White)", a$oe); show("z (White)", a$z)
show("events White, Asian", c(sum(dead[g == "White"]), sum(dead[g == "Asian"])))
F <- "FoxKit/Tests/FoxCoreTests/SurvivalRunnerTests.swift"
check(paste0(F, ":373"), "log-rank p", a$p, "0.13583923781523405", 1e-12)
check(paste0(F, ":374"), "O-E (White)", a$oe, "3.0366499969328702", 1e-10)
check(paste0(F, ":375"), "z (White)", a$z, "1.4914658227916282", 1e-10)
check(paste0(F, ":377"), "events White", sum(dead[g == "White"]), "11", kind = "exact")
check(paste0(F, ":378"), "events Asian", sum(dead[g == "Asian"]), "8", kind = "exact")
check(paste0(F, ":395"), "log-rank p (PanCan endpoint)", a$p, "0.13583923781523405", 1e-12)
check(paste0(F, ":703"), "log-rank p (survival card)", a$p, "0.13583923781523405", 1e-12)

## ---------------------------------------------------------------------------------------
section("LB11k fixture B: 5 White v 5 Asian, exact label permutation (SurvivalRunnerTests.swift)")
# Inputs copied verbatim from LB11kSurvivalFixture.smallRaceCases.
sdays <- c(100, 250, 400, 610, 900, 150, 300, 320, 700, 1000)
sdead <- c(1, 1, 0, 1, 1, 1, 1, 1, 0, 1)
sg <- factor(c(rep("White", 5), rep("Asian", 5)), levels = c("Asian", "White"))
# GeneFox draws (and tests) Asian first: equal sizes, the tie broken by label.
b <- two_group(sdays, sdead, sg, "Asian")
print(b$fit)
obs_abs_z <- abs(b$z)
idx <- combn(length(sdays), 5)
perm_abs_z <- apply(idx, 2, function(first) {
  lab <- rep("second", length(sdays)); lab[first] <- "first"
  f <- tryCatch(survdiff(Surv(sdays, sdead) ~ factor(lab, levels = c("first", "second"))),
                error = function(e) NULL)
  if (is.null(f) || !is.finite(f$chisq)) 0 else sqrt(max(f$chisq, 0))
})
exact_p <- mean(perm_abs_z + 1e-12 >= obs_abs_z)
show("assignments enumerated", ncol(idx))
show("|z_obs|", obs_abs_z); show("exact permutation p", exact_p)
show("O-E (Asian)", b$oe); show("asymptotic survdiff p (NOT what GeneFox reports)", b$p)
check(paste0(F, ":407"), "exact permutation p", exact_p, "0.6428571428571429", 1e-12)
check(paste0(F, ":408"), "O-E (Asian)", b$oe, "-0.62698412698412653", 1e-10)

## ---------------------------------------------------------------------------------------
section("LB11m signature survival fixture: median split, 12 High v 12 Low (SignatureRunnerTests.swift)")
# Inputs copied verbatim from LB11mSignatureFixture.survivalScores / survivalDays / survivalDead.
score <- c(1.62, 1.85, -0.40, 2.10, 0.95, -1.20, 0.30, 1.40, -0.75, 1.10, 0.55, 1.35,
           -0.60, 0.25, 0.80, 1.95, -0.90, 0.20, 1.25, -0.30, 0.65, 1.70, -1.05, 0.40)
sdays2 <- c(120, 1500, 300, 2200, 860, 150, 1800, 600, 410, 1320, 990, 300,
            2600, 90, 1100, 2050, 520, 700, 1450, 380, 1500, 1900, 260, 820)
sdead2 <- c(1,0,1,0,1,1,0,1,1,1,0,1, 0,1,1,1,0,1,0,1,1,0,1,0)
# GeneFox's median split: cutoff = median (mean of the middle two for even n); High = score > cutoff.
cutoff <- median(score)
grp <- factor(ifelse(score > cutoff, "High", "Low"), levels = c("High", "Low"))
show("cutoff (median)", cutoff); show("n High, n Low", as.vector(table(grp)))
s <- two_group(sdays2, sdead2, grp, "High")
print(s$fit)
show("chisq", s$chisq)
G <- "FoxKit/Tests/FoxCoreTests/SignatureRunnerTests.swift"
check(paste0(G, ":604"), "median cutoff, printed \"0.60\"", as.numeric(sprintf("%.2f", cutoff)), "0.60", kind = "exact")
check(paste0(G, ":605"), "realized n High (== 12)", sum(grp == "High"), "12", kind = "exact")
check(paste0(G, ":605"), "realized n Low (== 12)", sum(grp == "Low"), "12", kind = "exact")
check(paste0(G, ":580"), "events High", sum(sdead2[grp == "High"]), "8", kind = "exact")
check(paste0(G, ":581"), "events Low", sum(sdead2[grp == "Low"]), "7", kind = "exact")
check(paste0(G, ":585 (comment)"), "survdiff chisq", s$chisq, "0.50955268728167691", kind = "exact")
check(paste0(G, ":587"), "log-rank p", s$p, "0.47533255846536576", 1e-12)
check(paste0(G, ":588"), "O-E (High)", s$oe, "-1.3075934721714777", 1e-12)
check(paste0(G, ":589"), "z (High)", s$z, "-0.71382959260714096", 1e-12)
check(paste0(G, ":656"), "log-rank p (PanCan endpoint)", s$p, "0.47533255846536576", 1e-12)

## ---------------------------------------------------------------------------------------
section("SurvivalScriptEmitterTests fixture: 10 High v 10 Low (Tests/LocusTests)")
# Inputs copied verbatim from SurvivalScriptEmitterTests.fixture(). choose(20, 10) = 184,756
# is above the exact ceiling, so GeneFox reports survdiff's asymptotic tail.
hi_t <- c(5, 8, 8, 12, 15, 20, 25, 30, 35, 40); hi_e <- c(1,1,1,1,0,1,1,0,1,0)
lo_t <- c(10, 18, 22, 22, 30, 33, 40, 45, 50, 60); lo_e <- c(0,1,1,0,1,0,1,0,1,0)
eg <- factor(c(rep("High", 10), rep("Low", 10)), levels = c("High", "Low"))
e <- two_group(c(hi_t, lo_t), c(hi_e, lo_e), eg, "High")
print(e$fit)
show("O-E (High)", e$oe)
H <- "Tests/LocusTests/SurvivalScriptEmitterTests.swift"
check(paste0(H, ":72"), "log-rank chisq", e$chisq, "3.0766979903", 1e-7, kind = "lt")
check(paste0(H, ":73"), "log-rank p", e$p, "0.0794216183", 1e-7, kind = "lt")

## ---------------------------------------------------------------------------------------
section("RNABrowser-327.4 LOGRANK-COMPLETE: chi-square, df, obs and exp (SurvivalCompletenessTests.swift)")
# survdiff's chisq, obs, exp and var for two groups; df = groups - 1 = 1. GeneFox's
# LogRankComparison.chiSquare is (O-E)^2 / V for group 1, survdiff's quadratic form for two
# groups. exp counts every death time, including one with a single patient at risk.
C <- "FoxKit/Tests/FoxCoreTests/SurvivalCompletenessTests.swift"
check(paste0(C, ":318"), "chisq White v Asian", a$fit$chisq, "2.2244703005555038", 1e-12)
check(paste0(C, ":321"), "obs White", a$fit$obs[1], "11.0", kind = "exact")
check(paste0(C, ":321"), "obs Asian", a$fit$obs[2], "8.0", kind = "exact")
check(paste0(C, ":322"), "exp White", a$fit$exp[1], "7.9633500030671298", 1e-10)
check(paste0(C, ":323"), "exp Asian", a$fit$exp[2], "11.0366499969328675", 1e-10)
check(paste0(C, ":324"), "var[1,1]", a$fit$var[1, 1], "4.1453658435312066", 1e-10)
check(paste0(C, ":397"), "CSV chisq (categorical race)", a$fit$chisq, "2.2244703005555038", 1e-12)
check(paste0(C, ":399"), "CSV exp White", a$fit$exp[1], "7.9633500030671298", 1e-10)
check(paste0(C, ":401"), "CSV z White", a$z, "1.4914658227916282", 1e-10)
asian_z <- (a$fit$obs[2] - a$fit$exp[2]) / sqrt(a$fit$var[2, 2])
check(paste0(C, ":405"), "CSV z Asian (own O-E / sqrt(V22))", asian_z, "-1.4914658227916282", 1e-10)
check(paste0(C, ":406"), "GroupedSurvival.logRankChiSquare", a$fit$chisq, "2.2244703005555038", 1e-12)
check(paste0(C, ":343"), "chisq signature High v Low", s$fit$chisq, "0.50955268728167691", 1e-12)
check(paste0(C, ":345"), "obs High", s$fit$obs[1], "8.0", kind = "exact")
check(paste0(C, ":345"), "obs Low", s$fit$obs[2], "7.0", kind = "exact")
check(paste0(C, ":346"), "exp High", s$fit$exp[1], "9.3075934721714777", 1e-10)
check(paste0(C, ":347"), "exp Low", s$fit$exp[2], "5.6924065278285223", 1e-10)
# Alternating deaths at days 1..6: the last death has one patient at risk.
lt <- c(1, 3, 5, 2, 4, 6); lg <- factor(c(1, 1, 1, 2, 2, 2))
l <- survdiff(Surv(lt, rep(1, 6)) ~ lg)
print(l)
check(paste0(C, ":357"), "obs group 1 (== 3)", l$obs[1], "3.0", kind = "exact")
check(paste0(C, ":358"), "exp group 1", l$exp[1], "2.2333333333333334", 1e-12)
check(paste0(C, ":359"), "exp group 2 (counts the lone survivor's death)", l$exp[2], "3.7666666666666666", 1e-12)
check(paste0(C, ":360"), "chisq", l$chisq, "0.48487626031164066", 1e-12)

## ---------------------------------------------------------------------------------------
section("RNABrowser-327.5 KGROUP-LOGRANK: three races, Unknown excluded (SurvivalCompletenessTests.swift)")
# R call: survdiff(Surv(t, e) ~ g, subset = !is.na(g)), race "Unknown" coded NA, levels in
# GeneFox's drawn order (White, Black, Asian); p = pchisq(chisq, 2, lower.tail = FALSE).
wd <- c(150, 320, 410, 600, 720, 880, 1010, 1200, 1350, 1500, 1800, 2100); we <- c(1, 1, 0, 1, 1, 0, 1, 0, 1, 0, 0, 1)
bd <- c(90, 200, 260, 330, 450, 520, 700, 940, 1100, 1300); be <- c(1, 1, 1, 0, 1, 1, 1, 0, 1, 0)
ad <- c(400, 650, 900, 1200, 1400, 1700, 1950, 2300, 2600); ae <- c(1, 0, 1, 0, 0, 1, 0, 1, 0)
ud <- c(60, 120, 180, 240, 300, 360); ue <- c(1, 1, 1, 1, 1, 1)
kt <- c(wd, bd, ad, ud); ke <- c(we, be, ae, ue)
race <- c(rep("White", 12), rep("Black", 10), rep("Asian", 9), rep(NA, 6))
g3 <- factor(race, levels = c("White", "Black", "Asian"))
k3 <- survdiff(Surv(kt, ke) ~ g3, subset = !is.na(g3))
print(k3)
k3p <- pchisq(k3$chisq, length(k3$n) - 1, lower.tail = FALSE)
show("df", length(k3$n) - 1); show("p", k3p)
check(paste0(C, ":442"), "k=3 chisq", k3$chisq, "7.1897729237875261", 1e-10)
check(paste0(C, ":443"), "k=3 df (== 2)", length(k3$n) - 1, "2", kind = "exact")
check(paste0(C, ":444"), "k=3 p", k3p, "0.027463801186983057", 1e-12)
check(paste0(C, ":446"), "obs White", k3$obs[1], "7.0", kind = "exact")
check(paste0(C, ":446"), "obs Black", k3$obs[2], "7.0", kind = "exact")
check(paste0(C, ":446"), "obs Asian", k3$obs[3], "4.0", kind = "exact")
check(paste0(C, ":447"), "exp White", k3$exp[1], "6.7604333550954268", 1e-10)
check(paste0(C, ":448"), "exp Black", k3$exp[2], "3.2579137798467883", 1e-10)
check(paste0(C, ":449"), "exp Asian", k3$exp[3], "7.9816528650577849", 1e-10)
check(paste0(C, ":450"), "var[Black, Black]", k3$var[2, 2], "2.4537744171384728", 1e-10)
check(paste0(C, ":488"), "k=3 p (CSV cell)", k3p, "0.027463801186983057", 1e-12)
# What the old code would have tested: Unknown as a fourth group (shown, not pinned).
k4 <- survdiff(Surv(kt, ke) ~ factor(ifelse(is.na(race), "Unknown", race)))
show("WRONG: Unknown tested as a level, chisq / p on 3 df", c(k4$chisq, pchisq(k4$chisq, 3, lower.tail = FALSE)))
# Two races plus five "Not Reported": with subset = !is.na(race) the test is fixture A's.
nd <- c(days, 50, 70, 110, 130, 170); ne <- c(dead, 1, 1, 1, 1, 1)
nr <- c(rep("White", 16), rep("Asian", 14), rep(NA, 5))
n2 <- survdiff(Surv(nd, ne) ~ factor(nr, levels = c("White", "Asian")), subset = !is.na(nr))
n2p <- pchisq(n2$chisq, 1, lower.tail = FALSE)
check(paste0(C, ":499"), "Not Reported excluded: p", n2p, "0.13583923781523405", 1e-12)
check(paste0(C, ":500"), "Not Reported excluded: chisq", n2$chisq, "2.2244703005555038", 1e-12)
check(paste0(C, ":501"), "Not Reported excluded: O-E (White)", n2$obs[1] - n2$exp[1], "3.0366499969328702", 1e-10)

## ---------------------------------------------------------------------------------------
section("RNABrowser-327.5: an ineligible level dropped; every eligible level tested past the cap")
# A level below the per-group floor (3 patients, 3 events) is dropped, as if coded NA:
# survdiff(..., subset = g in the eligible levels). The three-race fixture plus "Other"
# (500, 800, 1000 days; dead 1, 0, 1: two events) gives the same test as above.
od <- c(kt, 500, 800, 1000); oe <- c(ke, 1, 0, 1); orace <- c(race, rep("Other", 3))
eligible <- orace %in% c("White", "Black", "Asian")
ko <- survdiff(Surv(od, oe) ~ factor(orace, levels = c("White", "Black", "Asian")), subset = eligible)
kop <- pchisq(ko$chisq, length(ko$n) - 1, lower.tail = FALSE)
show("events per level", tapply(oe, ifelse(is.na(orace), "NA", orace), sum))
check(paste0(C, ":530"), "Other dropped: chisq", ko$chisq, "7.1897729237875261", 1e-10)
check(paste0(C, ":531"), "Other dropped: p", kop, "0.027463801186983057", 1e-12)
# LB11kSurvivalFixture.racedCohort([5, 4, 3], races: white, asian, other): patient s has
# 100 + 37 s days and dies unless s %% 3 == 0. Other (2 events) is dropped; White v Asian
# (5 v 4, choose(9, 5) = 126 <= 20,000) gets the exact label permutation.
rs <- 0:11; rt <- 100 + 37 * rs; re <- as.numeric(rs %% 3 != 0)
rg <- c(rep("White", 5), rep("Asian", 4), rep("Other", 3))
rk <- rg != "Other"
rf <- survdiff(Surv(rt, re) ~ factor(rg, levels = c("White", "Asian")), subset = rk)
print(rf)
tt <- rt[rk]; ee <- re[rk]
rz <- (rf$obs[1] - rf$exp[1]) / sqrt(rf$var[1, 1])
ridx <- combn(length(tt), 5)
rpz <- apply(ridx, 2, function(first) {
  lab <- rep("second", length(tt)); lab[first] <- "first"
  f <- tryCatch(survdiff(Surv(tt, ee) ~ factor(lab, levels = c("first", "second"))), error = function(e) NULL)
  if (is.null(f) || !is.finite(f$chisq)) 0 else sqrt(max(f$chisq, 0))
})
rexact <- mean(rpz + 1e-12 >= abs(rz))
check(paste0(C, ":550"), "White v Asian exact permutation p", rexact, "0.03968253968253968", 1e-12)
check(paste0(C, ":551"), "White v Asian chisq", rf$chisq, "5.3477718915549994", 1e-10)
check(paste0(C, ":552"), "exp White", rf$exp[1], "1.1285714285714286", 1e-10)
# Eight eligible races (48 patients; patient s has 100 + 37 ((7 s) mod 48) days and dies
# unless s %% 4 == 0). GeneFox draws six; the test is over all eight, as plain survdiff.
sizes <- c(9, 8, 7, 6, 5, 5, 4, 4)
races8 <- c("White", "Black", "Asian", "Other", "Pacific", "Native", "Mixed", "Arab")
ms <- 0:47; mt <- 100 + 37 * ((ms * 7) %% 48); me <- as.numeric(ms %% 4 != 0)
mg <- rep(races8, sizes)
m8 <- survdiff(Surv(mt, me) ~ factor(mg, levels = races8))
print(m8)
m8p <- pchisq(m8$chisq, length(m8$n) - 1, lower.tail = FALSE)
check(paste0(C, ":564"), "eight levels: df (== 7)", length(m8$n) - 1, "7", kind = "exact")
check(paste0(C, ":565"), "eight levels: chisq", m8$chisq, "5.3018479743882665", 1e-10)
check(paste0(C, ":566"), "eight levels: p", m8p, "0.62317948226317121", 1e-12)
check(paste0(C, ":583"), "obs Arab (== 3)", m8$obs[8], "3.0", kind = "exact")
check(paste0(C, ":584"), "exp Arab", m8$exp[8], "3.5043145231829449", 1e-10)
check(paste0(C, ":585"), "exp White", m8$exp[1], "4.3532655251748640", 1e-10)
m6 <- survdiff(Surv(mt, me) ~ factor(mg), subset = !(mg %in% c("Arab", "Mixed")))
show("WRONG: only the six drawn levels, chisq", m6$chisq)

report()
