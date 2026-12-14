# Clean-room acceptance oracle for FoxCore's contingency statistics (RNABrowser-h1o6, spec
# sections 18-22): fisher.test (2 x 2 p, conditional MLE odds ratio and its interval for every
# alternative and two levels, zero cells, r x c p by enumeration near GeneFox's 1,000,000-table
# limit, and the tie-tolerance probes), chisq.test (Yates on and off, r x c) and phyper (both
# tails at extreme q). R is run only as a black box; every value printed with %.17g.
#
# The r x c tie probes are 2 x 3 tables with exactly one neighbouring table (1 + d) times as
# probable as the observed one (d from exact rational arithmetic, independent of R). R keeps
# the neighbour for d <= 3.452418e-7 and drops it for d >= 3.454275e-7. FEXACT's summation
# differs from the exact rational p by up to 1.7e-11 relative on these, hence their 2e-11 pin.
# The 2 x 2 probe uses fisher.test's `or`: on [[2, 2], [2, 2]], or = (1 + d) 9/4 makes
# P(X = 3) = (1 + d) P(X = 2).
#
# Run (from the repo root):  Rscript Scripts/r-reference/fisher_chisq.R
source("Scripts/r-reference/_common.R")
T <- "FoxKit/Tests/FoxCoreTests/ContingencyCleanRoomTests.swift"
at <- function(test) paste0(T, " ", test)
rows <- function(...) { x <- rbind(...); dimnames(x) <- NULL; x }
fisher4 <- function(where, label, x, lit, tol = 4e-14, ...) {
  r <- fisher.test(x, ...)
  v <- c(r$p.value, unname(r$estimate), r$conf.int)
  show(label, sprintf("%.17g", v))
  names <- c("p", "odds ratio", "conf.int lower", "conf.int upper")
  for (i in 1:4) {
    if (lit[i] %in% c("0.0", "Inf")) check(where, paste(label, names[i]), v[i], lit[i], kind = "exact")
    else check(where, paste(label, names[i]), v[i], lit[i], tol, "rel")
  }
}
fp <- function(x, ...) fisher.test(x, ...)$p.value
chisq <- function(x, ...) suppressWarnings(chisq.test(x, ...))

section("Fisher 2 x 2: section 21 rows")
w <- at("fisherWorkedRows")
fisher4(w, "[[3,1],[1,3]]", rows(c(3,1),c(1,3)), c("0.4857142857142856", "6.4083088670057906", "0.21173291530550312", "621.93375054541684"))
fisher4(w, "[[10,2],[3,15]]", rows(c(10,2),c(3,15)), c("0.00053672411914343593", "21.305331275016748", "2.7534383656420318", "300.682787419401"))
fisher4(w, "[[10,2],[3,15]] less", rows(c(10,2),c(3,15)), c("0.99998451901868612", "21.305331275016748", "0.0", "199.58806211657014"), alternative = "less")
fisher4(w, "[[10,2],[3,15]] greater", rows(c(10,2),c(3,15)), c("0.00046518094336290487", "21.305331275016748", "3.5092627595025374", "Inf"), alternative = "greater")
fisher4(w, "[[5,5],[5,5]]", rows(c(5,5),c(5,5)), c("1.0", "1.0", "0.12589161533593668", "7.9433407644467859"))
fisher4(w, "[[12,5],[7,7]] 0.9", rows(c(12,5),c(7,7)), c("0.28830810401250967", "2.3307237306298583", "0.54796090632141714", "10.570421513757159"), conf.level = 0.9)

section("Fisher 2 x 2: one-sided alternatives at 0.99, a gene-set-sized table, a sparse one")
w <- at("oneSided")
fisher4(w, "[[12,5],[7,7]] less 0.99", rows(c(12,5),c(7,7)), c("0.93869839273911437", "2.3307237306298583", "0.0", "18.335080233140889"), alternative = "less", conf.level = 0.99)
fisher4(w, "[[12,5],[7,7]] greater 0.99", rows(c(12,5),c(7,7)), c("0.2117915235930419", "2.3307237306298583", "0.33529549874252229", "Inf"), alternative = "greater", conf.level = 0.99)
fisher4(w, "[[40,960],[160,18840]] greater", rows(c(40,960),c(160,18840)), c("3.9860455633792195e-14", "4.9054179759617158", "3.567735964731801", "Inf"), alternative = "greater")
fisher4(w, "[[2,250],[30,3000]]", rows(c(2,250),c(30,3000)), c("1.0", "0.80003434133565221", "0.092116877058664115", "3.1845461700394067"))

section("Fisher 2 x 2: zero cells, CI [0, x] or [x, Inf]")
w <- at("zeroCells")
fisher4(w, "[[0,5],[6,2]]", rows(c(0,5),c(6,2)), c("0.020979020979020987", "0.0", "0.0", "0.82577183519107067"))
fisher4(w, "[[0,5],[6,2]] less", rows(c(0,5),c(6,2)), c("0.016317016317016316", "0.0", "0.0", "0.58479766599895489"), alternative = "less")
fisher4(w, "[[0,5],[6,2]] greater", rows(c(0,5),c(6,2)), c("1.0", "0.0", "0.0", "Inf"), alternative = "greater")
fisher4(w, "[[7,0],[0,9]]", rows(c(7,0),c(0,9)), c("8.7412587412587331e-05", "Inf", "6.65151108493985", "Inf"))
fisher4(w, "[[7,0],[0,9]] less", rows(c(7,0),c(0,9)), c("1.0", "Inf", "0.0", "Inf"), alternative = "less")
fisher4(w, "[[7,0],[0,9]] greater", rows(c(7,0),c(0,9)), c("8.7412587412587426e-05", "Inf", "9.5031205056296795", "Inf"), alternative = "greater")
fisher4(w, "[[0,3],[0,4]]", rows(c(0,3),c(0,4)), c("1.0", "0.0", "0.0", "Inf"))

section("Fisher r x c: section 21 rows and 993,003 tables (inside the limit)")
w <- at("fisherLargerTables")
check(w, "2 x 3 [[2,3,1],[4,0,5]]", fp(rows(c(2,3,1),c(4,0,5))), "0.083916083916084044", 5e-13, "rel")
check(w, "3 x 3 all 3s", fp(matrix(3, 3, 3)), "0.99999999999999256", 5e-13, "rel")
check(w, "3 x 3 diagonal 5", fp(diag(5, 3)), "7.9285793571507712e-06", 5e-13, "rel")
check(w, "3 x 4 with 993,003 tables", fp(rows(c(10,5,0,2),c(4,8,5,4),c(2,4,11,7)), workspace = 4e8), "0.00094124128370371254", 1e-11, "rel")
show("3 x 4 with 1,077,742 tables (GeneFox refuses)", sprintf("%.17g", fp(rows(c(10,5,0,2),c(4,8,5,4),c(2,4,11,8)), workspace = 4e8)))

section("Tie tolerance: 2 x 2 via `or`")
w <- at("twoByTwoTolerance")
check(w, "d = 9.9e-8 kept", fp(rows(c(2,2),c(2,2)), or = (1 + 9.9e-8) * 9 / 4), "1.0", 1e-14, "rel")
check(w, "d = 1.01e-7 dropped", fp(rows(c(2,2),c(2,2)), or = (1 + 1.01e-7) * 9 / 4), "0.57331379985060282", 1e-13, "rel")
check(w, "or = 9/4 exactly", fp(rows(c(2,2),c(2,2)), or = 9 / 4), "1.0", 1e-14, "rel")

section("Tie tolerance: r x c (2 x 3 near-tie probes)")
w <- at("largerTableTolerance")
check(w, "d = 3.452418e-7 kept", fp(rows(c(72,27,80),c(50,21,8))), "6.9067353037726122e-08", 2e-11, "rel")
check(w, "d = 3.454275e-7 dropped", fp(rows(c(26,128,164),c(68,28,175))), "3.2213278089183388e-19", 2e-11, "rel")
check(w, "d = 1.706455e-7 kept", fp(rows(c(76,47,16),c(108,12,37))), "2.5978907139910064e-08", 2e-11, "rel")
check(w, "d = 9.691643e-9 kept", fp(rows(c(61,65,72),c(78,17,74))), "4.064369038020579e-07", 2e-11, "rel")

section("chisq.test: Yates on and off, r x c")
w <- at("chiSquaredRows")
r <- chisq(rows(c(12,5),c(7,9)))
check(w, "[[12,5],[7,9]] Yates X2", unname(r$statistic), "1.4559963788146839", 4.5e-16, "rel")
check(w, "[[12,5],[7,9]] Yates p", r$p.value, "0.22756821457580992", 2e-14, "rel")
stopifnot(r$method == "Pearson's Chi-squared test with Yates' continuity correction")
r <- chisq(rows(c(12,5),c(7,9)), correct = FALSE)
check(w, "[[12,5],[7,9]] plain X2", unname(r$statistic), "2.4305755196815575", 4.5e-16, "rel")
check(w, "[[12,5],[7,9]] plain p", r$p.value, "0.1189892055321448", 2e-14, "rel")
r <- chisq(rows(c(10,10),c(10,11)))
check(w, "[[10,10],[10,11]] X2", unname(r$statistic), "0.0", kind = "exact")
stopifnot(r$method == "Pearson's Chi-squared test with Yates' continuity correction")
r <- chisq(rows(c(5,5),c(5,5)))
check(w, "[[5,5],[5,5]] X2", unname(r$statistic), "0.0", kind = "exact")
stopifnot(r$method == "Pearson's Chi-squared test")
for (correct in c(TRUE, FALSE)) {
  r <- chisq(rows(c(30,10,4),c(20,5,1)), correct = correct)
  check(w, paste("2 x 3 X2, correct =", correct), unname(r$statistic), "0.89743589743589713", 4.5e-16, "rel")
  check(w, paste("2 x 3 p, correct =", correct), r$p.value, "0.63844614785555009", 2e-14, "rel")
}
r <- chisq(rows(c(200,10),c(10,200)))
check(w, "[[200,10],[10,200]] X2", unname(r$statistic), "340.19999999999999", 4.5e-16, "rel")
check(w, "[[200,10],[10,200]] p", r$p.value, "5.7718388519252397e-76", 2e-14, "rel")
r <- chisq(rows(c(8,3,5,2,9),c(4,7,6,3,2),c(5,5,1,8,4),c(2,6,7,3,9)))
check(w, "4 x 5 X2", unname(r$statistic), "21.188198076713523", 4.5e-16, "rel")
check(w, "4 x 5 p", r$p.value, "0.047691576327710004", 2e-14, "rel")

section("phyper: both tails, extreme q")
w <- at("phyperTails")
check(w, "phyper(3, 10, 7, 8)", phyper(3, 10, 7, 8), "0.11703002879473487", 6e-14, "rel")
check(w, "phyper(3, 10, 7, 8, upper)", phyper(3, 10, 7, 8, lower.tail = FALSE), "0.8829699712052651", 6e-14, "rel")
check(w, "dhyper(3, 10, 7, 8)", dhyper(3, 10, 7, 8), "0.10366104483751559", 6e-14, "rel")
check(w, "phyper(1, 300, 280, 290)", phyper(1, 300, 280, 290), "0.0", kind = "exact")
check(w, "phyper(289, 300, 280, 290, upper)", phyper(289, 300, 280, 290, lower.tail = FALSE), "1.0670144178412523e-155", 6e-14, "rel")
check(w, "phyper(10, 300, 280, 290)", phyper(10, 300, 280, 290), "1.0670144178412523e-155", 6e-14, "rel")
check(w, "phyper(200, 300, 280, 290, upper)", phyper(200, 300, 280, 290, lower.tail = FALSE), "1.1195541681479355e-17", 6e-14, "rel")
check(w, "phyper(60, 300, 280, 290)", phyper(60, 300, 280, 290), "5.1826624822968043e-54", 6e-14, "rel")
check(w, "phyper(150, 300, 280, 290)", phyper(150, 300, 280, 290), "0.53310716108192124", 6e-14, "rel")
check(w, "phyper(150, 300, 280, 290, upper)", phyper(150, 300, 280, 290, lower.tail = FALSE), "0.46689283891807876", 6e-14, "rel")
check(w, "phyper(40, 200, 19800, 1000)", phyper(40, 200, 19800, 1000), "0.99999999999999212", 6e-14, "rel")
check(w, "phyper(40, 200, 19800, 1000, upper)", phyper(40, 200, 19800, 1000, lower.tail = FALSE), "7.8666785451633713e-15", 6e-14, "rel")
d <- dhyper(0:3, 5, 4, 3)
lit <- c("0.04761904761904763", "0.35714285714285726", "0.47619047619047622", "0.11904761904761897")
for (i in 1:4) check(w, sprintf("dhyper(%d, 5, 4, 3)", i - 1), d[i], lit[i], 6e-14, "rel")

section("log density")
w <- at("logKernel")
check(w, "dhyper(0, 2000, 2000, 2000, log)", dhyper(0, 2000, 2000, 2000, log = TRUE), "-2768.2158435670858", 1e-13, "rel")
check(w, "dhyper(1000, 2000, 2000, 2000, log)", dhyper(1000, 2000, 2000, 2000, log = TRUE), "-3.6798564921260297", 1e-13, "rel")
check(w, "dhyper(3, 10, 7, 8, log)", dhyper(3, 10, 7, 8, log = TRUE), "-2.2666288868046984", 1e-14, "rel")

report()
