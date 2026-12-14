# R reference for multivariable inference (partial/semi-partial correlation, OLS linear regression
# with interaction, binary logistic regression with interaction) and linear batch correction
# matching limma::removeBatchEffect (RNABrowser-t35).
# Pinned by FoxKit/Tests/FoxCoreTests/MultivariableAndBatchCorrectionTests.swift.
source("Scripts/r-reference/_common.R")
set_meta(
  method = "multivariable_and_batch",
  r_call = "stats::lm(outcome ~ x + z1 + z2 + x:z1), stats::glm(outcome ~ g1 + g2 + g1:g2, family = binomial(), control = glm.control(epsilon = 1e-15, maxit = 100)), residual partial/semi-partial correlation, contr.sum linear batch removal"
)

F <- "FoxKit/Tests/FoxCoreTests/MultivariableAndBatchCorrectionTests.swift"

section("Partial & semi-partial correlation (Pearson & Spearman)")
x <- c(1.2, 2.5, 3.1, 4.8, 5.0, 6.2, 7.1, 8.4, 9.0, 10.5, 11.2, 12.8)
y <- c(2.1, 3.8, 4.0, 6.9, 6.1, 8.8, 9.2, 11.5, 10.9, 13.8, 14.2, 16.9)
z1 <- c(0.5, 1.0, 1.8, 1.5, 2.2, 2.9, 3.1, 3.9, 4.0, 4.8, 5.2, 6.0)
z2 <- c(10, 12, 9, 15, 11, 14, 16, 13, 18, 17, 19, 20)

rx <- resid(lm(x ~ z1 + z2))
ry <- resid(lm(y ~ z1 + z2))
r_p <- cor(rx, ry)
r_sp <- cor(rx, y)
df_p <- length(x) - 2 - 2
t_p <- r_p * sqrt(df_p / (1 - r_p^2))
p_p <- 2 * pt(abs(t_p), df = df_p, lower.tail = FALSE)

check(paste0(F, ":23"), "Pearson partial r", r_p, "0.73900587591363", tol = 1e-10)
check(paste0(F, ":24"), "Pearson semi-partial r", r_sp, "0.10768410283147", tol = 1e-10)
check(paste0(F, ":25"), "Pearson partial t", t_p, "3.10260862417204", tol = 1e-10)
check(paste0(F, ":26"), "Pearson partial p", p_p, "0.01460796763616", tol = 1e-10)

rx_s <- resid(lm(rank(x) ~ rank(z1) + rank(z2)))
ry_s <- resid(lm(rank(y) ~ rank(z1) + rank(z2)))
rs_p <- cor(rx_s, ry_s)
ts_p <- rs_p * sqrt(df_p / (1 - rs_p^2))
ps_p <- 2 * pt(abs(ts_p), df = df_p, lower.tail = FALSE)

check(paste0(F, ":31"), "Spearman partial rho", rs_p, "0.68903955404916", tol = 1e-10)
check(paste0(F, ":32"), "Spearman partial t", ts_p, "2.68916011569113", tol = 1e-10)
check(paste0(F, ":33"), "Spearman partial p", ps_p, "0.02753243548020", tol = 1e-10)

section("Multivariable OLS linear regression with interaction (stats::lm)")
df_lm <- data.frame(outcome = y, x = x, z1 = z1, z2 = z2)
fit_lm <- lm(outcome ~ x + z1 + z2 + x:z1, data = df_lm)
sm <- summary(fit_lm)
ci <- confint(fit_lm, level = 0.95)
f_p <- unname(pf(sm$fstatistic[1], sm$fstatistic[2], sm$fstatistic[3], lower.tail = FALSE))

check(paste0(F, ":56"), "lm (Intercept) estimate", sm$coefficients[1, 1], "1.64363868514191", tol = 1e-9)
check(paste0(F, ":57"), "lm (Intercept) SE", sm$coefficients[1, 2], "1.46862115866421", tol = 1e-9)
check(paste0(F, ":58"), "lm (Intercept) p", sm$coefficients[1, 4], "0.29999513935507", tol = 1e-9)
check(paste0(F, ":59"), "lm (Intercept) CI low", ci[1, 1], "-1.82909852303779", tol = 1e-8)
check(paste0(F, ":60"), "lm (Intercept) CI high", ci[1, 2], "5.11637589332160", tol = 1e-8)

check(paste0(F, ":62"), "lm x estimate", sm$coefficients[2, 1], "1.63027879204848", tol = 1e-9)
check(paste0(F, ":63"), "lm x SE", sm$coefficients[2, 2], "0.51106376510042", tol = 1e-9)
check(paste0(F, ":64"), "lm x t", sm$coefficients[2, 3], "3.18997139569881", tol = 1e-9)
check(paste0(F, ":65"), "lm x p", sm$coefficients[2, 4], "0.01527725907036", tol = 1e-9)

check(paste0(F, ":67"), "lm z1 estimate", sm$coefficients[3, 1], "-1.00869650044154", tol = 1e-9)
check(paste0(F, ":68"), "lm z2 estimate", sm$coefficients[4, 1], "-0.09652646055450", tol = 1e-9)
check(paste0(F, ":69"), "lm x:z1 estimate", sm$coefficients[5, 1], "0.02845496493446", tol = 1e-9)
check(paste0(F, ":70"), "lm x:z1 p", sm$coefficients[5, 4], "0.40148990347547", tol = 1e-9)

check(paste0(F, ":72"), "lm R^2", sm$r.squared, "0.99134872577025", tol = 1e-10)
check(paste0(F, ":73"), "lm adj R^2", sm$adj.r.squared, "0.98640514049611", tol = 1e-10)
check(paste0(F, ":74"), "lm RSE", sm$sigma, "0.53880230657402", tol = 1e-10)
check(paste0(F, ":75"), "lm F statistic", unname(sm$fstatistic[1]), "200.53234055776812", tol = 1e-8)
check(paste0(F, ":76"), "lm F p-value", f_p, "0.00000026919107", tol = 1e-10)

section("Multivariable logistic regression with interaction (stats::glm binomial)")
y_bin <- c(0, 1, 0, 1, 0, 1, 0, 1, 1, 1, 0, 0, 1, 0, 1, 0, 1, 1, 0, 1)
g1 <- c(1.0, 2.0, 2.5, 3.0, 4.0, 4.5, 5.0, 5.5, 6.0, 7.0, 1.2, 2.3, 2.8, 3.5, 4.1, 4.8, 5.2, 5.9, 6.1, 7.2)
g2 <- c(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1)
df_glm <- data.frame(outcome = y_bin, g1 = g1, g2 = g2)
fit_glm <- glm(outcome ~ g1 + g2 + g1:g2, data = df_glm, family = binomial(),
               control = glm.control(epsilon = 1e-15, maxit = 100))
sg <- summary(fit_glm)
cig <- exp(confint.default(fit_glm, level = 0.95))
lrt <- fit_glm$null.deviance - fit_glm$deviance
lrt_p <- pchisq(lrt, df = length(coef(fit_glm)) - 1, lower.tail = FALSE)

check(paste0(F, ":110"), "glm (Intercept) estimate", sg$coefficients[1, 1], "-1.67143210852094", tol = 1e-8)
check(paste0(F, ":111"), "glm (Intercept) SE (exact MLE)", sg$coefficients[1, 2], "1.772042174971549", tol = 1e-12)
check(paste0(F, ":112"), "glm (Intercept) p", sg$coefficients[1, 4], "0.34556650887456", tol = 1e-8)

check(paste0(F, ":114"), "glm g1 estimate", sg$coefficients[2, 1], "0.53323716943783", tol = 1e-8)
check(paste0(F, ":115"), "glm g1 SE", sg$coefficients[2, 2], "0.43105675280724", tol = 1e-8)
check(paste0(F, ":116"), "glm g1 odds ratio", exp(sg$coefficients[2, 1]), "1.70444095176002", tol = 1e-8)
check(paste0(F, ":117"), "glm g1 OR CI low", cig[2, 1], "0.73226080217101", tol = 1e-7)
check(paste0(F, ":118"), "glm g1 OR CI high", cig[2, 2], "3.96732823800413", tol = 1e-7)

check(paste0(F, ":120"), "glm g2 estimate", sg$coefficients[3, 1], "-0.58172968189440", tol = 1e-8)
check(paste0(F, ":121"), "glm g1:g2 estimate", sg$coefficients[4, 1], "-0.01223730433269", tol = 1e-8)

check(paste0(F, ":123"), "glm null deviance", fit_glm$null.deviance, "27.52555254854353", tol = 1e-9)
check(paste0(F, ":124"), "glm residual deviance", fit_glm$deviance, "23.69316709663353", tol = 1e-9)
check(paste0(F, ":125"), "glm AIC", fit_glm$aic, "31.69316709663352", tol = 1e-9)
check(paste0(F, ":126"), "glm LRT statistic", lrt, "3.83238545191001", tol = 1e-9)
check(paste0(F, ":127"), "glm LRT p-value", lrt_p, "0.28014156563597", tol = 1e-9)

section("Linear batch correction (contr.sum matching limma::removeBatchEffect)")
batch <- factor(c("B1", "B1", "B1", "B1", "B2", "B2", "B2", "B2", "B3", "B3", "B3", "B3"))
group <- factor(c("Ctrl", "Ctrl", "Treated", "Treated", "Ctrl", "Ctrl", "Treated", "Treated", "Ctrl", "Ctrl", "Treated", "Treated"))
bio_design <- model.matrix(~ group)
contrasts(batch) <- contr.sum(levels(batch))
B <- model.matrix(~ batch)[, -1, drop = FALSE]
X <- cbind(bio_design, B)
gene1 <- c(5.1, 4.9, 8.2, 7.8, 7.0, 7.2, 10.1, 9.9, 3.8, 4.2, 6.9, 7.1)
beta_b <- coef(lm.fit(X, gene1))
adj1 <- gene1 - as.vector(B %*% beta_b[(ncol(bio_design) + 1):ncol(X)])
expected_adj1 <- c("5.45", "5.25", "8.55", "8.15", "5.30", "5.50", "8.40", "8.20", "5.15", "5.55", "8.25", "8.45")
for (idx in seq_along(expected_adj1)) {
  check(paste0(F, ":157"), paste0("batch-adjusted gene1[", idx, "]"), adj1[idx], expected_adj1[idx], tol = 1e-10)
}

report()
