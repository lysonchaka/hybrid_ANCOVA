################################################################################
## Supplementary Code S1
## Analysis script for: "Analysis of covariance for factors with both fixed and
## random levels: prediction, tolerance and membership inference, with an
## application to on-farm maize data" (revised version 3)
##
## Reproduces every table and figure of the case study in the paper and the
## Supplementary Material. The simulation study is in Code S3.
##
## Requirements: R >= 4.3; packages readxl, dplyr, lme4, lmerTest, pbkrtest,
##   emmeans, multcomp, multcompView, ggplot2, glmmTMB.
## Data: place "Chiapas_Field_Data.xlsx" (Verhulst et al., 2021) in the working
##   directory. Results are written to "output_analysis/" and figures to
##   "figures/".
## Run time: about 15 minutes (Kenward-Roger computations and the sensitivity
##   refits are the slow steps).
################################################################################
suppressPackageStartupMessages({
  library(readxl); library(dplyr); library(lme4); library(lmerTest); library(pbkrtest)
  library(emmeans); library(multcomp); library(ggplot2); library(glmmTMB)
})
options(width = 200)
out <- "output_analysis"; figs <- "figures"
dir.create(out, showWarnings = FALSE); dir.create(figs, showWarnings = FALSE)
emm_options(lmer.df = "satterthwaite", pbkrtest.limit = 1e5, lmerTest.limit = 1e5)
wcsv <- function(x, f) write.csv(x, file.path(out, f), row.names = FALSE)
txt <- function(...) cat(..., "\n", file = file.path(out, "log.txt"), append = TRUE)
suppressWarnings(file.remove(file.path(out, "log.txt")))

################################################################################
## 1. Helper functions
################################################################################
## Exact two-sided content tolerance factor for m ~ N(mu, s^2/n), s2 ~ s^2 chi2_df/df,
## solved numerically so that n and df may be non-integer (Note S2).
tol_k_exact <- function(n, df, coverage, conf.level) {
  if (!is.finite(n) || !is.finite(df) || n <= 0 || df <= 0) return(NA_real_)
  r_of_z <- function(z) uniroot(function(r) pnorm(z + r) - pnorm(z - r) - coverage,
                                lower = 0, upper = z + 10, tol = 1e-10)$root
  conf_of_K <- function(K) integrate(function(z) vapply(z, function(zz) {
    r <- r_of_z(zz); 2 * sqrt(n) * dnorm(zz * sqrt(n)) * pchisq(df * r^2 / K^2, df, lower.tail = FALSE)
  }, numeric(1)), 0, 12 / sqrt(n), rel.tol = 1e-8)$value
  tryCatch(uniroot(function(K) conf_of_K(K) - conf.level,
                   lower = qnorm((1 + coverage) / 2), upper = 10 * qnorm((1 + coverage) / 2),
                   extendInt = "upX", tol = 1e-8)$root, error = function(e) NA_real_)
}
## Random terms of the hybrid-level model and the sub-structures they enter
random_terms <- data.frame(
  grp = c("gA:A", "gA:gB:B", "gB:B", "gB:gA:A", "gA:A:gB:B"),
  term = c("(sA - 1 | gA:A)", "(sB - 1 | gA:gB:B)", "(sB - 1 | gB:B)", "(sA - 1 | gB:gA:A)", "(sA:sB - 1 | gA:A:gB:B)"),
  needs = c("A", "B", "B", "A", "AB"), stringsAsFactors = FALSE)
rand <- paste(random_terms$term, collapse = " + ")
applicable <- function(a, b) random_terms$grp[random_terms$needs %in% c(if (a) "A", if (b) "B", if (a && b) "AB")]
varpar <- function(fit) list(grp = names(getME(fit, "cnms")), theta = unname(getME(fit, "theta")), sigma = sigma(fit))
## variance sigma^2 (wres + sum_k w_k theta_k^2) and its gradient w.r.t. (theta, sigma)
wvar <- function(vp, w, wres) {
  s2 <- vp$sigma^2
  list(var = s2 * (wres + sum(w * vp$theta^2)),
       grad = c(2 * s2 * w * vp$theta, 2 * vp$sigma * (wres + sum(w * vp$theta^2))))
}
satt_df <- function(value, grad, W) {
  v <- drop(crossprod(grad, W %*% grad)); if (!is.finite(v) || v <= 0) NA_real_ else 2 * value^2 / v
}
grad_se2 <- function(fit, Lrow) vapply(fit@Jac_list, function(J) drop(Lrow %*% J %*% Lrow), numeric(1))
is_pop <- function(g) g %in% c("RH", "RL", "R")
ctr <- list(gA = "contr.sum", gB = "contr.sum")
fit_hyb <- function(fixed_rhs, data, resp = "YIELD", extra = "")
  lmer(as.formula(paste(resp, "~", fixed_rhs, "+", rand, extra)), data = data, REML = TRUE, contrasts = ctr)

## Equality and membership tests of fixed levels against their random-level
## population (Section 3.7). 'map' names the population pseudo-level for each
## fixed level; 'fac' is "A" or "B"; 'other' are the fixed levels of the other
## factor over which marginal means are averaged.
memb_tests <- function(fit, fac, map, other, rg_kr = NULL, alpha = 0.05) {
  vp <- varpar(fit); W <- fit@vcov_varpar
  spec <- if (fac == "A") ~ gA else ~ gB
  at <- if (fac == "A") list(gB = other) else list(gA = other)
  em <- emmeans(fit, spec, at = at)
  lev <- as.character(summary(em)[[if (fac == "A") "gA" else "gB"]])
  cl <- setNames(lapply(names(map), function(l) { v <- rep(0, length(lev)); v[lev == l] <- 1; v[lev == map[[l]]] <- -1; v }),
                 paste(names(map), "-", unlist(map)))
  ct <- contrast(em, cl); cs <- as.data.frame(summary(ct, infer = TRUE))
  Lc <- ct@linfct[, !is.na(ct@bhat), drop = FALSE]
  w <- if (fac == "A") as.numeric(vp$grp == "gA:A") + as.numeric(vp$grp == "gB:gA:A") / length(other)
       else as.numeric(vp$grp == "gB:B") + as.numeric(vp$grp == "gA:gB:B") / length(other)
  tau <- wvar(vp, w, 0)
  ## population means and a beta-content tolerance interval for the population of level means
  pops <- unique(unlist(map)); popsum <- as.data.frame(summary(em)); popsum <- popsum[popsum[[1]] %in% pops, ]
  Lp <- em@linfct[, !is.na(em@bhat), drop = FALSE]
  res <- do.call(rbind, lapply(seq_len(nrow(cs)), function(i) {
    gv <- grad_se2(fit, Lc[i, ]); T2 <- cs$SE[i]^2 + tau$var
    dfm <- satt_df(T2, gv + tau$grad, W); tm <- cs$estimate[i] / sqrt(T2)
    pl <- map[[i]]; ip <- which(lev == pl)
    se_p <- summary(em)$SE[ip]; mu_p <- summary(em)$emmean[ip]
    df_tau <- satt_df(tau$var, tau$grad, W)
    K <- if (tau$var > 1e-6) tol_k_exact(tau$var / se_p^2, df_tau, 0.90, 0.95) else NA_real_
    TI <- mu_p + c(-1, 1) * K * sqrt(tau$var)
    fix_ci <- summary(em, infer = TRUE)[which(lev == names(map)[i]), c("lower.CL", "upper.CL")]
    data.frame(Factor = fac, Level = names(map)[i], Population = pl,
               Diff = cs$estimate[i], SE = cs$SE[i], df = cs$df[i], t_E = cs$t.ratio[i], p_E = cs$p.value[i],
               tau2 = tau$var, SE_M = sqrt(T2), df_M = dfm, t_M = tm, p_M = 2 * pt(-abs(tm), dfm),
               MPI_L = -qt(1 - alpha / 2, dfm) * sqrt(T2), MPI_U = qt(1 - alpha / 2, dfm) * sqrt(T2),
               Percentile = if (tau$var > 1e-6) 100 * pnorm(cs$estimate[i] / sqrt(tau$var)) else NA_real_,
               PopTI90_L = TI[1], PopTI90_U = TI[2], dfTau = df_tau,
               CI_outside_PopTI = if (is.finite(K)) (fix_ci$upper.CL < TI[1] | fix_ci$lower.CL > TI[2]) else NA)
  }))
  res$p_E_Holm <- p.adjust(res$p_E, "holm"); res$p_M_Holm <- p.adjust(res$p_M, "holm")
  if (!is.null(rg_kr)) {
    emk <- emmeans(rg_kr, spec)
    levk <- as.character(summary(emk)[[1]])
    clk <- setNames(lapply(names(map), function(l) { v <- rep(0, length(levk)); v[levk == l] <- 1; v[levk == map[[l]]] <- -1; v }), names(cl))
    ck <- as.data.frame(summary(contrast(emk, clk), infer = TRUE))
    res$SE_KR <- ck$SE; res$df_KR <- ck$df; res$p_E_KR <- ck$p.value
    tmk <- ck$estimate / sqrt(ck$SE^2 + tau$var); res$p_M_KR <- 2 * pt(-abs(tmk), res$df_M)
  }
  res
}

## CI, PI and TI for cell means (Sections 3.5-3.6). 'at' may fix covariate values.
cell_intervals <- function(fit, data, at = list(), conf = 0.95, cover = 0.95) {
  vp <- varpar(fit); W <- fit@vcov_varpar
  em <- emmeans(fit, ~ gA * gB, at = at)
  s <- as.data.frame(summary(em)); s$gA <- as.character(s$gA); s$gB <- as.character(s$gB)
  L <- em@linfct[, !is.na(em@bhat), drop = FALSE]
  for (i in seq_len(nrow(s))) {
    ar <- is_pop(s$gA[i]); br <- is_pop(s$gB[i])
    nv <- wvar(vp, as.numeric(vp$grp %in% applicable(ar, br)), 1)
    se2 <- s$SE[i]^2; tot <- se2 + nv$var; g <- grad_se2(fit, L[i, ])
    s$n[i] <- sum(as.character(data$gA) == s$gA[i] & as.character(data$gB) == s$gB[i])
    s$SD_new[i] <- sqrt(nv$var)
    s$CI_L[i] <- s$emmean[i] - qt((1 + conf) / 2, s$df[i]) * s$SE[i]; s$CI_U[i] <- s$emmean[i] + qt((1 + conf) / 2, s$df[i]) * s$SE[i]
    s$df_PI[i] <- satt_df(tot, g + nv$grad, W)
    s$PI_L[i] <- s$emmean[i] - qt((1 + conf) / 2, s$df_PI[i]) * sqrt(tot); s$PI_U[i] <- s$emmean[i] + qt((1 + conf) / 2, s$df_PI[i]) * sqrt(tot)
    s$n_eff[i] <- nv$var / se2; s$df_TI[i] <- satt_df(nv$var, nv$grad, W)
    s$K[i] <- tol_k_exact(s$n_eff[i], s$df_TI[i], cover, conf)
    s$TI_L[i] <- s$emmean[i] - s$K[i] * s$SD_new[i]; s$TI_U[i] <- s$emmean[i] + s$K[i] * s$SD_new[i]
  }
  s
}

################################################################################
## 2. Data
################################################################################
data_file <- if (file.exists("Chiapas_Field_Data.xlsx")) "Chiapas_Field_Data.xlsx" else "../Chiapas_Field_Data.xlsx"
raw <- read_excel(data_file, sheet = 2) %>%
  dplyr::select(Field_ID, Year, YIELD, Cultivar, System, Tillage, Slope, Clay, CEC) %>%
  mutate(Cultivar = as.character(Cultivar), across(c(YIELD, Slope, Clay, CEC), ~ suppressWarnings(as.numeric(.x))))
txt("Records:", nrow(raw), "; distinct Field_ID:", n_distinct(raw$Field_ID))
## Pre-specified rule: named cultivars with at least 50 records; the mixed
## category "OTRA (ESPECIFIQUE)" is not a cultivar and is excluded.
min_n <- 50
cnt <- raw %>% filter(!is.na(Cultivar)) %>% count(Cultivar, System, sort = TRUE)
wcsv(cnt, "cultivar_counts_all.csv")
keep <- cnt$Cultivar[cnt$n >= min_n & cnt$Cultivar != "OTRA (ESPECIFIQUE)"]
codes <- c("P4082W" = "A1", "DEKALB 390" = "A2", "CRIOLLO AMARILLO" = "A3", "P4063W" = "A4", "DEKALB 370" = "A5",
           "CRIOLLO" = "A6", "DEKALB 7500" = "A7", "OTRA (ESPECIFIQUE)" = "A8", "CRIOLLO BLANCO" = "A9", "IMPACTO" = "A10",
           "P3966W" = "A11", "DEKALB 395" = "A12", "RW4000" = "A13", "AMARILLO CHAPINGO" = "A14", "CRIOLLO TUXPENO" = "A15",
           "DEKALB 380" = "A16")
stopifnot(all(keep %in% names(codes)))
steps <- list(
  "Cultivar missing" = function(d) !is.na(d$Cultivar),
  "Mixed category OTRA (ESPECIFIQUE)" = function(d) d$Cultivar != "OTRA (ESPECIFIQUE)",
  "Named cultivar with fewer than 50 records" = function(d) d$Cultivar %in% keep,
  "Clay missing or outside [0,100]" = function(d) !is.na(d$Clay) & d$Clay >= 0 & d$Clay <= 100,
  "Yield missing" = function(d) !is.na(d$YIELD),
  "Slope or CEC missing" = function(d) !is.na(d$Slope) & !is.na(d$CEC))
screen <- function(d, steps) {
  log <- data.frame(Step = "Records read", Removed = NA, Remaining = nrow(d))
  for (s in names(steps)) { k <- steps[[s]](d); log <- rbind(log, data.frame(Step = s, Removed = sum(!k), Remaining = sum(k))); d <- d[k, ] }
  list(data = d, log = log)
}
sc <- screen(raw, steps); wcsv(sc$log, "exclusion_log.csv")
clay_breaks <- c(0, 5, 15, 25, 35, 45, 50, 100)
prep <- function(d) d %>% mutate(
  A = factor(codes[Cultivar], levels = intersect(unname(codes), codes[Cultivar])),
  B = factor(paste0("B", as.integer(cut(Clay, clay_breaks, include.lowest = TRUE))), levels = paste0("B", 1:7)),
  Year = factor(Year), Tillage = factor(Tillage)) %>% droplevels()
dat0 <- prep(sc$data)
mS <- mean(dat0$Slope); mC <- mean(dat0$CEC); mClay <- mean(dat0$Clay)
dat0 <- dat0 %>% mutate(Slope_c = Slope - mS, CEC_c = CEC - mC, Clay_c = Clay - mClay)
txt("N =", nrow(dat0), "; cultivars =", nlevels(dat0$A), "; years =", paste(levels(dat0$Year), collapse = ","))
txt("Slope mean", round(mS, 3), "; CEC mean", round(mC, 3), "; Slope quartiles", paste(round(quantile(dat0$Slope, c(.25, .75)), 2), collapse = ", "))
txt("Clay-CEC Pearson", round(cor(dat0$Clay, dat0$CEC), 3), "Spearman", round(cor(dat0$Clay, dat0$CEC, method = "spearman"), 3),
    "; Clay-Slope", round(cor(dat0$Clay, dat0$Slope), 3), "; CEC-Slope", round(cor(dat0$CEC, dat0$Slope), 3))

fixedA <- c("A1", "A3", "A6"); fixedB <- c("B5", "B6", "B7")
## Group-and-switch coding. Random cultivars are pooled by seed system into the
## pseudo-levels RH (hybrids) and RL (landraces); random clay classes into R.
mk <- function(d, fA = fixedA, fB = fixedB, strat = TRUE) {
  d %>% mutate(
    gA = factor(ifelse(A %in% fA, as.character(A), if (strat) ifelse(System == "Hybrid", "RH", "RL") else "R"),
                levels = c(fA, if (strat) c("RH", "RL") else "R")),
    sA = as.numeric(!(A %in% fA)),
    gB = factor(ifelse(B %in% fB, as.character(B), "R"), levels = c(fB, "R")),
    sB = as.numeric(!(B %in% fB)))
}
dat <- mk(dat0)
desc <- dat %>% group_by(A, Cultivar, System, gA) %>% summarise(n = n(), mean = mean(YIELD), sd = sd(YIELD), slope = mean(Slope),
  cec = mean(CEC), clay = mean(Clay), nB5 = sum(B == "B5"), nB6 = sum(B == "B6"), nB7 = sum(B == "B7"), nR = sum(gB == "R"), .groups = "drop")
wcsv(desc, "desc_A.csv")
wcsv(as.data.frame.matrix(table(dat$gA, dat$gB)), "gAgB_counts.csv")
wcsv(as.data.frame.matrix(table(dat$A, dat$B)), "AxB_counts.csv")
wcsv(as.data.frame.matrix(table(dat$Year, dat$gA)), "year_by_gA.csv")
wcsv(dat %>% group_by(B) %>% summarise(n = n(), mean = mean(YIELD), sd = sd(YIELD), cec = mean(CEC)), "desc_B.csv")
wcsv(dat %>% group_by(gA) %>% summarise(n = n(), sd = sd(YIELD), slope = mean(Slope), cec = mean(CEC)), "desc_gA.csv")

################################################################################
## 3. Main model
################################################################################
fit <- fit_hyb("gA * gB + Slope_c + CEC_c", dat)
txt("Main model singular:", isSingular(fit), "; messages:", paste(fit@optinfo$conv$lme4$messages, collapse = " | "))
vp <- varpar(fit)
vc <- data.frame(Group = c(vp$grp, "Residual"), Variance = c(vp$sigma^2 * vp$theta^2, vp$sigma^2))
vc$SD <- sqrt(vc$Variance)
vc$Levels <- c(sapply(vp$grp, function(g) { v <- strsplit(g, ":")[[1]]; nd <- random_terms$needs[random_terms$grp == g]
  ind <- switch(nd, A = dat$sA == 1, B = dat$sB == 1, AB = dat$sA == 1 & dat$sB == 1)
  nlevels(interaction(dat[ind, v, drop = FALSE], drop = TRUE)) }), nrow(dat))
## Share of the variance of a new observation in an RR cell (all components apply there)
vc$Pct_RR <- 100 * vc$Variance / sum(vc$Variance)
## REML LRT for each component (dropped one at a time; boundary: chi2_0:chi2_1 mixture)
vc$LRT <- NA; vc$p_boundary <- NA
for (k in seq_along(vp$grp)) {
  r2 <- paste(random_terms$term[random_terms$grp != vp$grp[k]], collapse = " + ")
  m0 <- suppressMessages(lmer(as.formula(paste("YIELD ~ gA * gB + Slope_c + CEC_c +", r2)), data = dat, contrasts = ctr))
  lrt <- max(0, 2 * (as.numeric(logLik(fit)) - as.numeric(logLik(m0))))
  vc$LRT[k] <- lrt; vc$p_boundary[k] <- 0.5 * pchisq(lrt, 1, lower.tail = FALSE)
}
wcsv(vc, "varcomp.csv")
wcsv(as.data.frame(summary(fit)$coefficients) %>% mutate(term = rownames(summary(fit)$coefficients)), "fixef.csv")

## Kenward-Roger reference grids (computed once and reused)
t0 <- Sys.time()
rgA_kr <- ref_grid(fit, at = list(gB = fixedB), lmer.df = "kenward-roger")
rgB_kr <- ref_grid(fit, at = list(gA = fixedA), lmer.df = "kenward-roger")
rgF_kr <- ref_grid(fit, at = list(gA = fixedA, gB = fixedB), lmer.df = "kenward-roger")
txt("Kenward-Roger grids:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min")

## Targeted tests that replace Type III tests involving the pseudo-levels (Section 3.3)
jt <- function(x, label) { r <- as.data.frame(test(x, joint = TRUE)); data.frame(Test = label, df1 = r$df1, df2 = r$df2, F = r$F.ratio, p = r$p.value) }
emAk <- emmeans(rgA_kr, ~ gA); emBk <- emmeans(rgB_kr, ~ gB); emFk <- emmeans(rgF_kr, ~ gA * gB)
emAk_f <- emmeans(rgF_kr, ~ gA); emBk_f <- emmeans(rgF_kr, ~ gB)
tests <- rbind(
  jt(pairs(emAk_f), "Among fixed cultivars (A1 = A3 = A6)"),
  jt(contrast(emAk, list("RH - RL" = c(0, 0, 0, 1, -1))), "Between seed-system populations (RH = RL)"),
  jt(pairs(emBk_f), "Among fixed clay classes (B5 = B6 = B7)"),
  jt(contrast(emBk, list(B5 = c(1, 0, 0, -1), B6 = c(0, 1, 0, -1), B7 = c(0, 0, 1, -1))), "Fixed clay classes vs population R (joint)"),
  jt(contrast(emFk, interaction = c("pairwise", "pairwise")), "Interaction among fixed levels (A1, A3, A6 x B5, B6, B7)"))
ck <- summary(fit)$coefficients
tests <- rbind(tests, data.frame(Test = c("Slope (common slope)", "CEC (common slope)"), df1 = 1, df2 = ck[c("Slope_c", "CEC_c"), "df"],
                                 F = ck[c("Slope_c", "CEC_c"), "t value"]^2, p = ck[c("Slope_c", "CEC_c"), "Pr(>|t|)"]))
wcsv(tests, "targeted_tests_KR.csv")
aov_kr <- anova(fit, ddf = "Kenward-Roger", type = 3)
wcsv(data.frame(term = rownames(aov_kr), as.data.frame(aov_kr)), "anova_typeIII_KR.csv")

################################################################################
## 4. Homogeneity of slopes and within-between check of the covariates
################################################################################
fit_ext <- fit_hyb("gA * gB + Slope_c + CEC_c + gA:Slope_c + gB:Slope_c + gA:CEC_c + gB:CEC_c", dat)
a_ext <- anova(fit_ext, ddf = "Satterthwaite")
wcsv(data.frame(term = rownames(a_ext), as.data.frame(a_ext))[grepl(":.*_c|_c:", rownames(a_ext)), ], "slopes_homogeneity_Satt.csv")
txt("Extended model messages:", paste(fit_ext@optinfo$conv$lme4$messages, collapse = " | "))
trend_tab <- function(v) {
  x <- as.data.frame(summary(emtrends(fit_ext, ~ gA, var = v, at = list(gB = fixedB)), infer = TRUE))
  names(x)[names(x) == paste0(v, ".trend")] <- "trend"; data.frame(cov = v, x)
}
tr <- bind_rows(trend_tab("Slope_c"), trend_tab("CEC_c")); wcsv(tr, "group_slopes_ext.csv")
## EMMs of the extended model (i) at the overall covariate means and (ii) at each
## cultivar group's own covariate means, compared with the common-slope EMMs
emm_main <- as.data.frame(summary(emmeans(fit, ~ gA, at = list(gB = fixedB))))
emm_ext_all <- as.data.frame(summary(emmeans(fit_ext, ~ gA, at = list(gB = fixedB))))
own <- dat %>% group_by(gA) %>% summarise(s = mean(Slope_c), c = mean(CEC_c))
emm_ext_own <- sapply(levels(dat$gA), function(g) summary(emmeans(fit_ext, ~ gA, at = list(gB = fixedB, gA = g,
  Slope_c = own$s[own$gA == g], CEC_c = own$c[own$gA == g])))$emmean)
emm_main_own <- sapply(levels(dat$gA), function(g) summary(emmeans(fit, ~ gA, at = list(gB = fixedB, gA = g,
  Slope_c = own$s[own$gA == g], CEC_c = own$c[own$gA == g])))$emmean)
wcsv(data.frame(gA = levels(dat$gA), mean_slope = own$s + mS, mean_CEC = own$c + mC,
                common_at_overall = emm_main$emmean, separate_at_overall = emm_ext_all$emmean,
                common_at_own = emm_main_own, separate_at_own = emm_ext_own), "slopes_emm_comparison.csv")
for (cv in c("Slope_c", "CEC_c")) {
  q <- quantile(dat[[cv]], c(.25, .75))
  e <- sapply(c(q[1], 0, q[2]), function(v) summary(emmeans(fit_ext, ~ gA, at = setNames(list(fixedB, v), c("gB", cv))))$emmean)
  wcsv(data.frame(gA = levels(dat$gA), Q1 = e[, 1], Mean = e[, 2], Q3 = e[, 3]), paste0("ext_emm_by_", cv, ".csv"))
}
## Within-between (Mundlak) check: cultivar-mean covariates of the random cultivars
## (zero for fixed cultivars, whose means are absorbed by their fixed effects)
rnd <- dat$sA == 1
dat <- dat %>% group_by(A) %>% mutate(mSlope = sA * (mean(Slope) - mean(dat$Slope[rnd])), mCEC = sA * (mean(CEC) - mean(dat$CEC[rnd]))) %>% ungroup()
fit_wb <- fit_hyb("gA * gB + Slope_c + CEC_c + mSlope + mCEC", dat)
wb <- as.data.frame(summary(fit_wb)$coefficients)[c("Slope_c", "CEC_c", "mSlope", "mCEC"), ]
wb$term <- rownames(wb); wcsv(wb, "within_between.csv")
wcsv(as.data.frame(summary(emmeans(fit_wb, ~ gA, at = list(gB = fixedB, mSlope = 0, mCEC = 0)))), "within_between_emm.csv")

################################################################################
## 5. Marginal means, contrasts, equality and membership tests
################################################################################
emA <- emmeans(fit, ~ gA, at = list(gB = fixedB)); emB <- emmeans(fit, ~ gB, at = list(gA = fixedA))
wcsv(cbind(as.data.frame(summary(emA, infer = TRUE)), df_KR = summary(emAk)$df, SE_KR = summary(emAk)$SE), "emm_A.csv")
wcsv(cbind(as.data.frame(summary(emB, infer = TRUE)), df_KR = summary(emBk)$df, SE_KR = summary(emBk)$SE), "emm_B.csv")
emA_f <- emmeans(fit, ~ gA, at = list(gA = fixedA, gB = fixedB)); emB_f <- emmeans(fit, ~ gB, at = list(gA = fixedA, gB = fixedB))
wcsv(as.data.frame(summary(pairs(emA_f, adjust = "tukey"), infer = TRUE)), "pairs_A.csv")
wcsv(as.data.frame(summary(pairs(emB_f, adjust = "tukey"), infer = TRUE)), "pairs_B.csv")
mapA <- list(A1 = "RH", A3 = "RL", A6 = "RL"); mapB <- list(B5 = "R", B6 = "R", B7 = "R")
H <- rbind(memb_tests(fit, "A", mapA, fixedB, rgA_kr), memb_tests(fit, "B", mapB, fixedA, rgB_kr))
wcsv(H, "hypothesis_tests.csv")
## cross-system equality contrasts (for information)
wcsv(as.data.frame(summary(contrast(emA, list("A1 - RL" = c(1, 0, 0, 0, -1), "A3 - RH" = c(0, 1, 0, -1, 0),
  "A6 - RH" = c(0, 0, 1, -1, 0), "RH - RL" = c(0, 0, 0, 1, -1))), infer = TRUE)), "cross_system_contrasts.csv")

################################################################################
## 6. Cell means: CI, PI, TI (at the covariate means and at slope quartiles)
################################################################################
cells <- cell_intervals(fit, dat); wcsv(cells, "cells_CI_PI_TI.csv")
qS <- quantile(dat$Slope, c(.25, .75))
cq <- rbind(data.frame(Slope = qS[1], cell_intervals(fit, dat, at = list(Slope_c = qS[1] - mS))),
            data.frame(Slope = qS[2], cell_intervals(fit, dat, at = list(Slope_c = qS[2] - mS))))
wcsv(cq[cq$gB == "B5", ], "cells_B5_at_slope_quartiles.csv")

################################################################################
## 7. Slices, letter displays, SED / LSD / HSD
################################################################################
atl <- list(gA = fixedA, gB = fixedB)
cldA <- as.data.frame(cld(emmeans(fit, ~ gA | gB, at = atl), adjust = "tukey", Letters = letters))
cldB <- as.data.frame(cld(emmeans(fit, ~ gB | gA, at = atl), adjust = "tukey", Letters = letters))
## unadjusted 95% CIs for plotting (letters are Tukey-adjusted within each slice)
cellsF <- as.data.frame(summary(emmeans(fit, ~ gA * gB, at = atl), infer = TRUE))
cldA <- merge(cldA[, c("gA", "gB", ".group")], cellsF, by = c("gA", "gB"))
cldB <- merge(cldB[, c("gA", "gB", ".group")], cellsF, by = c("gA", "gB"))
wcsv(cldA, "cld_A_in_B.csv"); wcsv(cldB, "cld_B_in_A.csv")
sj <- bind_rows(data.frame(by = "gB", as.data.frame(joint_tests(fit, by = "gB", at = atl))),
            data.frame(by = "gA", as.data.frame(joint_tests(fit, by = "gA", at = atl))))
wcsv(sj, "simple_effects.csv")
posthoc <- function(by, lev) {
  spec <- if (by == "gB") ~ gA | gB else ~ gB | gA
  p <- as.data.frame(summary(pairs(emmeans(fit, spec, at = atl), adjust = "none")))
  pt_ <- as.data.frame(summary(pairs(emmeans(fit, spec, at = atl), adjust = "tukey")))
  p <- p[p[[by]] == lev, ]; pt_ <- pt_[pt_[[by]] == lev, ]; m <- 3
  data.frame(Slice = paste(by, "=", lev), Contrast = p$contrast, Diff = p$estimate, SED = p$SE, df = p$df,
             LSD = qt(.975, p$df) * p$SE, HSD = qtukey(.95, m, p$df) / sqrt(2) * p$SE, p_unadj = p$p.value, p_tukey = pt_$p.value)
}
PH <- rbind(posthoc("gB", "B5"), posthoc("gA", "A3")); wcsv(PH, "posthoc.csv")

################################################################################
## 8. Sensitivity analyses
################################################################################
sens_row <- function(name, f, d, map, extra_note = "") {
  ea <- as.data.frame(summary(emmeans(f, ~ gA, at = list(gB = fixedB))))
  vc <- as.data.frame(VarCorr(f))
  h <- memb_tests(f, "A", map, fixedB)
  g <- function(l) ea$emmean[as.character(ea$gA) == l]
  pops <- setdiff(levels(d$gA), fixedA)
  data.frame(Model = name, N = nrow(d), RandomLevels = n_distinct(d$A[d$sA == 1]),
             A1 = g("A1"), A3 = g("A3"), A6 = g("A6"),
             Pop1 = g(pops[1]), Pop2 = if (length(pops) > 1) g(pops[2]) else NA,
             s2A = vc$vcov[vc$grp == "gA:A"], s2AgB = vc$vcov[vc$grp == "gB:gA:A"], tau2 = h$tau2[1],
             pE_A1 = h$p_E[1], pM_A1 = h$p_M[1], pE_A3 = h$p_E[2], pM_A3 = h$p_M[2], pE_A6 = h$p_E[3], pM_A6 = h$p_M[3],
             A1_minus_A6 = g("A1") - g("A6"), Note = extra_note)
}
S <- list()
S[[1]] <- sens_row("Main model (seed-system strata, 12 random cultivars)", fit, dat, mapA)
datP <- mk(dat0, strat = FALSE); fitP <- fit_hyb("gA * gB + Slope_c + CEC_c", datP)
S[[2]] <- sens_row("Single pooled population (12 random cultivars)", fitP, datP, list(A1 = "R", A3 = "R", A6 = "R"))
## version-2 definition: the eight original labels including the mixed category A8
sc2 <- screen(raw, list("Cultivar missing" = function(d) !is.na(d$Cultivar),
  "Not among the eight cultivars of version 2" = function(d) d$Cultivar %in% c("P4082W", "DEKALB 390", "CRIOLLO AMARILLO", "P4063W",
    "DEKALB 370", "CRIOLLO", "DEKALB 7500", "OTRA (ESPECIFIQUE)"),
  "Clay missing" = function(d) !is.na(d$Clay), "Yield missing" = function(d) !is.na(d$YIELD),
  "Slope or CEC missing" = function(d) !is.na(d$Slope) & !is.na(d$CEC)))
dat8 <- mk(prep(sc2$data) %>% mutate(Slope_c = Slope - mS, CEC_c = CEC - mC), strat = FALSE)
fit8 <- fit_hyb("gA * gB + Slope_c + CEC_c", dat8)
S[[3]] <- sens_row("Version-2 definition (5 random labels incl. mixed category A8)", fit8, dat8, list(A1 = "R", A3 = "R", A6 = "R"))
fitY <- fit_hyb("gA * gB + Slope_c + CEC_c", dat, extra = "+ (1 | Year) + (1 | Year:A)")
vY <- as.data.frame(VarCorr(fitY))
S[[4]] <- sens_row("+ random year and year x cultivar", fitY, dat, mapA,
  sprintf("s2_year = %.3f; s2_year:cultivar = %.3f", vY$vcov[vY$grp == "Year"], vY$vcov[vY$grp == "Year:A"]))
fitT <- fit_hyb("gA * gB + Slope_c + CEC_c + Tillage", dat)
S[[5]] <- sens_row("+ tillage system (fixed)", fitT, dat, mapA, sprintf("tillage p = %.3g", anova(fitT)["Tillage", "Pr(>F)"]))
fitC <- fit_hyb("gA * gB + Slope_c + CEC_c + Clay_c", dat)
S[[6]] <- sens_row("+ clay content (%) as covariate", fitC, dat, mapA, sprintf("clay slope p = %.3g", summary(fitC)$coefficients["Clay_c", 5]))
S[[7]] <- sens_row("Within-between covariates for random cultivars", fit_wb, dat, mapA,
  sprintf("contextual slope p = %.3g; contextual CEC p = %.3g", wb["mSlope", 5], wb["mCEC", 5]))
fitL <- fit_hyb("gA * gB + Slope_c + CEC_c", dat, resp = "log(YIELD)")
sl <- sens_row("log(yield) scale (EMMs back-transformed)", fitL, dat, mapA)
sl[, c("A1", "A3", "A6", "Pop1", "Pop2")] <- exp(sl[, c("A1", "A3", "A6", "Pop1", "Pop2")]); sl$A1_minus_A6 <- sl$A1 - sl$A6
S[[8]] <- sl
sens <- do.call(rbind, S); wcsv(sens, "sensitivity.csv")

## Heterogeneous residual variance by cultivar group (glmmTMB, REML)
fTMB <- as.formula(paste("YIELD ~ gA * gB + Slope_c + CEC_c +", rand))
tmb0 <- glmmTMB(fTMB, data = dat, REML = TRUE, contrasts = ctr)
tmb1 <- glmmTMB(fTMB, dispformula = ~ gA, data = dat, REML = TRUE, contrasts = ctr)
lr <- 2 * (as.numeric(logLik(tmb1)) - as.numeric(logLik(tmb0)))
## residual SD per group from the dispersion model (for the Gaussian family,
## predict(type = "disp") returns the residual standard deviation)
dpar <- fixef(tmb1)$disp
sdg <- data.frame(gA = levels(dat$gA), resid_SD = as.numeric(tapply(predict(tmb1, type = "disp"), dat$gA, function(x) x[1])))
sdg$resid_SD_lmer_residuals <- as.numeric(tapply(resid(fit), dat$gA, sd))
emT <- as.data.frame(summary(emmeans(tmb1, ~ gA, at = list(gB = fixedB))))
vcT <- VarCorr(tmb1)$cond
s2A_T <- as.numeric(vcT[["gA:A"]]); s2AgB_T <- as.numeric(vcT[["gB:gA:A"]]); tauT <- s2A_T + s2AgB_T / 3
ctT <- as.data.frame(summary(contrast(emmeans(tmb1, ~ gA, at = list(gB = fixedB)),
  list("A1 - RH" = c(1, 0, 0, -1, 0), "A3 - RL" = c(0, 1, 0, 0, -1), "A6 - RL" = c(0, 0, 1, 0, -1)))))
ctT$t_M <- ctT$estimate / sqrt(ctT$SE^2 + tauT); ctT$p_M_z <- 2 * pnorm(-abs(ctT$t_M))
wcsv(list2DF(list(AIC_homogeneous = AIC(tmb0), AIC_heterogeneous = AIC(tmb1), LRT = lr, df = length(dpar) - 1,
                  p = pchisq(lr, length(dpar) - 1, lower.tail = FALSE))), "hetero_LRT.csv")
wcsv(merge(sdg, emT[, c("gA", "emmean", "SE")], by = "gA"), "hetero_groupSD_emm.csv")
wcsv(ctT, "hetero_tests.csv")
## PI for FF and RF cells in B5 under heterogeneous residual variance (large-sample t for FF)
cT <- as.data.frame(summary(emmeans(tmb1, ~ gA * gB, at = list(gB = "B5"))))
cT$V_new <- sdg$resid_SD[match(as.character(cT$gA), sdg$gA)]^2 + ifelse(is_pop(as.character(cT$gA)), s2A_T + s2AgB_T, 0)
cT$PI_L <- cT$emmean - qnorm(.975) * sqrt(cT$SE^2 + cT$V_new); cT$PI_U <- cT$emmean + qnorm(.975) * sqrt(cT$SE^2 + cT$V_new)
wcsv(cT, "hetero_PI_B5.csv")
## log-scale cell intervals in B5, back-transformed
cL <- cell_intervals(fitL, dat); cL <- cL[cL$gB == "B5", ]
for (v in c("emmean", "CI_L", "CI_U", "PI_L", "PI_U", "TI_L", "TI_U")) cL[[v]] <- exp(cL[[v]])
wcsv(cL, "log_cells_B5_backtransformed.csv")

################################################################################
## 9. Figures
################################################################################
th <- theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank(), legend.position = "top",
                                       plot.title = element_text(hjust = 0.5, face = "bold"))
pd <- position_dodge(0.55)
cldA$Letters <- trimws(cldA$.group); cldB$Letters <- trimws(cldB$.group)
yl <- scale_y_continuous(limits = c(-0.5, 7), breaks = 0:7)
g1 <- ggplot(cldA, aes(gB, emmean, colour = gA, shape = gA)) +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), width = .2, position = pd) + geom_point(size = 2.6, position = pd) +
  geom_text(aes(y = upper.CL, label = Letters), vjust = -0.6, position = pd, size = 3.4, show.legend = FALSE) +
  scale_colour_manual(values = c(A1 = "#1b5e20", A3 = "#c75b12", A6 = "#3949ab")) + yl +
  labs(title = "(a) Cultivar within clay class", x = "Clay class (factor B, fixed levels)", y = expression("Adjusted mean yield (t ha"^-1*")"), colour = "Cultivar", shape = "Cultivar") + th
g2 <- ggplot(cldB, aes(gA, emmean, colour = gB, shape = gB)) +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), width = .2, position = pd) + geom_point(size = 2.6, position = pd) +
  geom_text(aes(y = upper.CL, label = Letters), vjust = -0.6, position = pd, size = 3.4, show.legend = FALSE) +
  scale_colour_manual(values = c(B5 = "#6d4c41", B6 = "#00838f", B7 = "#8e24aa")) + yl +
  labs(title = "(b) Clay class within cultivar", x = "Cultivar (factor A, fixed levels)", y = expression("Adjusted mean yield (t ha"^-1*")"), colour = "Clay class", shape = "Clay class") + th
png(file.path(figs, "Fig3_slices.png"), width = 6.3, height = 8, units = "in", res = 300)
grid::grid.newpage(); grid::pushViewport(grid::viewport(layout = grid::grid.layout(2, 1)))
print(g1, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1)); print(g2, vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
dev.off()
lab <- c(RH = "New hybrid", RL = "New landrace", R = "New class")
iv <- cells %>% mutate(A_lab = ifelse(gA %in% names(lab), lab[gA], gA), B_lab = ifelse(gB == "R", "new clay class", gB),
  cell = paste0(A_lab, " × ", B_lab, "  (n = ", n, ")"), type = ifelse(is_pop(gA), "New cultivar (random level)", "Fixed cultivar"))
iv <- iv %>% arrange(factor(gA, levels = levels(dat$gA)), factor(gB, levels = levels(dat$gB)))
iv$cell <- factor(iv$cell, levels = rev(iv$cell))
lng <- rbind(data.frame(cell = iv$cell, type = iv$type, int = "TI (95%/95%)", lo = iv$TI_L, hi = iv$TI_U),
             data.frame(cell = iv$cell, type = iv$type, int = "PI (95%)", lo = iv$PI_L, hi = iv$PI_U),
             data.frame(cell = iv$cell, type = iv$type, int = "CI (95%)", lo = iv$CI_L, hi = iv$CI_U))
lng$int <- factor(lng$int, levels = c("TI (95%/95%)", "PI (95%)", "CI (95%)"))
g3 <- ggplot(lng, aes(y = cell)) + geom_vline(xintercept = 0, linetype = 2, colour = "grey40") +
  geom_linerange(aes(xmin = lo, xmax = hi, colour = int, linewidth = int)) +
  geom_point(data = iv, aes(x = emmean, y = cell), size = 1.6) +
  facet_grid(type ~ ., scales = "free_y", space = "free_y") +
  scale_colour_manual(values = c("TI (95%/95%)" = "#c9d6e3", "PI (95%)" = "#6a8fb3", "CI (95%)" = "#0b2e59")) +
  scale_linewidth_manual(values = c(4.5, 2.6, 1.2)) +
  labs(x = expression("Maize yield (t ha"^-1*")"), y = NULL, colour = NULL, linewidth = NULL) + th
ggsave(file.path(figs, "Fig4_intervals.png"), g3, width = 7, height = 7.2, dpi = 300)
## diagnostics
png(file.path(figs, "FigS5_diagnostics.png"), width = 6.3, height = 5.6, units = "in", res = 300)
op <- par(mfrow = c(2, 2), mar = c(4, 4, 2, 1), cex = .8)
r <- resid(fit); fv <- fitted(fit)
plot(fv, r, pch = 16, col = "#1b5e2040", xlab = "Fitted values", ylab = "Residuals", main = "(a) Residuals vs fitted"); abline(h = 0, lty = 2)
qqnorm(r, pch = 16, col = "#1b5e2040", main = "(b) Normal Q-Q: residuals"); qqline(r)
plot(fv, sqrt(abs(r / sigma(fit))), pch = 16, col = "#1b5e2040", xlab = "Fitted values", ylab = expression(sqrt("|std. residual|")), main = "(c) Scale-location")
lines(lowess(fv, sqrt(abs(r / sigma(fit)))), col = "red", lwd = 2)
boxplot(r ~ dat$gA, col = "#c9d6e3", xlab = "Cultivar group", ylab = "Residuals", main = "(d) Residuals by cultivar group")
par(op); dev.off()
txt("Residual skewness", round(mean((r - mean(r))^3) / sd(r)^3, 3), "; kurtosis (non-excess)", round(mean((r - mean(r))^4) / sd(r)^4, 3))

## Conceptual figure: sub-structures and the variance of a new observation
png(file.path(figs, "Fig1_substructures.png"), width = 6.3, height = 3.8, units = "in", res = 300)
op <- par(mar = c(2.2, 7.2, 0.6, 0.4))
plot(NA, xlim = c(0, 2), ylim = c(0, 2), axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
fills <- c(FF = "#e3edf7", FR = "#c9d6e3", RF = "#c9d6e3", RR = "#9fb6cd")
pos <- list(FF = c(0, 1), FR = c(1, 1), RF = c(0, 0), RR = c(1, 0))
for (k in names(pos)) rect(pos[[k]][1] + .01, pos[[k]][2] + .01, pos[[k]][1] + .99, pos[[k]][2] + .99, col = fills[k], border = NA)
cx <- 0.78
text(0.5, 1.72, "FF", font = 2, cex = 1); text(0.5, 1.4, expression(italic(V)[new] == sigma^2), cex = cx)
text(1.5, 1.72, "FR", font = 2, cex = 1); text(1.5, 1.4, expression(italic(V)[new] == sigma[B]^2 + sigma[B %.% gA]^2 + sigma^2), cex = cx)
text(0.5, 0.72, "RF", font = 2, cex = 1); text(0.5, 0.4, expression(italic(V)[new] == sigma[A]^2 + sigma[A %.% gB]^2 + sigma^2), cex = cx)
text(1.5, 0.76, "RR", font = 2, cex = 1)
text(1.5, 0.48, expression(italic(V)[new] == sigma[A]^2 + sigma[A %.% gB]^2 + sigma[B]^2), cex = cx)
text(1.5, 0.24, expression(phantom(italic(V)[new]) + sigma[B %.% gA]^2 + sigma[AB]^2 + sigma^2), cex = cx)
mtext(c("Fixed level of B", "Random level of B"), side = 1, at = c(0.5, 1.5), line = 0.6, cex = 0.85)
mtext(c("Fixed level of A", "Random level of A"), side = 2, at = c(1.5, 0.5), line = 0.4, las = 1, cex = 0.85)
par(op); dev.off()

sink(file.path(out, "sessionInfo.txt")); print(sessionInfo()); sink()
txt("DONE")
