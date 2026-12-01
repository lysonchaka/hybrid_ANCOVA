################################################################################
## Supplementary Code S3
## Simulation study for: "Analysis of covariance for factors with both fixed and
## random levels: prediction, tolerance and membership inference, with an
## application to on-farm maize data" (revised version)
##
## Evaluates, for the two-factor hybrid-level ANCOVA model of Section 3:
##   * coverage of 95% CIs, PIs and 95%/95% TIs in each sub-structure
##     (FF, FR, RF, RR), compared with two naive PIs that use a single
##     variance for all cells;
##   * size of the equality test (H0E true) and of the membership test
##     (H0M true), and their power when the fixed level differs.
##
## Design: factor A has 3 fixed levels (F1, F2, F3) and r random levels;
## factor B has 3 fixed levels (B1-B3) and 4 random levels; n = 4 records per
## A x B cell; one covariate x ~ N(0, 4^2) with slope -0.03.
##   F1: d = mu_F1 - mu_R = 1 (power);
##   F2: mu_F2 drawn from the random-level population in every replicate
##       (H0M true);
##   F3: mu_F3 = mu_R exactly (H0E true).
## Scenarios: r in {3, 6, 12} x sigma2_A in {0.10, 0.75}; 1,000 replicates each.
## Run time: about 30 minutes on 18 cores.
################################################################################
suppressPackageStartupMessages({ library(lme4); library(lmerTest); library(emmeans); library(parallel) })
m2 <- function(p) mean(p < 0.05, na.rm = TRUE)

sim_one <- function(rep, r, s2A, seed) {
  set.seed(seed)
  s2AgB <- 0.15; s2B <- 0.10; s2BgA <- 0.05; s2AB <- 0.08; s2 <- 1.25; gam <- -0.03; nrep <- 4
  fA <- c("F1", "F2", "F3"); rA <- paste0("R", seq_len(r)); fB <- c("B1", "B2", "B3"); rB <- paste0("Q", 1:4)
  gAlev <- c(fA, "R"); gBlev <- c(fB, "R")
  ## fixed cell means mu[gA, gB]
  mu <- matrix(5, 4, 4, dimnames = list(gAlev, gBlev))
  mu["F1", ] <- 6
  u2 <- rnorm(1, 0, sqrt(s2A)); w2 <- rnorm(4, 0, sqrt(s2AgB))
  mu["F2", ] <- mu["R", ] + u2 + w2                     # H0M: F2 is a draw from the population
  mu["F3", ] <- mu["R", ]                                # H0E: F3 equals the population mean
  ## random effects
  u <- setNames(rnorm(r, 0, sqrt(s2A)), rA)
  w <- matrix(rnorm(r * 4, 0, sqrt(s2AgB)), r, 4, dimnames = list(rA, gBlev))
  v <- setNames(rnorm(4, 0, sqrt(s2B)), rB)
  z <- matrix(rnorm(4 * 4, 0, sqrt(s2BgA)), 4, 4, dimnames = list(gAlev, rB))
  e <- matrix(rnorm(r * 4, 0, sqrt(s2AB)), r, 4, dimnames = list(rA, rB))
  d <- expand.grid(k = seq_len(nrep), A = c(fA, rA), B = c(fB, rB), stringsAsFactors = FALSE)
  d$gA <- ifelse(d$A %in% fA, d$A, "R"); d$gB <- ifelse(d$B %in% fB, d$B, "R")
  d$sA <- as.numeric(d$gA == "R"); d$sB <- as.numeric(d$gB == "R")
  d$x <- rnorm(nrow(d), 0, 4)
  eta <- mu[cbind(d$gA, d$gB)] + gam * d$x
  eta <- eta + ifelse(d$sA == 1, u[d$A] + w[cbind(ifelse(d$sA == 1, d$A, rA[1]), d$gB)], 0)
  eta <- eta + ifelse(d$sB == 1, v[d$B] + z[cbind(d$gA, ifelse(d$sB == 1, d$B, rB[1]))], 0)
  eta <- eta + ifelse(d$sA == 1 & d$sB == 1, e[cbind(ifelse(d$sA == 1, d$A, rA[1]), ifelse(d$sB == 1, d$B, rB[1]))], 0)
  d$y <- eta + rnorm(nrow(d), 0, sqrt(s2))
  d$gA <- factor(d$gA, levels = gAlev); d$gB <- factor(d$gB, levels = gBlev); d$A <- factor(d$A); d$B <- factor(d$B)
  xbar <- mean(d$x)

  f <- y ~ gA * gB + x + (sA - 1 | gA:A) + (sB - 1 | gA:gB:B) + (sB - 1 | gB:B) + (sA - 1 | gB:gA:A) + (sA:sB - 1 | gA:A:gB:B)
  fit <- tryCatch(suppressMessages(suppressWarnings(lmer(f, data = d, contrasts = list(gA = "contr.sum", gB = "contr.sum")))), error = function(e) NULL)
  if (is.null(fit) || !inherits(fit, "lmerModLmerTest")) return(NULL)
  W <- fit@vcov_varpar; Jac <- fit@Jac_list
  if (!length(W) || any(!is.finite(W))) W <- NULL
  cn <- getME(fit, "cnms"); grp <- names(cn); th <- unname(getME(fit, "theta")); sig <- sigma(fit)
  needs <- c("gA:A" = "A", "gB:gA:A" = "A", "gB:B" = "B", "gA:gB:B" = "B", "gA:A:gB:B" = "AB")[grp]
  wvar <- function(wt, wres) { s2h <- sig^2; list(var = s2h * (wres + sum(wt * th^2)), grad = c(2 * s2h * wt * th, 2 * sig * (wres + sum(wt * th^2)))) }
  sdf <- function(val, g) { if (is.null(W)) return(NA_real_); q <- drop(crossprod(g, W %*% g)); if (!is.finite(q) || q <= 0) NA_real_ else 2 * val^2 / q }

  out <- list(singular = isSingular(fit))
  ## ---- cells
  em <- emmeans(fit, ~ gA * gB, lmer.df = "satterthwaite")
  s <- summary(em); L <- em@linfct[, !is.na(em@bhat), drop = FALSE]
  truthV <- c(FF = s2, FR = s2B + s2BgA + s2, RF = s2A + s2AgB + s2, RR = s2A + s2AgB + s2B + s2BgA + s2AB + s2)
  naiveV <- sum(truthV["RR"])
  cells <- list(FF = c("F1", "B1"), FR = c("F1", "R"), RF = c("R", "B1"), RR = c("R", "R"))
  for (ty in names(cells)) {
    i <- which(as.character(s$gA) == cells[[ty]][1] & as.character(s$gB) == cells[[ty]][2])
    m <- s$emmean[i]; se <- s$SE[i]; target <- mu[cells[[ty]][1], cells[[ty]][2]] + gam * xbar
    aR <- cells[[ty]][1] == "R"; bR <- cells[[ty]][2] == "R"
    wt <- as.numeric(needs %in% c(if (aR) "A", if (bR) "B", if (aR && bR) "AB"))
    nv <- wvar(wt, 1)
    gse <- if (length(Jac)) vapply(Jac, function(J) drop(L[i, ] %*% J %*% L[i, ]), numeric(1)) else NA
    tot <- se^2 + nv$var
    ci <- m + c(-1, 1) * qt(.975, s$df[i]) * se
    dfp <- sdf(tot, gse + nv$grad); pi <- m + c(-1, 1) * qt(.975, dfp) * sqrt(tot)
    dft <- sdf(nv$var, nv$grad); K <- tol_k_exact(nv$var / se^2, dft, .95, .95); ti <- m + c(-1, 1) * K * sqrt(nv$var)
    tv <- unname(truthV[ty])
    cont <- function(lim) pnorm((lim[2] - target) / sqrt(tv)) - pnorm((lim[1] - target) / sqrt(tv))
    ## naive PI 1: residual variance only (ignores the random-level components)
    pin1 <- m + c(-1, 1) * qt(.975, df.residual(fit)) * sqrt(se^2 + sig^2)
    ## naive PI 2: one pooled variance = sum of all components (as for an RR observation)
    pin2 <- m + c(-1, 1) * qt(.975, df.residual(fit)) * sqrt(se^2 + sig^2 * (1 + sum(th^2)))
    ## PI coverage probability (analytic, given the estimates): new Y ~ N(target, tv)
    out[[paste0("ci_", ty)]] <- as.numeric(ci[1] <= target & target <= ci[2])
    out[[paste0("pi_", ty)]] <- cont(pi); out[[paste0("dfPI_", ty)]] <- dfp
    out[[paste0("ti_", ty)]] <- if (is.finite(K)) as.numeric(cont(ti) >= 0.95) else NA_real_; out[[paste0("dfTI_", ty)]] <- dft
    out[[paste0("piN1_", ty)]] <- cont(pin1); out[[paste0("piN2_", ty)]] <- cont(pin2)
    out[[paste0("w_pi_", ty)]] <- diff(pi); out[[paste0("w_ti_", ty)]] <- diff(ti)
    ## level-based Satterthwaite df: each component has (number of contributing levels - 1) df
    nlev <- c("gA:A" = r, "gB:gA:A" = r * 4, "gB:B" = 4, "gA:gB:B" = 16, "gA:A:gB:B" = r * 4)[grp]
    comp <- sig^2 * th^2
    vden <- sum(wt * comp^2 / (nlev - 1)) + sig^4 / df.residual(fit)
    dfl <- nv$var^2 / vden; dflp <- tot^2 / vden
    Kl <- tol_k_exact(nv$var / se^2, dfl, .95, .95); til <- m + c(-1, 1) * Kl * sqrt(nv$var)
    pil <- m + c(-1, 1) * qt(.975, dflp) * sqrt(tot)
    out[[paste0("tiL_", ty)]] <- if (is.finite(Kl)) as.numeric(cont(til) >= 0.95) else NA_real_
    out[[paste0("piL_", ty)]] <- cont(pil); out[[paste0("dfTIL_", ty)]] <- dfl
  }
  ## ---- equality and membership tests (marginal over fixed B levels)
  emA <- emmeans(fit, ~ gA, at = list(gB = fB), lmer.df = "satterthwaite")
  ct <- contrast(emA, list(F1 = c(1, 0, 0, -1), F2 = c(0, 1, 0, -1), F3 = c(0, 0, 1, -1)))
  cs <- summary(ct); Lc <- ct@linfct[, !is.na(ct@bhat), drop = FALSE]
  wt <- as.numeric(grp == "gA:A") + as.numeric(grp == "gB:gA:A") / 3
  tau <- wvar(wt, 0)
  for (k in 1:3) {
    gv <- if (length(Jac)) vapply(Jac, function(J) drop(Lc[k, ] %*% J %*% Lc[k, ]), numeric(1)) else NA
    T2 <- cs$SE[k]^2 + tau$var; dfm <- sdf(T2, gv + tau$grad)
    out[[paste0("pE_F", k)]] <- cs$p.value[k]
    out[[paste0("pM_F", k)]] <- 2 * pt(-abs(cs$estimate[k] / sqrt(T2)), dfm)
  }
  out$tau2hat <- tau$var
  unlist(out)
}

tol_k_exact <- function(n, df, coverage, conf.level) {
  if (!is.finite(n) || !is.finite(df) || n <= 0 || df <= 0) return(NA_real_)
  r_of_z <- function(z) uniroot(function(r) pnorm(z + r) - pnorm(z - r) - coverage, lower = 0, upper = z + 10, tol = 1e-10)$root
  conf_of_K <- function(K) integrate(function(z) vapply(z, function(zz) {
    r <- r_of_z(zz); 2 * sqrt(n) * dnorm(zz * sqrt(n)) * pchisq(df * r^2 / K^2, df, lower.tail = FALSE)
  }, numeric(1)), 0, 12 / sqrt(n), rel.tol = 1e-8)$value
  tryCatch(uniroot(function(K) conf_of_K(K) - conf.level, lower = qnorm((1 + coverage) / 2),
                   upper = 10 * qnorm((1 + coverage) / 2), extendInt = "upX", tol = 1e-8)$root, error = function(e) NA_real_)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  nrep <- if (length(args)) as.integer(args[1]) else 1000
  outdir <- if (length(args) > 1) args[2] else "output_simulation"
  libs <- if (length(args) > 2) args[3] else ""
  dir.create(outdir, showWarnings = FALSE)
  sc <- expand.grid(r = c(3, 6, 12), s2A = c(0.10, 0.75))
  cl <- makeCluster(max(1, detectCores() - 2))
  clusterExport(cl, c("sim_one", "tol_k_exact", "libs"))
  clusterEvalQ(cl, { if (nzchar(libs)) .libPaths(c(libs, .libPaths()))
    suppressPackageStartupMessages({ library(lme4); library(lmerTest); library(emmeans) })
    emm_options(lmerTest.limit = 1e5); NULL })
  res <- list()
  for (j in seq_len(nrow(sc))) {
    t0 <- Sys.time()
    rr <- parLapply(cl, seq_len(nrep), function(i, r, s2A, j) tryCatch(sim_one(i, r, s2A, seed = 1e5 * j + i), error = function(e) NULL),
                    r = sc$r[j], s2A = sc$s2A[j], j = j)
    rr <- do.call(rbind, rr[!vapply(rr, is.null, logical(1))])
    res[[j]] <- data.frame(r = sc$r[j], s2A = sc$s2A[j], rr)
    saveRDS(res, file.path(outdir, "sim_raw.rds"))
    cat(sprintf("scenario %d (r = %d, s2A = %.2f): %d valid replicates, %.1f min\n", j, sc$r[j], sc$s2A[j], nrow(rr),
                as.numeric(difftime(Sys.time(), t0, units = "mins"))), file = file.path(outdir, "sim_log.txt"), append = TRUE)
  }
  stopCluster(cl)
  all <- do.call(rbind, res)
  summ <- do.call(rbind, lapply(split(all, list(all$r, all$s2A)), function(x) {
    m <- function(v) mean(x[[v]], na.rm = TRUE)
    data.frame(r = x$r[1], s2A = x$s2A[1], nvalid = nrow(x), singular = m("singular"),
      CI_FF = m("ci_FF"), CI_RF = m("ci_RF"), CI_RR = m("ci_RR"),
      PI_FF = m("pi_FF"), PI_FR = m("pi_FR"), PI_RF = m("pi_RF"), PI_RR = m("pi_RR"),
      TI_FF = m("ti_FF"), TI_FR = m("ti_FR"), TI_RF = m("ti_RF"), TI_RR = m("ti_RR"),
      PIres_FF = m("piN1_FF"), PIres_RF = m("piN1_RF"), PIres_RR = m("piN1_RR"),
      PIpool_FF = m("piN2_FF"), PIpool_RF = m("piN2_RF"),
      TIlev_FF = m("tiL_FF"), TIlev_FR = m("tiL_FR"), TIlev_RF = m("tiL_RF"), TIlev_RR = m("tiL_RR"),
      PIlev_RF = m("piL_RF"), PIlev_RR = m("piL_RR"), dfTIlev_RF = median(x$dfTIL_RF, na.rm = TRUE),
      dfPI_RF = median(x$dfPI_RF, na.rm = TRUE), dfTI_RF = median(x$dfTI_RF, na.rm = TRUE),
      Eq_size_F3 = m2(x$pE_F3), Mem_size_F2 = m2(x$pM_F2), Eq_rej_F2 = m2(x$pE_F2), Mem_rej_F3 = m2(x$pM_F3),
      Eq_power_F1 = m2(x$pE_F1), Mem_power_F1 = m2(x$pM_F1))
  }))
  write.csv(summ[order(summ$s2A, summ$r), ], file.path(outdir, "sim_summary.csv"), row.names = FALSE)
}
