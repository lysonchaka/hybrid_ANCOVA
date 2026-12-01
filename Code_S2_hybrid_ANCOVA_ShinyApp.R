################################################################################
######### Hybrid-level ANCOVA: factors with fixed and random levels ###########
######### Interval estimates, LS-means, contrasts, slicing, post-hoc ##########
######### tests and equality / membership hypothesis tests ####################
################################################################################
#
# R Shiny application accompanying the paper "Analysis of covariance for
# factors with both fixed and random levels: prediction, tolerance and
# membership inference, with an application to on-farm maize data"
# (Supplementary Code S2, version 5).
#
# MODEL
#   Each factor (A, B) may have fixed levels (selected by the user) and random
#   levels (all other levels). Random levels are pooled into a fixed
#   pseudo-level ("random", or "random_<stratum>" when the random levels of A
#   are stratified, e.g. by seed system) and their deviations enter as random
#   slopes on 0/1 indicators sA, sB:
#     Y = gA * gB + covariates (common slopes, centred)
#       + (sA - 1 | gA:A) + (sB - 1 | gA:gB:B) + (sB - 1 | gB:B)
#       + (sA - 1 | gB:gA:A) + (sA:sB - 1 | gA:A:gB:B) + e
#   fitted by REML (lmerTest), sum-to-zero contrasts.
#
# INFERENCE
#   * Tests among the fixed levels only, and of fixed levels against their
#     random-level population (no Type III test mixes the two silently).
#   * LS-means, Tukey contrasts, sliced letter displays, SED/LSD/HSD.
#   * Cell CI, PI and TI with a cell-specific new-observation variance,
#     Satterthwaite df (delta method) and an exact tolerance factor with an
#     effective sample size; evaluated at user-chosen covariate values.
#   * Hypothesis tests of each fixed level against the random-level population:
#       equality test   H0E: mu_i = mu_R
#       membership test H0M: level i is a typical member of the population of
#                            random levels, mu_i - mu_R ~ N(0, tau^2)
#     with Holm adjustment, the membership prediction interval, the estimated
#     percentile of the level within the population, and a tolerance interval
#     for the population of level means.
#
# DATA
#   Built-in: Chiapas_Field_Data.xlsx (Verhulst et al., 2021), sheet 2, in the
#   working directory. Alternatively upload any CSV or Excel file and map the
#   response, the two factors, the covariates and an optional stratum.
#
# Packages: shiny, readxl, dplyr, lme4, lmerTest, emmeans, multcomp,
#   multcompView, ggplot2, stringr; pbkrtest for Kenward-Roger df (optional).
################################################################################


################################################################################
# 1. PACKAGES AND OPTIONS
################################################################################

library(shiny)
library(readxl)
library(dplyr)
library(lme4)
library(lmerTest)
library(emmeans)
library(multcomp)
library(ggplot2)
library(stringr)

if (!requireNamespace("multcompView", quietly = TRUE)) {
  stop("Package 'multcompView' is required for compact letter displays. ",
       "Install it with install.packages('multcompView').")
}

has_KR <- requireNamespace("pbkrtest", quietly = TRUE)

# Never switch silently to asymptotic (df = Inf) inference.
emm_options(pbkrtest.limit = 1e5, lmerTest.limit = 1e5)

options(shiny.maxRequestSize = 50 * 1024^2)


################################################################################
# 2. STATISTICAL HELPER FUNCTIONS
################################################################################

#-------------------------------------------------------------------------------
# 2.1 Exact two-sided normal tolerance factor (content p, confidence gamma)
#   m ~ N(mu, sigma^2 / n), s^2 ~ sigma^2 chi^2_df / df, interval m +/- K s:
#   2 Int_0^Inf sqrt(n) phi(z sqrt(n)) P(chi^2_df > df r(z)^2 / K^2) dz = gamma,
#   Phi(z + r) - Phi(z - r) = p.  Solved numerically so that n and df may be
#   non-integer. Check: n = 10, df = 9, p = gamma = 0.95 gives K = 3.393.
#-------------------------------------------------------------------------------

tol_k_exact <- function(n, df, coverage, conf.level) {
  if (!is.finite(n) || !is.finite(df) || n <= 0 || df <= 0) return(NA_real_)
  r_of_z <- function(z) {
    uniroot(function(r) pnorm(z + r) - pnorm(z - r) - coverage,
            lower = 0, upper = z + 10, tol = 1e-10)$root
  }
  conf_of_K <- function(K) {
    integrand <- function(z) {
      vapply(z, function(zz) {
        r <- r_of_z(zz)
        2 * sqrt(n) * dnorm(zz * sqrt(n)) * pchisq(df * r^2 / K^2, df, lower.tail = FALSE)
      }, numeric(1))
    }
    integrate(integrand, 0, 12 / sqrt(n), rel.tol = 1e-8)$value
  }
  tryCatch(
    uniroot(function(K) conf_of_K(K) - conf.level,
            lower = qnorm((1 + coverage) / 2), upper = 10 * qnorm((1 + coverage) / 2),
            extendInt = "upX", tol = 1e-8)$root,
    error = function(e) NA_real_
  )
}


#-------------------------------------------------------------------------------
# 2.2 Random-effect terms. Each is a random slope on a 0/1 indicator, so it
#     contributes only to observations in random levels.
#-------------------------------------------------------------------------------

random_terms <- data.frame(
  grp   = c("gA:A", "gA:gB:B", "gB:B", "gB:gA:A", "gA:A:gB:B"),
  term  = c("(sA - 1 | gA:A)", "(sB - 1 | gA:gB:B)", "(sB - 1 | gB:B)",
            "(sA - 1 | gB:gA:A)", "(sA:sB - 1 | gA:A:gB:B)"),
  needs = c("A", "B", "B", "A", "AB"),
  label = c("Random A levels (sigma2_A)",
            "Random B levels within each A group (sigma2_B.gA)",
            "Random B levels (sigma2_B)",
            "Random A levels within each B group (sigma2_A.gB)",
            "Random A x random B (sigma2_AB)"),
  stringsAsFactors = FALSE
)

is_random_level <- function(x) startsWith(as.character(x), "random")

applicable_groups <- function(a_random, b_random) {
  needs <- c(if (a_random) "A", if (b_random) "B", if (a_random && b_random) "AB")
  random_terms$grp[random_terms$needs %in% needs]
}

active_levels <- function(dat, grp) {
  vars <- strsplit(grp, ":")[[1]]
  ind <- switch(random_terms$needs[random_terms$grp == grp],
                A = dat$sA == 1, B = dat$sB == 1, AB = dat$sA == 1 & dat$sB == 1)
  if (!any(ind)) return(0L)
  nlevels(interaction(dat[ind, vars, drop = FALSE], drop = TRUE))
}


#-------------------------------------------------------------------------------
# 2.3 Variance parameters (lme4: sigma_k^2 = sigma^2 theta_k^2), weighted sums
#     of variance components and Satterthwaite df by the delta method.
#-------------------------------------------------------------------------------

varpar_info <- function(fit) {
  cn <- getME(fit, "cnms")
  theta <- getME(fit, "theta")
  if (length(theta) != length(cn) || any(lengths(cn) != 1)) {
    stop("Unexpected random-effects structure (non-scalar terms).")
  }
  list(grp = names(cn), theta = unname(theta), sigma = sigma(fit))
}

# Q = sigma^2 (w_res + sum_k w_k theta_k^2) and its gradient w.r.t. (theta, sigma)
weighted_var <- function(vp, w, w_res) {
  s2 <- vp$sigma^2
  list(var  = s2 * (w_res + sum(w * vp$theta^2)),
       grad = c(2 * s2 * w * vp$theta, 2 * vp$sigma * (w_res + sum(w * vp$theta^2))))
}

new_obs_var <- function(vp, a_random, b_random) {
  use <- vp$grp %in% applicable_groups(a_random, b_random)
  nv <- weighted_var(vp, as.numeric(use), 1)
  nv$used <- vp$grp[use]
  nv
}

satt_df <- function(value, grad, W) {
  v <- drop(crossprod(grad, W %*% grad))
  if (!is.finite(v) || v <= 0) return(NA_real_)
  2 * value^2 / v
}

grad_se2 <- function(fit, Lrow) {
  vapply(fit@Jac_list, function(J) drop(Lrow %*% J %*% Lrow), numeric(1))
}

sed_variability_label <- function(rel_range) {
  if (is.na(rel_range)) "undetermined"
  else if (rel_range <= 10) "low"
  else if (rel_range <= 20) "moderate"
  else "high"
}

fmt_p <- function(p) ifelse(is.na(p), "NA", format.pval(p, digits = 3, eps = 1e-4))


################################################################################
# 3. DATA LOADERS
#
# Both loaders return a list with
#   data       : Y (response), A, B (factors), optional Stratum, covariates
#   log        : exclusion log
#   mapA, mapB : code -> label tables
#   covariates : names of numeric covariates offered to the user
#   has_stratum, response_label, defaults (fixed levels / covariates)
################################################################################

clay_breaks <- c(0, 5, 15, 25, 35, 45, 50, 100)
clay_labels <- c("[0,5]", "(5,15]", "(15,25]", "(25,35]", "(35,45]", "(45,50]", "(50,100]")

chiapas_codes <- c(
  "P4082W" = "A1", "DEKALB 390" = "A2", "CRIOLLO AMARILLO" = "A3", "P4063W" = "A4",
  "DEKALB 370" = "A5", "CRIOLLO" = "A6", "DEKALB 7500" = "A7", "OTRA (ESPECIFIQUE)" = "A8",
  "CRIOLLO BLANCO" = "A9", "IMPACTO" = "A10", "P3966W" = "A11", "DEKALB 395" = "A12",
  "RW4000" = "A13", "AMARILLO CHAPINGO" = "A14", "CRIOLLO TUXPENO" = "A15", "DEKALB 380" = "A16"
)

run_exclusions <- function(d, steps) {
  log <- data.frame(Step = "Rows read", Rows_removed = NA_integer_, Rows_remaining = nrow(d))
  for (s in names(steps)) {
    keep <- steps[[s]](d)
    log <- rbind(log, data.frame(Step = s, Rows_removed = sum(!keep), Rows_remaining = sum(keep)))
    d <- d[keep, , drop = FALSE]
  }
  list(data = d, log = log)
}

load_chiapas <- function(path = "Chiapas_Field_Data.xlsx", min_n = 50, exclude_other = TRUE) {
  raw <- read_excel(path, sheet = 2) %>%
    dplyr::select(YIELD, Cultivar, System, Year, Slope, Clay, CEC) %>%
    mutate(Cultivar = as.character(Cultivar), System = as.character(System),
           across(c(YIELD, Slope, Clay, CEC), ~ suppressWarnings(as.numeric(.x))))
  n_by <- table(raw$Cultivar)
  eligible <- names(n_by)[n_by >= min_n]
  steps <- list(
    "Cultivar missing" = function(d) !is.na(d$Cultivar),
    "Mixed category OTRA (ESPECIFIQUE) excluded" = function(d) !(exclude_other & d$Cultivar == "OTRA (ESPECIFIQUE)"),
    "Cultivar with fewer records than the minimum" = function(d) d$Cultivar %in% eligible,
    "Clay missing or outside [0, 100]" = function(d) !is.na(d$Clay) & d$Clay >= 0 & d$Clay <= 100,
    "Yield missing / non-numeric" = function(d) !is.na(d$YIELD),
    "Slope or CEC missing / non-numeric" = function(d) !is.na(d$Slope) & !is.na(d$CEC)
  )
  ex <- run_exclusions(raw, steps)
  d <- ex$data
  # cultivars outside the code list receive codes A17, A18, ... by frequency
  extra <- setdiff(names(sort(table(d$Cultivar), decreasing = TRUE)), names(chiapas_codes))
  codes <- c(chiapas_codes, setNames(paste0("A", 16 + seq_along(extra)), extra))
  codes <- codes[names(codes) %in% d$Cultivar]
  code_order <- codes[order(as.integer(sub("A", "", codes)))]
  d <- d %>% mutate(
    Y = YIELD,
    A = factor(codes[Cultivar], levels = unname(code_order)),
    B = factor(paste0("B", as.integer(cut(Clay, clay_breaks, include.lowest = TRUE))), levels = paste0("B", 1:7)),
    Stratum = System
  ) %>% droplevels()
  mapA <- d %>% group_by(Code = A) %>%
    summarise(Label = first(Cultivar), Stratum = first(Stratum), n = n(), .groups = "drop") %>%
    arrange(Code)
  mapB <- data.frame(Code = paste0("B", 1:7), Label = paste0("Clay ", clay_labels, " %")) %>%
    filter(Code %in% levels(d$B))
  list(data = d, log = ex$log, mapA = mapA, mapB = mapB,
       covariates = c("Slope", "CEC", "Clay"), has_stratum = TRUE,
       stratum_label = "seed system (System)", response_label = "Grain yield (t/ha)",
       defaults = list(fixedA = c("A1", "A3", "A6"), fixedB = c("B5", "B6", "B7"),
                       covars = c("Slope", "CEC")),
       source = "Built-in Chiapas data (Verhulst et al., 2021)")
}

load_upload <- function(df, resp, facA, facB, covs, strat) {
  keep_cols <- unique(c(resp, facA, facB, covs, if (strat != "(none)") strat))
  d <- as.data.frame(df)[, keep_cols, drop = FALSE]
  d[[resp]] <- suppressWarnings(as.numeric(d[[resp]]))
  for (cv in covs) d[[cv]] <- suppressWarnings(as.numeric(d[[cv]]))
  steps <- list(
    "Response missing / non-numeric" = function(x) !is.na(x[[resp]]),
    "Factor A missing" = function(x) !is.na(x[[facA]]) & as.character(x[[facA]]) != "",
    "Factor B missing" = function(x) !is.na(x[[facB]]) & as.character(x[[facB]]) != "",
    "Covariate missing / non-numeric" = function(x) if (length(covs)) stats::complete.cases(x[, covs, drop = FALSE]) else rep(TRUE, nrow(x))
  )
  if (strat != "(none)") steps[["Stratum missing"]] <- function(x) !is.na(x[[strat]])
  ex <- run_exclusions(d, steps)
  d <- ex$data
  out <- data.frame(Y = d[[resp]], A = factor(as.character(d[[facA]])), B = factor(as.character(d[[facB]])))
  if (strat != "(none)") out$Stratum <- as.character(d[[strat]])
  for (cv in covs) out[[cv]] <- d[[cv]]
  mapA <- out %>% group_by(Code = A) %>% summarise(Label = as.character(first(A)),
            Stratum = if ("Stratum" %in% names(out)) first(Stratum) else NA_character_, n = n(), .groups = "drop")
  mapB <- out %>% group_by(Code = B) %>% summarise(Label = as.character(first(B)), n = n(), .groups = "drop")
  list(data = out, log = ex$log, mapA = mapA, mapB = mapB, covariates = covs,
       has_stratum = strat != "(none)", stratum_label = strat, response_label = resp,
       defaults = list(fixedA = NULL, fixedB = NULL, covars = covs),
       source = "Uploaded data")
}


################################################################################
# 4. USER INTERFACE
################################################################################

ui <- fluidPage(

  tags$head(tags$style(HTML("
    body { background-color: #eaf6ea; }
    h4, h5 { color: #2e7d32; }
    table { background-color: #ffffff; }
    .analysis-box { background-color: #ffffff; border: 1px solid #d8e8d8; border-radius: 6px;
                    padding: 15px; margin-bottom: 15px; }
    .run-button { margin-top: 10px; margin-bottom: 10px; }
    .status-box { padding: 8px; border-radius: 5px; margin-bottom: 10px; }
    .caution { background-color: #fff3cd; color: #856404; border: 1px solid #ffeeba;
               border-radius: 5px; padding: 8px; }
    .hyp { background-color: #ffffff; border-left: 4px solid #2e7d32; padding: 10px 14px; margin-bottom: 12px; }
    .levels-3col .shiny-options-group { column-count: 3; }
  "))),

  titlePanel("Hybrid-level ANCOVA: factors with fixed and random levels"),

  sidebarLayout(

    sidebarPanel(

      uiOutput("run_status"),

      h4("1. Data"),
      radioButtons("data_source", NULL,
                   choices = c("Built-in Chiapas data" = "builtin", "Upload CSV / Excel" = "upload"),
                   selected = "builtin"),
      conditionalPanel(
        "input.data_source == 'builtin'",
        numericInput("min_n", "Minimum records per cultivar", value = 50, min = 1, step = 5),
        checkboxInput("exclude_other", "Exclude the mixed category 'OTRA (ESPECIFIQUE)' (A8)", value = TRUE)
      ),
      conditionalPanel(
        "input.data_source == 'upload'",
        fileInput("upload_file", "Data file (.csv, .xlsx, .xls)", accept = c(".csv", ".xlsx", ".xls")),
        uiOutput("upload_mapping_ui")
      ),
      actionButton("load_data", "Load data", class = "btn-info run-button"),

      hr(),
      h4("2. Model"),
      HTML("<p class='caution' style='font-size:90%;'>To reproduce the paper: built-in data,
            minimum 50 records, A8 excluded; fixed A1, A3, A6 and B5, B6, B7; covariates Slope
            and CEC; stratify random cultivars by seed system.</p>"),
      div(class = "levels-3col", uiOutput("fixedA_ui")),
      div(class = "levels-3col", uiOutput("fixedB_ui")),
      uiOutput("covars_ui"),
      uiOutput("stratify_ui"),
      selectInput("ddf", "Degrees of freedom for tests and CIs:",
                  choices = c(if (has_KR) c("Kenward-Roger" = "kenward-roger"), "Satterthwaite" = "satterthwaite"),
                  selected = if (has_KR) "kenward-roger" else "satterthwaite"),
      selectInput("conf_level", "Confidence level (CIs; TI confidence):",
                  choices = c("90%" = 0.90, "95%" = 0.95, "99%" = 0.99), selected = "0.95"),
      actionButton("runModel", "Run ANCOVA", class = "btn-primary run-button"),

      hr(),
      h4("3. Interval estimates"),
      radioButtons("interval_target", "Estimate intervals for:",
                   choices = c("Factor A (CI only)" = "A", "Factor B (CI only)" = "B",
                               "A × B cells (CI, PI, TI)" = "AB"), selected = "AB"),
      selectInput("pi_level", "Prediction interval level:",
                  choices = c("90%" = 0.90, "95%" = 0.95, "99%" = 0.99), selected = "0.95"),
      selectInput("ti_coverage", "TI content (proportion of observations covered):",
                  choices = c("90%" = 0.90, "95%" = 0.95, "99%" = 0.99), selected = "0.95"),
      checkboxInput("include_random", "A × B: also give intervals for a NEW random level", value = TRUE),
      uiOutput("cov_values_ui"),
      selectInput("interval_adjust", "Simultaneous intervals:",
                  choices = c("None (per-interval)" = "none", "Bonferroni" = "bonferroni"), selected = "none"),
      actionButton("runCI", "Run Interval Estimates", class = "btn-success run-button"),

      hr(),
      h4("4. LS-means and contrasts"),
      selectInput("lsm_factor", "Factor:", choices = c("Factor A (gA)" = "gA", "Factor B (gB)" = "gB")),
      actionButton("run_lsmeans", "Run LS-means", class = "btn-success run-button"),
      selectInput("contrast_adjust", "Multiplicity adjustment for contrasts:",
                  choices = c("Tukey" = "tukey", "Bonferroni" = "bonferroni", "Holm" = "holm", "None" = "none")),
      actionButton("run_contrasts", "Run Contrasts", class = "btn-success run-button"),

      hr(),
      h4("5. Slicing"),
      selectInput("slice_adjust", "Multiplicity adjustment for letter displays:",
                  choices = c("Tukey" = "tukey", "Bonferroni" = "bonferroni", "Holm" = "holm", "None" = "none")),
      actionButton("run_A_within_B", "Run A within B", class = "btn-success run-button"),
      actionButton("run_B_within_A", "Run B within A", class = "btn-success run-button"),

      hr(),
      h4("6. Post-hoc SED / LSD / HSD"),
      selectInput("sed_slice", "Slice by:", choices = c("gB (compare A levels)" = "gB", "gA (compare B levels)" = "gA")),
      selectInput("contrast_type", "Output:", choices = c("SED", "LSD", "HSD", "All"), selected = "All"),
      uiOutput("sed_level_ui"),
      actionButton("compute_sed", "Run Post-hoc tests", class = "btn-success run-button"),

      hr(),
      h4("7. Hypothesis tests: fixed level vs random-level population"),
      selectInput("hyp_factor", "Factor:", choices = c("Factor A (gA)" = "A", "Factor B (gB)" = "B")),
      uiOutput("hyp_levels_ui"),
      selectInput("hyp_alpha", "Significance level:", choices = c("0.10" = 0.10, "0.05" = 0.05, "0.01" = 0.01), selected = "0.05"),
      selectInput("hyp_adjust", "Multiplicity adjustment over the tested levels:",
                  choices = c("Holm" = "holm", "Bonferroni" = "bonferroni", "None" = "none"), selected = "holm"),
      selectInput("hyp_ti_content", "Content of the tolerance interval for the population of level means:",
                  choices = c("80%" = 0.80, "90%" = 0.90, "95%" = 0.95), selected = "0.9"),
      actionButton("run_hypothesis", "Run Hypothesis Tests", class = "btn-warning run-button")
    ),

    mainPanel(
      tabsetPanel(
        id = "main_tabs",

        tabPanel(
          "Data & Factors",
          h4("Data source"), textOutput("data_source_text"),
          h4("Interpretation caveats"),
          HTML("<div class='caution'><ul>
            <li><b>Observational data.</b> If levels were not randomised to units, differences between
                levels are covariate-adjusted associations, not causal effects.</li>
            <li><b>Population of random levels.</b> Inference about 'a new random level' refers to the
                population that the unselected levels represent. Mixed or catch-all categories are not
                exchangeable with genuine levels and should be excluded or modelled separately. If the
                random levels fall into distinct groups (e.g. hybrids and landraces), stratify them.</li>
            <li><b>Number of random levels.</b> Variance components estimated from fewer than about five
                random levels are very imprecise, and so are the membership test, the PI and the TI.</li>
            <li><b>Choice of fixed levels.</b> Fix the choice from the research question before looking at
                the results.</li>
            <li><b>Clustering.</b> If records are clustered (e.g. by year or locality), add that structure
                to the analysis; otherwise standard errors and intervals are too narrow.</li></ul></div>"),
          h4("Data exclusion log"), tableOutput("exclusion_table"),
          h4("Dataset preview"), tableOutput("data_preview"),
          h4("Observations per A × B level"), verbatimTextOutput("cell_table_all"),
          h4("Correlations among the numeric covariates"), verbatimTextOutput("cov_cor"),
          h4("Factor A levels"), tableOutput("map_A"),
          h4("Factor B levels"), tableOutput("map_B")
        ),

        tabPanel(
          "ANCOVA Model",
          h4("Model formula and data used"), verbatimTextOutput("model_info"),
          h4("Fitting messages (singularity, rank deficiency, convergence)"), uiOutput("fit_messages"),
          h4("Observations per gA × gB cell"), verbatimTextOutput("cell_table_model"),
          h4("Tests among the fixed levels and of fixed levels against their populations"),
          tableOutput("targeted_table"), uiOutput("targeted_note"),
          h4("Type III F-tests (all levels of gA and gB, including the pseudo-levels)"),
          verbatimTextOutput("anovaTable"), uiOutput("fixed_summary"),
          h4("Covariate slopes"), tableOutput("slope_table"),
          h4("Random effects (variance components)"), tableOutput("random_table"), uiOutput("random_summary"),
          h4("Homogeneity of covariate slopes"), verbatimTextOutput("slope_test"),
          h4("Model diagnostics"), plotOutput("diagnostics_plot", height = "650px"),
          verbatimTextOutput("resid_by_group")
        ),

        tabPanel(
          "Interval Estimates",
          div(class = "analysis-box",
              p("The centre of every interval is the estimated marginal mean (LS-mean), evaluated at the
                 covariate values shown below the table."),
              p("CI: for the mean. PI: for one future observation in the cell. TI: contains at least the
                 chosen proportion of future observations in the cell, with the chosen confidence.")),
          tableOutput("interval_table"), hr(),
          h4("Interpretation"), verbatimTextOutput("interval_interpret"), hr(),
          h4("Calculation details"), verbatimTextOutput("interval_details")
        ),

        tabPanel("LS-means", h4("LS-means"), verbatimTextOutput("lsm_results"), tableOutput("lsm_summary"), htmlOutput("lsm_interpret")),

        tabPanel("Contrasts", h4("Pairwise contrasts among the fixed levels"), tableOutput("contrast_table"), verbatimTextOutput("contrast_results")),

        tabPanel(
          "A within B",
          div(class = "analysis-box", h4("Slicing: Factor A within Factor B"),
              p("Compares the fixed levels of A within each fixed level of B. Error bars are unadjusted
                 confidence intervals; letters use the selected multiplicity adjustment within each slice.")),
          tableOutput("A_within_B_table"), plotOutput("A_within_B_plot"), htmlOutput("A_within_B_summary")
        ),

        tabPanel(
          "B within A",
          div(class = "analysis-box", h4("Slicing: Factor B within Factor A"),
              p("Compares the fixed levels of B within each fixed level of A. Error bars are unadjusted
                 confidence intervals; letters use the selected multiplicity adjustment within each slice.")),
          tableOutput("B_within_A_table"), plotOutput("B_within_A_plot"), htmlOutput("B_within_A_summary")
        ),

        tabPanel("Post-hoc tests", tableOutput("sed_summary_table"), verbatimTextOutput("sed_critvals")),

        tabPanel(
          "Hypothesis Test",
          div(class = "analysis-box",
              h4("Does a fixed level differ from, or belong to, the population of random levels?"),
              p("Each selected fixed level is compared with the population of random levels it belongs to
                 (the pooled random levels, or those of its own stratum). Two different questions are asked:
                 the equality test asks whether the level's mean equals the population MEAN; the membership
                 test asks whether the level could be one more TYPICAL MEMBER of the population.")),
          h4("Hypotheses being tested"), uiOutput("hyp_hypotheses"),
          h4("Results"), tableOutput("hyp_table"),
          h4("Interpretation"), uiOutput("hyp_interpret"),
          h4("Calculation details"), verbatimTextOutput("hyp_details")
        )
      )
    )
  )
)


################################################################################
# 5. SERVER
################################################################################

server <- function(input, output, session) {

  base_store       <- reactiveVal(NULL)
  model_store      <- reactiveVal(NULL)
  interval_store   <- reactiveVal(NULL)
  lsm_store        <- reactiveVal(NULL)
  contrast_store   <- reactiveVal(NULL)
  A_within_B_store <- reactiveVal(NULL)
  B_within_A_store <- reactiveVal(NULL)
  posthoc_store    <- reactiveVal(NULL)
  hyp_store        <- reactiveVal(NULL)

  clear_results <- function() {
    interval_store(NULL); lsm_store(NULL); contrast_store(NULL)
    A_within_B_store(NULL); B_within_A_store(NULL); posthoc_store(NULL); hyp_store(NULL)
  }

  require_model <- function() {
    if (is.null(model_store())) {
      showNotification("Please run the ANCOVA model first.", type = "error", duration = 7)
      return(FALSE)
    }
    TRUE
  }


  ##############################################################################
  # DATA LOADING
  ##############################################################################

  load_builtin <- function() {
    if (!file.exists("Chiapas_Field_Data.xlsx")) {
      showNotification("Chiapas_Field_Data.xlsx was not found in the working directory.", type = "error", duration = 10)
      return(NULL)
    }
    tryCatch(load_chiapas("Chiapas_Field_Data.xlsx", min_n = input$min_n, exclude_other = isTRUE(input$exclude_other)),
             error = function(e) { showNotification(paste("Data loading failed:", conditionMessage(e)), type = "error", duration = 10); NULL })
  }

  # Load the built-in data at start-up.
  observe({
    isolate({
      if (is.null(base_store()) && file.exists("Chiapas_Field_Data.xlsx")) {
        base_store(load_chiapas("Chiapas_Field_Data.xlsx", min_n = 50, exclude_other = TRUE))
      }
    })
  })

  uploaded_raw <- reactive({
    f <- input$upload_file
    req(f)
    ext <- tolower(tools::file_ext(f$name))
    tryCatch(
      if (ext == "csv") read.csv(f$datapath, check.names = FALSE, stringsAsFactors = FALSE)
      else as.data.frame(read_excel(f$datapath)),
      error = function(e) { showNotification(paste("Could not read the file:", conditionMessage(e)), type = "error"); NULL })
  })

  output$upload_mapping_ui <- renderUI({
    d <- uploaded_raw(); req(d)
    nm <- names(d)
    num <- nm[vapply(d, function(x) is.numeric(x) || mean(!is.na(suppressWarnings(as.numeric(x)))) > 0.9, logical(1))]
    tagList(
      selectInput("map_resp", "Response (numeric):", choices = num),
      selectInput("map_A", "Factor A:", choices = nm),
      selectInput("map_B", "Factor B:", choices = nm, selected = nm[min(2, length(nm))]),
      selectInput("map_covs", "Candidate covariates (numeric):", choices = num, multiple = TRUE),
      selectInput("map_strat", "Optional stratum of the A levels (constant within each A level):", choices = c("(none)", nm))
    )
  })

  observeEvent(input$load_data, {
    bd <- if (input$data_source == "builtin") {
      load_builtin()
    } else {
      d <- uploaded_raw()
      if (is.null(d)) { showNotification("Please upload a file first.", type = "error"); return(NULL) }
      if (input$map_A == input$map_B) { showNotification("Factor A and Factor B must be different columns.", type = "error"); return(NULL) }
      tryCatch(load_upload(d, input$map_resp, input$map_A, input$map_B, input$map_covs, input$map_strat),
               error = function(e) { showNotification(paste("Data mapping failed:", conditionMessage(e)), type = "error", duration = 10); NULL })
    }
    if (is.null(bd)) return(NULL)
    if (bd$has_stratum) {
      inconsistent <- bd$data %>% group_by(A) %>% summarise(k = n_distinct(Stratum)) %>% filter(k > 1)
      if (nrow(inconsistent) > 0) {
        showNotification("The stratum is not constant within some A levels; stratification is disabled.", type = "warning", duration = 10)
        bd$has_stratum <- FALSE
      }
    }
    base_store(bd)
    model_store(NULL); clear_results()
    showNotification(paste0("Data loaded: ", nrow(bd$data), " rows, ", nlevels(bd$data$A), " levels of A, ",
                            nlevels(bd$data$B), " levels of B."), type = "message")
  })

  output$fixedA_ui <- renderUI({
    bd <- req(base_store())
    checkboxGroupInput("fixedA", "Fixed levels of Factor A:", choices = levels(bd$data$A),
                       selected = intersect(bd$defaults$fixedA, levels(bd$data$A)))
  })
  output$fixedB_ui <- renderUI({
    bd <- req(base_store())
    checkboxGroupInput("fixedB", "Fixed levels of Factor B:", choices = levels(bd$data$B),
                       selected = intersect(bd$defaults$fixedB, levels(bd$data$B)))
  })
  output$covars_ui <- renderUI({
    bd <- req(base_store())
    checkboxGroupInput("covars", "Covariates (additive, common slopes):", choices = bd$covariates,
                       selected = bd$defaults$covars, inline = TRUE)
  })
  output$stratify_ui <- renderUI({
    bd <- req(base_store())
    if (!bd$has_stratum) return(NULL)
    checkboxInput("stratify", paste0("Pool the random levels of A separately within each stratum (", bd$stratum_label, ")"),
                  value = TRUE)
  })


  ##############################################################################
  # RUN STATUS AND DATA TAB
  ##############################################################################

  output$run_status <- renderUI({
    m <- model_store()
    if (is.null(m)) {
      div(class = "status-box", style = "background-color:#f8d7da;color:#721c24;border:1px solid #f5c6cb;",
          strong("Model status: "), "not fitted yet.")
    } else {
      div(class = "status-box", style = "background-color:#d4edda;color:#155724;border:1px solid #c3e6cb;",
          strong("Model status: "),
          paste0("fitted on N = ", nrow(m$data), "; df: ", m$ddf_label, if (m$singular) " (SINGULAR FIT - see ANCOVA tab)" else ""))
    }
  })

  output$data_source_text <- renderText({ bd <- req(base_store()); paste0(bd$source, "; response: ", bd$response_label) })
  output$exclusion_table <- renderTable({ req(base_store())$log })
  output$data_preview <- renderTable({ head(req(base_store())$data, 10) })
  output$cell_table_all <- renderPrint({ bd <- req(base_store()); print(addmargins(table(A = bd$data$A, B = bd$data$B))) })
  output$cov_cor <- renderPrint({
    bd <- req(base_store())
    cv <- bd$covariates
    if (length(cv) < 2) { cat("Fewer than two numeric covariates.\n"); return(invisible()) }
    cat("Pearson correlations:\n"); print(round(cor(bd$data[, cv]), 3))
    cat("\nA covariate that is strongly correlated with the variable defining Factor B (e.g. CEC with clay)\n",
        "partly overlaps with B; B effects are then effects at a fixed covariate value.\n", sep = "")
  })
  output$map_A <- renderTable({ req(base_store())$mapA })
  output$map_B <- renderTable({ req(base_store())$mapB })


  ##############################################################################
  # RUN ANCOVA MODEL
  ##############################################################################

  observeEvent(input$runModel, {

    bd <- base_store()
    if (is.null(bd)) { showNotification("Please load data first.", type = "error"); return(NULL) }
    dat <- bd$data

    fixedA <- levels(dat$A)[levels(dat$A) %in% input$fixedA]
    fixedB <- levels(dat$B)[levels(dat$B) %in% input$fixedB]
    if (length(fixedA) == 0 || length(fixedB) == 0) {
      showNotification("Please select at least one fixed level of Factor A and of Factor B.", type = "error", duration = 7)
      return(NULL)
    }
    randA <- setdiff(levels(dat$A), fixedA)
    randB <- setdiff(levels(dat$B), fixedB)

    for (f in c("A", "B")) {
      if (length(if (f == "A") randA else randB) == 1) {
        showNotification(paste0("Factor ", f, " has exactly one unselected level; its variance cannot be separated from ",
                                "the pseudo-level mean. Select all levels (fully fixed) or leave at least two unselected."),
                         type = "error", duration = 12)
        return(NULL)
      }
    }
    if (length(randA) == 0 && length(randB) == 0) {
      showNotification("All levels are fixed, so the model has no random terms. Leave at least two levels of one factor unselected.",
                       type = "error", duration = 12)
      return(NULL)
    }

    # Pseudo-level labels for the random levels of A (optionally stratified)
    stratify <- isTRUE(input$stratify) && bd$has_stratum && length(randA) > 0
    if (stratify) {
      strat_of <- tapply(dat$Stratum, dat$A, function(x) x[1])
      rand_strata <- table(strat_of[randA])
      if (any(rand_strata < 2)) {
        showNotification(paste0("Stratified pooling needs at least two random A levels in every stratum (",
                                paste(names(rand_strata), rand_strata, sep = ": ", collapse = ", "),
                                "). Untick stratification or change the fixed levels."), type = "error", duration = 15)
        return(NULL)
      }
      a_label <- ifelse(dat$A %in% fixedA, as.character(dat$A), paste0("random_", dat$Stratum))
      pops_A <- paste0("random_", names(rand_strata))
    } else {
      a_label <- ifelse(dat$A %in% fixedA, as.character(dat$A), "random")
      pops_A <- if (length(randA)) "random" else character(0)
    }

    dat <- dat %>% mutate(
      gA = factor(a_label, levels = c(fixedA, pops_A)),
      sA = as.numeric(is_random_level(gA)),
      gB = factor(ifelse(B %in% fixedB, as.character(B), "random"), levels = c(fixedB, if (length(randB)) "random")),
      sB = as.numeric(gB == "random")
    )
    if (nlevels(dat$gA) < 2 || nlevels(dat$gB) < 2) {
      showNotification("gA and gB must each have at least two levels.", type = "error", duration = 10)
      return(NULL)
    }

    # Population of each fixed A level for the membership tests
    pop_map_A <- setNames(rep(NA_character_, length(fixedA)), fixedA)
    if (length(pops_A)) {
      for (l in fixedA) {
        pop_map_A[l] <- if (stratify) {
          p <- paste0("random_", dat$Stratum[dat$A == l][1]); if (p %in% pops_A) p else NA_character_
        } else "random"
      }
    }
    pop_map_B <- setNames(rep(if (length(randB)) "random" else NA_character_, length(fixedB)), fixedB)

    # Covariates: centred at their means (EMMs are evaluated at the means)
    covs <- input$covars
    cov_means <- vapply(covs, function(cv) mean(dat[[cv]]), numeric(1))
    for (cv in covs) dat[[cv]] <- dat[[cv]] - cov_means[[cv]]

    fixed_part <- paste(c("Y ~ gA * gB", covs), collapse = " + ")
    groups_in_model <- applicable_groups(length(randA) > 0, length(randB) > 0)
    random_part <- paste(random_terms$term[random_terms$grp %in% groups_in_model], collapse = " + ")
    model_formula <- as.formula(paste(fixed_part, "+", random_part))

    showNotification("Fitting the mixed ANCOVA model. Please wait...", type = "message", duration = 5)
    fit_msgs <- character(0)
    fit_lmer <- function(form) {
      withCallingHandlers(
        tryCatch(lmerTest::lmer(form, data = dat, REML = TRUE, contrasts = list(gA = "contr.sum", gB = "contr.sum")),
                 error = function(e) { showNotification(paste("Model fitting failed:", conditionMessage(e)), type = "error", duration = 10); NULL }),
        warning = function(w) { fit_msgs <<- c(fit_msgs, conditionMessage(w)); invokeRestart("muffleWarning") },
        message = function(msg) { fit_msgs <<- c(fit_msgs, trimws(conditionMessage(msg))); invokeRestart("muffleMessage") }
      )
    }
    fit <- fit_lmer(model_formula)
    if (is.null(fit)) return(NULL)
    if (!inherits(fit, "lmerModLmerTest")) {
      showNotification("lmerTest could not compute the derivatives needed for F-tests and Satterthwaite df.", type = "error", duration = 12)
      return(NULL)
    }
    model_msgs <- fit_msgs
    n_dropped <- ncol(model.matrix(lme4::nobars(model_formula), data = fit@frame)) - length(fixef(fit))

    ddf <- input$ddf
    ddf_label <- if (ddf == "kenward-roger") "Kenward-Roger" else "Satterthwaite"

    # Homogeneity of covariate slopes (extended model, Satterthwaite F-tests)
    slope_test <- NULL
    if (length(covs) > 0) {
      ext_formula <- as.formula(paste(fixed_part, "+", paste(c(paste0("gA:", covs), paste0("gB:", covs)), collapse = " + "), "+", random_part))
      fit_msgs <- character(0)
      ext_fit <- fit_lmer(ext_formula)
      if (!is.null(ext_fit) && inherits(ext_fit, "lmerModLmerTest")) {
        ext_anova <- tryCatch(anova(ext_fit, ddf = "Satterthwaite"), error = function(e) NULL)
        if (!is.null(ext_anova)) {
          rows <- grepl(":", rownames(ext_anova)) & grepl(paste(covs, collapse = "|"), rownames(ext_anova))
          slope_test <- list(table = ext_anova[rows, , drop = FALSE], messages = unique(fit_msgs))
        }
      }
    }

    # One reference grid of all cells; every marginal mean / test below is a
    # linear combination of these cells, so Kenward-Roger is computed once.
    showNotification(paste0("Computing the reference grid (", ddf_label, " df)..."), type = "message", duration = 5)
    cells_grid <- tryCatch(emmeans(fit, ~ gA * gB, lmer.df = ddf), error = function(e) NULL)
    if (is.null(cells_grid)) {
      showNotification("The reference grid could not be computed.", type = "error", duration = 10)
      return(NULL)
    }
    g <- as.data.frame(cells_grid@grid)
    coef_marg <- function(fac, lev, over) {
      tc <- if (fac == "A") "gA" else "gB"; oc <- if (fac == "A") "gB" else "gA"
      as.numeric(g[[tc]] == lev & g[[oc]] %in% over) / length(over)
    }
    jt <- function(meth, label) {
      r <- tryCatch(as.data.frame(test(contrast(cells_grid, method = meth), joint = TRUE)), error = function(e) NULL)
      if (is.null(r)) return(NULL)
      data.frame(Test = label, df1 = r$df1, df2 = round(r$df2, 1), F = round(r$F.ratio, 3), p = fmt_p(r$p.value))
    }
    pair_list <- function(fac, levs, over) {
      cmb <- combn(levs, 2)
      setNames(lapply(seq_len(ncol(cmb)), function(k) coef_marg(fac, cmb[1, k], over) - coef_marg(fac, cmb[2, k], over)),
               paste(cmb[1, ], "-", cmb[2, ]))
    }
    targeted <- list()
    if (length(fixedA) >= 2) targeted[[length(targeted) + 1]] <- jt(pair_list("A", fixedA, fixedB), paste0("Among fixed A levels (", paste(fixedA, collapse = " = "), ")"))
    if (length(fixedB) >= 2) targeted[[length(targeted) + 1]] <- jt(pair_list("B", fixedB, fixedA), paste0("Among fixed B levels (", paste(fixedB, collapse = " = "), ")"))
    if (length(fixedA) >= 2 && length(fixedB) >= 2) {
      ia <- list(); ca <- combn(fixedA, 2); cb <- combn(fixedB, 2)
      for (i in seq_len(ncol(ca))) for (j in seq_len(ncol(cb))) {
        cell <- function(a, b) as.numeric(g$gA == a & g$gB == b)
        ia[[paste(i, j)]] <- cell(ca[1, i], cb[1, j]) - cell(ca[2, i], cb[1, j]) - cell(ca[1, i], cb[2, j]) + cell(ca[2, i], cb[2, j])
      }
      targeted[[length(targeted) + 1]] <- jt(ia, "Interaction among fixed levels (fixed A x fixed B)")
    }
    if (length(pops_A) >= 2) targeted[[length(targeted) + 1]] <- jt(pair_list("A", pops_A, fixedB), paste0("Between random-level populations of A (", paste(pops_A, collapse = " = "), ")"))
    okA <- names(pop_map_A)[!is.na(pop_map_A)]
    if (length(okA)) targeted[[length(targeted) + 1]] <- jt(setNames(lapply(okA, function(l) coef_marg("A", l, fixedB) - coef_marg("A", pop_map_A[[l]], fixedB)), okA),
                                                            "Fixed A levels vs their population (joint)")
    if (length(randB)) targeted[[length(targeted) + 1]] <- jt(setNames(lapply(fixedB, function(l) coef_marg("B", l, fixedA) - coef_marg("B", "random", fixedA)), fixedB),
                                                              "Fixed B levels vs their population (joint)")
    targeted <- do.call(rbind, targeted)

    anova_tab <- tryCatch(anova(fit, ddf = ddf_label, type = 3), error = function(e) anova(fit, ddf = "Satterthwaite", type = 3))

    model_store(list(
      fit = fit, data = dat, formula = model_formula, fixedA = fixedA, fixedB = fixedB,
      randA = randA, randB = randB, pops_A = pops_A, pop_map_A = pop_map_A, pop_map_B = pop_map_B,
      stratify = stratify, covars = covs, cov_means = cov_means, groups_in_model = groups_in_model,
      messages = unique(model_msgs), singular = isSingular(fit), n_dropped = n_dropped,
      slope_test = slope_test, anova = anova_tab, targeted = targeted, cells_grid = cells_grid,
      ddf = ddf, ddf_label = ddf_label, response_label = bd$response_label, mapA = bd$mapA
    ))
    clear_results()
    showNotification("ANCOVA model fitted.", type = "message", duration = 5)
    updateTabsetPanel(session, "main_tabs", selected = "ANCOVA Model")
  })


  ##############################################################################
  # ANCOVA TAB OUTPUTS
  ##############################################################################

  output$model_info <- renderPrint({
    m <- req(model_store())
    cat("Formula:\n"); print(m$formula, showEnv = FALSE)
    cat("\nObservations used:", nrow(m$data), "\n")
    cat("Fixed A levels:", paste(m$fixedA, collapse = ", "), "| random A levels:",
        if (length(m$randA)) paste(m$randA, collapse = ", ") else "none", "\n")
    if (length(m$pops_A)) cat("Random A levels pooled into:", paste(m$pops_A, collapse = ", "),
                              if (m$stratify) "(stratified)" else "", "\n")
    cat("Fixed B levels:", paste(m$fixedB, collapse = ", "), "| random B levels:",
        if (length(m$randB)) paste(m$randB, collapse = ", ") else "none", "\n")
    cat("Covariates (additive, centred):", if (length(m$covars)) paste(m$covars, collapse = ", ") else "none", "\n")
    if (length(m$covars)) { cat("Covariate means (all LS-means are evaluated here unless stated):\n"); print(round(m$cov_means, 4)) }
    cat("Contrasts: sum-to-zero; estimation: REML; df for tests and CIs:", m$ddf_label, "\n")
  })

  output$fit_messages <- renderUI({
    m <- req(model_store())
    items <- m$messages
    if (m$singular) items <- c(items, "Singular fit: at least one variance component is estimated at (or near) zero. Its uncertainty is not reflected in the Satterthwaite df of the PI, TI and membership test.")
    if (m$n_dropped > 0) items <- c(items, paste0(m$n_dropped, " fixed-effect column(s) were dropped (empty or aliased gA × gB cells); the corresponding LS-means are non-estimable."))
    if (length(items) == 0) return(p("No warnings or messages."))
    div(class = "caution", HTML(paste0("<ul>", paste0("<li>", items, "</li>", collapse = ""), "</ul>")))
  })

  output$cell_table_model <- renderPrint({ m <- req(model_store()); print(addmargins(table(gA = m$data$gA, gB = m$data$gB))) })

  output$targeted_table <- renderTable({ req(model_store())$targeted })

  output$targeted_note <- renderUI({
    m <- req(model_store())
    HTML(paste0("<p>Means are marginal over the FIXED levels of the other factor, at the covariate means; df: ", m$ddf_label,
                ". 'Among fixed levels' tests compare only the levels of specific interest. Tests 'vs their population' are ",
                "equality tests against the population MEAN; see the Hypothesis Test tab for the membership test.</p>"))
  })

  output$anovaTable <- renderPrint({ req(model_store())$anova })

  output$fixed_summary <- renderUI({
    HTML(paste0("<p class='caution'>Type III tests of gA and gB treat the pseudo-level(s) like ordinary levels: the gA test ",
                "jointly tests differences among the fixed levels AND between the fixed levels and the population mean(s), ",
                "averaged over all levels of gB including its pseudo-level. Prefer the targeted tests above.</p>"))
  })

  output$slope_table <- renderTable({
    m <- req(model_store())
    if (!length(m$covars)) return(NULL)
    cf <- summary(m$fit, ddf = "Satterthwaite")$coefficients
    data.frame(Covariate = m$covars, Slope = cf[m$covars, "Estimate"], SE = cf[m$covars, "Std. Error"],
               df = cf[m$covars, "df"], t = cf[m$covars, "t value"], p = fmt_p(cf[m$covars, "Pr(>|t|)"]))
  }, digits = 4)

  output$random_table <- renderTable({
    m <- req(model_store())
    vp <- varpar_info(m$fit)
    data.frame(Group = c(vp$grp, "Residual"),
               Description = c(random_terms$label[match(vp$grp, random_terms$grp)], "Within-cell residual"),
               Contributing_levels = c(vapply(vp$grp, function(g) active_levels(m$data, g), integer(1)), nrow(m$data)),
               Variance = c(vp$sigma^2 * vp$theta^2, vp$sigma^2), SD = c(vp$sigma * vp$theta, vp$sigma))
  }, digits = 5)

  output$random_summary <- renderUI({
    m <- req(model_store())
    vp <- varpar_info(m$fit)
    few <- vp$grp[vapply(vp$grp, function(g) active_levels(m$data, g), integer(1)) < 5]
    txt <- "<p>Each random variance applies only to observations in random levels, because it multiplies the 0/1 indicator sA, sB or sA·sB.</p>"
    if (length(few)) txt <- paste0(txt, "<p class='caution'>Variance components estimated from fewer than 5 levels (", paste(few, collapse = ", "),
                                   ") are very imprecise; this affects the PI, TI and membership test.</p>")
    HTML(txt)
  })

  output$slope_test <- renderPrint({
    m <- req(model_store())
    if (!length(m$covars)) { cat("No covariates selected.\n"); return(invisible()) }
    if (is.null(m$slope_test)) { cat("The extended model (covariate x factor interactions) could not be fitted or tested.\n"); return(invisible()) }
    print(m$slope_test$table)
    if (length(m$slope_test$messages)) cat("\nExtended-model messages:", paste(m$slope_test$messages, collapse = " | "), "\n")
    alpha <- 1 - as.numeric(input$conf_level)
    if (any(m$slope_test$table[, "Pr(>F)"] < alpha, na.rm = TRUE)) {
      cat("\nAt least one covariate slope differs among gA or gB groups. LS-means of groups whose covariate\n",
          "distribution lies far from the overall mean then depend strongly on the covariate value used;\n",
          "compare LS-means at several covariate values before relying on the common-slope model.\n", sep = "")
    } else cat("\nNo evidence against common covariate slopes at the selected level.\n")
  })

  output$diagnostics_plot <- renderPlot({
    m <- req(model_store()); fit <- m$fit
    r <- resid(fit); f <- fitted(fit)
    op <- par(mfrow = c(2, 2)); on.exit(par(op))
    plot(f, r, xlab = "Fitted values", ylab = "Residuals", main = "Residuals vs fitted", pch = 19, col = "#2e7d3255"); abline(h = 0, lty = 2)
    qqnorm(r, main = "Normal Q-Q: residuals", pch = 19, col = "#2e7d3255"); qqline(r)
    sl <- sqrt(abs(r / sigma(fit)))
    plot(f, sl, xlab = "Fitted values", ylab = "sqrt(|standardised residual|)", main = "Scale-location", pch = 19, col = "#2e7d3255")
    lines(lowess(f, sl), col = "red", lwd = 2)
    boxplot(r ~ m$data$gA, col = "#c9d6e3", xlab = "gA", ylab = "Residuals", main = "Residuals by gA group", las = 2)
  })

  output$resid_by_group <- renderPrint({
    m <- req(model_store())
    r <- resid(m$fit)
    cat("Residual SD by gA group:\n"); print(round(tapply(r, m$data$gA, sd), 3))
    ft <- fligner.test(r, m$data$gA)
    cat(sprintf("\nFligner-Killeen test of equal residual spread across gA groups: chi2 = %.2f, df = %d, p = %s\n",
                ft$statistic, ft$parameter, fmt_p(ft$p.value)))
    cat("The model assumes ONE residual variance. If the spread differs markedly between groups, the PI and TI\n",
        "of fixed-level cells use a pooled residual variance and are too wide for some groups and too narrow for others.\n", sep = "")
  })


  ##############################################################################
  # INTERVAL ESTIMATES
  ##############################################################################

  output$cov_values_ui <- renderUI({
    m <- model_store()
    if (is.null(m) || !length(m$covars)) return(NULL)
    tagList(
      helpText("Covariate values at which the A × B intervals are evaluated (default: means):"),
      lapply(m$covars, function(cv) numericInput(paste0("covval_", cv), cv, value = round(m$cov_means[[cv]], 3)))
    )
  })

  observeEvent(input$runCI, {
    if (!require_model()) return(NULL)
    m <- model_store(); fit <- m$fit
    conf <- as.numeric(input$conf_level); pi_level <- as.numeric(input$pi_level); coverage <- as.numeric(input$ti_coverage)
    target <- input$interval_target
    levA <- m$fixedA; levB <- m$fixedB
    if (target == "AB" && isTRUE(input$include_random)) {
      levA <- c(levA, m$pops_A)
      if (length(m$randB)) levB <- c(levB, "random")
    }
    at <- list(gA = levA, gB = levB)
    cov_used <- m$cov_means
    if (target == "AB" && length(m$covars)) {
      for (cv in m$covars) {
        v <- input[[paste0("covval_", cv)]]
        if (!is.null(v) && is.finite(v)) { cov_used[[cv]] <- v; at[[cv]] <- v - m$cov_means[[cv]] }
      }
    }
    specs <- switch(target, A = ~ gA, B = ~ gB, AB = ~ gA * gB)
    target_label <- switch(target, A = "Factor A (marginal over the fixed B levels)", B = "Factor B (marginal over the fixed A levels)", AB = "A × B cell means")
    if (target == "A") at$gB <- m$fixedB
    if (target == "B") at$gA <- m$fixedA
    emm <- tryCatch(emmeans(fit, specs = specs, at = at, lmer.df = m$ddf),
                    error = function(e) { showNotification(paste("LS-mean calculation failed:", conditionMessage(e)), type = "error", duration = 10); NULL })
    if (is.null(emm)) return(NULL)
    s <- as.data.frame(summary(emm, infer = c(FALSE, FALSE)))
    for (col in intersect(c("gA", "gB"), names(s))) s[[col]] <- as.character(s[[col]])
    estimable <- !is.na(s$emmean); n_int <- sum(estimable)
    if (n_int == 0) { showNotification("No estimable LS-means for this target.", type = "error"); return(NULL) }
    m_adj <- if (input$interval_adjust == "bonferroni") n_int else 1
    alpha_ci <- (1 - conf) / m_adj; alpha_pi <- (1 - pi_level) / m_adj; conf_ti <- 1 - (1 - conf) / m_adj
    s$t_CI <- qt(1 - alpha_ci / 2, s$df)
    s$CI_Lower <- s$emmean - s$t_CI * s$SE; s$CI_Upper <- s$emmean + s$t_CI * s$SE
    pi_ti_cols <- c("SD_new", "df_PI", "t_PI", "PI_Lower", "PI_Upper", "n_eff", "df_TI", "K", "TI_Lower", "TI_Upper")
    s[pi_ti_cols] <- NA_real_; s$components <- NA_character_; s$n_cell <- NA_integer_
    satt_ok <- TRUE
    if (target == "AB") {
      vp <- varpar_info(fit); W <- fit@vcov_varpar
      satt_ok <- length(W) > 0 && all(is.finite(W)) && nrow(W) == length(vp$theta) + 1 && length(fit@Jac_list) == nrow(W)
      if (!satt_ok) showNotification("The asymptotic covariance of the variance parameters is unavailable (often a badly singular fit); PI and TI are not reported.", type = "warning", duration = 15)
      L <- emm@linfct[, !is.na(emm@bhat), drop = FALSE]
      for (i in which(estimable)) {
        a_rand <- is_random_level(s$gA[i]); b_rand <- is_random_level(s$gB[i])
        s$n_cell[i] <- sum(as.character(m$data$gA) == s$gA[i] & as.character(m$data$gB) == s$gB[i])
        nv <- new_obs_var(vp, a_rand, b_rand)
        s$SD_new[i] <- sqrt(nv$var); s$components[i] <- paste(c(nv$used, "Residual"), collapse = " + ")
        if (!satt_ok) next
        se2 <- s$SE[i]^2; var_tot <- se2 + nv$var; g_se2 <- grad_se2(fit, L[i, ])
        s$df_PI[i] <- satt_df(var_tot, g_se2 + nv$grad, W)
        s$t_PI[i] <- qt(1 - alpha_pi / 2, s$df_PI[i])
        s$PI_Lower[i] <- s$emmean[i] - s$t_PI[i] * sqrt(var_tot); s$PI_Upper[i] <- s$emmean[i] + s$t_PI[i] * sqrt(var_tot)
        s$n_eff[i] <- nv$var / se2; s$df_TI[i] <- satt_df(nv$var, nv$grad, W)
        s$K[i] <- tol_k_exact(s$n_eff[i], s$df_TI[i], coverage, conf_ti)
        s$TI_Lower[i] <- s$emmean[i] - s$K[i] * sqrt(nv$var); s$TI_Upper[i] <- s$emmean[i] + s$K[i] * sqrt(nv$var)
      }
    }
    id_cols <- switch(target, A = "gA", B = "gB", AB = c("gA", "gB"))
    show_cols <- c(id_cols, "emmean", "SE", "df", "CI_Lower", "CI_Upper")
    if (target == "AB") show_cols <- c(id_cols, "n_cell", "emmean", "SE", "df", "CI_Lower", "CI_Upper", "SD_new", "df_PI",
                                       "PI_Lower", "PI_Upper", "n_eff", "df_TI", "K", "TI_Lower", "TI_Upper")
    display <- s[, show_cols, drop = FALSE]
    names(display)[names(display) == "emmean"] <- "Estimate"; names(display)[names(display) == "df"] <- "df_CI"
    for (col in intersect(c("gA", "gB"), names(display))) {
      display[[col]] <- ifelse(is_random_level(display[[col]]), paste0("NEW level (", display[[col]], ")"), display[[col]])
    }
    interval_store(list(table = display, full = s, target = target, target_label = target_label, conf = conf,
                        pi_level = pi_level, coverage = coverage, adjust = input$interval_adjust, m_adj = m_adj,
                        n_nonest = sum(!estimable), satt_ok = satt_ok, vp = if (target == "AB") varpar_info(fit) else NULL,
                        cov_used = if (target == "AB") cov_used else m$cov_means, ddf_label = m$ddf_label))
    if (sum(!estimable) > 0) showNotification(paste(sum(!estimable), "LS-mean(s) are non-estimable (empty cells) and shown as NA."), type = "warning")
    updateTabsetPanel(session, "main_tabs", selected = "Interval Estimates")
  })

  output$interval_table <- renderTable({ req(interval_store())$table }, digits = 3, bordered = TRUE, striped = TRUE, hover = TRUE, na = "-")

  output$interval_interpret <- renderPrint({
    info <- req(interval_store())
    cat("INTERVAL ESTIMATES -", info$target_label, "\n=============================================\n\n")
    cat("Confidence level (CI, TI confidence):", paste0(info$conf * 100, "%"), "\n")
    if (info$target == "AB") {
      cat("Prediction level (PI):", paste0(info$pi_level * 100, "%"), "\n")
      cat("TI content:", paste0(info$coverage * 100, "%"), "\n")
    }
    cat("Simultaneous adjustment:", if (info$adjust == "bonferroni") paste0("Bonferroni over ", info$m_adj, " intervals") else "none", "\n")
    if (length(info$cov_used)) cat("Covariate values used:", paste(names(info$cov_used), round(unlist(info$cov_used), 3), sep = " = ", collapse = "; "), "\n")
    cat("\n")
    if (info$target != "AB") {
      cat("Only CIs are reported for marginal means: a marginal mean averages several cells, so a single\n",
          "future observation 'at that mean' is not well defined. Use the A × B target for PI and TI.\n\n", sep = "")
    }
    if (info$n_nonest > 0) cat(info$n_nonest, "non-estimable LS-mean(s) (empty cells) are shown as NA.\n\n")
    cat("CI: range for the true mean of the level / cell at the covariate values shown.\n")
    if (info$target == "AB") {
      cat("PI: range expected to contain ONE future observation from the cell (a new field at those covariate values).\n")
      cat("TI: range expected to contain at least", paste0(info$coverage * 100, "%"), "of all future observations from the cell,\n")
      cat("    with", paste0(info$conf * 100, "%"), "confidence.\n\n")
      cat("Fixed A × fixed B cells: a future observation varies only by the residual variance.\n")
      cat("'NEW level' cells describe an observation on a NEW, not yet observed random level drawn from the\n",
          "population (or stratum) named in brackets; they add the random-effect variances, so they are wider.\n",
          "These intervals are marginal over new levels: they cover the spread of fields AND of new levels.\n\n", sep = "")
      cat("All intervals assume normality and one residual variance; check the diagnostics in the ANCOVA tab.\n")
    }
  })

  output$interval_details <- renderPrint({
    info <- req(interval_store())
    cat("FORMULAS\n========\n\n")
    cat("CI : EMM +/- t(1 - a/2, df_CI) * SE              df_CI:", info$ddf_label, "\n")
    if (info$target == "AB") {
      cat("PI : EMM +/- t(1 - a_PI/2, df_PI) * sqrt(SE^2 + var.new)\n")
      cat("     df_PI = 2 (SE^2 + var.new)^2 / Var(SE^2 + var.new)          (Satterthwaite, delta method)\n")
      cat("TI : EMM +/- K * sqrt(var.new)\n")
      cat("     K = two-sided normal tolerance factor with n_eff = var.new / SE^2 and\n")
      cat("         df_TI = 2 var.new^2 / Var(var.new). K treats n_eff as known and the EMM as independent of\n")
      cat("         var.new, so it is an approximation in random-level cells.\n\n")
      cat("var.new = sigma^2 (1 + sum of theta_k^2 over the terms that apply to the cell)\n\n")
      cat("VARIANCE COMPONENTS AND WHERE THEY APPLY\n----------------------------------------\n")
      vp <- info$vp
      for (k in seq_along(vp$grp)) {
        cat(sprintf("  %-10s var = %.5f   applies to cells with %s random\n", vp$grp[k], vp$sigma^2 * vp$theta[k]^2,
                    switch(random_terms$needs[random_terms$grp == vp$grp[k]], A = "A", B = "B", AB = "both A and B")))
      }
      cat(sprintf("  %-10s var = %.5f   applies to every cell\n\n", "Residual", vp$sigma^2))
      cat("COMPONENTS USED PER CELL\n------------------------\n")
      full <- info$full
      for (i in seq_len(nrow(full))) if (!is.na(full$components[i])) cat(sprintf("  %s × %s : %s\n", full$gA[i], full$gB[i], full$components[i]))
      if (!info$satt_ok) cat("\nSatterthwaite df unavailable -> PI and TI not computed.\n")
    }
  })


  ##############################################################################
  # LS-MEANS AND CONTRASTS (fixed levels only)
  ##############################################################################

  observeEvent(input$run_lsmeans, {
    if (!require_model()) return(NULL)
    m <- model_store(); conf <- as.numeric(input$conf_level)
    res <- tryCatch(emmeans(m$fit, specs = as.formula(paste("~", input$lsm_factor)), at = list(gA = m$fixedA, gB = m$fixedB), lmer.df = m$ddf),
                    error = function(e) { showNotification(paste("LS-means failed:", conditionMessage(e)), type = "error"); NULL })
    if (is.null(res)) return(NULL)
    lsm_store(list(emm = res, factor = input$lsm_factor, conf = conf))
    updateTabsetPanel(session, "main_tabs", selected = "LS-means")
  })

  output$lsm_results <- renderPrint({ l <- req(lsm_store()); summary(l$emm, level = l$conf, infer = c(TRUE, FALSE)) })

  output$lsm_summary <- renderTable({
    l <- req(lsm_store()); em <- summary(l$emm, level = l$conf, infer = c(TRUE, FALSE))
    data.frame(Level = em[[l$factor]], Mean = round(em$emmean, 3), SE = round(em$SE, 3), df = round(em$df, 2),
               CI_Lower = round(em$lower.CL, 3), CI_Upper = round(em$upper.CL, 3))
  })

  output$lsm_interpret <- renderUI({
    l <- req(lsm_store()); em <- summary(l$emm, infer = c(FALSE, FALSE)); ok <- !is.na(em$emmean)
    if (!any(ok)) return(HTML("<p>No estimable LS-means.</p>"))
    hi <- which.max(em$emmean); lo <- which.min(em$emmean)
    HTML(paste0("<ul><li>Highest LS-mean: ", em[[l$factor]][hi], " (", round(em$emmean[hi], 3), ")</li>",
                "<li>Lowest LS-mean: ", em[[l$factor]][lo], " (", round(em$emmean[lo], 3), ")</li></ul>",
                "<p>LS-means average with equal weights over the FIXED levels of the other factor, at the covariate means. ",
                "Use the Contrasts tab to judge differences.</p>",
                if (any(!ok)) "<p class='caution'>Some LS-means are non-estimable because of empty cells.</p>" else ""))
  })

  observeEvent(input$run_contrasts, {
    if (!require_model()) return(NULL)
    m <- model_store(); conf <- as.numeric(input$conf_level)
    em <- tryCatch(emmeans(m$fit, specs = as.formula(paste("~", input$lsm_factor)), at = list(gA = m$fixedA, gB = m$fixedB), lmer.df = m$ddf),
                   error = function(e) { showNotification(paste("Contrasts failed:", conditionMessage(e)), type = "error"); NULL })
    if (is.null(em)) return(NULL)
    res <- pairs(em, adjust = input$contrast_adjust)
    contrast_store(list(res = res, df = as.data.frame(summary(res, infer = c(TRUE, TRUE), level = conf)), conf = conf))
    updateTabsetPanel(session, "main_tabs", selected = "Contrasts")
  })

  output$contrast_table <- renderTable({ cs <- req(contrast_store()); cs$df %>% mutate(across(where(is.numeric), ~ round(.x, 4))) })
  output$contrast_results <- renderPrint({ cs <- req(contrast_store()); print(summary(cs$res, infer = c(TRUE, TRUE), level = cs$conf)) })


  ##############################################################################
  # SLICING (letters adjusted within slices; error bars unadjusted CIs)
  ##############################################################################

  run_slice <- function(slice_type) {
    if (!require_model()) return(NULL)
    m <- model_store(); conf <- as.numeric(input$conf_level); adj <- input$slice_adjust
    specs <- if (slice_type == "A_within_B") ~ gA | gB else ~ gB | gA
    tab <- tryCatch({
      em <- emmeans(m$fit, specs = specs, at = list(gA = m$fixedA, gB = m$fixedB), lmer.df = m$ddf)
      cl <- as.data.frame(cld(em, adjust = adj, alpha = 1 - conf, Letters = letters))
      ci <- as.data.frame(summary(em, infer = c(TRUE, FALSE), level = conf))
      merge(cl[, c("gA", "gB", ".group")], ci, by = c("gA", "gB"))
    }, error = function(e) { showNotification(paste("Slicing failed:", conditionMessage(e)), type = "error"); NULL })
    if (is.null(tab)) return(NULL)
    tab <- tab %>% rename(Letters = .group); tab$Letters <- trimws(tab$Letters)
    res <- list(table = tab, adjust = adj, conf = conf, ylab = m$response_label)
    if (slice_type == "A_within_B") { A_within_B_store(res); updateTabsetPanel(session, "main_tabs", selected = "A within B") }
    else { B_within_A_store(res); updateTabsetPanel(session, "main_tabs", selected = "B within A") }
  }
  observeEvent(input$run_A_within_B, run_slice("A_within_B"))
  observeEvent(input$run_B_within_A, run_slice("B_within_A"))

  slice_plot <- function(tab, x, colour, conf, ylab) {
    ggplot(tab, aes(x = .data[[x]], y = emmean, color = .data[[colour]])) +
      geom_point(position = position_dodge(0.6), size = 4) +
      geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), width = 0.2, position = position_dodge(0.6)) +
      geom_text(aes(y = upper.CL, label = Letters), position = position_dodge(0.6), vjust = -0.6, size = 5, show.legend = FALSE) +
      labs(y = paste0("LS-mean ", ylab, " (unadjusted ", conf * 100, "% CI)")) + theme_minimal()
  }
  output$A_within_B_table <- renderTable({ req(A_within_B_store())$table })
  output$A_within_B_plot <- renderPlot({ s <- req(A_within_B_store()); slice_plot(s$table, "gB", "gA", s$conf, s$ylab) })
  output$A_within_B_summary <- renderUI({ s <- req(A_within_B_store()); cld_interpret(s$table, "gB", "gA", s$adjust, s$conf) })
  output$B_within_A_table <- renderTable({ req(B_within_A_store())$table })
  output$B_within_A_plot <- renderPlot({ s <- req(B_within_A_store()); slice_plot(s$table, "gA", "gB", s$conf, s$ylab) })
  output$B_within_A_summary <- renderUI({ s <- req(B_within_A_store()); cld_interpret(s$table, "gA", "gB", s$adjust, s$conf) })

  cld_interpret <- function(cld_df, slice_var, within_var, adjust, conf) {
    out_lines <- "<ul>"
    for (sl in unique(as.character(cld_df[[slice_var]]))) {
      out_lines <- paste0(out_lines, "<li>Within ", slice_var, " = ", sl, "<ul>")
      sub <- cld_df[as.character(cld_df[[slice_var]]) == sl, , drop = FALSE]
      lts <- sort(unique(unlist(strsplit(sub$Letters, "")))); lts <- lts[lts != " " & lts != ""]
      for (ltr in lts) {
        members <- sub[[within_var]][str_detect(sub$Letters, fixed(ltr))]
        if (length(members)) out_lines <- paste0(out_lines, "<li>Letter '", ltr, "': ", paste(members, collapse = ", "), "</li>")
      }
      out_lines <- paste0(out_lines, "</ul></li>")
    }
    HTML(paste0(out_lines, "</ul><p>Within each slice, levels sharing a letter do not differ significantly at alpha = ", 1 - conf,
                " (", adjust, " adjustment within the slice; slices are not adjusted jointly). Non-significance is not evidence of equality.</p>"))
  }


  ##############################################################################
  # POST-HOC SED / LSD / HSD
  ##############################################################################

  output$sed_level_ui <- renderUI({
    m <- model_store()
    if (is.null(m)) return(helpText("Fit the ANCOVA model first."))
    lv <- if (input$sed_slice == "gB") m$fixedB else m$fixedA
    sel <- isolate(input$sed_level); if (is.null(sel) || !(sel %in% lv)) sel <- lv[1]
    selectInput("sed_level", "Level of the slicing factor:", choices = lv, selected = sel)
  })

  observeEvent(input$compute_sed, {
    if (!require_model()) return(NULL)
    m <- model_store()
    if (is.null(input$sed_level)) { showNotification("Please select a level.", type = "error"); return(NULL) }
    alpha <- 1 - as.numeric(input$conf_level)
    if (input$sed_slice == "gB") { specs <- ~ gA; at_list <- list(gA = m$fixedA, gB = input$sed_level); compared <- "gA" }
    else { specs <- ~ gB; at_list <- list(gA = input$sed_level, gB = m$fixedB); compared <- "gB" }
    emm <- tryCatch(emmeans(m$fit, specs = specs, at = at_list, lmer.df = m$ddf),
                    error = function(e) { showNotification(paste("Post-hoc failed:", conditionMessage(e)), type = "error"); NULL })
    if (is.null(emm)) return(NULL)
    n_means <- sum(!is.na(summary(emm, infer = c(FALSE, FALSE))$emmean))
    if (n_means < 2) { showNotification("Fewer than two estimable means in this slice.", type = "error"); return(NULL) }
    pr_none <- as.data.frame(summary(pairs(emm, adjust = "none"), infer = c(FALSE, TRUE)))
    pr_tukey <- as.data.frame(summary(pairs(emm, adjust = "tukey"), infer = c(FALSE, TRUE)))
    ok <- !is.na(pr_none$SE); pr_none <- pr_none[ok, ]; pr_tukey <- pr_tukey[ok, ]
    sed <- pr_none$SE; dfs <- pr_none$df
    t_crit <- qt(1 - alpha / 2, dfs); q_crit <- qtukey(1 - alpha, nmeans = n_means, df = dfs)
    tab <- data.frame(Contrast = pr_none$contrast, Estimate = round(pr_none$estimate, 3), SED = round(sed, 3), df = round(dfs, 2),
                      LSD = round(t_crit * sed, 3), HSD = round(q_crit / sqrt(2) * sed, 3),
                      p_unadj = signif(pr_none$p.value, 4), p_Tukey = signif(pr_tukey$p.value, 4))
    rel <- if (mean(sed) > 0) 100 * (max(sed) - min(sed)) / mean(sed) else NA_real_
    posthoc_store(list(table = tab, type = input$contrast_type, alpha = alpha, slice = input$sed_slice, level = input$sed_level,
                       compared = compared, n_means = n_means, df_range = range(dfs), t_range = range(t_crit), q_range = range(q_crit),
                       sed = c(min = min(sed), mean = mean(sed), max = max(sed)), rel_range = rel, ddf_label = m$ddf_label))
    updateTabsetPanel(session, "main_tabs", selected = "Post-hoc tests")
  })

  output$sed_summary_table <- renderTable({
    ph <- req(posthoc_store()); base <- c("Contrast", "Estimate", "df")
    switch(ph$type, SED = ph$table[, c(base, "SED")], LSD = ph$table[, c(base, "SED", "LSD", "p_unadj")],
           HSD = ph$table[, c(base, "SED", "HSD", "p_Tukey")], ph$table)
  })

  output$sed_critvals <- renderPrint({
    ph <- req(posthoc_store())
    cat(sprintf("alpha = %.3f\nComparing %d levels of %s within %s = %s\n\n", ph$alpha, ph$n_means, ph$compared, ph$slice, ph$level))
    cat(sprintf("Contrast df (%s): %.2f to %.2f\n", ph$ddf_label, ph$df_range[1], ph$df_range[2]))
    cat(sprintf("t critical (two-sided) for LSD: %.4f to %.4f\n", ph$t_range[1], ph$t_range[2]))
    cat(sprintf("q critical (Tukey, m = %d) for HSD: %.4f to %.4f\n", ph$n_means, ph$q_range[1], ph$q_range[2]))
    cat("HSD_ij = q / sqrt(2) * SED_ij (Tukey-Kramer; each contrast uses its own SED and df)\n\n")
    cat(sprintf("SED: min = %.4f, mean = %.4f, max = %.4f, relative range = %.1f%%\n", ph$sed["min"], ph$sed["mean"], ph$sed["max"], ph$rel_range))
    lab <- sed_variability_label(ph$rel_range)
    cat(sprintf("Variability of SEDs: %s (<= 10%% low, 10-20%% moderate, > 20%% high; a working rule)\n\n", lab))
    if (lab == "high") cat("The SEDs differ substantially: report contrast-specific LSD/HSD or Tukey p-values, not one common value.\n")
    else cat("The SEDs are similar enough that an average LSD/HSD is a reasonable summary.\n")
    cat("\nLSD controls the per-comparison error rate only; HSD / Tukey p-values control the family-wise rate within the slice.\n")
  })


  ##############################################################################
  # HYPOTHESIS TESTS: FIXED LEVEL VERSUS ITS RANDOM-LEVEL POPULATION
  #
  # For fixed level i of factor A (B analogous), with means averaged over the
  # FIXED levels of the other factor at the covariate means:
  #   d_i = mu_i - mu_P, P = the population (pseudo-level) that level i is
  #         compared with (pooled random levels or those of its stratum).
  #   Equality test   H0E: d_i = 0                     T_E = d / SE(d)
  #   Membership test H0M: d_i ~ N(0, tau^2)            T_M = d / sqrt(SE^2(d) + tau^2)
  #     tau^2 = sigma2_A + sigma2_A.gB / f_B  (A),  sigma2_B + sigma2_B.gA / f_A  (B)
  #     = variance of the marginal mean of a NEW random level about mu_P.
  #   df of T_E: Kenward-Roger or Satterthwaite (as chosen); df of T_M:
  #   Satterthwaite of SE^2 + tau^2 (delta method).
  #   Also: membership prediction interval for d, percentile 100 Phi(d / tau),
  #   and a tolerance interval (content p, confidence 1 - alpha) for the
  #   population of level means, mu_P +/- K tau, K from n_eff = tau^2 / SE^2(mu_P).
  ##############################################################################

  output$hyp_levels_ui <- renderUI({
    m <- model_store()
    if (is.null(m)) return(helpText("Fit the ANCOVA model first."))
    lv <- if (input$hyp_factor == "A") m$fixedA else m$fixedB
    checkboxGroupInput("hyp_levels", "Fixed levels to test:", choices = lv, selected = lv, inline = TRUE)
  })

  observeEvent(input$run_hypothesis, {
    if (!require_model()) return(NULL)
    m <- model_store(); fit <- m$fit
    fac <- input$hyp_factor
    alpha <- as.numeric(input$hyp_alpha); adj <- input$hyp_adjust; content <- as.numeric(input$hyp_ti_content)
    levs <- input$hyp_levels
    if (!length(levs)) { showNotification("Select at least one fixed level to test.", type = "error"); return(NULL) }
    pop_map <- if (fac == "A") m$pop_map_A else m$pop_map_B
    has_rand <- if (fac == "A") length(m$randA) > 0 else length(m$randB) > 0
    if (!has_rand) { showNotification(paste("Factor", fac, "has no random levels, so there is no population to test against."), type = "error", duration = 10); return(NULL) }
    no_pop <- levs[is.na(pop_map[levs])]
    if (length(no_pop)) showNotification(paste0("No random levels in the stratum of ", paste(no_pop, collapse = ", "), "; not tested."), type = "warning", duration = 10)
    levs <- setdiff(levs, no_pop)
    if (!length(levs)) return(NULL)

    over <- if (fac == "A") m$fixedB else m$fixedA
    tc <- if (fac == "A") "gA" else "gB"; oc <- if (fac == "A") "gB" else "gA"
    grid <- m$cells_grid; g <- as.data.frame(grid@grid)
    coef_marg <- function(lev) as.numeric(g[[tc]] == lev & g[[oc]] %in% over) / length(over)
    vp <- varpar_info(fit); W <- fit@vcov_varpar
    w <- if (fac == "A") as.numeric(vp$grp == "gA:A") + as.numeric(vp$grp == "gB:gA:A") / length(over)
         else as.numeric(vp$grp == "gB:B") + as.numeric(vp$grp == "gA:gB:B") / length(over)
    tau <- weighted_var(vp, w, 0)
    df_tau <- satt_df(tau$var, tau$grad, W)
    boundary <- tau$var < 1e-6

    res <- tryCatch({
      ct <- contrast(grid, method = setNames(lapply(levs, function(l) coef_marg(l) - coef_marg(pop_map[[l]])), paste(levs, "-", pop_map[levs])))
      mm <- contrast(grid, method = setNames(lapply(c(levs, unique(pop_map[levs])), coef_marg), c(levs, unique(pop_map[levs]))))
      list(ct = ct, cs = as.data.frame(summary(ct, infer = TRUE, level = 1 - alpha)),
           ms = as.data.frame(summary(mm, infer = TRUE, level = 1 - alpha)), Lc = ct@linfct[, !is.na(ct@bhat), drop = FALSE])
    }, error = function(e) { showNotification(paste("Hypothesis test failed:", conditionMessage(e)), type = "error", duration = 10); NULL })
    if (is.null(res)) return(NULL)
    cs <- res$cs; ms <- res$ms
    rows <- lapply(seq_along(levs), function(i) {
      l <- levs[i]; P <- pop_map[[l]]
      gv <- grad_se2(fit, res$Lc[i, ])
      T2 <- cs$SE[i]^2 + tau$var
      dfm <- satt_df(T2, gv + tau$grad, W)
      tm <- cs$estimate[i] / sqrt(T2)
      se_p <- ms$SE[ms$contrast == P]; mu_p <- ms$estimate[ms$contrast == P]
      K <- if (!boundary) tol_k_exact(tau$var / se_p^2, df_tau, content, 1 - alpha) else NA_real_
      ti <- mu_p + c(-1, 1) * K * sqrt(tau$var)
      ci_l <- ms$lower.CL[ms$contrast == l]; ci_u <- ms$upper.CL[ms$contrast == l]
      ti_class <- if (!is.finite(K)) "not available"
                  else if (ci_u < ti[1] || ci_l > ti[2]) "outside" else if (ci_l >= ti[1] && ci_u <= ti[2]) "inside" else "overlaps boundary"
      data.frame(Level = l, Population = P, Mean_level = ms$estimate[ms$contrast == l], Mean_population = mu_p,
                 Difference = cs$estimate[i], SE = cs$SE[i], df_E = cs$df[i], t_E = cs$t.ratio[i], p_E = cs$p.value[i],
                 tau2 = tau$var, SE_M = sqrt(T2), df_M = dfm, t_M = tm, p_M = 2 * pt(-abs(tm), dfm),
                 MPI_Lower = -qt(1 - alpha / 2, dfm) * sqrt(T2), MPI_Upper = qt(1 - alpha / 2, dfm) * sqrt(T2),
                 Percentile = if (!boundary) 100 * pnorm(cs$estimate[i] / sqrt(tau$var)) else NA_real_,
                 PopTI_Lower = ti[1], PopTI_Upper = ti[2], CI_Lower = ci_l, CI_Upper = ci_u, TI_class = ti_class,
                 stringsAsFactors = FALSE)
    })
    tab <- do.call(rbind, rows)
    tab$p_E_adj <- p.adjust(tab$p_E, adj); tab$p_M_adj <- p.adjust(tab$p_M, adj)
    n_rand <- if (fac == "A") {
      vapply(tab$Population, function(P) n_distinct(m$data$A[as.character(m$data$gA) == P]), integer(1))
    } else rep(length(m$randB), nrow(tab))
    tab$n_random_levels <- n_rand
    hyp_store(list(table = tab, factor = fac, alpha = alpha, adjust = adj, content = content, tau = tau, df_tau = df_tau,
                   boundary = boundary, over = over, vp = vp, ddf_label = m$ddf_label, response = m$response_label,
                   comps = if (fac == "A") c("gA:A", "gB:gA:A") else c("gB:B", "gA:gB:B"), mapA = m$mapA, stratify = m$stratify))
    updateTabsetPanel(session, "main_tabs", selected = "Hypothesis Test")
  })

  output$hyp_hypotheses <- renderUI({
    h <- req(hyp_store())
    f <- h$factor; other <- if (f == "A") "B" else "A"
    comp_txt <- if (f == "A") "&sigma;&sup2;<sub>A</sub> + &sigma;&sup2;<sub>A&middot;gB</sub> / f<sub>B</sub>" else "&sigma;&sup2;<sub>B</sub> + &sigma;&sup2;<sub>B&middot;gA</sub> / f<sub>A</sub>"
    HTML(paste0(
      "<div class='hyp'><b>Quantity compared.</b> For each fixed level <i>i</i> of Factor ", f, ": d<sub>i</sub> = &mu;<sub>i</sub> &minus; &mu;<sub>P</sub>, ",
      "where &mu;<sub>i</sub> is the mean of level <i>i</i> and &mu;<sub>P</sub> is the mean of the population P of random levels it is compared with ",
      if (f == "A" && h$stratify) "(the random levels of its own stratum)" else "(all random levels pooled)",
      ". Both means are averaged with equal weights over the fixed levels of Factor ", other, " (", paste(h$over, collapse = ", "),
      ") and evaluated at the covariate means.</div>",
      "<div class='hyp'><b>1. Equality test (comparison with the population MEAN).</b><br>",
      "H<sub>0E</sub>: d<sub>i</sub> = 0 &nbsp;&mdash;&nbsp; the mean of level <i>i</i> equals the mean of the population of random levels.<br>",
      "H<sub>1E</sub>: d<sub>i</sub> &ne; 0 &nbsp;&mdash;&nbsp; level <i>i</i> differs from the average random level.<br>",
      "Test statistic T<sub>E</sub> = d&#770;<sub>i</sub> / SE(d&#770;<sub>i</sub>), compared with a t distribution (", h$ddf_label, " df). ",
      "SE(d&#770;<sub>i</sub>) includes the uncertainty of &mu;&#770;<sub>P</sub>, which is estimated from a finite number of random levels.</div>",
      "<div class='hyp'><b>2. Membership test (is level <i>i</i> a TYPICAL MEMBER of the population?).</b><br>",
      "H<sub>0M</sub>: level <i>i</i> is exchangeable with the random levels, i.e. its mean is one more draw from the population: ",
      "d<sub>i</sub> ~ N(0, &tau;&sup2;), with &tau;&sup2; = ", comp_txt, " (the variance of the marginal mean of a new random level about &mu;<sub>P</sub>).<br>",
      "H<sub>1M</sub>: the mean of level <i>i</i> lies outside the range that members of the population typically span.<br>",
      "Test statistic T<sub>M</sub> = d&#770;<sub>i</sub> / &radic;(SE&sup2;(d&#770;<sub>i</sub>) + &tau;&#770;&sup2;), compared with a t distribution with ",
      "Satterthwaite df. Equivalently, H<sub>0M</sub> is rejected when d&#770;<sub>i</sub> falls outside the membership prediction interval ",
      "&plusmn; t &radic;(SE&sup2; + &tau;&#770;&sup2;). This is the prediction interval for the mean of a new random level.</div>",
      "<div class='hyp'><b>3. Descriptive summaries.</b> The <i>percentile</i> 100&Phi;(d&#770;<sub>i</sub>/&tau;&#770;) estimates the percentage of population ",
      "members whose mean is below that of level <i>i</i>. The <i>population tolerance interval</i> &mu;&#770;<sub>P</sub> &plusmn; K&tau;&#770; is expected to contain at least ",
      h$content * 100, "% of the means of population members, with ", (1 - h$alpha) * 100, "% confidence; a level whose ", (1 - h$alpha) * 100,
      "% CI lies entirely outside it lies outside the typical range of the population.</div>",
      "<p>Significance level &alpha; = ", h$alpha, "; adjustment over the ", nrow(h$table), " tested level(s): ", h$adjust, ".</p>"
    ))
  })

  output$hyp_table <- renderTable({
    h <- req(hyp_store()); t <- h$table
    data.frame(Level = t$Level, Population = t$Population, `Random levels` = t$n_random_levels,
               `Mean (level)` = t$Mean_level, `Mean (population)` = t$Mean_population, `d = difference` = t$Difference,
               `SE(d)` = t$SE, `df (eq.)` = t$df_E, `t (eq.)` = t$t_E, `p (eq.)` = fmt_p(t$p_E), `p adj (eq.)` = fmt_p(t$p_E_adj),
               `tau^2` = t$tau2, `SE (memb.)` = t$SE_M, `df (memb.)` = t$df_M, `t (memb.)` = t$t_M,
               `p (memb.)` = fmt_p(t$p_M), `p adj (memb.)` = fmt_p(t$p_M_adj),
               `Membership PI for d` = sprintf("%.3f to %.3f", t$MPI_Lower, t$MPI_Upper),
               Percentile = ifelse(is.na(t$Percentile), "-", sprintf("%.1f", t$Percentile)),
               `Population TI` = ifelse(is.na(t$PopTI_Lower), "-", sprintf("%.3f to %.3f", t$PopTI_Lower, t$PopTI_Upper)),
               check.names = FALSE)
  }, digits = 3, bordered = TRUE, striped = TRUE)

  output$hyp_interpret <- renderUI({
    h <- req(hyp_store()); t <- h$table; a <- h$alpha; f <- h$factor
    unit <- h$response
    lab_of <- function(l) {
      if (f == "A" && !is.null(h$mapA)) { k <- match(l, as.character(h$mapA$Code)); if (!is.na(k)) return(paste0(l, " (", h$mapA$Label[k], ")")) }
      l
    }
    pop_txt <- function(P) if (P == "random") "the population of random levels" else paste0("the population of random levels in stratum '", sub("^random_", "", P), "'")
    items <- vapply(seq_len(nrow(t)), function(i) {
      r <- t[i, ]
      dir <- if (r$Difference > 0) "above" else "below"
      eq_rej <- r$p_E_adj < a; mem_rej <- r$p_M_adj < a
      s1 <- sprintf("<b>%s</b> versus %s (%d random levels): its adjusted mean is %.3f, which is %.3f %s the population mean of %.3f (response: %s).",
                    lab_of(r$Level), pop_txt(r$Population), r$n_random_levels, r$Mean_level, abs(r$Difference), dir, r$Mean_population, unit)
      s2 <- if (eq_rej) sprintf("<b>Equality test:</b> H<sub>0E</sub> is rejected (adjusted p = %s): the level differs from the MEAN of the population.", fmt_p(r$p_E_adj))
            else sprintf("<b>Equality test:</b> H<sub>0E</sub> is not rejected (adjusted p = %s): the data do not show that the level differs from the population mean.", fmt_p(r$p_E_adj))
      s3 <- if (mem_rej) sprintf("<b>Membership test:</b> H<sub>0M</sub> is rejected (adjusted p = %s): the difference lies outside the membership prediction interval (%.3f to %.3f), so the level is NOT a typical member of the population; it lies %s the range that population members typically span.",
                                 fmt_p(r$p_M_adj), r$MPI_Lower, r$MPI_Upper, dir)
            else sprintf("<b>Membership test:</b> H<sub>0M</sub> is not rejected (adjusted p = %s): the difference lies inside the membership prediction interval (%.3f to %.3f), so the level is consistent with being one more member of the population.",
                         fmt_p(r$p_M_adj), r$MPI_Lower, r$MPI_Upper)
      s4 <- if (eq_rej && !mem_rej) "<i>Taken together:</i> the level differs from the average population member, but not by more than population members differ among themselves."
            else if (eq_rej && mem_rej) "<i>Taken together:</i> the level differs from the population mean AND lies outside the typical range of the population; this is the stronger claim."
            else if (!eq_rej && !mem_rej) "<i>Taken together:</i> no evidence that the level differs from the population, either in mean or as an atypical member."
            else "<i>Taken together:</i> the membership test rejects while the equality test does not; this can only occur through differing df and should be checked."
      s5 <- if (!is.na(r$Percentile)) sprintf("An estimated %.0f%% of population members have a lower mean than this level.", r$Percentile) else ""
      s6 <- switch(r$TI_class,
                   outside = sprintf("Its %.0f%% CI lies entirely outside the population tolerance interval (%.3f to %.3f).", (1 - a) * 100, r$PopTI_Lower, r$PopTI_Upper),
                   inside = sprintf("Its %.0f%% CI lies entirely inside the population tolerance interval (%.3f to %.3f).", (1 - a) * 100, r$PopTI_Lower, r$PopTI_Upper),
                   `overlaps boundary` = sprintf("Its %.0f%% CI overlaps the boundary of the population tolerance interval (%.3f to %.3f).", (1 - a) * 100, r$PopTI_Lower, r$PopTI_Upper),
                   "")
      paste0("<li>", s1, "<br>", s2, "<br>", s3, "<br>", s4, " ", s5, " ", s6, "</li>")
    }, character(1))
    cav <- c(
      "Not rejecting H<sub>0M</sub> is not proof of membership: with few random levels the test has low power.",
      if (any(t$n_random_levels < 5)) "<b>Fewer than 5 random levels</b> inform &tau;&sup2; for at least one population: treat the membership results as indicative only." else NULL,
      if (h$boundary) "<b>&tau;&#770;&sup2; is (close to) zero</b> (boundary estimate): the membership and equality tests coincide, the uncertainty in &tau;&sup2; is not reflected in the df, and percentiles and the population TI are not available." else NULL,
      if (any(!is.finite(t$df_M))) "Satterthwaite df of the membership test could not be computed for some levels (singular fit); p-values are not reliable." else NULL,
      "Both tests depend on how the population of random levels is defined: mixed or catch-all categories, or random levels from distinct groups (e.g. seed systems), change &mu;<sub>P</sub> and &tau;&sup2;."
    )
    HTML(paste0("<ul>", paste(items, collapse = ""), "</ul><div class='caution'><b>Cautions</b><ul>",
                paste0("<li>", cav, "</li>", collapse = ""), "</ul></div>"))
  })

  output$hyp_details <- renderPrint({
    h <- req(hyp_store()); vp <- h$vp
    cat("Variance components entering tau^2 (factor ", h$factor, "):\n", sep = "")
    for (cn in h$comps) {
      k <- which(vp$grp == cn)
      if (length(k)) cat(sprintf("  %-10s %-48s variance = %.5f\n", cn, random_terms$label[random_terms$grp == cn], vp$sigma^2 * vp$theta[k]^2))
    }
    cat(sprintf("\ntau^2 = %.5f  (averaged over %d fixed levels of the other factor: %s)\n", h$tau$var, length(h$over), paste(h$over, collapse = ", ")))
    cat(sprintf("Satterthwaite df of tau^2 = %s\n", if (is.finite(h$df_tau)) sprintf("%.2f", h$df_tau) else "not available"))
    cat("\nEquality test : T_E = d / SE(d), df =", h$ddf_label, "\n")
    cat("Membership    : T_M = d / sqrt(SE(d)^2 + tau^2), df = 2 Q^2 / Var(Q), Q = SE(d)^2 + tau^2 (delta method)\n")
    cat("Percentile    : 100 * Phi(d / tau)\n")
    cat("Population TI : mu_P +/- K tau, K = two-sided tolerance factor (content ", h$content, ", confidence ", 1 - h$alpha,
        ") with n_eff = tau^2 / SE(mu_P)^2 and df = df(tau^2)\n", sep = "")
    cat("\nMeans and differences are marginal over the fixed levels of the other factor at the covariate means;\n")
    cat("p-values adjusted over the tested levels with the", h$adjust, "method.\n")
  })
}


################################################################################
# 6. RUN APPLICATION
################################################################################

shinyApp(ui = ui, server = server)
