## Installs the R packages needed by Supplementary Code S1-S3 (R >= 4.3).
pkgs <- c(
  "readxl", "dplyr", "lme4", "lmerTest", "pbkrtest", "emmeans",   # Code S1, S2, S3
  "multcomp", "multcompView", "ggplot2", "glmmTMB",               # Code S1, S2
  "shiny", "stringr"                                               # Code S2
)
new <- setdiff(pkgs, rownames(installed.packages()))
if (length(new)) install.packages(new)
invisible(lapply(pkgs, requireNamespace))
cat("All packages available.\n")
