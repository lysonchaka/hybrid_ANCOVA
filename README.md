# Hybrid-level ANCOVA: Supplementary Code S1–S3

R code accompanying the paper

> **Analysis of covariance for factors with both fixed and random levels: prediction, tolerance and membership inference, with an application to on-farm maize data**

| File | Description |
|---|---|
| `Code_S1_hybrid_ANCOVA_analysis.R` | **Code S1** – analysis script. Reproduces the case-study tables and figures (Figs 1, 3, 4 and S5). |
| `Code_S2_hybrid_ANCOVA_ShinyApp.R` | **Code S2** – interactive R Shiny application. The user guide is Supplementary Note S5. |
| `Code_S3_simulation_study.R` | **Code S3** – simulation study (coverage of CI/PI/TI; size and power of the equality and membership tests). |
| `install_packages.R` | Installs the required R packages. |

## Data (download separately)

Code S1 and the built-in example in Code S2 use the on-farm maize data of Verhulst et al. (2021). These data are **not included in this repository**: CIMMYT's terms of use do not allow redistribution, and ask that new users download the data directly from the CIMMYT repository.

1. Open the dataset page: <https://hdl.handle.net/11529/10548624>
2. Accept the CIMMYT terms of use and download **`Chiapas Field Data 2012-2018.xlsx`** (version 3, released April 2022). The analysis uses the `Data` sheet (sheet 2).
3. Rename the file to **`Chiapas_Field_Data.xlsx`** and save it in the same folder as the R scripts.

The results in the paper were obtained with version 3 of the dataset. Code S3 (the simulation study) needs no data file.

## Requirements

R ≥ 4.3 (results in the paper were produced with R 4.3.2). Install the packages once with

```r
source("install_packages.R")
```

| Script | Packages |
|---|---|
| Code S1 | readxl, dplyr, lme4, lmerTest, pbkrtest, emmeans, multcomp, multcompView, ggplot2, glmmTMB |
| Code S2 | shiny, readxl, dplyr, lme4, lmerTest, emmeans, multcomp, multcompView, ggplot2, stringr; pbkrtest (optional, for Kenward–Roger df) |
| Code S3 | lme4, lmerTest, emmeans, parallel (base R) |

## Usage

Keep the scripts and `Chiapas_Field_Data.xlsx` in one folder and set it as the R working directory (e.g. `setwd("path/to/this/folder")`, or open the folder as an RStudio project).

**Code S1 – analysis** (about 15 min)

```r
source("Code_S1_hybrid_ANCOVA_analysis.R")
```

Tables (CSV), a log and `sessionInfo.txt` are written to `output_analysis/`, and figures to `figures/`. Both folders are created automatically.

**Code S2 – Shiny app**

```r
shiny::runApp("Code_S2_hybrid_ANCOVA_ShinyApp.R")
```

The built-in example loads `Chiapas_Field_Data.xlsx` from the working directory. You can also upload your own CSV or Excel file and map the response, the two factors, the covariates and an optional stratum. See Supplementary Note S5 for a step-by-step guide.

**Code S3 – simulation study** (about 30 min on 18 cores with 1,000 replicates per scenario)

Run from the command line:

```sh
Rscript Code_S3_simulation_study.R [nrep] [outdir]
# e.g. a quick check with 20 replicates:
Rscript Code_S3_simulation_study.R 20 output_simulation_test
```

`nrep` defaults to 1000 and `outdir` defaults to `output_simulation/`. The script writes `sim_raw.rds`, `sim_summary.csv` and `sim_log.txt`. It uses all but two CPU cores. Code S3 needs no data file.

## Data source

Verhulst, N., Trevisan, R.G., Martin, N.F., Fonteyne, S., Dorado Betancourt, H.A., Jimenez, D. and Gardeazabal, A. (2021) *Agronomic, soil and weather data from modules and extension areas in hub Chiapas, Mexico 2012–2018* [Data set]. CIMMYT Research Data & Software Repository Network, V3. <https://hdl.handle.net/11529/10548624>

Data descriptor: Trevisan, R.G., Martin, N.F., Fonteyne, S., Verhulst, N., Dorado Betancourt, H.A., Jimenez, D. and Gardeazabal, A. (2022) Multiyear maize management dataset collected in Chiapas, Mexico. *Data in Brief* 40, 107837. <https://doi.org/10.1016/j.dib.2022.107837>

Please cite the dataset and respect CIMMYT's terms of use if you use these data.

## Citation

If you use this code, please cite the paper above.

## Licence

The code is released under the [MIT Licence](LICENSE). The licence covers the code only. The Chiapas data remain subject to CIMMYT's terms of use.
