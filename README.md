# Rclass

Rclass tidies the clinical patient table of The Cancer Genome Atlas (TCGA)
and draws publication-ready Kaplan-Meier survival curves, with subgroup
(forest plot) and sensitivity analyses.

## Installation

Install the development version from GitHub:

```r
# install.packages("remotes")
remotes::install_github("ghostdeityj-spec/Rclass", build_vignettes = TRUE)
```

## Example

```r
library(Rclass)

file <- system.file("extdata", "tcga_blca_kirc_clinical.txt",
                    package = "Rclass")
blca <- tidy_tcga_clinical(file, project = "BLCA_TCGA")

# Kaplan-Meier curves by pathologic stage
plot_km(blca, group = "stage_group")

# Stage III-IV versus I-II, within subgroups
blca$stage_2grp <- factor(
  ifelse(blca$stage_group %in% c("III", "IV"), "III-IV",
         ifelse(blca$stage_group %in% c("I", "II"), "I-II", NA)),
  levels = c("I-II", "III-IV")
)
res <- subgroup_cox(blca, exposure = "stage_2grp", subgroups = c("sex", "age"))
plot_forest(res)

# Sensitivity analyses
sensitivity_cox(blca, exposure = "stage_2grp")
```

See `vignette("Rclass")` for the full workflow with bladder (BLCA) and
clear cell renal cell carcinoma (KIRC).

## Functions

| Function | Purpose |
|---|---|
| `tidy_tcga_clinical()` | Read and tidy the TCGA clinical patient table |
| `plot_km()` | Kaplan-Meier curves with confidence band, log-rank p and risk table |
| `subgroup_cox()` | Cox hazard ratios within subgroups, with interaction tests |
| `plot_forest()` | Forest plot of the subgroup hazard ratios |
| `sensitivity_cox()` | Unadjusted and adjusted hazard ratios, with and without early deaths |

## Data

The example file in `inst/extdata` is an extract of the open-access TCGA
clinical data (BLCA and KIRC patients, 12 columns).

## License

MIT
