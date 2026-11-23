# PET degradation in Dictyostelium discoideum: analysis documentation

This repository accompanies the Molecular Biotechnology master's thesis. It contains the analysis scripts and final numerical data underlying the thesis figures.

Start with [the data guide](data/README.md) to find an experiment, or [the neural-network guide](neural_network/README.md) to predict cell counts. [data_catalog.csv](data_catalog.csv) lists every exported table, its observational level, units and associated figure assets. Figure asset names are used instead of page-dependent figure numbers.

## Contents

- `data/`: final figure data, separated by experiment. CSV, UTF-8, comma delimiter, decimal point, empty fields for missing values. One observation per row, one variable per column, one observational level per table.
- `scripts/analysis/`: copies of project scripts in their original relative directory layout. Each script has a companion `*.README.md` describing its role, invocation and configuration. Historical analysis and manuscript/layout utilities are identified in the script index; they are not all required to regenerate the final plots.
- `neural_network/`: the original training and prediction scripts with an English beginner guide, package list, labels and fixed chamber split.
- `script_index.csv`: script inventory with original relative locations and documentation links.
- `figure_data_index.csv`: mapping of manuscript figure assets to numerical tables; photographs, schematics and image montages do not have numerical plotting tables.

The data tables already contain the values used for plotting. Import them directly; do not apply additional sample-processing factors. Units and the definition of each outcome remain necessary for interpreting the data.

## Read the data in R

```r
library(readr)
library(dplyr)
d <- read_csv("data/lcms_bhet_timecourse/bhet_timecourse_observations.csv")
d |> group_by(condition, time_d, feature_id) |>
  summarise(n = sum(!is.na(value)),
            mean = mean(value, na.rm = TRUE),
            sd = sd(value, na.rm = TRUE), .groups = "drop")
```

Summary SDs describe the observations in each group, not confidence intervals. Keep repeated observations from the same flask or chamber linked by their identifiers.

## Reproduction scope

The final CSV tables can be used without raw instrument files. The archived scripts document the actual analyses, including historical versions. Full raw-data reruns additionally require the original inputs at the paths referenced by each script. Dependencies, local paths and required inputs are described in the companion documentation. Do not execute the whole archive indiscriminately: some utilities write manuscript files or replace figure assets.

The trained neural-network checkpoint is included in `neural_network/models/`. After installing the listed dependencies, use it with your own compatible phase-contrast images as described in the beginner guide. The large original ND2 microscopy file is not included; exact retraining additionally requires that acquisition. No training or inference rerun is claimed for this publication package. Original package-version locks were not found; the package list is a dependency list, not a verified historical environment lock.

## Export maintenance

`build_tables.R` is a maintainer utility: run `Rscript publication/build_tables.R` from the original thesis project root. It reads the established analysis outputs and writes this package's CSV tables. It requires base R only. It is not needed to open the published tables. It checks LC-MS means and sample SDs against the selected figure summaries.
