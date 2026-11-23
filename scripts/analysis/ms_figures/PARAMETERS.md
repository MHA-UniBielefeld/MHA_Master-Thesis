# LC-MS script parameters

## Analysis and figure scripts

| Setting | Meaning and configuration |
|---|---|
| `root` / `here` | Directory containing the script; preserve sibling `ms_pks13` and `ms_followup` locations for original-input reruns |
| `exp` / experiment subdirectory | `initial`, `20260401`, `20260427`, or `20260515`; identifies a separate analytical experiment, not interchangeable batches |
| `ids` / `id` | Feature-table row identifiers, local to an experiment; these are not universally valid compound identifiers |
| `groups` / `group` | Sample metadata groups to include; their cell-status meanings are experiment-specific (see data guide) |
| `day` | Sample time from metadata for time courses; endpoint metadata must not be interpreted as elapsed days |
| `endpoint` | Switch between time-course and endpoint presentation in the extended figure generator |
| `raw` | Use the raw peak-area axis with million-area display scaling in the manuscript renderer |
| `relabel` / `labels` | Map source group codes to display labels; no numerical operation |
| `pal` / `dark2` | Fixed group-to-colour mapping |
| `w`, `h`, `dpi` | Output width/height in inches and raster resolution; PDF exports are vector plots |
| `n`, `mean`, `sd` | Number of finite observations, arithmetic mean and sample SD; not SE or confidence limits |

`create_manuscript_figures.R` reads the final `extended/*_summary.csv` tables. `create_extended_figures.R` depends on `create_thesis_figures.R` and original screening/follow-up outputs. `restyle_exploratory.R` reads existing PCA/statistical outputs and changes presentation. These scripts have no user-facing CLI parameters beyond the Rscript filename; edit source-level paths in a working copy if the layout differs. The final publication tables already contain the values to plot.

## Exploratory PCA and statistical settings

`create_exploratory_overview.R` retains features with positive finite areas in at least 80% of samples of at least one condition. Missing/nonpositive areas are represented for PCA by half the feature's positive minimum. Log2 transformation, centring and unit-variance scaling precede `prcomp`. The displayed trajectories use condition/day mean scores with sample SD. `PC1`, `PC2` and `PC3` select components, not separate datasets. The median-centred PCA is an additional historical robustness view, not the selected publication score table.

The volcano analysis uses observed log2 areas rather than PCA-imputed values. Between-condition comparisons first average at least four observed days per flask, then use Welch tests with three flasks per condition. Early/late comparisons use days 0–1 versus 3–5, at least two observed days per window, and three complete paired flasks. BH adjustment is within contrast. Display cutoffs are q < 0.05 and absolute log2 fold change >= 1. These settings belong to exploratory analyses; the final manuscript's feature trajectories and PCA do not imply every volcano view is included.

`analyze_followup.py`, `analyze.py` and validation/inspection utilities operate on original feature exports. Read their path declarations and parser arguments in the companion README before running. Feature areas, normalized ratios and concentrations are different quantities; retain the `unit` in publication tables.
