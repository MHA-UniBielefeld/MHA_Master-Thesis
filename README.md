# Phagocytosis-Mediated Degradation of PET Particles in *Dictyostelium discoideum*

Companion repository to the Molecular Biotechnology master's thesis. The focus is automated cell counting (DictyCount), particle detection and quantitative microfluidic analysis. Final numerical tables for the other experimental chapters are also included. This is a curated publication package, not the complete development archive.

## Start here

| Topic | Entry point |
|---|---|
| Predict intact cells in microscopy images | [DictyCount setup and usage](neural_network/README.md) |
| Particle detection and TrackMate settings | [Counting workflow](scripts/README.md) and [parameters](parameters_microfluidics.md) |
| Data behind counting figures and appendix tables | [Counting index](counting_index.csv) |
| All final numerical data | [Data guide](data/README.md), [catalog](data_catalog.csv) |
| Original scientific analysis scripts | [Script index](script_index.csv) |
| Historical figure-asset mapping | [Figure data index](figure_data_index.csv) |

The final CNN checkpoint, original training and inference code, machine-readable labels, fixed chamber split, and predictions are included. The main particle readout is TrackMate; Fiji counts and fluorescence mask area are retained for the published comparison. Manual morphological cell counts underpin the microfluidic cell trajectories; CNN predictions are a separate benchmark.

## Reproduction scope

Published CSVs contain final analysis values; do not apply additional preprocessing factors. The original analysis scripts are retained unchanged for transparency and may require missing historical inputs and the original project layout. Original ND2 acquisitions are not included. The original particle detectors, spot and aggregate exports, Fiji output, earlier PET count export, and classical/Cellpose/RF implementation are now included. The exact command-line parameters of the earlier PET detector could not be recovered. Four TrackMate chambers had interrupted exports; see the [export audit](data/microfluidics_silica_pet/source/README.md) for the limitation of historical zero filling. See the counting workflow for details.

`python scripts/reanalyse_counts.py --out results` recomputes the particle-to-cell summary and fixed-effects coefficients from the included observations (requires numpy and pandas). `Rscript validate_tables.R` checks the supplied numerical tables (requires R). Neither command performs image detection or retraining.

The original experimental tables and checkpoint are unchanged. Two additional CSVs were recomputed from published chamber observations for Fig. 3.14 and Table B.1. The figure asset index uses historical asset names and is not an archive of the figures themselves. The thesis-numbered counting index refers to the supplied thesis version (25 November 2026).

## Original counting implementations and data exports

See [image-counting workflows](scripts/counting/README.md), [PET source export](data/microfluidics_pet_48h/source/README.md), [TrackMate/Fiji export audit](data/microfluidics_silica_pet/source/README.md) and [benchmark source results](data/cell_counting_benchmark/source/README.md). The archive excludes microscopy image stacks and development caches. Original code is preserved; full image-level execution has not been repeated.
