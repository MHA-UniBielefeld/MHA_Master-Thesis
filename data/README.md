# Final figure data

All tables use English `snake_case` column names. Identifiers are variables, not row names. Missing numeric values are empty fields and must not be interpreted as zero. Repeated outcomes such as PCA components, benchmark metrics and microscopy measurements are stored in long format.

| Directory | Experiment and observation unit |
|---|---|
| `lcms_screening` | Initial BHET/PET/HL5 screening; one flask sample and mass feature |
| `lcms_bhet_timecourse` | BHET time course with AX2 and cell-free comparator; one sample and mass feature |
| `lcms_endpoint` | Five-day TPA and BHET endpoints; one flask sample and mass feature |
| `lcms_later_timecourse` | Later BHET time course; one sample and mass feature |
| `casy_bhet3` | PET/BHET/HL5 cultivation comparison; one flask, day and measurement |
| `casy_ta1` | First TPA cultivation comparison; one flask, day and measurement |
| `casy_ta2` | Second TPA cultivation comparison; one flask, day and measurement |
| `eg_culture` | EG culture assay, cell counts and HPLC standard measurements |
| `eg_lysate` | Four-hour lysate assay and bracketing HPLC standards |
| `microfluidics_pet_48h` | PET particle time course, six-hour frame interval |
| `microfluidics_silica_pet` | Silica/PET particle and cell time course, three-hour frame interval |
| `cell_counting_benchmark` | Counting methods evaluated on matched images |
| `neural_network` | Predictions for all 3,219 labelled images, with train/validation/test membership |

## LC-MS

`sample_id` is the instrument filename; `feature_id` is local to an experiment, not a compound identity. `mz` is the plotted mass-to-charge ratio. `condition` retains the experimental group label. In the BHET comparison and endpoint experiment, BW denotes BHET with AX2 and BHET is cell-free. At the endpoint, TAWT denotes TPA with AX2 and TA is cell-free. In the initial screening, all displayed culture groups contain cells. In the later BHET time course, WT is the AX2 medium comparator. Do not transfer these label meanings between experiments without this context.

`value` is in the unit given by `unit`: initial screening uses arbitrary peak-area units; follow-ups use analyte peak area divided by internal-standard peak area. For the initial screening plots, divide mean and SD by one million to reproduce the displayed axis scaling. These ratios and areas are not concentrations.

`time_d` is cultivation time in days. Endpoint samples are at day 5. `n` is the number of available sample values contributing to a summary; `mean` is arithmetic mean and `sd` is sample standard deviation. PCA scores are dimensionless; component scores are computed per sample and plotted as condition/day means with SD. `flask_id` links repeated screening samples.

## Cell concentration and EG

CASY `time_d` starts at the first cell measurement. `viable_cell_concentration` is in cells/mL and `viability` in percent. Divide concentration by 10^7 for the displayed CASY axes. In the EG culture experiment, `time_h` is cultivation time (24 to 120 h); repeated CASY readings of one flask have already been averaged. The main growth-focus panel uses 72 and 120 h, the AFT no-glucose control, induced AFT at 0.5%/1% EG, non-induced AFT at 1% EG and AX2 at 1% EG. AFT is the expression construct; Dox indicates doxycycline induction; Glc means glucose; WT means AX2.

HPLC `peak_area_au` contains integrated peak areas. A zero exported EG area means no integrated peak, not an established zero concentration; such observations are missing in the relative-EG table. For the raw EG figure select EG-containing conditions with positive EG areas. The glucose plot uses all conditions. `replicate_scope` records that the 120 h pair index does not establish a longitudinal flask identity. The two culture flasks originate from one preculture.

`eg_relative.csv` contains the final within-flask relative EG areas for 24–96 h. `eg_percent_vv` is the assigned volume percentage of an EG standard. The repeat culture standards are repeat measurements of the standard vials, not independent cultures.

The lysate assay has one measured endpoint per condition, not replicated estimates. `injection_order` is acquisition order. Standard blocks bracket the samples. Regression residuals and fitted areas refer to separate linear area-on-concentration fits for each block. `response_change_percent` compares after-sample with before-sample standard response. It is not assay uncertainty.

## Microfluidics and counting

`chamber_id` identifies a microscopy position; `frame_index` is one-based. `time_h` starts at the first image. `particle_type` identifies PET or silica (or PET only/PET with cells in the 48 h experiment).

| `measurement` | Definition and unit |
|---|---|
| `intact_cells`, `dead_cells` | Manual morphological counts per chamber/image |
| `trackmate_particles`, `fiji_particles` | Detected particles per chamber/image |
| `fluorescent_mask_fraction` | Fraction of image foreground, 0–1 |
| `intact_cell_change` | Intact-cell count minus first-image count |
| `intact_cell_percent` | Intact cells divided by intact plus dead cells, percent |
| `trackmate_percent_initial`, `fiji_percent_initial`, `mask_percent_initial` | Corresponding measurement relative to first image, percent |
| `trackmate_percent_smoothed_peak` | Three-frame median-smoothed count relative to its chamber maximum, percent |
| `particles_per_intact_cell` | TrackMate particles divided by intact cells |

The heatmap uses `intact_cell_change`; `heatmap_order.csv` gives its within-material row order from bottom to top. A single missing cell count remains missing. Summary files contain `n`, arithmetic `mean`, sample `sd`, median and quartiles (`q25`, `q75`); these are statistics, not additional replicates. The main PET 48 h plot uses `selection = Selected chambers and frames`. The corresponding observation table contains exactly that selection. The appendix also shows the supplied all-available selection.

For counting comparisons, `manual_count` is the reference, `predicted_count` the model result, `error` is prediction minus reference, and `absolute_error` its magnitude. MAE and RMSE are in cells/image; bias is signed mean error. The all-images prediction table includes training images and must be filtered by `split` before evaluating held-out performance. The matched benchmark is a distinct comparison subset. Previously examined test chambers support exploratory within-experiment evaluation; they are not an external validation dataset.
