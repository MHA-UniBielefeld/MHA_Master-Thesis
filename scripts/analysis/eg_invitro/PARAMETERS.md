# Ethylene-glycol script parameters

| Setting | Meaning |
|---|---|
| `root`, `out`, `dest` | Experiment script directory, analysis output directory and manuscript figure directory |
| `conditions` | Nine culture combinations of AX2/AFT, glucose/EG and induction; group indices map to these labels in the analysis source |
| `replicate` | Parallel flask index; repeated readings are averaged within a flask before group summaries |
| `time_h` | Culture sampling time, 24–120 h |
| CASY `day` | Zero-based day from first measurement; `plot_growth.R` uses `24 * (day + 1)` for cultivation hours |
| `count` | In the original EG output, millions of cells/mL; final publication observations use cells/mL |
| `viability` | CASY viable-classified percentage |
| `sel` | Conditions in the main growth-focus panel |
| `--growth-only` | `editorial_figures.R` only: stop after rendering growth, without rebuilding lysate panels |
| `pal`, `spal`, `media` | Strain colours and facet grouping; do not determine replicates |
| `w`, `h`, `dpi` | Output dimensions in inches and raster resolution |

`analyze.R` in `eg_project` processes the culture HPLC/CASY experiment; the different `analyze.R` in `eg_invitro` processes the lysate assay. They are not interchangeable. Except for `--growth-only`, these R scripts use source-level settings, not command-line data paths.

`plot_hplc_raw.R` selects EG-containing conditions with an integrated EG peak, then groups by strain, medium and time. The within-run EG panel uses each flask's peak area relative to its 24 h area, through 96 h. The 120 h endpoint pair does not establish earlier flask identity. In `plot_growth.R`, plotted counts and SDs are divided by 10 relative to the original million-cell output, giving a 10^7 cells/mL axis.

`calibration_scenarios.R` uses five first-measurement EG standards (2, 1, 0.5, 0.25, 0.125% v/v) and two repeat standard measurements (0.125 and 2% v/v). The detector-response model is `area ~ concentration`; its slope is area units per percent v/v, intercept is area units. Two repeat points cannot establish linearity. Historical inverse-regression/endpoint comparisons in that script are distinct from the final peak-area figure tables.

The lysate assay script defines six endpoints after 4 h and standards at 1, 0.5, 0.25 and 0.125% v/v before and after the samples. The HPLC vial is diluted threefold relative to the assay. The main lysate figure uses integrated endpoint areas, not a replicated concentration comparison. Calibration residuals and response changes are diagnostic values, not biological error bars.

Sequence scripts require original SnapGene, FASTQ, reference and sequencing inputs. Coordinates, alignments and Q-score cutoffs are encoded in the respective source. Artwork scripts use pixel crop/placement coordinates, page dimensions and font paths; they do not perform band densitometry. Keep image originals when rerunning. Manuscript preparation/integration scripts can replace figure and LaTeX files and should run only in a working copy.
