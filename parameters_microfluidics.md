# Microfluidics script parameters

## Cell and particle time courses

| Setting | Value and meaning |
|---|---|
| `root`, `orig`, `sup` | Analysis root and the original/supplementary source bundles |
| `series` | Chamber/position identifier; do not treat repeated frames as independent chambers |
| `timepoint` | One-based frame index |
| `hours` | `(timepoint - 1) * 3` for the silica/PET experiment; the earlier PET experiment has a six-hour interval |
| `partikeltyp` | Particle condition; English publication column is `particle_type` |
| `lebende_zellen`, `tote_zellen` | Manual morphologically intact/dead-cell counts |
| `partikelzahl` | Final TrackMate particle count in the combined analysis |
| `safe(a,b)` | Ratio with a positive finite denominator; invalid denominators remain missing |
| `roll3` | Three-frame running median, truncated at the first/last frame |
| `particles_start` | Per-chamber particle count as percent of the first image |
| `particles_peak` | Smoothed count as percent of its chamber's smoothed maximum |
| `per_cell` | TrackMate particles divided by intact-cell count |
| `selection` | Named chamber/frame subset used for a plot; select the primary named subset for the main 48 h panel |
| `pal` | Condition colour map |
| `w`, `h`, `dpi` | Plot size in inches and raster resolution |

The main `analyze.R` has no command-line parameters and runs from the original project root. It derives observations, group summaries and diagnostic plots. `manuscript_figures.R` renders the main panels and copies selected supplementary figures. Run `final_heatmap.R` after it to obtain the selected heatmap: the earlier renderer also writes a heatmap with a different order.

The selected heatmap orders each material's full cell-change trajectories by Euclidean distance after asinh transformation and average-linkage clustering. Dendrogram orientation uses row means. Display colour uses `asinh(x / 5)` with inverse `5 * sinh(x)`, the observed range and a distinct missing-value colour. This display transform does not change exported cell counts.

The fixed-effect analysis uses `log(1 + particles) ~ intact_cells + factor(frame) + factor(chamber)`, with chamber-cluster HC1 uncertainty. The matched counting-method benchmark uses shared images. The descriptive chamber bootstrap uses seed 20261111, 1,500 resamples and 2.5%/97.5% quantiles. These are different observational levels; do not pool them with frame-level tables.

## Particle detection

The earlier Python mask/distance-transform detector is included for the separate 6-h PET experiment; it is not the final TrackMate detector. Section 2.3.4 records the settings for the actual comparison: TrackMate LoG radius 0.8 µm; quality thresholds 15 (PET) and 1.5 (silica); no temporal linking. Fiji: background subtraction, median filtering, threshold 25, watershed, area 0.5–20 µm², calibration approximately 0.07335 µm/pixel. Original detector scripts, TrackMate runtime configuration and spot exports are included. See [image-counting workflows](scripts/counting/README.md) and [source exports](data/microfluidics_silica_pet/source/README.md). The 6-h PET detector uses the default parameters defined in CountParticles_v4.py.

## Neural network

Use the dedicated English guide at the package root under `neural_network/README.md` for complete installation, input layout, inference, training flags, fixed hyperparameters, outputs and troubleshooting. Keep the original labels/split when reproducing the historical run.
