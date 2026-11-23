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

## Earlier particle detector

`CountParticles_SilicaPET_3h_parallel.py` is an earlier mask/distance-transform detector, not the final TrackMate detector. Its parser declarations are listed in its companion README; use `python ... --help` for the complete interface after installing the imports.

| Parameter family | Interpretation |
|---|---|
| Input/output and workers | ND2/input path, export directory and number of parallel processes; more workers increase memory and disk traffic |
| Expected radius | Particle radius used to derive filtering and peak-separation scales; preserve the units stated by the option |
| `clip_p`, `use_log`, `bg_radius_px` | Intensity percentile clipping, logarithmic transform and background-removal radius in pixels |
| `flood_frac` | Foreground fraction at which the mask is considered flooded (default 0.85) |
| `largest_cc_frac` | Maximum-component image fraction triggering flood handling (default 0.70) |
| `rescue_enable` | Enable local-threshold rescue of flooded masks |
| `rescue_window_factor` | Sauvola window scale relative to expected radius (default 8) |
| `rescue_k_start`, `rescue_k_step` | Starting Sauvola k (0) and iteration step (-0.05) |
| `rescue_target_mask_frac` | Target maximum foreground fraction in rescue (0.60) |
| `close_px`, `fill_holes` | Morphological closing radius in pixels and hole filling |
| `fillholes_max_cc_frac` | Largest component fraction eligible for hole filling (0.15) |
| `skip_fillholes_if_border` | Avoid filling components touching the image border |
| `dist_sigma` | Smoothing of the distance transform before peak detection |
| `peak_min_distance_px` | Minimum peak separation in pixels; separates nearby objects |
| `peak_min_radius_px` | Minimum accepted distance-transform peak radius in pixels |

The actual final TrackMate settings are retained in the original combined observation table (`trackmate_radius_um`, `trackmate_threshold`), not inferred from these earlier detector settings. TrackMate reconstruction/join scripts operate on exported spots; they do not substitute this detector for TrackMate.

## Neural network

Use the dedicated English guide at the package root under `neural_network/README.md` for complete installation, input layout, inference, training flags, fixed hyperparameters, outputs and troubleshooting. Keep the original labels/split when reproducing the historical run.
