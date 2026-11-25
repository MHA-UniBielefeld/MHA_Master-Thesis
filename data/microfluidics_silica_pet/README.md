# microfluidics silica pet  Silica/PET microscopy experiment: 140 chambers, 23 frames at three-hour intervals. Includes cell/particle observations, summary plots and the selected heatmap order.  See the [shared data dictionary](../README.md) for column definitions, units, condition codes and replicate structure. All values are final plotting values; empty fields are missing, not zero.  | Table | Rows | Observation | |---|---:|---|
| [observations.csv](observations.csv) | 38640 | One chamber, frame and measurement |
| [heatmap_order.csv](heatmap_order.csv) | 140 | One chamber |
| [summary_intact_cells.csv](summary_intact_cells.csv) | 46 | Observation or grouped summary at the identifiers in the table |
| [summary_particles_start.csv](summary_particles_start.csv) | 46 | Observation or grouped summary at the identifiers in the table |
| [summary_dead_cells.csv](summary_dead_cells.csv) | 46 | Observation or grouped summary at the identifiers in the table |
| [summary_intact_percent.csv](summary_intact_percent.csv) | 46 | Observation or grouped summary at the identifiers in the table |
| [particle_method_summary.csv](particle_method_summary.csv) | 138 | Observation or grouped summary at the identifiers in the table |
| [exclusion_cell_summary.csv](exclusion_cell_summary.csv) | 92 | Observation or grouped summary at the identifiers in the table |

Additional publication summaries (recomputed from `observations.csv` using [reanalyse_counts.py](../../scripts/reanalyse_counts.py)):

- `particle_to_cell_summary.csv`: Fig. 3.14; mean, SD and n for absolute and initial-ratio-normalised counts.
- `fixed_effects.csv`: Table B.1; beta, SE and 95% interval for the chamber/time fixed-effects models.
