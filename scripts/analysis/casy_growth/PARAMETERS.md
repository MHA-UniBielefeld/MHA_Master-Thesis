# CASY growth and viability settings

`analyze.R` runs with `Rscript analysis/casy_growth/analyze.R` from the original project root. It requires ggplot2 and patchwork and the three input CSV exports in `analysis/casy_growth/input`. Its settings are defined in the source, not command-line arguments.

| Setting | Meaning |
|---|---|
| `files` | `BHET3`, `TA1`, `TA2`: the three independent experimental series |
| `series` | Source experiment identifier, not a microscope position |
| `group`, `group_id` | Condition and labelled flask identifier |
| `replicate` | Flask number extracted from its label |
| `day` | Calendar-day difference from the first measurement of the series |
| `count` | Viable-classified cells/mL, as exported by CASY |
| `viable_pct` | Percentage in the viable classification |
| `diameter` | Mean diameter of viable-classified cells, micrometres; retained in analysis but not the selected plot |
| `metric` | `count` or `viable_pct` selects the panel outcome |
| `log` | Optional logarithmic cell-concentration axis; selected combined figure uses the linear axis |
| `pal` | Fixed condition colours shared with LC-MS panels |
| `w`, `h`, `dpi` | Figure width/height in inches and raster resolution |

Arithmetic means and sample SD are computed from three flask values per condition/day. The selected figure omits the cell-free BHET group from the first TPA experiment. Concentration and SD are divided by 10^7 only for axis display. The publication CSVs contain the final included flask measurements in cells/mL and percent; read them directly. The script writes daily summaries, growth metrics and PDF/PNG figures under `output`; the selected source figure is `04_growth_viability.pdf`.
