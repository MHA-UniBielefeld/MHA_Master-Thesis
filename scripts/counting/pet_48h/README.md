# PET particle detection (6 h)

`CountParticles_v4.py` is the original Python detector for `Dicty_quanty3.nd2`. It reads fluorescence channel 1 (zero-based), uses background removal, Otsu/hysteresis masking, morphological cleanup, optional local Sauvola rescue and distance-transform maxima within connected components. The script contains the relevant one-based chamber IDs and distinguishes PET and WT + PET.

Install Python packages: `python -m pip install numpy pandas nd2 xarray "dask[array]" tqdm scipy scikit-image tifffile imageio`.

Use `python CountParticles_v4.py --help` for all settings. Example invocation (illustrative only; exact historical flags unavailable):

```powershell
python CountParticles_v4.py "D:\path\Dicty_quanty3.nd2" --dt_hours 6 --out_dir results_v4 --save_params
```

Key options: `--channel` (zero-based; default 1), `--z_project` (max/first), `--dt_hours` (6), `--clip_p` (99.7 percentile), `--bg_radius_px` (20 px), `--smooth_sigma` (0.6 px), `--otsu_factor` (1), `--hyst_low_factor` (0.55), `--close_px` (3), `--fill_holes`, `--rescue_enable`, `--expected_area` (4, units controlled by `--area_unit`), `--min_area`, `--peak_min_distance_px`, `--peak_min_radius_px`, `--save_qc`, `--save_params`. Boolean flags are opt-in unless the code specifies otherwise. Defaults are not the recorded run configuration: the historical parameter JSON is unavailable.

The existing export is `data/microfluidics_pet_48h/source/counts.long.csv`. The original R analysis accepts the CSV path and an output directory as positional arguments: `Rscript updated_script_GROUP_FIX.R path/to/counts.long.csv path/to/plots` (script is under `scripts/analysis/microfluidics/source/original/02_Partikelzaehlung_48h/Skripte/`). R packages: data.table, dplyr, ggplot2.
