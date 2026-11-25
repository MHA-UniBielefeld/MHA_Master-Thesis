# TrackMate LoG particle detection (3 h)

Open `batch_trackmate_spot_counts.groovy` in Fiji's Script Editor (Groovy); Bio-Formats and TrackMate must be installed. Select the original `Silica+PET_3h.nd2` and an empty output directory. Do not open the output CSVs in another program while the script runs. Use the recorded settings from `data/microfluidics_silica_pet/source/trackmate_parameters.txt`:

- Series 1–140; silica series 1–63, PET 64–140.
- Fluorescence channel 2 (one-based); LoG radius 0.8 µm for both materials.
- Quality thresholds: silica 1.5, PET 15; median filtering and subpixel localization enabled.
- Fallback frame interval 10,800 s (actual calibration may differ); spot-level output enabled; no temporal linking.

Outputs: individual spot coordinates and quality, aggregate per-frame counts, parameters and error log. The original script and exports are preserved; the supplied historical run experienced file-write errors in four chambers. See the export audit before interpreting zero counts.

To repeat the historical join in a separate working directory, copy `neural_network/training_inputs/results.csv` (as `results.csv`) and the supplied `trackmate_spots.csv` there, then invoke the archived `01_prepare_results_with_trackmate.R` with that working directory as its argument. It reproduces the historical zero-fill policy; it is not a correction for the interrupted exports.
