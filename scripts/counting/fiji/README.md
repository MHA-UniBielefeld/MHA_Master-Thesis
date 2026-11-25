# Alternative Fiji particle readout

`count_particles_strict_area.groovy` uses rolling-ball background subtraction (50 px), median filtering (1 px), threshold 25, watershed and size filter 0.5–20 µm². Fluorescence channel 2 and Z slice 1 are one-based. It exports counts and pre/post-watershed white mask area and fraction. The original script also supports first-frame and per-frame automatic threshold modes, but the recorded output uses threshold 25.

Run in Fiji Script Editor with Bio-Formats, or use the original Windows launchers (`run_overnight_analysis.ps1` / `.bat`) in an experiment folder as described in `README_Windows.txt`. The accompanying `analyze_particles_with_area.R` is included. The original Windows guide is retained as supplied. Historical paths may need adjustment; pass the ND2, Fiji and R executable locations explicitly if necessary. Original per-frame CSV is under `data/microfluidics_silica_pet/source/`.
