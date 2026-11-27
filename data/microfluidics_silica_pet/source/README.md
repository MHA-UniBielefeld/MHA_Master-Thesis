# Original detector exports and provenance

These files contain numerical detection outputs for the silica/PET experiment; the original ND2 microscopy images are not included.

- `trackmate_spots.csv`: individual detected spots, coordinates and quality values.
- `trackmate_spot_counts.csv`: frame-level aggregate counts exported by TrackMate.
- `results_trackmate.csv`: joined cell and particle counts used in the analysis.
- `trackmate_parameters.txt`: runtime settings for particle detection.
- `fiji_particle_counts_series_1_to_end.csv`: Fiji counts and post-watershed mask fractions for all 3,220 frames.

`neural_network/training_inputs/results.csv` contains the original cell-count reference input. Final analysis values are provided in the observation tables in the parent directory.
