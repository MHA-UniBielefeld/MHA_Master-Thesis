# Counting workflow and scientific scripts

## 1. Cell counting

Use the original [DictyCount guide](../neural_network/README.md). The CNN uses phase-contrast images (channel 0), a ResNet-18 backbone, one global view and 16 tiles. The checkpoint and fixed chamber split are included. The matched 156-image benchmark includes six approaches; the original classical/Cellpose/RF implementation is included in [counting/benchmark](counting/benchmark/README.md). The benchmark is exploratory, not an external validation. The manually counted intact and dead cells in the 3-h dataset are distinct from model predictions.

## 2. Particle detection

The thesis (Section 2.3.4) describes TrackMate LoG detection without temporal linking: radius 0.8 µm, quality threshold PET 15, silica 1.5. The Fiji comparison uses background subtraction and median filtering, intensity threshold 25, watershed and particle area 0.5–20 µm²; calibration approximately 0.07335 µm/pixel. Fiji also measures the post-watershed fluorescence mask fraction. The original executable Groovy scripts, Windows Fiji runner and detector exports are now included under [counting](counting/README.md) and `data/microfluidics_silica_pet/source/`. The historical `01_prepare_results_with_trackmate.R` joins a compatible spot export and frame-level cell observations; it cannot recreate spots from counts. See the [parameter guide](../parameters_microfluidics.md).

## 3. Analysis from published data

Install `numpy` and `pandas` in Python, then from the repository root run `python scripts/reanalyse_counts.py --out results`. This new helper computes per-chamber particle-to-cell ratios relative to baseline and chamber/time fixed-effects models with chamber-clustered HC1 intervals. It does not modify the supplied tables. The archived `analysis/microfluidics/analyze.R` contains the historical comprehensive analysis; `manuscript_figures.R` and `final_heatmap.R` render the selected figures in the original project environment. Some historical paths and raw inputs still require the original project environment; detector exports are now bundled. Some intermediate diagnostic calculations remain inside the unchanged scripts; they are not additional published endpoints.

The 3-h experiment comprises 140 chambers × 23 frames (77 PET, 63 silica); one manual intact-cell count is missing. The 48-h dataset includes the selected frame-level series and both selected and all-available summaries. Sensitivity results reported in Appendix B are retained, including the omission of chambers 72/89, particle readout comparison and fixed-effects models. See [counting index](../counting_index.csv).

## 4. Other experiments

Selected scientific analysis scripts for CASY, EG and LC–MS are retained under `analysis/` and indexed in [script_index.csv](../script_index.csv). Their raw inputs and historical directory structure are required for complete reruns. Layout variants, manuscript integration tools and obsolete analyses are omitted. Published final data tables remain available independently of those scripts.
