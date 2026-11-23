# CountParticles_SilicaPET_3h_parallel.py

Detect particles using intensity masks and distance-transform peaks; export frame-level counts and QC images.

## Run

Run from a working copy with the original project layout, with its root as the current directory. The source archive starts at `scripts/`; change into that directory first. Supply the original input files required by the script before execution. Final publication CSVs are provided separately in `data/` and do not silently replace differently shaped historical inputs.

```text
python "analysis/microfluidics/source/original/03_Silica_PET_3h/Skripte/CountParticles_SilicaPET_3h_parallel.py"
```

For the neural-network scripts, follow the dedicated `neural_network/README.md` instead; training requires an action flag and prediction requires an image and checkpoint. Other Python command-line options are listed below directly from the parser. Most R scripts use source-level settings and do not accept positional data-file arguments.

## Configuration and parameters

See the [microfluidics parameter guide](PARAMETERS.md) in this directory for scientific definitions, units and defaults. The following are the actual source configuration/parser declarations, with line numbers for editing paths and options:

- Line 162: `out = rgb_u8.copy()`
- Line 280: `seed = x > hthr`
- Line 400: `out = np.zeros_like(m, dtype=bool)`
- Line 775: `ap.add_argument("nd2_path", type=str, nargs="?", default="Silica+PET_3h.nd2",`
- Line 777: `ap.add_argument("--out_dir", type=str, default="results_SilicaPET_3h_fast")`
- Line 778: `ap.add_argument("--out_csv", type=str, default="counts.long.csv")`
- Line 779: `ap.add_argument("--save_qc", action="store_true")`
- Line 780: `ap.add_argument("--qc_dir", type=str, default="qc")`
- Line 781: `ap.add_argument("--qc_every", type=int, default=1,`
- Line 783: `ap.add_argument("--qc_first_n", type=int, default=0,`
- Line 785: `ap.add_argument("--qc_series", type=str, default="",`
- Line 787: `ap.add_argument("--qc_light", action="store_true",`
- Line 789: `ap.add_argument("--no_qc_raw_tif", action="store_true",`
- Line 793: `ap.add_argument("--workers", type=int, default=1,`
- Line 797: `ap.add_argument("--channel", type=int, default=1)`
- Line 798: `ap.add_argument("--z_project", type=str, default="max", choices=["max", "first"])`
- Line 799: `ap.add_argument("--dt_hours", type=float, default=3.0,`
- Line 801: `ap.add_argument("--time_offset_hours", type=float, default=3.0,`
- Line 805: `ap.add_argument("--clip_p", type=float, default=99.7)`
- Line 806: `ap.add_argument("--use_log", action="store_true")`
- Line 807: `ap.add_argument("--bg_radius_px", type=int, default=20)`
- Line 808: `ap.add_argument("--smooth_sigma", type=float, default=0.6)`
- Line 809: `ap.add_argument("--no_robust_normalize", action="store_true",`
- Line 811: `ap.add_argument("--norm_p_low", type=float, default=0.2)`
- Line 812: `ap.add_argument("--norm_p_high", type=float, default=99.8)`
- Line 815: `ap.add_argument("--mask_mode", type=str, default="hysteresis", choices=["hysteresis", "low"])`
- Line 816: `ap.add_argument("--otsu_factor", type=float, default=None,`
- Line 818: `ap.add_argument("--hyst_low_factor", type=float, default=None,`
- Line 820: `ap.add_argument("--silica_otsu_factor", type=float, default=0.85,`
- Line 822: `ap.add_argument("--silica_hyst_low_factor", type=float, default=0.45)`
- Line 823: `ap.add_argument("--pet_otsu_factor", type=float, default=1.00)`
- Line 824: `ap.add_argument("--pet_hyst_low_factor", type=float, default=0.55)`
- Line 826: `ap.add_argument("--max_mask_fraction_pre", type=float, default=0.60, help="Guard VOR Cleanup")`
- Line 827: `ap.add_argument("--thr_step", type=float, default=1.08)`
- Line 828: `ap.add_argument("--thr_max_iter", type=int, default=20)`
- Line 830: `ap.add_argument("--roi_ignore_border_px", type=int, default=0,`
- Line 834: `ap.add_argument("--min_mask_area_px", type=int, default=3)`
- Line 835: `ap.add_argument("--close_px", type=int, default=3)`
- Line 836: `ap.add_argument("--fill_holes", action="store_true")`
- Line 837: `ap.add_argument("--open_px", type=int, default=0)`
- Line 839: `ap.add_argument("--fillholes_max_cc_frac", type=float, default=0.15,`
- Line 841: `ap.add_argument("--skip_fillholes_if_border", action="store_true",`
- Line 845: `ap.add_argument("--flood_frac", type=float, default=0.85)`
- Line 846: `ap.add_argument("--largest_cc_frac", type=float, default=0.70)`
- Line 849: `ap.add_argument("--rescue_enable", action="store_true", help="If flooded after cleanup, try local threshold rescue.")`
- Line 850: `ap.add_argument("--rescue_window_factor", type=float, default=8.0)`
- Line 851: `ap.add_argument("--rescue_k_start", type=float, default=0.00)`
- Line 852: `ap.add_argument("--rescue_k_step", type=float, default=-0.05)`
- Line 853: `ap.add_argument("--rescue_target_mask_frac", type=float, default=0.60)`
- Line 854: `ap.add_argument("--rescue_max_iter", type=int, default=15)`
- Line 857: `ap.add_argument("--expected_area", type=float, default=4.0)`
- Line 858: `ap.add_argument("--area_unit", type=str, default="auto", choices=["auto", "px2", "um2"])`
- Line 859: `ap.add_argument("--min_area", type=float, default=None)`
- Line 861: `ap.add_argument("--dist_sigma", type=float, default=0.8)`
- Line 862: `ap.add_argument("--peak_min_distance_px", type=int, default=None)`
- Line 863: `ap.add_argument("--peak_min_radius_px", type=float, default=None)`
- Line 864: `ap.add_argument("--peak_cap_factor", type=float, default=2.0)`
- Line 866: `ap.add_argument("--save_params", action="store_true")`

`root`/`here` locate the experiment directory; `src`/`orig`/`sup` locate input collections; `out`/`dest` control output locations; `pal` controls colour mapping; `files`/`conditions`/`media` specify the experiment or plotting groups. Plot dimensions are in inches and PNG resolution is in dpi. Changing a display setting does not change the biological observation unit.

## Dependencies

Imports used by this file (standard-library modules need no separate installation):

```text
from __future__ import annotations
import argparse
import json
import os
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Dict, List, Optional, Tuple, Any
import numpy as np
import pandas as pd
import nd2
import xarray as xr
from tqdm import tqdm
from scipy import ndimage as ndi
from skimage import filters, morphology, measure, feature
from skimage.color import label2rgb
import tifffile as tiff
import imageio.v2 as imageio
```

## Inputs, outputs and execution status

Input filenames and output destinations are explicit in the archived source. Raw instrument acquisitions, original photographs and intermediate source bundles are not automatically included with this script archive. Create the expected input layout or edit a working copy of the paths before a raw-data rerun. Existing outputs can be replaced when rerunning. Manuscript integration utilities also edit LaTeX files: use a separate working copy.

This file is archived from the thesis workspace; its inclusion does not mean every historical branch was used for a final figure. Consult `figure_data_index.csv` and `data_catalog.csv` for the selected numerical data. Archive completeness and documentation are checked separately from executing an entire historical pipeline.

