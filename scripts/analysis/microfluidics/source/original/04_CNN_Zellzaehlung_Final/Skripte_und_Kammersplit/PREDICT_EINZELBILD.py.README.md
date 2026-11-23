# PREDICT_EINZELBILD.py

Load the final DictyCount checkpoint and predict an intact-cell count from one phase-contrast image.

## Run

Run from a working copy with the original project layout, with its root as the current directory. The source archive starts at `scripts/`; change into that directory first. Supply the original input files required by the script before execution. Final publication CSVs are provided separately in `data/` and do not silently replace differently shaped historical inputs.

```text
python "analysis/microfluidics/source/original/04_CNN_Zellzaehlung_Final/Skripte_und_Kammersplit/PREDICT_EINZELBILD.py"
```

For the neural-network scripts, follow the dedicated `neural_network/README.md` instead; training requires an action flag and prediction requires an image and checkpoint. Other Python command-line options are listed below directly from the parser. Most R scripts use source-level settings and do not accept positional data-file arguments.

## Configuration and parameters

See the [microfluidics parameter guide](PARAMETERS.md) in this directory for scientific definitions, units and defaults. The following are the actual source configuration/parser declarations, with line numbers for editing paths and options:

- Line 20: `g.add_argument('--image',type=Path)`
- Line 21: `g.add_argument('--nd2',type=Path)`
- Line 22: `p.add_argument('--series',type=int,default=1,help='ND2 series index, 1-based')`
- Line 23: `p.add_argument('--timepoint',type=int,default=1,help='ND2 frame index, 1-based')`
- Line 24: `p.add_argument('--model',type=Path,default=MODELS/'DICtyCount_FineTuned_ResNet18_16Tiles_Std.pt')`
- Line 25: `p.add_argument('--cpu',action='store_true')`

`root`/`here` locate the experiment directory; `src`/`orig`/`sup` locate input collections; `out`/`dest` control output locations; `pal` controls colour mapping; `files`/`conditions`/`media` specify the experiment or plotting groups. Plot dimensions are in inches and PNG resolution is in dpi. Changing a display setting does not change the biological observation unit.

## Dependencies

Imports used by this file (standard-library modules need no separate installation):

```text
import argparse
import json
from pathlib import Path
import numpy as np
from dicty_finetune import make_network, images_to_views, read_frame, setup_torch, OUT, MODELS
    import torch
        import cv2
        import nd2
```

## Inputs, outputs and execution status

Input filenames and output destinations are explicit in the archived source. Raw instrument acquisitions, original photographs and intermediate source bundles are not automatically included with this script archive. Create the expected input layout or edit a working copy of the paths before a raw-data rerun. Existing outputs can be replaced when rerunning. Manuscript integration utilities also edit LaTeX files: use a separate working copy.

This file is archived from the thesis workspace; its inclusion does not mean every historical branch was used for a final figure. Consult `figure_data_index.csv` and `data_catalog.csv` for the selected numerical data. Archive completeness and documentation are checked separately from executing an entire historical pipeline.

