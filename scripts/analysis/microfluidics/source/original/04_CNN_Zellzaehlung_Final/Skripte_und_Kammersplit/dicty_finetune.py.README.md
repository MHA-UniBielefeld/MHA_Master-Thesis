# dicty_finetune.py

Train and evaluate the final chamber-disjoint ResNet-18 cell-count regression model.

## Run

Run from a working copy with the original project layout, with its root as the current directory. The source archive starts at `scripts/`; change into that directory first. Supply the original input files required by the script before execution. Final publication CSVs are provided separately in `data/` and do not silently replace differently shaped historical inputs.

```text
python "analysis/microfluidics/source/original/04_CNN_Zellzaehlung_Final/Skripte_und_Kammersplit/dicty_finetune.py"
```

For the neural-network scripts, follow the dedicated `neural_network/README.md` instead; training requires an action flag and prediction requires an image and checkpoint. Other Python command-line options are listed below directly from the parser. Most R scripts use source-level settings and do not accept positional data-file arguments.

## Configuration and parameters

See the [microfluidics parameter guide](PARAMETERS.md) in this directory for scientific definitions, units and defaults. The following are the actual source configuration/parser declarations, with line numbers for editing paths and options:

- Line 20: `HERE=Path(__file__).resolve().parent`
- Line 21: `ROOT=HERE.parent`
- Line 22: `ND2=ROOT.parent/'Silica+PET_3h.nd2'`
- Line 23: `CSV=ROOT/'results.csv'`
- Line 24: `SPLIT=HERE/'kammer_split_fix.csv'`
- Line 25: `OUT=HERE/'ergebnisse'`
- Line 26: `CACHE=OUT/'cache_17_ansichten'`
- Line 27: `MODELS=OUT/'modelle'`
- Line 28: `SEED=20260519`
- Line 30: `ALPHAS=[.1,1,10,100,1000,10000,30000,100000,300000,1000000]`
- Line 31: `IMAGE_SIZE=224`
- Line 32: `VIEWS=17`
- Line 33: `EXPECTED={'train':2208,'validation':506,'test':505}`
- Line 91: `channel=0,excluded='serie 42 t 5')`
- Line 318: `out=images_to_views(img)`
- Line 453: `split=df.split.to_numpy()`
- Line 543: `views=views.to(dev,non_blocking=True)`
- Line 622: `seed=seed,mode='mean_std',model=m.state_dict(),validation_MAE=va,`
- Line 648: `out=df.copy()`
- Line 805: `seed=SEED+k`
- Line 857: `parser.add_argument('--preflight',action='store_true')`
- Line 858: `parser.add_argument('--run',action='store_true')`
- Line 859: `parser.add_argument('--synthetic-test',action='store_true')`
- Line 860: `parser.add_argument('--seeds',type=int,default=2)`
- Line 861: `parser.add_argument('--max-epochs',type=int,default=24)`
- Line 862: `parser.add_argument('--patience',type=int,default=6)`
- Line 863: `parser.add_argument('--microbatch',type=int,default=0)`

`root`/`here` locate the experiment directory; `src`/`orig`/`sup` locate input collections; `out`/`dest` control output locations; `pal` controls colour mapping; `files`/`conditions`/`media` specify the experiment or plotting groups. Plot dimensions are in inches and PNG resolution is in dpi. Changing a display setting does not change the biological observation unit.

## Dependencies

Imports used by this file (standard-library modules need no separate installation):

```text
from __future__ import annotations
import os, sys, json, time, math, random, hashlib, shutil, traceback, tempfile, zipfile, argparse
from pathlib import Path
import numpy as np
import pandas as pd
    import cv2
    import nd2
    import torch
    from torchvision.models import resnet18,ResNet18_Weights
    from torch import nn
        import torch
    import torch,nd2,cv2,sklearn,matplotlib
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    from sklearn.linear_model import Ridge
            import gc
    import matplotlib
    import matplotlib.pyplot as plt
    from joblib import dump
    from joblib import load
```

## Inputs, outputs and execution status

Input filenames and output destinations are explicit in the archived source. Raw instrument acquisitions, original photographs and intermediate source bundles are not automatically included with this script archive. Create the expected input layout or edit a working copy of the paths before a raw-data rerun. Existing outputs can be replaced when rerunning. Manuscript integration utilities also edit LaTeX files: use a separate working copy.

This file is archived from the thesis workspace; its inclusion does not mean every historical branch was used for a final figure. Consult `figure_data_index.csv` and `data_catalog.csv` for the selected numerical data. Archive completeness and documentation are checked separately from executing an entire historical pipeline.

