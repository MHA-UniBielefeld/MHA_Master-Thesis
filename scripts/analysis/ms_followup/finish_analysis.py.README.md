# finish_analysis.py

Complete follow-up LC-MS result summaries and reports.

## Run

Run from a working copy with the original project layout, with its root as the current directory. The source archive starts at `scripts/`; change into that directory first. Supply the original input files required by the script before execution. Final publication CSVs are provided separately in `data/` and do not silently replace differently shaped historical inputs.

```text
python "analysis/ms_followup/finish_analysis.py"
```

For the neural-network scripts, follow the dedicated `neural_network/README.md` instead; training requires an action flag and prediction requires an image and checkpoint. Other Python command-line options are listed below directly from the parser. Most R scripts use source-level settings and do not accept positional data-file arguments.

## Configuration and parameters

See the [lcms parameter guide](PARAMETERS.md) in this directory for scientific definitions, units and defaults. The following are the actual source configuration/parser declarations, with line numbers for editing paths and options:

- Line 3: `ROOT=Path(__file__).parent`
- Line 14: `out=ROOT/date/'output';m=pd.read_csv(out/'sample_qc.csv').set_index('filename');N=pd.read_csv(out/'areas_IS_ratio.csv').set_index('id');X=pd.read_csv(out/'areas_raw.csv').set_index('id');st=pd.read_csv(out/'feature_states.csv').set_index('id');cat=pd.read_csv(out/'feature_catalog.csv').set_index('id');S=pd.read_csv(out/'all_feature_summaries.csv');T=pd.read_csv(out/'target_candidates.csv')`

`root`/`here` locate the experiment directory; `src`/`orig`/`sup` locate input collections; `out`/`dest` control output locations; `pal` controls colour mapping; `files`/`conditions`/`media` specify the experiment or plotting groups. Plot dimensions are in inches and PNG resolution is in dpi. Changing a display setting does not change the biological observation unit.

## Dependencies

Imports used by this file (standard-library modules need no separate installation):

```text
from pathlib import Path
import sys,os,itertools,json,html
import numpy as np,pandas as pd,matplotlib
import matplotlib.pyplot as plt
from scipy.stats import spearmanr
```

## Inputs, outputs and execution status

Input filenames and output destinations are explicit in the archived source. Raw instrument acquisitions, original photographs and intermediate source bundles are not automatically included with this script archive. Create the expected input layout or edit a working copy of the paths before a raw-data rerun. Existing outputs can be replaced when rerunning. Manuscript integration utilities also edit LaTeX files: use a separate working copy.

This file is archived from the thesis workspace; its inclusion does not mean every historical branch was used for a final figure. Consult `figure_data_index.csv` and `data_catalog.csv` for the selected numerical data. Archive completeness and documentation are checked separately from executing an entire historical pipeline.

