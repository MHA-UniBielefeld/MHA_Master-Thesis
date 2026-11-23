# analyze.R

Compute experiment-level observations, derived outcomes, group summaries and diagnostic plots.

## Run

Run from a working copy with the original project layout, with its root as the current directory. The source archive starts at `scripts/`; change into that directory first. Supply the original input files required by the script before execution. Final publication CSVs are provided separately in `data/` and do not silently replace differently shaped historical inputs.

```text
Rscript "analysis/eg_project/analyze.R"
```

For the neural-network scripts, follow the dedicated `neural_network/README.md` instead; training requires an action flag and prediction requires an image and checkpoint. Other Python command-line options are listed below directly from the parser. Most R scripts use source-level settings and do not accept positional data-file arguments.

## Configuration and parameters

See the [ethylene_glycol parameter guide](PARAMETERS.md) in this directory for scientific definitions, units and defaults. The following are the actual source configuration/parser declarations, with line numbers for editing paths and options:

- Line 2: `root <- dirname(normalizePath(sub('^--file=', '', grep('^--file=', args, value=TRUE))))`
- Line 5: `out <- file.path(root,'output')`
- Line 6: `conditions <- c('WT +Glc','WT -Glc','WT 1% EG','WT 0.5% EG','AFT +Glc +Dox','AFT -Glc +Dox','AFT 1% EG +Dox','AFT 1% EG -Dox','AFT 0.5% EG +Dox')`
- Line 53: `pal<-c('WT'='#7570B3','AFT +Dox'='#E7298A','AFT -Dox'='#A6761D')`

`root`/`here` locate the experiment directory; `src`/`orig`/`sup` locate input collections; `out`/`dest` control output locations; `pal` controls colour mapping; `files`/`conditions`/`media` specify the experiment or plotting groups. Plot dimensions are in inches and PNG resolution is in dpi. Changing a display setting does not change the biological observation unit.

## Dependencies

Imports used by this file (standard-library modules need no separate installation):

```text
suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
```

## Inputs, outputs and execution status

Input filenames and output destinations are explicit in the archived source. Raw instrument acquisitions, original photographs and intermediate source bundles are not automatically included with this script archive. Create the expected input layout or edit a working copy of the paths before a raw-data rerun. Existing outputs can be replaced when rerunning. Manuscript integration utilities also edit LaTeX files: use a separate working copy.

This file is archived from the thesis workspace; its inclusion does not mean every historical branch was used for a final figure. Consult `figure_data_index.csv` and `data_catalog.csv` for the selected numerical data. Archive completeness and documentation are checked separately from executing an entire historical pipeline.

