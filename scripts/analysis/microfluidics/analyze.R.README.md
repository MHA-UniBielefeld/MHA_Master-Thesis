# analyze.R

Compute experiment-level observations, derived outcomes, group summaries and diagnostic plots.

## Run

Run from a working copy with the original project layout, with its root as the current directory. The source archive starts at `scripts/`; change into that directory first. Supply the original input files required by the script before execution. Final publication CSVs are provided separately in `data/` and do not silently replace differently shaped historical inputs.

```text
Rscript "analysis/microfluidics/analyze.R"
```

For the neural-network scripts, follow the dedicated `neural_network/README.md` instead; training requires an action flag and prediction requires an image and checkpoint. Other Python command-line options are listed below directly from the parser. Most R scripts use source-level settings and do not accept positional data-file arguments.

## Configuration and parameters

See the [microfluidics parameter guide](PARAMETERS.md) in this directory for scientific definitions, units and defaults. The following are the actual source configuration/parser declarations, with line numbers for editing paths and options:

- Line 6: `root <- 'analysis/microfluidics'`
- Line 7: `out <- file.path(root,'output'); dir.create(out,recursive=TRUE,showWarnings=FALSE)`
- Line 8: `orig <- file.path(root,'source/original'); sup <- file.path(root,'source/supplement')`
- Line 11: `pal <- c(PET='#D95F02',Silica='#66A61E',PET only='#777777',PET + cells='#D95F02')`
- Line 96: `models<-list(); residuals<-list()`

`root`/`here` locate the experiment directory; `src`/`orig`/`sup` locate input collections; `out`/`dest` control output locations; `pal` controls colour mapping; `files`/`conditions`/`media` specify the experiment or plotting groups. Plot dimensions are in inches and PNG resolution is in dpi. Changing a display setting does not change the biological observation unit.

## Dependencies

Imports used by this file (standard-library modules need no separate installation):

```text
library(ggplot2)
library(patchwork)
```

## Inputs, outputs and execution status

Input filenames and output destinations are explicit in the archived source. Raw instrument acquisitions, original photographs and intermediate source bundles are not automatically included with this script archive. Create the expected input layout or edit a working copy of the paths before a raw-data rerun. Existing outputs can be replaced when rerunning. Manuscript integration utilities also edit LaTeX files: use a separate working copy.

This file is archived from the thesis workspace; its inclusion does not mean every historical branch was used for a final figure. Consult `figure_data_index.csv` and `data_catalog.csv` for the selected numerical data. Archive completeness and documentation are checked separately from executing an entire historical pipeline.

