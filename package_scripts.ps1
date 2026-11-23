# Maintainer utility. Run from the original thesis project root.
$ErrorActionPreference = 'Stop'
$repoPath = (Get-Location).Path
$publishPath = Join-Path $repoPath 'publication'
$files = Get-ChildItem analysis -Recurse -File | Where-Object {
    $_.FullName -notmatch '\\(python_lib|deps|r_lib|\.venv)\\' -and $_.Extension -in '.py','.R','.ijm'
}
$roles = @{
 'analyze.R' = 'Compute experiment-level observations, derived outcomes, group summaries and diagnostic plots.'
 'create_manuscript_figures.R' = 'Render the selected LC-MS manuscript panels from final feature summaries.'
 'create_extended_figures.R' = 'Generate LC-MS feature trajectories and export individual values and group summaries.'
 'create_thesis_figures.R' = 'Prepare initial LC-MS feature figures and data objects used by the extended renderer.'
 'create_exploratory_overview.R' = 'Compute the screening PCA, feature contributions and exploratory flask-level contrasts.'
 'restyle_exploratory.R' = 'Render alternative PCA and volcano layouts from previously computed statistics.'
 'manuscript_figures.R' = 'Render the main microfluidics panels and copy selected supplementary panels.'
 'final_heatmap.R' = 'Render the selected cell-count heatmap and export its hierarchical chamber ordering.'
 'plot_growth.R' = 'Render the EG culture concentration and viability panels from the established summaries.'
 'plot_hplc_raw.R' = 'Render EG HPLC peak-area trajectories for the appendix.'
 'editorial_figures.R' = 'Render the selected EG growth endpoints and lysate endpoint/standard panels.'
 'calibration_scenarios.R' = 'Fit EG detector-response regressions, render first/repeated standards and examine endpoint assignments.'
 'dicty_finetune.py' = 'Train and evaluate the final chamber-disjoint ResNet-18 cell-count regression model.'
 'PREDICT_EINZELBILD.py' = 'Load the final DictyCount checkpoint and predict an intact-cell count from one phase-contrast image.'
 'CountParticles_SilicaPET_3h_parallel.py' = 'Detect particles using intensity masks and distance-transform peaks; export frame-level counts and QC images.'
 'inspect_sequences.py' = 'Inspect plasmid and sequencing inputs and compare gene/cassette sequences.'
 'analyze_variants.py' = 'Compare the final consensus with the plasmid design and assess local sequence-quality support.'
 'check_reference.py' = 'Check variant-region reference sequences against the deposited plasmid reference.'
 'analyze_followup.py' = 'Parse follow-up LC-MS feature exports, metadata, peak areas and internal-standard ratios.'
 'analyze_first_experiment.R' = 'Summarize initial-screening target features in the supplied sample-selection scenarios.'
 'analyze.py' = 'Inspect the initial LC-MS feature export and derive sample/feature diagnostics.'
 'assemble_images.py' = 'Assemble supplied microscopy images into figure panels.'
 'create_introduction_figures.py' = 'Draw schematic introduction figures; this does not generate experimental measurements.'
 'create_introduction_sketches.py' = 'Draw preliminary introduction figure sketches.'
 'optimize_pdf_streams.py' = 'Optimize PDF image streams for manuscript delivery.'
 'render_introduction_review.py' = 'Render introduction pages for visual layout review.'
 'prepare_manuscript.py' = 'Copy selected EG figures and write molecular-validation artwork and a manuscript variant table.'
 'integrate_narrative.py' = 'Integrate the lysate-assay narrative into manuscript sources.'
 'integrate_manuscript.py' = 'Integrate microscopy time-lapse figure references and narrative into manuscript sources.'
 'prepare_figures.py' = 'Prepare microscopy time-lapse panels from supplied source images.'
 'prepare_compact.py' = 'Compose the selected compact time-lapse panels.'
 'layout_sanger_screenshots.py' = 'Arrange supplied Sanger sequencing screenshot excerpts in PDF panels.'
 'layout_author_cloning.py' = 'Arrange supplied cloning artwork and immunoblot panels.'
 'integrate_author_figures.py' = 'Install supplied cloning/immunoblot artwork in the manuscript figure layout.'
 'relabel_blot.py' = 'Update immunoblot panel labels without measuring band intensities.'
 'compose_figures.py' = 'Compute sequence-based candidate protein masses and compose molecular biology panels.'
 'draw_cloning.py' = 'Draw the cloning workflow and coordinate-scaled expression cassette.'
 'draw_cloning_alternatives.py' = 'Draw alternative layouts of the cloning workflow.'
 'validate.py' = 'Validate the corresponding analysis outputs and internal consistency.'
 'create_trial_figures.R' = 'Produce historical comparison variants of LC-MS plots.'
 'check_concentration.py' = 'Inspect LC-MS concentration/reference-feature diagnostics.'
 'inspect_evidence.py' = 'Inspect supplied LC-MS evidence and export structure.'
 'finish_analysis.py' = 'Complete follow-up LC-MS result summaries and reports.'
 'build_review.py' = 'Build an analysis review page from existing outputs.'
 'build_literature_review.py' = 'Build the LC-MS literature-review presentation.'
 'fetch_manuscript_references.py' = 'Retrieve reference material for the LC-MS manuscript review.'
 'prepare_review.py' = 'Prepare the microfluidics analysis review from supplied outputs.'
 'compare_heatmap_order.R' = 'Compare alternative chamber ordering for the cell-change heatmap.'
 'heatmap_reference_style.R' = 'Explore a reference-inspired heatmap presentation.'
 'heatmap_style_gallery.R' = 'Render a gallery of alternative heatmap styles.'
 'updated_script_GROUP_FIX.R' = 'Analyze the earlier PET particle-count time series with the revised experimental group mapping.'
 'updated_script_ORIGINAL.R' = 'Archive the earlier original PET particle-count analysis.'
 'analyze_particles_with_area.R' = 'Analyze fluorescence particle counts together with foreground-mask area.'
 '02_explore_cells_and_trackmate_particles_v2.R' = 'Explore chamber cell counts and TrackMate particle time courses (earlier version).'
 '02_explore_cells_and_trackmate_particles_v3.R' = 'Explore chamber cell counts, viability and TrackMate particle time courses.'
 '05_within_time_cell_masking_analysis_v2.R' = 'Fit within-time cell/particle relationships accounting for chamber effects.'
 '06_within_time_masking_presentation.R' = 'Present the existing within-time cell/particle model in alternative plots.'
 '00_REKONSTRUKTION_SPOT_COUNTS.py' = 'Reconstruct frame-level TrackMate spot counts from supplied exports.'
 'analyze_trackmate_retention.R' = 'Analyze particle retention relative to chamber loading maxima.'
 '03_presentation_plots_mean_sd_separate_folder.R' = 'Render particle/cell time courses using arithmetic means and sample SD.'
 '01_prepare_results_with_trackmate.R' = 'Join frame-level TrackMate counts to the existing chamber observation table.'
 'CellCount_original.R' = 'Archive the originally supplied EG cell-count/HPLC analysis.'
 'EG_Endpoint_original.R' = 'Archive the originally supplied EG endpoint analysis.'
}
$index = foreach($f in $files) {
    $relative = $f.FullName.Substring($repoPath.Length + 1).Replace('\','/')
    $target = Join-Path $publishPath ('scripts/' + $relative)
    New-Item -ItemType Directory -Path (Split-Path $target) -Force | Out-Null
    Copy-Item -LiteralPath $f.FullName -Destination $target -Force
    $sourceLines = Get-Content -LiteralPath $f.FullName -Encoding UTF8
    $purpose = $roles[$f.Name]
    if (-not $purpose) { throw "Missing script description: $relative" }
    $family = if($relative -match '/microfluidics/') {'microfluidics'} elseif($relative -match '/casy_growth/') {'casy'} elseif($relative -match '/(eg_project|eg_invitro)/') {'ethylene_glycol'} elseif($relative -match '/(ms_figures|ms_followup|ms_pks13)/') {'lcms'} else {'artwork'}
    $command = if($f.Extension -eq '.R') {"Rscript `"$relative`""} else {"python `"$relative`""}
    $config = for($i=0;$i -lt $sourceLines.Count;$i++) {
       $line=$sourceLines[$i].Trim()
       if($line -match 'add_argument\(' -or $line -match '^(ND2|CSV|SPLIT|OUT|CACHE|MODELS|SEED|ALPHAS|IMAGE_SIZE|VIEWS|EXPECTED|root|out|src|dest|orig|sup|pal|files|conditions|media|titles|here|INPUT|OUTPUT|CHANNEL|THRESHOLD|RADIUS)\s*(=|<-)') {
          "- Line $($i+1): ``$($line.Replace('`',''))``"
       }
    }
    $deps = @($sourceLines | Where-Object {$_ -match '(^\s*(from|import) |library\(|require\()'} | Select-Object -Unique)
    $body = @(
       "# $($f.Name)", '', $purpose, '',
       '## Run', '', 'Run from a working copy with the original project layout, with its root as the current directory. The source archive starts at `scripts/`; change into that directory first. Supply the original input files required by the script before execution. Final publication CSVs are provided separately in `data/` and do not silently replace differently shaped historical inputs.', '',
       '```text', $command, '```', '',
       'For the neural-network scripts, follow the dedicated `neural_network/README.md` instead; training requires an action flag and prediction requires an image and checkpoint. Other Python command-line options are listed below directly from the parser. Most R scripts use source-level settings and do not accept positional data-file arguments.', '',
       '## Configuration and parameters', '',
       "See the [$family parameter guide](PARAMETERS.md) in this directory for scientific definitions, units and defaults. The following are the actual source configuration/parser declarations, with line numbers for editing paths and options:", '',
       $(if($config){$config}else{'No dedicated command-line/configuration block was detected. Input paths and analysis constants are specified in the source; consult the family guide and the input/output calls before running.'}), '',
       '`root`/`here` locate the experiment directory; `src`/`orig`/`sup` locate input collections; `out`/`dest` control output locations; `pal` controls colour mapping; `files`/`conditions`/`media` specify the experiment or plotting groups. Plot dimensions are in inches and PNG resolution is in dpi. Changing a display setting does not change the biological observation unit.', '',
       '## Dependencies', '', 'Imports used by this file (standard-library modules need no separate installation):', '', '```text', $deps, '```', '',
       '## Inputs, outputs and execution status', '',
       'Input filenames and output destinations are explicit in the archived source. Raw instrument acquisitions, original photographs and intermediate source bundles are not automatically included with this script archive. Create the expected input layout or edit a working copy of the paths before a raw-data rerun. Existing outputs can be replaced when rerunning. Manuscript integration utilities also edit LaTeX files: use a separate working copy.', '',
       'This file is archived from the thesis workspace; its inclusion does not mean every historical branch was used for a final figure. Consult `figure_data_index.csv` and `data_catalog.csv` for the selected numerical data. Archive completeness and documentation are checked separately from executing an entire historical pipeline.', ''
    )
    Set-Content -LiteralPath ($target+'.README.md') -Value $body -Encoding utf8
    Copy-Item -LiteralPath (Join-Path $publishPath ('parameters_'+$family+'.md')) -Destination (Join-Path (Split-Path $target) 'PARAMETERS.md') -Force
    [pscustomobject]@{script=('scripts/'+$relative);purpose=$purpose;parameter_family=$family;readme=('scripts/'+$relative+'.README.md');sha256=(Get-FileHash -LiteralPath $f.FullName -Algorithm SHA256).Hash.ToLowerInvariant()}
}
$index | Export-Csv (Join-Path $publishPath 'script_index.csv') -NoTypeInformation -Encoding utf8
$nnSource='analysis/microfluidics/source/original/04_CNN_Zellzaehlung_Final/Skripte_und_Kammersplit'
foreach($n in @('dicty_finetune.py','PREDICT_EINZELBILD.py','kammer_split_fix.csv')) { Copy-Item -LiteralPath (Join-Path $nnSource $n) -Destination (Join-Path $publishPath ('neural_network/'+$n)) -Force }
New-Item -ItemType Directory -Path (Join-Path $publishPath 'neural_network/training_inputs') -Force | Out-Null
Copy-Item -LiteralPath 'analysis/microfluidics/source/original/01_Rohdaten/20260519_Silica_PET/manuelle_zaehlungen_results.csv' -Destination (Join-Path $publishPath 'neural_network/training_inputs/results.csv') -Force
$hash = (Get-FileHash (Join-Path $publishPath 'neural_network/training_inputs/results.csv') -Algorithm SHA256).Hash.ToLowerInvariant()
if($hash -ne '23ab5590d1cd984851380f91c23fa72b7ebe6c41c8c5e4656609e3bed3e18b6a') { throw "Training label hash differs from original training input: $hash" }
Write-Output "Copied and documented $($index.Count) scripts. Training input hash matches."
