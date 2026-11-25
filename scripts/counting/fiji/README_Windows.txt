# Windows overnight particle analysis

## Folder layout

Place this folder next to your ND2 file:

20260519\
  Silica+PET_3h.nd2
  overnight_particle_analysis_windows\
    run_overnight_analysis.ps1
    run_overnight_analysis.bat
    count_particles_strict_area.groovy
    analyze_particles_with_area.R

## Easiest start

Double-click:

  run_overnight_analysis.bat

or open PowerShell in this folder and run:

  powershell -ExecutionPolicy Bypass -File .\run_overnight_analysis.ps1

## If there is more than one ND2 in the parent folder

Use:

  powershell -ExecutionPolicy Bypass -File .\run_overnight_analysis.ps1 -ND2File "..\Silica+PET_3h.nd2"

## If Fiji is not found

Use:

  powershell -ExecutionPolicy Bypass -File .\run_overnight_analysis.ps1 -FijiExe "F:\Program Files\Fiji\fiji-windows-x64.exe"

## If Rscript is not found

Use:

  powershell -ExecutionPolicy Bypass -File .\run_overnight_analysis.ps1 -RscriptExe "C:\Program Files\R\R-4.4.1\bin\Rscript.exe"

## What it does

1. Checks that the ND2, Fiji, Groovy script, R script, and Rscript exist.
2. Runs Fiji in one process across all series.
3. Uses stricter particle size filtering:
   minSize = 0.5 µm²
   maxSize = 20 µm²
   manual threshold = 25
   watershed = true
4. Saves both particle counts and white mask area.
5. After Fiji is finished, automatically starts the R analysis.
6. Produces plots for:
   - particle count absolute
   - particle count fold change
   - white mask area absolute
   - white mask area fold change
   each for 4 groups and for Silica vs PET.

## Output

A timestamped folder will be created in the parent folder, e.g.:

  Fiji_results_strict_area_20260622_235900\

Important files:

  fiji_particle_counts_series_1_to_end.csv
  R_plots\
  fiji_stdout.log
  fiji_stderr.log
  r_stdout.log
  r_stderr.log
  RUN_FINISHED.ok
  ALL_DONE.ok

If ALL_DONE.ok exists, Fiji and R both completed.
