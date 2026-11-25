param(
    [string]$ND2File = "",
    [string]$FijiExe = "",
    [string]$RscriptExe = "",
    [int]$FirstSeries = 1,
    [int]$LastSeries = 0
)

# ============================================================
# Overnight Fiji + R particle analysis for Windows PowerShell
# ============================================================
#
# Expected folder layout:
#
# parent_folder\
#   Silica+PET_3h.nd2
#   overnight_particle_analysis_windows\
#     run_overnight_analysis.ps1
#     run_overnight_analysis.bat
#     count_particles_strict_area.groovy
#     analyze_particles_with_area.R
#
# Start from PowerShell inside this script folder:
#
#   powershell -ExecutionPolicy Bypass -File .\run_overnight_analysis.ps1
#
# Or specify the ND2 explicitly:
#
#   powershell -ExecutionPolicy Bypass -File .\run_overnight_analysis.ps1 -ND2File "..\Silica+PET_3h.nd2"
#
# Or use the BAT wrapper:
#
#   run_overnight_analysis.bat
#
# ============================================================

$ErrorActionPreference = "Stop"

function Write-Info {
    param([string]$Message)
    $stamp = Get-Date -Format "yyyy-MM-dd HH:mm:ss"
    Write-Host "[$stamp] $Message"
}

function Fail {
    param([string]$Message)
    Write-Host ""
    Write-Host "ERROR: $Message" -ForegroundColor Red
    exit 1
}

function Resolve-FullPath {
    param([string]$PathString)
    try {
        return (Resolve-Path -LiteralPath $PathString).Path
    } catch {
        return [System.IO.Path]::GetFullPath($PathString)
    }
}

function Find-ND2 {
    param(
        [string]$GivenND2,
        [string]$ScriptDir,
        [string]$ParentDir
    )

    if (-not [string]::IsNullOrWhiteSpace($GivenND2)) {
        $candidates = @(
            $GivenND2,
            (Join-Path $ScriptDir $GivenND2),
            (Join-Path $ParentDir $GivenND2)
        )

        foreach ($c in $candidates) {
            if (Test-Path -LiteralPath $c -PathType Leaf) {
                return (Resolve-FullPath $c)
            }
        }

        Fail "ND2File was set but not found: $GivenND2"
    }

    $nd2s = Get-ChildItem -LiteralPath $ParentDir -File |
        Where-Object { $_.Extension -match "^\.(nd2|ND2)$" } |
        Sort-Object Name

    if ($nd2s.Count -eq 0) {
        Fail "No .nd2 file found in parent folder: $ParentDir"
    }

    if ($nd2s.Count -gt 1) {
        Write-Host "Found multiple .nd2 files in parent folder:"
        foreach ($f in $nd2s) {
            Write-Host "  $($f.FullName)"
        }
        Fail "Please specify one explicitly, e.g. powershell -ExecutionPolicy Bypass -File .\run_overnight_analysis.ps1 -ND2File '..\Silica+PET_3h.nd2'"
    }

    return $nd2s[0].FullName
}

function Find-Fiji {
    param([string]$GivenFiji)

    if (-not [string]::IsNullOrWhiteSpace($GivenFiji)) {
        if (Test-Path -LiteralPath $GivenFiji -PathType Leaf) {
            return (Resolve-FullPath $GivenFiji)
        }
        Fail "Fiji executable not found: $GivenFiji"
    }

    $candidates = @(
        "F:\Program Files\Fiji\fiji-windows-x64.exe",
        "F:\Program Files\Fiji\ImageJ-win64.exe",
        "F:\Program Files\Fiji\Fiji.app\ImageJ-win64.exe",
        "C:\Program Files\Fiji\fiji-windows-x64.exe",
        "C:\Program Files\Fiji\ImageJ-win64.exe",
        "C:\Program Files\Fiji\Fiji.app\ImageJ-win64.exe",
        "$env:USERPROFILE\Fiji.app\ImageJ-win64.exe",
        "$env:USERPROFILE\Fiji\fiji-windows-x64.exe"
    )

    foreach ($c in $candidates) {
        if (Test-Path -LiteralPath $c -PathType Leaf) {
            return (Resolve-FullPath $c)
        }
    }

    $cmd = Get-Command "fiji-windows-x64.exe" -ErrorAction SilentlyContinue
    if ($cmd) { return $cmd.Source }

    $cmd = Get-Command "ImageJ-win64.exe" -ErrorAction SilentlyContinue
    if ($cmd) { return $cmd.Source }

    Fail "Could not find Fiji. Use -FijiExe 'F:\Program Files\Fiji\fiji-windows-x64.exe'"
}

function Find-Rscript {
    param([string]$GivenRscript)

    if (-not [string]::IsNullOrWhiteSpace($GivenRscript)) {
        if (Test-Path -LiteralPath $GivenRscript -PathType Leaf) {
            return (Resolve-FullPath $GivenRscript)
        }
        Fail "Rscript executable not found: $GivenRscript"
    }

    $cmd = Get-Command "Rscript.exe" -ErrorAction SilentlyContinue
    if ($cmd) { return $cmd.Source }

    $candidateRoots = @(
        "C:\Program Files\R",
        "C:\Program Files (x86)\R"
    )

    foreach ($root in $candidateRoots) {
        if (Test-Path -LiteralPath $root -PathType Container) {
            $hits = Get-ChildItem -LiteralPath $root -Recurse -Filter "Rscript.exe" -ErrorAction SilentlyContinue |
                Sort-Object FullName -Descending
            if ($hits.Count -gt 0) {
                return $hits[0].FullName
            }
        }
    }

    Fail "Could not find Rscript.exe. Add R to PATH or use -RscriptExe 'C:\Program Files\R\R-4.x.x\bin\Rscript.exe'"
}

# ------------------------------------------------------------
# Script location and files
# ------------------------------------------------------------

$ScriptDir = Split-Path -Parent $MyInvocation.MyCommand.Path
$ParentDir = Split-Path -Parent $ScriptDir

$GroovyScript = Join-Path $ScriptDir "count_particles_strict_area.groovy"
$RScript = Join-Path $ScriptDir "analyze_particles_with_area.R"

if (-not (Test-Path -LiteralPath $GroovyScript -PathType Leaf)) {
    Fail "Missing Groovy script: $GroovyScript"
}
if (-not (Test-Path -LiteralPath $RScript -PathType Leaf)) {
    Fail "Missing R script: $RScript"
}

$ND2Path = Find-ND2 -GivenND2 $ND2File -ScriptDir $ScriptDir -ParentDir $ParentDir
$FijiPath = Find-Fiji -GivenFiji $FijiExe
$RscriptPath = Find-Rscript -GivenRscript $RscriptExe

$RunId = Get-Date -Format "yyyyMMdd_HHmmss"
$OutDir = Join-Path $ParentDir "Fiji_results_strict_area_$RunId"
New-Item -ItemType Directory -Path $OutDir -Force | Out-Null

$FijiLog = Join-Path $OutDir "fiji_stdout.log"
$FijiErr = Join-Path $OutDir "fiji_stderr.log"
$RLog = Join-Path $OutDir "r_stdout.log"
$RErr = Join-Path $OutDir "r_stderr.log"
$Sentinel = Join-Path $OutDir "RUN_FINISHED.ok"
$Failed = Join-Path $OutDir "RUN_FAILED.err"
$AllDone = Join-Path $OutDir "ALL_DONE.ok"

# ------------------------------------------------------------
# Fiji parameters
# ------------------------------------------------------------

$FluoChannel = 2
$ZSlice = 1

$RollingBall = "50"
$MedianRadius = "1"

# Stricter size filter for 1 µm particles
$MinSizeUm2 = "0.5"
$MaxSizeUm2 = "20"

$ThresholdMethod = "Otsu"
$ThresholdMode = "manual"
$ManualThreshold = "25"
$UseWatershed = "true"

$QcEvery = 20
$QcBelow = "1"
$QcAbove = "500"
$SaveTriggeredRaw = "true"
$SaveProcessedQC = "true"

$MaxWaitHours = 72

# ------------------------------------------------------------
# Preflight report
# ------------------------------------------------------------

Write-Info "Starting overnight particle analysis"
Write-Info "Script folder: $ScriptDir"
Write-Info "Parent folder: $ParentDir"
Write-Info "ND2: $ND2Path"
Write-Info "Fiji: $FijiPath"
Write-Info "Rscript: $RscriptPath"
Write-Info "Output: $OutDir"

$RunInfo = Join-Path $OutDir "run_info.txt"
@"
Run started: $(Get-Date)
Script folder: $ScriptDir
Parent folder: $ParentDir
ND2 file: $ND2Path
Fiji executable: $FijiPath
Rscript: $RscriptPath
Groovy script: $GroovyScript
R script: $RScript
Output folder: $OutDir

Fiji parameters:
firstSeries=$FirstSeries
lastSeries=$LastSeries
fluoChannel=$FluoChannel
zSlice=$ZSlice
rollingBallText=$RollingBall
medianRadiusText=$MedianRadius
minSizeUm2Text=$MinSizeUm2
maxSizeUm2Text=$MaxSizeUm2
thresholdMethod=$ThresholdMethod
thresholdMode=$ThresholdMode
manualThresholdText=$ManualThreshold
useWatershed=$UseWatershed
qcEvery=$QcEvery
qcBelowText=$QcBelow
qcAboveText=$QcAbove
saveTriggeredRaw=$SaveTriggeredRaw
saveProcessedQC=$SaveProcessedQC
"@ | Set-Content -LiteralPath $RunInfo -Encoding UTF8

# Use quoted strings in the SciJava parameter list.
$Params = "nd2File='$ND2Path',outDir='$OutDir',firstSeries=$FirstSeries,lastSeries=$LastSeries,fluoChannel=$FluoChannel,zSlice=$ZSlice,rollingBallText='$RollingBall',medianRadiusText='$MedianRadius',minSizeUm2Text='$MinSizeUm2',maxSizeUm2Text='$MaxSizeUm2',thresholdMethod='$ThresholdMethod',thresholdMode='$ThresholdMode',manualThresholdText='$ManualThreshold',useWatershed=$UseWatershed,qcEvery=$QcEvery,qcBelowText='$QcBelow',qcAboveText='$QcAbove',saveTriggeredRaw=$SaveTriggeredRaw,saveProcessedQC=$SaveProcessedQC,exitWhenDone=true"

# ------------------------------------------------------------
# Run Fiji
# ------------------------------------------------------------

Write-Info "Launching Fiji counting step"
Write-Info "Fiji stdout log: $FijiLog"
Write-Info "Fiji stderr log: $FijiErr"

$FijiArgs = @(
    "--headless",
    "--run",
    "`"$GroovyScript`"",
    "`"$Params`""
)

try {
    $FijiProcess = Start-Process -FilePath $FijiPath `
        -ArgumentList $FijiArgs `
        -RedirectStandardOutput $FijiLog `
        -RedirectStandardError $FijiErr `
        -PassThru
} catch {
    Fail "Could not launch Fiji: $($_.Exception.Message)"
}

Write-Info "Fiji launcher PID: $($FijiProcess.Id)"
Write-Info "Waiting for Fiji sentinel: $Sentinel"

$MaxWaitSeconds = $MaxWaitHours * 3600
$Stopwatch = [System.Diagnostics.Stopwatch]::StartNew()

while (-not (Test-Path -LiteralPath $Sentinel)) {
    if (Test-Path -LiteralPath $Failed) {
        Write-Host ""
        Write-Host "Fiji reported failure. Last stderr lines:"
        if (Test-Path -LiteralPath $FijiErr) { Get-Content -LiteralPath $FijiErr -Tail 80 }
        Write-Host "Last stdout lines:"
        if (Test-Path -LiteralPath $FijiLog) { Get-Content -LiteralPath $FijiLog -Tail 80 }
        Fail "Fiji failed. See logs in $OutDir"
    }

    if ($Stopwatch.Elapsed.TotalSeconds -ge $MaxWaitSeconds) {
        Write-Host ""
        Write-Host "Timeout waiting for Fiji. Last stdout lines:"
        if (Test-Path -LiteralPath $FijiLog) { Get-Content -LiteralPath $FijiLog -Tail 80 }
        Fail "Timed out after $MaxWaitHours hours waiting for Fiji."
    }

    $elapsedMin = [int]$Stopwatch.Elapsed.TotalMinutes
    if (($elapsedMin % 5) -eq 0 -and ($Stopwatch.Elapsed.Seconds -lt 35)) {
        Write-Info "Still running... waited $elapsedMin min"
        if (Test-Path -LiteralPath $FijiLog) {
            Get-Content -LiteralPath $FijiLog -Tail 5
        }
    }

    Start-Sleep -Seconds 30
}

Write-Info "Fiji sentinel found."

# Give Fiji a moment to exit cleanly. Then stop launcher if it is still alive.
Start-Sleep -Seconds 10
try {
    $FijiProcess.Refresh()
    if (-not $FijiProcess.HasExited) {
        Write-Info "Fiji process still running after sentinel; stopping launcher PID $($FijiProcess.Id)"
        Stop-Process -Id $FijiProcess.Id -Force -ErrorAction SilentlyContinue
    }
} catch {
    # Launcher may already be gone; fine.
}

$MasterCsv = Join-Path $OutDir ("fiji_particle_counts_series_{0}_to_end.csv" -f $FirstSeries)
if (-not (Test-Path -LiteralPath $MasterCsv -PathType Leaf)) {
    $csvs = Get-ChildItem -LiteralPath $OutDir -File -Filter "fiji_particle_counts_series_*.csv" | Sort-Object Name
    if ($csvs.Count -gt 0) {
        $MasterCsv = $csvs[0].FullName
    }
}

if (-not (Test-Path -LiteralPath $MasterCsv -PathType Leaf)) {
    Fail "Fiji finished but no master CSV was found in $OutDir"
}

Write-Info "Counting complete."
Write-Info "Master CSV: $MasterCsv"

# ------------------------------------------------------------
# Run R
# ------------------------------------------------------------

$PlotDir = Join-Path $OutDir "R_plots"
New-Item -ItemType Directory -Path $PlotDir -Force | Out-Null

Write-Info "Launching R analysis"
Write-Info "R stdout log: $RLog"
Write-Info "R stderr log: $RErr"

$RArgs = @(
    "`"$RScript`"",
    "`"$MasterCsv`"",
    "`"$PlotDir`""
)

try {
    $RProcess = Start-Process -FilePath $RscriptPath `
        -ArgumentList $RArgs `
        -RedirectStandardOutput $RLog `
        -RedirectStandardError $RErr `
        -Wait `
        -PassThru
} catch {
    Fail "Could not launch Rscript: $($_.Exception.Message)"
}

if ($RProcess.ExitCode -ne 0) {
    Write-Host ""
    Write-Host "R analysis failed. Last stderr lines:"
    if (Test-Path -LiteralPath $RErr) { Get-Content -LiteralPath $RErr -Tail 80 }
    Write-Host "Last stdout lines:"
    if (Test-Path -LiteralPath $RLog) { Get-Content -LiteralPath $RLog -Tail 80 }
    Fail "R failed. See logs in $OutDir"
}

"Finished at $(Get-Date)" | Set-Content -LiteralPath $AllDone -Encoding UTF8

Write-Host ""
Write-Host "============================================================"
Write-Host "ALL DONE" -ForegroundColor Green
Write-Host "Results folder: $OutDir"
Write-Host "Plots folder:   $PlotDir"
Write-Host "Logs:"
Write-Host "  $FijiLog"
Write-Host "  $FijiErr"
Write-Host "  $RLog"
Write-Host "  $RErr"
Write-Host "============================================================"
