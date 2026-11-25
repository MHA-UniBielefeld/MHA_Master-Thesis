@echo off
setlocal

REM ============================================================
REM Windows wrapper for overnight Fiji + R particle analysis
REM ============================================================

cd /d "%~dp0"

echo Starting overnight particle analysis...
echo Script folder: %CD%
echo.

powershell -NoProfile -ExecutionPolicy Bypass -File "%~dp0run_overnight_analysis.ps1" %*

echo.
echo Script finished.
pause
