@echo off
setlocal enableextensions
cd /d "%~dp0"
title Dicty Nachtlauf v2 - DICHTE-SPLIT - FULL RESOLUTION - GPU
set "PYDIR=%~dp0.venv_dicty_nacht"
set "PYEXE=%PYDIR%\Scripts\python.exe"
set "PKGOK=%PYDIR%\install_ok.txt"
echo ===============================================================
echo Dicty Mikrofluidik - 1000 Originalbilder - RTX GPU
 echo ===============================================================
echo.
if not exist "%PYEXE%" (
  echo Erstelle separate Python-Umgebung. Python 3.12 bevorzugt.
  py -3.12 -m venv "%PYDIR%" 2>nul
  if errorlevel 1 (
    py -3.11 -m venv "%PYDIR%" 2>nul
    if errorlevel 1 (
      py -3.13 -m venv "%PYDIR%" 2>nul
      if errorlevel 1 (
        echo FEHLER: Keine passende Python-Version gefunden. Python 3.12 installieren.
        pause
        exit /b 1
      )
    )
  )
)
if not exist "%PKGOK%" (
  echo Installiere einmalig PyTorch CUDA und Analysepakete. INTERNET ERFORDERLICH.
  "%PYEXE%" -m pip install --upgrade pip
  if errorlevel 1 goto SETUPFAIL
  "%PYEXE%" -m pip install torch==2.11.0 torchvision==0.26.0 --index-url https://download.pytorch.org/whl/cu126
  if errorlevel 1 goto SETUPFAIL
  "%PYEXE%" -m pip install "cellpose==4.2.1.1" "nd2>=0.10,<1" "dask[array]" "numpy>=1.26,<3" "pandas>=2.2,<3" "opencv-python-headless>=4.9,<5" "scikit-learn>=1.5,<2" "matplotlib>=3.8,<4" "pillow>=10,<13" "psutil>=5.9,<8" "joblib>=1.3,<2"
  if errorlevel 1 goto SETUPFAIL
  echo Installation erfolgreich.>"%PKGOK%"
)
echo.
echo Installierte Umgebung: "%PYEXE%"
echo Vorabtest startet. Vor dem eigentlichen Nachtlauf folgt eine ENTER-Abfrage.
echo.
"%PYEXE%" -u "%~dp0dicty_nachtlauf.py"
set ERR=%ERRORLEVEL%
echo.
if not "%ERR%"=="0" (
  echo NACHTLAUF NICHT VOLLSTAENDIG, CODE %ERR%. Details im Ausgabeordner.
) else (
  echo 1000/1000 Bilder verarbeitet. Ergebnisse im Ausgabeordner.
)
pause
exit /b %ERR%
:SETUPFAIL
echo.
echo INSTALLATIONSFEHLER: Lauf wurde nicht gestartet. Keine Bildverarbeitung erfolgt.
pause
exit /b 1
