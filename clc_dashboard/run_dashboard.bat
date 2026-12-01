@echo off
cd /d "%~dp0"

rem --- Python: use the conda env "UoW" if it exists, otherwise the shared Anaconda install. ---
rem --- Either one needs h5py + flask + plotly. ---
set "PY=%USERPROFILE%\miniconda3\envs\UoW\python.exe"
if not exist "%PY%" set "PY=%ProgramData%\Anaconda3\python.exe"
if not exist "%PY%" (
    echo ERROR: no Python found. Looked for the conda env "UoW" in your user folder
    echo and for Anaconda at %PY%
    pause
    exit /b 1
)

rem --- Results folder: CLC_RUNS_DIR if already set, else ..\Runs if it exists, else Desktop\Results. ---
if not defined CLC_RUNS_DIR if not exist "..\Runs\" set "CLC_RUNS_DIR=%USERPROFILE%\Desktop\Results"

echo Starting the CLC dashboard...
echo It opens in the browser by itself when ready: http://localhost:5050
echo Keep this window open while you use it. Ctrl+C or close the window to stop it.
echo.
"%PY%" app.py --open
if errorlevel 1 pause
