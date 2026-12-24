@echo off
setlocal
cd /d "%~dp0"
call build_cells.cmd
if errorlevel 1 exit /b 1
python -B cell_batch.py minimal minus3 full
if errorlevel 1 exit /b 1
python -B screen_analysis.py minimal minus3 full
if errorlevel 1 exit /b 1
python -B compare_models.py
if errorlevel 1 exit /b 1
python -B controls.py
if errorlevel 1 exit /b 1
python -B additional_controls.py full minus3
if errorlevel 1 exit /b 1
python -B extract_one.py
if errorlevel 1 exit /b 1
python -B robustness.py
if errorlevel 1 exit /b 1
python -B thresholds.py
if errorlevel 1 exit /b 1
