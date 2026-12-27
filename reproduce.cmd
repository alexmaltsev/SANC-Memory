@echo off
setlocal
cd /d "%~dp0"
set "PYTHONPATH="
set "PYTHONHOME="
set "PYTHONUTF8=1"
if not exist ".venv-reproduce\Scripts\python.exe" (
    py -3.12 -m venv .venv-reproduce
    if errorlevel 1 exit /b 1
)
set "PATH=%CD%\.venv-reproduce\Scripts;%PATH%"
python -m pip install --disable-pip-version-check -q -r simulations\requirements.txt -r simulations\requirements-render.txt
if errorlevel 1 exit /b 1
python -B reproduce.py %*
exit /b %errorlevel%
