@echo off
setlocal
cd /d "%~dp0"
if not exist build mkdir build
set "TEMP=%CD%\build"
set "TMP=%TEMP%"
python -B cell_model.py
if errorlevel 1 exit /b 1
if not defined SANC_VCVARS set "SANC_VCVARS=C:\Program Files (x86)\Microsoft Visual Studio\2022\BuildTools\VC\Auxiliary\Build\vcvars64.bat"
call "%SANC_VCVARS%" >nul
if errorlevel 1 exit /b 1
if not defined SANC_ARCH set "SANC_ARCH=sm_86"
nvcc -O3 -std=c++17 -arch=%SANC_ARCH% --fmad=false -allow-unsupported-compiler -D_ALLOW_COMPILER_AND_STL_VERSION_MISMATCH -Xcompiler "/wd4819 /wd4244 /wd4267" -Xptxas=-v cells.cu -o build\cells.exe
if errorlevel 1 exit /b 1
