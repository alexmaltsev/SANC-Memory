@echo off
setlocal
cd /d "%~dp0"
if not exist build mkdir build
set "TEMP=%CD%\build"
set "TMP=%TEMP%"
python -B generate_generic.py
if errorlevel 1 exit /b 1
if not defined SANC_VCVARS set "SANC_VCVARS=C:\Program Files (x86)\Microsoft Visual Studio\2022\BuildTools\VC\Auxiliary\Build\vcvars64.bat"
call "%SANC_VCVARS%" >nul
if errorlevel 1 exit /b 1
cl /nologo /O2 /fp:precise /EHsc /LD build\generic_cell.cpp /Fobuild\generic_cell.obj /Febuild\generic_check.dll
if errorlevel 1 exit /b 1
