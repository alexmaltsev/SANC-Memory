@echo off
setlocal
cd /d "%~dp0"
if not exist build mkdir build
set "TEMP=%CD%\build"
set "TMP=%TEMP%"
python -B make_reference.py
if errorlevel 1 exit /b 1
if not defined SANC_VCVARS set "SANC_VCVARS=C:\Program Files (x86)\Microsoft Visual Studio\2022\BuildTools\VC\Auxiliary\Build\vcvars64.bat"
call "%SANC_VCVARS%" >nul
if errorlevel 1 exit /b 1
cl /nologo /O2 /fp:precise /EHsc /LD build\check_min.cpp /Fobuild\check_min.obj /Febuild\minref.dll
if errorlevel 1 exit /b 1
