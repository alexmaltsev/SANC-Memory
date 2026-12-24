@echo off
setlocal
cd /d "%~dp0"
if not exist build mkdir build
set "TEMP=%CD%\build"
set "TMP=%TEMP%"
if not defined SANC_VCVARS set "SANC_VCVARS=C:\Program Files (x86)\Microsoft Visual Studio\2022\BuildTools\VC\Auxiliary\Build\vcvars64.bat"
call "%SANC_VCVARS%" >nul
if errorlevel 1 exit /b 1
cl /nologo /std:c++17 /O2 /fp:precise /EHsc one_cell.cpp /Fobuild\one_cell.obj /Febuild\one_cell.exe
if errorlevel 1 exit /b 1
