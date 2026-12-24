@echo off
setlocal
cd /d "%~dp0"
if not defined SANC_VCVARS set "SANC_VCVARS=C:\Program Files (x86)\Microsoft Visual Studio\2022\BuildTools\VC\Auxiliary\Build\vcvars64.bat"
call "%SANC_VCVARS%" >nul
cl /nologo /std:c++17 /O2 /fp:precise /EHsc /LD solver.cpp /Fesolver.dll
