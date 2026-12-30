@echo off
setlocal
for %%I in ("%~dp0..\openseespy") do set "OPENSEESPY=%%~fI"
set "SOURCE=%OPENSEESPY%\_src\OpenSees-3.8.0\SRC\material\nD"
set "WORK=%~dp0build\fortran"
set "PYTHON=%OPENSEESPY%\.venv-build\Scripts\python.exe"
call "C:\Program Files\Microsoft Visual Studio\2022\Community\VC\Auxiliary\Build\vcvars64.bat" >nul
if errorlevel 1 exit /b 1
call "C:\Program Files (x86)\Intel\oneAPI\setvars.bat" intel64 >nul
if errorlevel 1 exit /b 1
if not exist "%WORK%" mkdir "%WORK%"
pushd "%WORK%"
ifort /nologo /O2 /I"%SOURCE%" /exe:cdp_reference.exe "%~dp0validation\fortran_driver.f90" "%SOURCE%\psumat_cdp.f" "%SOURCE%\cdp_DCM.f"
if errorlevel 1 goto :failure
popd
"%PYTHON%" "%~dp0validation\fortran_reference.py" --executable "%WORK%\cdp_reference.exe" --output "%~dp0build\fortran_smoke.json" %*
if errorlevel 1 exit /b 1
exit /b 0
:failure
popd
exit /b 1
