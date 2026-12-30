@echo off
setlocal
for %%I in ("%~dp0..\openseespy") do set "OPENSEESPY=%%~fI"
set "INCLUDE=%OPENSEESPY%\_src\OpenSees-3.8.0\SRC\material\nD"
set "WORK=%~dp0build\fortran"
for %%I in ("%~dp0..") do set "ROOT=%%~fI"
call "C:\Program Files\Microsoft Visual Studio\2022\Community\VC\Auxiliary\Build\vcvars64.bat" >nul
if errorlevel 1 exit /b 1
call "C:\Program Files (x86)\Intel\oneAPI\setvars.bat" intel64 >nul
if errorlevel 1 exit /b 1
if not exist "%WORK%" mkdir "%WORK%"
pushd "%WORK%"
ifort /nologo /O2 /I"%INCLUDE%" /exe:qdlib_reference.exe "%~dp0validation\qdlib_driver.f90" "%ROOT%\qdlib.for"
if errorlevel 1 goto :failure
popd
exit /b 0
:failure
popd
exit /b 1
