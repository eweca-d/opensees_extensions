@echo off
setlocal
for %%I in ("%~dp0..\openseespy") do set "OPENSEESPY=%%~fI"
set "OPENSEES_SRC=%OPENSEESPY%\_src\OpenSees-3.8.0"
set "BUILD_ROOT=%~dp0build\opensees"
set "BUILD_DIR=%BUILD_ROOT%\build\Release"
set "INSTALL_DIR=%~dp0build\openseespy"
set "CONAN_HOME=%OPENSEESPY%\_conan_home"
set "CONAN=%OPENSEESPY%\.venv-build\Scripts\conan.exe"
set "PYTHON=%OPENSEESPY%\.venv-build\Scripts\python.exe"
set "CMAKE=C:\Program Files\Microsoft Visual Studio\2022\Community\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe"
call "C:\Program Files\Microsoft Visual Studio\2022\Community\VC\Auxiliary\Build\vcvars64.bat" >nul
if errorlevel 1 exit /b 1
call "C:\Program Files (x86)\Intel\oneAPI\setvars.bat" intel64 >nul
if errorlevel 1 exit /b 1
set "PATH=%OPENSEESPY%\.venv-build\Scripts;C:\Program Files\Microsoft Visual Studio\2022\Community\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin;%PATH%"
set "VSCMD_ARG_VCVARS_VER=14.44"
"%PYTHON%" "%~dp0tools\integrate_opensees.py" --opensees "%OPENSEES_SRC%"
if errorlevel 1 exit /b 1
"%CONAN%" install "%OPENSEES_SRC%" --output-folder="%BUILD_ROOT%" -s arch=x86_64 -s build_type=Release -s compiler.version=194 -s compiler.cppstd=17 -s compiler.runtime=static -c tools.microsoft.msbuild:vs_version=17 -c "tools.microsoft.msbuild:installation_path=C:\Program Files\Microsoft Visual Studio\2022\Community" -c tools.cmake.cmaketoolchain:generator=Ninja --build=missing
if errorlevel 1 exit /b 1
"%CMAKE%" -S "%OPENSEES_SRC%" -B "%BUILD_DIR%" -G Ninja -DCMAKE_TOOLCHAIN_FILE="%BUILD_DIR%\generators\conan_toolchain.cmake" -DCMAKE_BUILD_TYPE=Release -DOPS_FINAL_TARGET=OpenSeesPy -DPython_EXECUTABLE="%PYTHON%" -DPython3_EXECUTABLE="%PYTHON%" -DPython3_LIBRARY=C:/Users/DQM2021/AppData/Roaming/uv/python/cpython-3.12-windows-x86_64-none/libs/python312.lib -DPython3_INCLUDE_DIR=C:/Users/DQM2021/AppData/Roaming/uv/python/cpython-3.12-windows-x86_64-none/include -DPython_LIBRARIES=C:/Users/DQM2021/AppData/Roaming/uv/python/cpython-3.12-windows-x86_64-none/libs/python312.lib -DPython_INCLUDE_DIRS=C:/Users/DQM2021/AppData/Roaming/uv/python/cpython-3.12-windows-x86_64-none/include -DCMAKE_Fortran_COMPILER="C:/Program Files (x86)/Intel/oneAPI/compiler/2022.2.0/windows/bin/intel64/ifort.exe" -DBLA_STATIC=ON -DMKL_LINK=static -DMKL_INTERFACE_FULL=intel_lp64 -DCMAKE_NINJA_FORCE_RESPONSE_FILE=ON -DCMAKE_C_USE_RESPONSE_FILE_FOR_OBJECTS=ON -DCMAKE_CXX_USE_RESPONSE_FILE_FOR_OBJECTS=ON -DCMAKE_INSTALL_PREFIX="%INSTALL_DIR%"
if errorlevel 1 exit /b 1
"%CMAKE%" --build "%BUILD_DIR%" --target OpenSeesPy --config Release --parallel 16
if errorlevel 1 exit /b 1
"%CMAKE%" --install "%BUILD_DIR%" --prefix "%INSTALL_DIR%"
if errorlevel 1 exit /b 1
if not exist "%INSTALL_DIR%\openseespywin" mkdir "%INSTALL_DIR%\openseespywin"
powershell.exe -NoProfile -Command "$ErrorActionPreference = 'Stop'; Copy-Item -LiteralPath '%BUILD_DIR%\OpenSeesPy.dll' -Destination '%INSTALL_DIR%\openseespywin\opensees.pyd' -Force; Copy-Item -LiteralPath 'C:\Program Files (x86)\Intel\oneAPI\compiler\2022.2.0\windows\redist\intel64_win\compiler\libmmd.dll' -Destination '%INSTALL_DIR%\openseespywin\libmmd.dll' -Force"
if errorlevel 1 exit /b 1
endlocal
