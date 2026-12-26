@echo off
setlocal
cd /d "%~dp0.." || exit /b 1
set "mode=Release"
if /I "%~1"=="debug" set "mode=Debug"

rem A preconfigured oneAPI prompt also works. Otherwise discover the VS tools.
where cl.exe >nul 2>&1
if errorlevel 1 call :visualstudio
if errorlevel 1 exit /b 1
where ifx.exe >nul 2>&1
if errorlevel 1 call "%ProgramFiles(x86)%\Intel\oneAPI\compiler\latest\env\vars.bat"
if errorlevel 1 exit /b 1
cmake -S src -B build\%mode% -G "NMake Makefiles" -DCMAKE_Fortran_COMPILER=ifx -DCMAKE_BUILD_TYPE=%mode% || exit /b 1
cmake --build build\%mode% || exit /b 1
ctest --test-dir build\%mode% --output-on-failure
exit /b %ERRORLEVEL%

:visualstudio
set "vcvars="
for /f "usebackq delims=" %%V in (`"%ProgramFiles(x86)%\Microsoft Visual Studio\Installer\vswhere.exe" -latest -products * -requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64 -find VC\Auxiliary\Build\vcvars64.bat`) do set "vcvars=%%V"
if not defined vcvars (
  echo Visual Studio x64 C++ build tools not found.
  exit /b 1
)
call "%vcvars%"
exit /b %ERRORLEVEL%
