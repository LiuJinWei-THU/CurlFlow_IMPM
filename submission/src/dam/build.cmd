@echo off
setlocal
where cl.exe >nul 2>&1
if errorlevel 1 call :msvc
if errorlevel 1 exit /b 1
where ifx.exe >nul 2>&1
if errorlevel 1 call "%ProgramFiles(x86)%\Intel\oneAPI\compiler\latest\env\vars.bat"
if errorlevel 1 exit /b 1
python -B "%~dp0build.py" %*
exit /b %errorlevel%

:msvc
set "vcvars="
for /f "usebackq delims=" %%V in (`"%ProgramFiles(x86)%\Microsoft Visual Studio\Installer\vswhere.exe" -latest -products * -requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64 -find VC\Auxiliary\Build\vcvars64.bat`) do set "vcvars=%%V"
if not defined vcvars exit /b 1
call "%vcvars%"
exit /b %errorlevel%
