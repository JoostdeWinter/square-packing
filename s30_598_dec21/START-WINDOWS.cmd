@echo off
setlocal
pushd "%~dp0" || exit /b 1
echo Running all 2751 cases under WSL. The first run downloads four input files of wlo2. Nothing is installed.
wsl.exe --cd "%CD%" --exec bash ./run.sh
set "result=%ERRORLEVEL%"
popd
if not "%result%"=="0" echo The replay did not complete successfully.
pause
exit /b %result%
