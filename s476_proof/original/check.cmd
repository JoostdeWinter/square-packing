@echo off
setlocal
cd /d "%~dp0"
py -3 -B check.py %*
if errorlevel 1 (
  echo Check failed. See the error above.
  pause
  exit /b 1
)
pause
