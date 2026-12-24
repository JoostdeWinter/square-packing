@echo off
setlocal
cd /d "%~dp0"
where py >nul 2>nul
if errorlevel 1 (
  python -B run.py %*
) else (
  py -3 -B run.py %*
)
set "RC=%ERRORLEVEL%"
if not "%RC%"=="0" echo Check failed. See the message above.
pause
exit /b %RC%
