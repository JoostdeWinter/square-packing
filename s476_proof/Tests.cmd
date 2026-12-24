@echo off
setlocal
cd /d "%~dp0"
where py >nul 2>nul
if errorlevel 1 (
  python -B run.py --tests %*
) else (
  py -3 -B run.py --tests %*
)
set "RC=%ERRORLEVEL%"
if not "%RC%"=="0" echo Check failed. See the message above.
pause
exit /b %RC%
