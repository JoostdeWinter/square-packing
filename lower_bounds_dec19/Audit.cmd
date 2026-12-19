@echo off
cd /d "%~dp0"
python -B check40.py > audit-log.txt 2>&1
set "rc=%ERRORLEVEL%"
type audit-log.txt
pause
exit /b %rc%
