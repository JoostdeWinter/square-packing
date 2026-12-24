@echo off
setlocal
cd /d "%~dp0"
py -3 -B strip\check.py && py -3 -B strip\tests.py && py -3 -B strip\example.py
if errorlevel 1 echo Check failed. See the error above.
pause
