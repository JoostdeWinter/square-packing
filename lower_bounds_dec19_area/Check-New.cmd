@echo off
setlocal
cd /d "%~dp0"
echo Checking the 60 lower bounds. This needs Python 3.10+ and 64-bit g++.
if defined CXX goto checkpython
where g++.exe >nul 2>nul
if not errorlevel 1 goto checkpython
echo g++ was not found on PATH. Open a terminal with a 64-bit MinGW compiler.
echo Then run python -B replay.py --new --jobs 8 from this directory.
pause
exit /b 2

:checkpython
where py.exe >nul 2>nul
if errorlevel 1 goto plainpython
py -3 -B replay.py --new --jobs 8
goto finished

:plainpython
python -B replay.py --new --jobs 8

:finished
set "result=%ERRORLEVEL%"
if not "%result%"=="0" echo Verification did not complete.
pause
exit /b %result%

