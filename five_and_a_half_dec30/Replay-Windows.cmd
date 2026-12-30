@echo off
cd /d "%~dp0"
where py >nul 2>nul
if errorlevel 1 (set "PYTHON=python") else (set "PYTHON=py -3")
%PYTHON% -IB tests.py
if errorlevel 1 goto failed
%PYTHON% -IB check.py --mode update --threads 2 --trap
if errorlevel 1 goto failed
echo All additional certificates since issue 1501 passed.
pause
exit /b 0
:failed
echo Check did not complete successfully. Read the message above.
pause
exit /b 1
