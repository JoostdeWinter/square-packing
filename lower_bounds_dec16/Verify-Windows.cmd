@echo off
setlocal
pushd "%~dp0" || exit /b 1
set "PYTHONPATH="
set "PYTHONOPTIMIZE="
set "PYTHONUTF8=1"
set "CXX="
where.exe python.exe >nul 2>nul
if errorlevel 1 goto usepy
python.exe -B -c "import sys; sys.exit(0 if sys.version_info >= (3,10) and sys.maxsize > 2**32 else 1)" >nul 2>nul
if errorlevel 1 goto usepy
python.exe -B windows_review.py
goto done
:usepy
where.exe py.exe >nul 2>nul
if errorlevel 1 goto nopython
py.exe -3 -B windows_review.py
goto done
:nopython
echo 64-bit Python 3.10 or later is required. See WINDOWS.md.
set "status=1"
goto finish
:done
set "status=%errorlevel%"
:finish
if not "%status%"=="0" echo Stopped. This run does not certify the requested results.
popd
pause
exit /b %status%
