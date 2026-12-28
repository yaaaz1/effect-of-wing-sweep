@echo off
setlocal
title Swept-Wing Aeroelasticity App (Python Launcher)

REM Switch to the folder where this .bat file is located
cd /d "%~dp0"

echo ============================================================
echo   Swept-Wing Aeroelasticity Desktop App (Python v5)
echo ============================================================
echo.

REM 1. Verify the Python app script is in the same folder
if not exist "dynamicapp_py.py" goto :missing_script

REM 2. Find a real, working Python interpreter (skips Windows Store stubs)
set "PY_CMD="
py -3 -c "import sys" >nul 2>&1
if not errorlevel 1 (
set "PY_CMD=py -3"
goto :found_python
)

python -c "import sys" >nul 2>&1
if not errorlevel 1 (
set "PY_CMD=python"
goto :found_python
)

goto :no_python

:found_python
echo [OK] Found Python: %PY_CMD%
%PY_CMD% --version
echo.

REM 3. Check if numpy, scipy, matplotlib, and tkinter are available
echo Checking required packages...
%PY_CMD% -c "import numpy, scipy, matplotlib, tkinter" >nul 2>&1
if not errorlevel 1 (
echo [OK] All dependencies are already installed.
goto :launch_app
)

echo [INFO] Installing missing dependencies...
if exist "requirements.txt" (
%PY_CMD% -m pip install -r requirements.txt
) else (
%PY_CMD% -m pip install numpy scipy matplotlib
)
if errorlevel 1 goto :pip_failed

REM Re-check after installation
%PY_CMD% -c "import numpy, scipy, matplotlib, tkinter" >nul 2>&1
if errorlevel 1 goto :pip_failed
echo [OK] Dependencies installed successfully.

:launch_app
echo.
echo Launching dynamicapp_py.py ...
%PY_CMD% "dynamicapp_py.py"
if errorlevel 1 (
echo.
echo [ERROR] dynamicapp_py.py exited with an error. See details above.
pause
exit /b 1
)
exit /b 0

:missing_script
echo [ERROR] Could not find "dynamicapp_py.py" in:
echo         %cd%
echo Make sure start_dynamicapp_windows.bat is in the same folder as dynamicapp_py.py.
echo.
pause
exit /b 1

:no_python
echo [ERROR] Python 3 was not found on this PC.
echo Please install Python 3 from https://www.python.org/downloads/
echo and check "Add python.exe to PATH" during installation.
echo.
pause
exit /b 1

:pip_failed
echo.
echo [ERROR] Failed to install or import required packages (numpy, scipy, matplotlib, tkinter).
echo Check your internet connection or try running:
echo     %PY_CMD% -m pip install -r requirements.txt
echo.
pause
exit /b 1