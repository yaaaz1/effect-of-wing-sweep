@echo off
setlocal
title DynamicApp Web - Local Debug Launcher

REM Switch to the directory where this .bat file is located
cd /d "%~dp0"

echo ==========================================
echo   Starting DynamicApp (Local Debug Mode)
echo ==========================================
echo.

REM 1. Verify dynamicapp_web.py is in the same folder
if not exist "dynamicapp_web.py" goto :missing_script

REM 2. Pick Python: prefer local .venv or venv if present, else global Python 3
set "PY_CMD="

if exist ".venv\Scripts\python.exe" (
    echo [INFO] Using local .venv Python.
    set "PY_CMD=.venv\Scripts\python.exe"
    goto :found_python
)

if exist "venv\Scripts\python.exe" (
    echo [INFO] Using local venv Python.
    set "PY_CMD=venv\Scripts\python.exe"
    goto :found_python
)

echo [INFO] No local venv found, checking global Python...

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
echo [OK] Python command: %PY_CMD%
%PY_CMD% --version
echo.

REM 3. Check whether all required web-app packages are installed
echo [INFO] Checking required packages (streamlit, numpy, scipy, matplotlib, pillow)...
%PY_CMD% -c "import streamlit, numpy, scipy, matplotlib, PIL" >nul 2>&1
if not errorlevel 1 (
    echo [OK] All dependencies are already installed.
    goto :launch_app
)

REM 4. Auto-install missing dependencies (keeps repo folder clean, no extra venv created)
echo [INFO] Missing dependencies detected. Installing now...
echo.
if exist "requirements.txt" (
    %PY_CMD% -m pip install -r requirements.txt
) else if exist "requirements_web.txt" (
    %PY_CMD% -m pip install -r requirements_web.txt
) else (
    %PY_CMD% -m pip install streamlit numpy pandas scipy matplotlib pillow
)
if errorlevel 1 goto :pip_failed

REM Verify imports succeeded after installation
%PY_CMD% -c "import streamlit, numpy, scipy, matplotlib, PIL" >nul 2>&1
if errorlevel 1 goto :pip_failed
echo.
echo [OK] Dependencies installed successfully.

:launch_app
echo.
echo [INFO] Launching dynamicapp_web.py...
echo [INFO] Press Ctrl+C in this window to stop the local server.
echo.
%PY_CMD% -m streamlit run dynamicapp_web.py
set "EXIT_CODE=%errorlevel%"
echo.
echo [INFO] Streamlit exited with code %EXIT_CODE%.
if not "%EXIT_CODE%"=="0" pause
exit /b %EXIT_CODE%

:missing_script
echo [ERROR] Could not find "dynamicapp_web.py" in:
echo         %cd%
echo Make sure debug_local_startapp.bat is in the same folder as dynamicapp_web.py.
echo.
pause
exit /b 1

:no_python
echo [ERROR] Python 3 was not found on this PC.
echo Install Python 3 from https://www.python.org/downloads/
echo and check "Add python.exe to PATH" during installation.
echo.
pause
exit /b 1

:pip_failed
echo.
echo [ERROR] Failed to install or import required packages.
echo Check your internet connection or try running manually in PowerShell:
echo     %PY_CMD% -m pip install -r requirements.txt
echo.
pause
exit /b 1