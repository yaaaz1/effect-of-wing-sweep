@echo off
setlocal
cd /d "%~dp0"

echo ==========================================
echo   Starting DynamicApp (Local Debug Mode)
echo ==========================================

:: Locate dynamicapp_web.py automatically
if exist "dynamicapp_web.py" (
    set "APP_PATH=dynamicapp_web.py"
) else if exist "dynamicapp_web\dynamicapp_web.py" (
    set "APP_PATH=dynamicapp_web\dynamicapp_web.py"
) else (
    echo [ERROR] Could not find dynamicapp_web.py in "%CD%" or "%CD%\dynamicapp_web\".
    pause
    exit /b 1
)

:: Auto-activate virtual environment if present (checks current and parent dir)
if exist ".venv\Scripts\activate.bat" (
    echo [INFO] Activating .venv...
    call ".venv\Scripts\activate.bat"
) else if exist "..\.venv\Scripts\activate.bat" (
    echo [INFO] Activating ..\.venv...
    call "..\.venv\Scripts\activate.bat"
) else if exist "venv\Scripts\activate.bat" (
    echo [INFO] Activating venv...
    call "venv\Scripts\activate.bat"
) else if exist "..\venv\Scripts\activate.bat" (
    echo [INFO] Activating ..\venv...
    call "..\venv\Scripts\activate.bat"
) else (
    echo [INFO] No local venv found, using global Python.
)

echo [INFO] Launching %APP_PATH%...
python -m streamlit run "%APP_PATH%" ^
    --logger.level=debug ^
    --server.runOnSave=true

echo.
echo [INFO] Streamlit exited with code %ERRORLEVEL%.
pause