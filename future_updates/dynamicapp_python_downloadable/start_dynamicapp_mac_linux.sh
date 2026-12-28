#!/usr/bin/env bash
# ==============================================================================
# Swept-Wing Aeroelasticity Desktop App (Python v5) - macOS & Linux Launcher
# Mirrors start_dynamicapp_windows.bat:
#   1. Switches to the script's directory
#   2. Verifies dynamicapp_py.py is present
#   3. Locates a working Python 3 interpreter
#   4. Checks tkinter (system GUI library) and numpy/scipy/matplotlib
#   5. Installs missing Python packages automatically (uses local .venv if needed)
#   6. Launches dynamicapp_py.py and pauses on any error
# ==============================================================================

# Switch to the folder where this script is located
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
cd "$SCRIPT_DIR" || exit 1

pause_on_error() {
    echo ""
    if [ -t 0 ]; then
        read -r -p "Press Enter to exit..."
    fi
}

echo "============================================================"
echo "  Swept-Wing Aeroelasticity Desktop App (Python v5)"
echo "============================================================"
echo ""

# 1. Verify the Python app script is in the same folder
if [ ! -f "dynamicapp_py.py" ]; then
    echo "[ERROR] Could not find \"dynamicapp_py.py\" in:"
    echo "        $SCRIPT_DIR"
    echo "Make sure this launcher is in the same folder as dynamicapp_py.py."
    pause_on_error
    exit 1
fi

# 2. Find a working Python 3 interpreter (reuse local .venv if already created)
PY_CMD=""
if [ -x "$SCRIPT_DIR/.venv/bin/python" ]; then
    if "$SCRIPT_DIR/.venv/bin/python" -c "import sys; assert sys.version_info[0] == 3" >/dev/null 2>&1; then
        PY_CMD="$SCRIPT_DIR/.venv/bin/python"
    fi
fi

if [ -z "$PY_CMD" ]; then
    if command -v python3 >/dev/null 2>&1 && python3 -c "import sys; assert sys.version_info[0] == 3" >/dev/null 2>&1; then
        PY_CMD="python3"
    elif command -v python >/dev/null 2>&1 && python -c "import sys; assert sys.version_info[0] == 3" >/dev/null 2>&1; then
        PY_CMD="python"
    fi
fi

if [ -z "$PY_CMD" ]; then
    echo "[ERROR] Python 3 was not found on this computer."
    echo "Install Python 3 from https://www.python.org/downloads/ or via your package manager:"
    echo "  macOS (Homebrew): brew install python python-tk"
    echo "  Ubuntu / Debian : sudo apt install python3 python3-pip python3-tk"
    pause_on_error
    exit 1
fi

echo "[OK] Found Python: $PY_CMD"
"$PY_CMD" --version
echo ""

# 3. Check tkinter separately (it is a system package on Linux/macOS, not pip-installable)
if ! "$PY_CMD" -c "import tkinter" >/dev/null 2>&1; then
    echo "[ERROR] Python's 'tkinter' GUI library is missing."
    echo "tkinter cannot be installed with pip. Please install it for your OS:"
    echo "  macOS (Homebrew): brew install python-tk"
    echo "  Ubuntu / Debian : sudo apt install python3-tk"
    echo "  Fedora          : sudo dnf install python3-tkinter"
    echo "  Arch Linux      : sudo pacman -S tk"
    pause_on_error
    exit 1
fi

# 4. Check if numpy, scipy, and matplotlib are available
echo "Checking required packages..."
if "$PY_CMD" -c "import numpy, scipy, matplotlib" >/dev/null 2>&1; then
    echo "[OK] All dependencies are already installed."
else
    echo "[INFO] Installing missing dependencies..."

    # On modern Linux/macOS (PEP 668), global pip install is often blocked.
    # Try creating a local .venv first; fall back to --user if venv is unavailable.
    if [ "$PY_CMD" != "$SCRIPT_DIR/.venv/bin/python" ]; then
        if "$PY_CMD" -m venv "$SCRIPT_DIR/.venv" >/dev/null 2>&1; then
            echo "[INFO] Created local virtual environment in .venv/"
            PY_CMD="$SCRIPT_DIR/.venv/bin/python"
        fi
    fi

    if [ -f "requirements.txt" ]; then
        if [ "$PY_CMD" = "$SCRIPT_DIR/.venv/bin/python" ]; then
            "$PY_CMD" -m pip install --upgrade pip >/dev/null 2>&1
            "$PY_CMD" -m pip install -r requirements.txt
        else
            "$PY_CMD" -m pip install --user -r requirements.txt
        fi
    else
        if [ "$PY_CMD" = "$SCRIPT_DIR/.venv/bin/python" ]; then
            "$PY_CMD" -m pip install --upgrade pip >/dev/null 2>&1
            "$PY_CMD" -m pip install numpy scipy matplotlib
        else
            "$PY_CMD" -m pip install --user numpy scipy matplotlib
        fi
    fi

    # Re-check after installation
    if ! "$PY_CMD" -c "import numpy, scipy, matplotlib" >/dev/null 2>&1; then
        echo ""
        echo "[ERROR] Failed to install or import required packages (numpy, scipy, matplotlib)."
        echo "Check your internet connection or try running manually:"
        echo "    $PY_CMD -m pip install -r requirements.txt"
        pause_on_error
        exit 1
    fi
    echo "[OK] Dependencies installed successfully."
fi

# 5. Launch the desktop app
echo ""
echo "Launching dynamicapp_py.py ..."
"$PY_CMD" "dynamicapp_py.py"
STATUS=$?

if [ "$STATUS" -ne 0 ]; then
    echo ""
    echo "[ERROR] dynamicapp_py.py exited with an error (code $STATUS). See details above."
    pause_on_error
    exit 1
fi

exit 0