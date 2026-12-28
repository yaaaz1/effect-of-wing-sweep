# Aeroelasticity dynamicapp python porting (local + web_app) 

[![Open in Streamlit](https://static.streamlit.io/badges/streamlit_badge_black_white.svg)](https://dynamicapp-aeroelasticity-pylaunchable.streamlit.app/)

## Overview

This repository hosts the **Python desktop** and **interactive web** ports of the MATLAB App Designer application (`dynamicapp.m`, v5) originally developed to study the effect of wing sweep ($\Lambda \in [-30^\circ, +30^\circ]$) on static divergence ($V_{\mathrm{div}}$) and dynamic bending–torsion flutter ($V_{\mathrm{flu}}$).

Both Python editions preserve **exact numerical parity** with the MATLAB v5 solver while making the tool accessible without a MATLAB license:

1. **Interactive Web Application (`dynamicapp_web/`):** A browser-based Streamlit port featuring automatic Light/Dark theme adaptation, crisp inline vector SVG plots, cached eigenvalue sweeps, native LaTeX equations & closed-form matrices, and one-click ZIP/PDF/PNG/SVG downloads.
2. **Downloadable Desktop Application (`dynamicapp_python_downloadable/`):** A standalone native `tkinter` + `matplotlib` desktop GUI with one-click launchers for Windows, macOS, and Linux, plus automatic export routing into an `Export DynamicApp/` folder.

---

## Table of Contents

- [Repository Structure](#repository-structure)
- [Quick Start](#quick-start)
  - [Option 1 — Launch the Web App (Browser / Streamlit)](#option-1--launch-the-web-app-browser--streamlit)
  - [Option 2 — Run the Downloadable Desktop App](#option-2--run-the-downloadable-desktop-app)
- [Feature Comparison](#feature-comparison)
- [5-Tab Workspace & Model Refinement](#5-tab-workspace--model-refinement)
  - [4-Step Model Refinement Progression](#4-step-model-refinement-progression)
  - [5-Tab Layout](#5-tab-layout)
- [Physical & Numerical Formulation (v5 Parity)](#physical--numerical-formulation-v5-parity)
- [Exports & Output Files](#exports--output-files)
- [Troubleshooting](#troubleshooting)
- [References & License](#references--license)

---

## Repository Structure

```text
.
├── PostSubmission_updates.md                  # Post-submission changelog & Python porting notes
│
├── dynamicapp_python_downloadable/            # Standalone native desktop app (Tkinter + Matplotlib)
│   ├── dynamicapp_py.py                       # Main desktop application script
│   ├── requirements.txt                       # Python dependencies (numpy, scipy, matplotlib)
│   ├── start_dynamicapp_windows.bat           # One-click Windows launcher (auto-checks/installs deps)
│   ├── start_dynamicapp_mac_linux.sh          # macOS & Linux launcher (tkinter + local .venv check)
│   └── dynamicapp_py backup.zip               # Archived backup of the desktop edition
│
└── dynamicapp_web/                            # Browser-based Streamlit web app
    ├── dynamicapp_web.py                      # Main Streamlit application script
    ├── requirements.txt                       # Web dependencies (streamlit, numpy, pandas, scipy, matplotlib)
    ├── logo.png                               # Custom browser tab favicon
    ├── debug_local_startapp.bat               # Local Windows launcher for testing the web app
    ├── README.md                              # Web-specific deployment & usage notes
    └── dynamicapp_web.zip                     # Archived backup of the web edition
```

---

## Quick Start

### Option 1 — Launch the Web App (Browser / Streamlit)

#### A. Online (Zero Installation)
Click the **Open in Streamlit** badge at the top of this page to run `dynamicapp_web.py` directly in your browser:
[open dynamicapp_web here!](https://dynamicapp-aeroelasticity-pylaunchable.streamlit.app/)

#### B. Run Locally
1. Navigate to `dynamicapp_web/`.
2. **Windows:** Double-click `debug_local_startapp.bat`, or run in PowerShell / Command Prompt:
   ```powershell
   py -3 -m pip install -r requirements.txt
   py -3 -m streamlit run dynamicapp_web.py
   ```
3. **macOS / Linux:**
   ```bash
   python3 -m pip install -r requirements.txt
   python3 -m streamlit run dynamicapp_web.py
   ```

---

### Option 2 — Run the Downloadable Desktop App

Requires **Python 3.9+** (with `tkinter`, included by default on Windows).

#### Windows (One-Click)
1. Download or clone the repository and open `dynamicapp_python_downloadable/`.
2. Double-click **`start_dynamicapp_windows.bat`**.
   - On the first run, it locates Python 3, installs any missing packages from `requirements.txt`, and opens the app.
   - On subsequent runs, it skips installation and launches immediately.

#### macOS / Linux
1. Open a terminal in `dynamicapp_python_downloadable/`.
2. Make the launcher executable (first time only) and run it:
   ```bash
   chmod +x start_dynamicapp_mac_linux.sh
   ./start_dynamicapp_mac_linux.sh
   ```
   - Automatically checks for `tkinter` (printing the exact `brew` / `apt` / `dnf` / `pacman` command if missing) and creates a local `.venv/` if system `pip` is restricted (PEP 668).

#### Manual Launch (Any OS)
```bash
pip install -r requirements.txt
python dynamicapp_py.py
```

---

## Feature Comparison

| Feature | Web App (`dynamicapp_web.py`) | Desktop App (`dynamicapp_py.py`) |
| :--- | :--- | :--- |
| **Interface** | Browser (Streamlit) | Native desktop window (`tkinter`) |
| **Installation** | None via Streamlit Cloud (or `pip` locally) | One-click `.bat` / `.sh` launcher |
| **Theme Support** | Auto-detects Streamlit Light / Dark theme (transparent dark plots) | Clean light academic theme |
| **Plot Rendering** | Crisp inline vector **SVG** (non-draggable) | Embedded Matplotlib `TkAgg` canvas |
| **Caching** | `@st.cache_data` (instant slider/tab/toggle updates) | Cached in-memory arrays |
| **Assumptions Tab** | Boxed HTML cards with blue `ACTIVE` highlights | Scrollable boxed Tk cards with blue `ACTIVE` highlights |
| **Formulas & Matrices** | Native KaTeX/LaTeX + 2-page A4 vector PDF + `.tex` | Pure-Matplotlib closed-form renderer + 2-page A4 PDF + `.tex` |
| **Exports** | Direct browser downloads + ZIP bundles (`Export All` & `All 4 Steps`) | Auto-saved & overwritten in `Export DynamicApp/` beside `.py` |

---

## 5-Tab Workspace & Model Refinement

### 4-Step Model Refinement Progression

Both apps open directly at **Step 2** and keep structural damping fixed at $\zeta = 1\%$ across all four presets, with one-click step buttons, **Next Step** cycling, and batch export for Steps 1–4:

| Step | Mode Shapes | Aerodynamic Damping | Lift-Curve Slope | Structural Damping | Span / Sweep $\mathbf{B}$ |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **Step 1** | 2-DoF ($u^2, u$) | Quasi-steady ($M_{\dot{\theta}} = 0$) | 2D ($2\pi$) | $\zeta = 1\%$ | Fixed $s$, swept $\mathbf{B}$ |
| **Step 2 *(default)*** | 2-DoF ($u^2, u$) | Unsteady ($M_{\dot{\theta}} = -1.2$) | 2D ($2\pi$) | $\zeta = 1\%$ | Fixed $s$, swept $\mathbf{B}$ |
| **Step 3** | 3-DoF ($u^2 + u^3, u$) | Unsteady ($M_{\dot{\theta}} = -1.2$) | 2D ($2\pi$) | $\zeta = 1\%$ | Fixed $s$, swept $\mathbf{B}$ |
| **Step 4** | 3-DoF ($u^2 + u^3, u$) | Unsteady ($M_{\dot{\theta}} = -1.2$) | 3D ($a_w$) | $\zeta = 1\%$ | Fixed $s$, swept $\mathbf{B}$ |

### 5-Tab Layout

1. **Critical Speeds vs Sweep:** Plots $V_{\mathrm{div}}$ and $V_{\mathrm{flu}}$ over $\Lambda \in [-30^\circ, +30^\circ]$ in $5^\circ$ increments.
2. **Frequency vs Speed ($V$–$f$):** $1 \times 3$ subplots for $[-\vert\Lambda\vert, 0, +\vert\Lambda\vert]$ controlled by the $\vert\Lambda\vert$ slider, with a **Mode Colors** toggle.
3. **Damping Ratio vs Speed ($V$–$g$):** $1 \times 3$ subplots with flutter circles, divergence markers/vertical lines, and `NaN` jump masking across the $+100\% \to -100\%$ divergence discontinuity.
4. **Assumptions & Trade-offs:** Live conservatism banner, **All (15) / Active (7)** filter, TXT export, and individually boxed assumption cards highlighting active choices in light blue.
5. **Formulas & Matrices:** Governing equations and complete closed-form expanded matrices ($\mathbf{A}$, $\mathbf{E}$ & $\mathbf{D}$, $\mathbf{B}$, $\mathbf{C}_{\mathrm{aero}}$) for 2-DoF, 3-DoF, and 4-DoF, plus a unified **2-page ISO A4 vector PDF** exporter (zero split boxes) and Overleaf-ready `.tex` source code.

---

## Physical & Numerical Formulation (v5 Parity)

Both Python applications implement the exact MATLAB v5 swept-wing binary/multi-DoF aeroelastic engine:

- **Governing Equations of Motion:**
  $$\mathbf{A}\ddot{\mathbf{q}} + \left(\rho V \mathbf{B} + \mathbf{D}\right)\dot{\mathbf{q}} + \left(\rho V^{2}\mathbf{C}_{\mathrm{aero}} + \mathbf{E}\right)\mathbf{q} = \mathbf{0}$$
- **Reference Parameters:** $s_{\mathrm{ref}} = 7.5\ \mathrm{m}$, $c = 2.0\ \mathrm{m}$, $m = 100\ \mathrm{kg/m^2}$, $\rho = 1.225\ \mathrm{kg/m^3}$, airspeed $V = 1.0 : 0.1 : 250.0\ \mathrm{m/s}$.
- **Registration-Derived Structural Properties** (from last three digits $d_1, d_2, d_3$; default `2211346`):
  $$x_f = (0.400 + 0.015 d_1)c, \qquad EI = (0.75 + 0.06 d_3)\cdot 6.0\times 10^{7}\ \mathrm{N\cdot m^2}, \qquad GJ = (0.75 + 0.06 d_2)\cdot 2.0\times 10^{6}\ \mathrm{N\cdot m^2}$$
- **Fixed Planform-Mass Inertia Matrix ($\mathbf{A}$):** Integrated on projected span $s$ ($\mathbf{A} = m s \mathbf{A}_{\mathrm{shape}}$) so semi-wing mass $M_{\mathrm{semiwing}} = msc = 1500\ \mathrm{kg}$ stays constant across sweep, while structural stiffness $\mathbf{E}$ uses structural beam length $s_0 = s / \cos\Lambda$.
- **Quadrature & Mode Tracking:** 12-point Gauss–Legendre quadrature over $u \in [0, 1]$ (`numpy.polynomial.legendre.leggauss`) and smooth eigenvalue tracking via `scipy.optimize.linear_sum_assignment` (direct equivalent of MATLAB's `matchpairs`).
- **Stability Criteria:**
  - **Static Divergence ($V_{\mathrm{div}}$):** Linear interpolation of the first positive-to-non-positive crossing of $\det(\mathbf{K}_{\mathrm{eff}}) / \det(\mathbf{E})$.
  - **Dynamic Flutter ($V_{\mathrm{flu}}$):** Linear interpolation of the first oscillatory mode ($f = \vert\mathrm{Im}(\lambda)\vert / (2\pi) > 0.1\ \mathrm{Hz}$) whose damping ratio $\zeta = -100\,\mathrm{Re}(\lambda)/\vert\lambda\vert$ crosses below $-10^{-6}\%$, accepted only when $V_{\mathrm{flu}} < V_{\mathrm{div}}$.

---

## Exports & Output Files

All exported plots (300 DPI PNG, plus optional vector SVG when the **Vector SVG Plots** toggle is enabled) and A4 PDFs are always rendered on a clean **white publication background**, even when the web app is viewed in dark mode.

| File | Description |
| :--- | :--- |
| `workspace_export[_StepK].txt` | Active configuration parameters and $\Lambda$ vs. $V_{\mathrm{div}}, V_{\mathrm{flu}}$ table |
| `Critical_Speeds_vs_Sweep_Angle[_StepK].png` (+ `.svg`) | Critical speeds vs. sweep angle plot |
| `Vf_Sweep_Comparison[_StepK].png` (+ `.svg`) | $1 \times 3$ frequency vs. speed ($V$–$f$) comparison |
| `Vg_Sweep_Comparison[_StepK].png` (+ `.svg`) | $1 \times 3$ damping ratio vs. speed ($V$–$g$) comparison |
| `Model_Formulas_and_Matrices[_StepK].pdf` | Unified 2-page ISO A4 vector PDF (Page 1: Formulation, $\mathbf{A}$, $\mathbf{E}$ & $\mathbf{D}$; Page 2: $\mathbf{B}$, $\mathbf{C}_{\mathrm{aero}}$) |
| `Model_Formulas_and_Matrices[_StepK].tex` | Live Overleaf-ready LaTeX equations & closed-form matrices |
| `Model_Assumptions_and_Tradeoffs.txt` | Formatted engineering trade-offs summary |

---

## Troubleshooting

- **`streamlit` is not recognized on Windows PowerShell:** Launch using Python's module flag instead:
  ```powershell
  py -3 -m streamlit run dynamicapp_web.py
  ```
- **`pyarrow` / `pandas` NumPy ABI mismatch locally:** Upgrade all scientific packages together against NumPy 2.0+:
  ```powershell
  py -3 -m pip install --upgrade numpy pandas pyarrow scipy matplotlib streamlit
  ```
- **`tkinter` missing on Linux/macOS (Desktop App):** Install the OS package (`sudo apt install python3-tk` on Ubuntu/Debian or `brew install python-tk` on macOS).
- **Line endings on `start_dynamicapp_mac_linux.sh`:** Ensure the `.sh` file uses **LF** (Unix) line endings rather than CRLF when edited on Windows.

---

## References

1. J. R. Wright and J. E. Cooper, *Introduction to Aircraft Aeroelasticity and Loads*, 2nd ed., Chichester, UK: John Wiley & Sons, 2015. (Ch. 7 swept-wing strip theory, Eqs. 7.42, 7.44, 7.45; Ch. 10 binary flutter, Eqs. 10.8, 10.9, 10.14);
2. F. Scabbia, *Structural Dynamics and Aeroelasticity*, lecture notes, Department of Industrial Engineering, University of Padova, Padova, Italy, 2026.

<sub>Developed for the *Structural Dynamics and Aeroelasticity* course, Master's Degree in Aerospace Engineering, University of Padova.</sub>
