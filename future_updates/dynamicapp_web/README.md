# Swept-Wing Aeroelasticity Web App (`dynamicapp_web`)

An interactive browser-based engineering tool for analyzing **static divergence** ($V_{\mathrm{div}}$) and **dynamic bending–torsion flutter** ($V_{\mathrm{flu}}$) of straight and swept cantilevered wings across sweep angles $\Lambda \in [-30^\circ, +30^\circ]$.

Built with **Streamlit** as a Python web port of the MATLAB `dynamicapp.m` (v5) solver, this app delivers identical aeroelastic physics and numerical accuracy directly in your browser—**no MATLAB license required**.

> **Launch Online:** *(https://dynamicapp-aeroelasticity-pylaunchable.streamlit.app/)*

---

## Highlights

* **Zero-install browser interface:** Runs online via Streamlit Cloud or locally in any modern web browser.
* **Automatic Light & Dark Mode:** Automatically adapts plots, assumption cards, and styling to your active Streamlit theme, while keeping all downloaded figures on a clean white publication background.
* **Crisp Vector SVG Display:** All interactive charts render as inline vector SVGs so they stay sharp at any zoom level.
* **Instant Exploration:** Solver results are cached, so adjusting the sweep slider, toggling legends/mode colors, or switching tabs updates instantaneously.
* **Report-Ready Exports:** Download individual PNG/SVG plots, a unified 2-page ISO A4 vector PDF of all formulas and closed-form matrices, Overleaf-ready `.tex` source code, or complete `.zip` bundles.

---

## Quick Start

### Option 1: Use Online (Recommended)
Open the hosted Streamlit link for this app in your browser.
*(If the app has been inactive for a while, Streamlit Cloud wakes it up automatically in ~10–15 seconds.)*

### Option 2: Run Locally on Your Computer
Requires **Python 3.9 or newer** ([python.org/downloads](https://www.python.org/downloads/)).

#### Windows
* **One-click:** Double-click **`debug_local_startapp.bat`** inside this folder.
* **PowerShell:** Open PowerShell in `dynamicapp_web/` and run:
  ```powershell
  py -3 -m pip install -r requirements.txt
  py -3 -m streamlit run dynamicapp_web.py
  ```

#### macOS & Linux
Open a terminal in `dynamicapp_web/` and run:
```bash
python3 -m pip install -r requirements.txt
python3 -m streamlit run dynamicapp_web.py
```

Your default browser will open the application automatically.

---

## How to Use the App

### Sidebar Controls
* **Student / Registration Number:** Choose a preset registration number or select **Custom Registration Number...** to enter any $\ge 3$-digit ID. The last three digits $(d_1, d_2, d_3)$ automatically compute the elastic axis position $x_f$, bending rigidity $EI$, and torsional rigidity $GJ$.
* **6 Model Assumptions:** Independently configure Aerodynamic Damping, Lift-Curve Slope ($2\pi$ vs. 3D $a_w$), Structural Damping ($\zeta = 0\%$ vs. $1\%$), Constant-Span Convention ($s$ vs. $s_0$), Sweep Terms in $\mathbf{B}$, and Assumed Mode Shapes (2-DoF, 3-DoF, or 4-DoF).
* **Sweep $\vert\Lambda\vert$ Slider:** Selects the symmetric sweep angles $[-\vert\Lambda\vert, 0^\circ, +\vert\Lambda\vert]$ displayed in the $V$–$f$ and $V$–$g$ tabs ($5^\circ$ increments up to $30^\circ$).
* **Display Toggles:** Toggle plot legends on/off and switch between per-mode colors and monochrome curves.
* **Live Summary Table:** Displays $\Lambda$, $V_{\mathrm{div}}$, and $V_{\mathrm{flu}}$ for all 13 sweep angles ($-30^\circ$ to $+30^\circ$).

### 4-Step Model Refinement Progression
The app opens directly at **Step 2** and provides one-click presets to step through four standard modeling levels (all keeping structural damping at $\zeta = 1\%$):

| Preset | Mode Shapes | Aerodynamic Damping | Lift-Curve Slope | Structural Damping |
| :--- | :--- | :--- | :--- | :--- |
| **Step 1** | 2-DoF ($u^2, u$) | Quasi-steady ($M_{\dot{\theta}} = 0$) | 2D ($2\pi$) | $\zeta = 1\%$ |
| **Step 2 *(default)*** | 2-DoF ($u^2, u$) | Unsteady ($M_{\dot{\theta}} = -1.2$) | 2D ($2\pi$) | $\zeta = 1\%$ |
| **Step 3** | 3-DoF ($u^2 + u^3, u$) | Unsteady ($M_{\dot{\theta}} = -1.2$) | 2D ($2\pi$) | $\zeta = 1\%$ |
| **Step 4** | 3-DoF ($u^2 + u^3, u$) | Unsteady ($M_{\dot{\theta}} = -1.2$) | 3D Finite Wing ($a_w$) | $\zeta = 1\%$ |

Use **Next Step** to cycle through Steps $1 \to 4$, or download all four steps at once with **Prepare All 4 Steps (ZIP)**.

### 5-Tab Workspace
1. **Critical Speeds vs Sweep:** Plots $V_{\mathrm{div}}$ and $V_{\mathrm{flu}}$ across $\Lambda \in [-30^\circ, +30^\circ]$.
2. **Frequency vs Speed ($V$–$f$):** Side-by-side modal frequency curves for $-\vert\Lambda\vert$, $0^\circ$, and $+\vert\Lambda\vert$.
3. **Damping Ratio vs Speed ($V$–$g$):** Side-by-side modal damping curves with flutter markers, divergence vertical lines, and `NaN` masking across the $+100\% \to -100\%$ divergence jump.
4. **Assumptions & Trade-offs:** Live active-model conservatism banner, **All (15) / Active (7)** filter, and boxed cards highlighting active assumptions in blue with their effect on $V_{\mathrm{div}}$/$V_{\mathrm{flu}}$, pros, and cons.
5. **Formulas & Matrices:** Live native LaTeX rendering of the governing equations and complete closed-form matrices ($\mathbf{A}$, $\mathbf{E}$ & $\mathbf{D}$, $\mathbf{B}$, $\mathbf{C}_{\mathrm{aero}}$), plus a 2-page ISO A4 vector PDF export and copyable Overleaf-ready `.tex` source code.

---

## Downloads & Exports

Enable the **Vector SVG Plots** toggle in the sidebar if you want `.svg` files included alongside 300 DPI `.png` plots. All exported graphics and PDFs use a clean white background for direct inclusion in reports.

* **Per-tab downloads:** Export individual plots (`.png` / `.svg`), the trade-offs summary (`.txt`), the 2-page ISO A4 vector PDF (`Model_Formulas_and_Matrices.pdf`), or the LaTeX source (`Model_Formulas_and_Matrices.tex`).
* **Prepare Export All (ZIP):** Bundles `workspace_export.txt`, all three plot figures, the 2-page A4 PDF, and `.tex` source for the current model into one `.zip` archive.
* **Prepare All 4 Steps (ZIP):** Runs Steps 1–4 in sequence and bundles all `_Step1` through `_Step4` files into one `.zip` archive.

---

## Folder Contents

```text
dynamicapp_web/
├── dynamicapp_web.py          # Main Streamlit web application
├── requirements.txt           # Python dependencies (streamlit, numpy, pandas, scipy, matplotlib)
├── logo.png                   # Browser tab favicon
├── debug_local_startapp.bat   # Windows one-click helper to run the web app locally
├── README.md                  # This user guide
└── dynamicapp_web.zip         # Archived backup copy of the web app
```

---

## Aeroelastic Model Summary

The solver integrates the coupled bending–torsion equations of motion over airspeed $V = 1.0 : 0.1 : 250.0\ \mathrm{m/s}$ and sweep $\Lambda = -30^\circ : 5^\circ : +30^\circ$:

$$
\mathbf{A}\ddot{\mathbf{q}} + \left(\rho V \mathbf{B} + \mathbf{D}\right)\dot{\mathbf{q}} + \left(\rho V^{2}\mathbf{C}_{\mathrm{aero}} + \mathbf{E}\right)\mathbf{q} = \mathbf{0}
$$

* **Reference wing properties:** $s_{\mathrm{ref}} = 7.5\ \mathrm{m}$, $c = 2.0\ \mathrm{m}$, $m = 100\ \mathrm{kg/m^2}$, $\rho = 1.225\ \mathrm{kg/m^3}$.
* **Registration-derived parameters** (default `2211346` $\Rightarrow d_1=6, d_2=4, d_3=3$):
  $$
  x_f = (0.400 + 0.015 d_1)c, \qquad EI = (0.75 + 0.06 d_3)\cdot 6.0\times 10^{7}\ \mathrm{N\cdot m^2}, \qquad GJ = (0.75 + 0.06 d_2)\cdot 2.0\times 10^{6}\ \mathrm{N\cdot m^2}
  $$
* **Fixed planform-mass inertia ($\mathbf{A}$):** Scaled by projected semi-span $s$ ($\mathbf{A} = m s \mathbf{A}_{\mathrm{shape}}$) so semi-wing mass $M_{\mathrm{semiwing}} = msc = 1500\ \mathrm{kg}$ remains constant across sweep, while structural stiffness $\mathbf{E}$ uses beam length $s_0 = s / \cos\Lambda$.
* **Numerical methods:** 12-point Gauss–Legendre quadrature on $u \in [0, 1]$ and smooth eigenvalue tracking via `scipy.optimize.linear_sum_assignment`.
* **Instability criteria:**
  * **Static divergence ($V_{\mathrm{div}}$):** Linear interpolation of the first sign change of $\det(\rho V^2 \mathbf{C}_{\mathrm{aero}} + \mathbf{E}) / \det(\mathbf{E})$.
  * **Dynamic flutter ($V_{\mathrm{flu}}$):** First oscillatory mode ($f > 0.1\ \mathrm{Hz}$) whose damping ratio $\zeta = -100\,\mathrm{Re}(\lambda)/\vert\lambda\vert$ crosses below $-10^{-6}\%$, accepted only for $V_{\mathrm{flu}} < V_{\mathrm{div}}$.

---

## Troubleshooting

* **`streamlit` is not recognized (Windows PowerShell):** Launch Streamlit through Python directly:
  ```powershell
  py -3 -m streamlit run dynamicapp_web.py
  ```
* **NumPy / Pandas / PyArrow binary compatibility error (local run):** Upgrade the scientific Python stack together:
  ```powershell
  py -3 -m pip install --upgrade numpy pandas pyarrow scipy matplotlib streamlit
  ```
* **Slow first load online:** Free Streamlit Cloud instances sleep after ~24 hours of inactivity and wake automatically in ~10–15 seconds when visited.

---

## References

* J. R. Wright and J. E. Cooper, *Introduction to Aircraft Aeroelasticity and Loads*, 2nd ed., John Wiley & Sons, 2015 (Ch. 7 swept-wing strip theory; Ch. 10 binary flutter).
* F. Scabbia, *Structural Dynamics and Aeroelasticity — Lecture Notes*, Department of Industrial Engineering, University of Padova, Academic Year 2026–2027.
