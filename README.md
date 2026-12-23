# Effect of Wing Sweep on Divergence and Flutter Speed

A MATLAB aeroelasticity suite developed by **Group T** for the *Structural Dynamics and Aeroelasticity* course (M.Sc. in Aerospace Engineering, University of Padova) to investigate the static divergence ($V_D$) and dynamic flutter ($V_F$) behaviour of straight and swept cantilever wings across forward, unswept, and backward sweep angles ($\Lambda \in [-30^\circ, +30^\circ]$).

## Quick Navigation & Direct File Links

Because the repository separates the interactive application, its underlying CLI solver, the progressive standalone coursework scripts, and post-submission extensions, use the direct links below to jump straight to any file:

| Component | File / Direct Link | Description |
| ----- | ----- | ----- |
| **Interactive 5-Tab GUI** | [`dynamicapp/dynamicapp.m`](dynamicapp/dynamicapp.m) | Full MATLAB App Designer interface (`DynamicApp_Aeroelasticity`) with live assumption switching, 4-step refinement presets, trade-offs table, closed-form LaTeX matrices, and A4 PDF / `.tex` export. |
| **Unified CLI Solver (v5)** | [`dynamicapp/base_code/FinalAeroelasticityCodeV5.m`](dynamicapp/base_code/FinalAeroelasticityCodeV5.m) | Standalone command-line v5 solver (2/3/4-DoF, 12-point Gauss–Legendre quadrature) on which the interactive app is built. |
| **Straight-Wing 2-DoF** | [`standalone_scripts/unswept.m`](standalone_scripts/unswept.m) | Baseline unswept binary bending–torsion model ($\Lambda = 0^\circ$) used for analytical verification. |
| **Swept-Wing 2-DoF** | [`standalone_scripts/swept_2dof.m`](standalone_scripts/swept_2dof.m) | Standalone 2-DoF swept-wing model ($\Lambda \in [-30^\circ, +30^\circ]$) with quadratic bending and linear torsion. |
| **Swept-Wing 3-DoF** | [`standalone_scripts/swept_3dof.m`](standalone_scripts/swept_3dof.m) | Standalone 3-DoF Rayleigh–Ritz swept-wing model adding a cubic bending shape ($u^3$) to capture bending–torsion flutter across all sweep angles. |
| **Post-Submission Log** | [`future_updates/PostSubmission_updates.md`](future_updates/PostSubmission_updates.md) | Changelog and dedicated sandbox for any post-deadline refinements, keeping official graded deliverables untouched. |

## Table of Contents

* [Overview & Main Features](#overview--main-features)
* [Getting Started](#getting-started)
  * [Requirements](#requirements)
  * [How to Run](#how-to-run)
  * [Input Parameters & Assigned Data](#input-parameters--assigned-data)
  * [Outputs & Export Folder](#outputs--export-folder)
* [Interactive App (`dynamicapp.m`)](#interactive-app-dynamicappm)
  * [4-Step Model Refinement Progression](#4-step-model-refinement-progression)
  * [5-Tab Workspace Overview](#5-tab-workspace-overview)
* [Numerical Methodology](#numerical-methodology)
  * [Equations of Motion](#equations-of-motion)
  * [Assumed Mode Shapes & Span Definitions](#assumed-mode-shapes--span-definitions)
  * [Structural & Aerodynamic Matrices](#structural--aerodynamic-matrices)
  * [Rayleigh Structural Damping](#rayleigh-structural-damping)
  * [Divergence & Flutter Criteria](#divergence--flutter-criteria)
  * [Notation](#notation)
  * [Assumptions & Limitations](#assumptions--limitations)
* [Verification & Benchmark Results](#verification--benchmark-results)
  * [Zero-Sweep Validation](#zero-sweep-validation)
  * [2-DoF vs. 3-DoF Sweep Comparison](#2-dof-vs-3-dof-sweep-comparison)
* [Repository Structure](#repository-structure)
* [References](#references)
* [License](#license)

## Overview & Main Features

This repository provides two complementary workflows—an **interactive 5-tab MATLAB GUI** and **modular standalone scripts**—to study how wing sweep, aerodynamic/structural damping assumptions, and Rayleigh–Ritz mode-shape fidelity govern aeroelastic stability.

* **Progressive Model Fidelity:** Seamless progression from straight-wing 2-DoF ([`unswept.m`](standalone_scripts/unswept.m)) to swept 2-DoF ([`swept_2dof.m`](standalone_scripts/swept_2dof.m)), swept 3-DoF ([`swept_3dof.m`](standalone_scripts/swept_3dof.m)), and generalized 2/3/4-DoF v5 solvers ([`FinalAeroelasticityCodeV5.m`](dynamicapp/base_code/FinalAeroelasticityCodeV5.m), [`dynamicapp.m`](dynamicapp/dynamicapp.m)).
* **Consistent Sweep Kinematics:** Fixed planform-mass inertia matrix ($\mathbf{A} = m s \mathbf{A}_{\mathrm{shape}}$) preserving constant semi-wing mass ($1500~\mathrm{kg}$) and planform area ($S = 2sc$) across sweep angles, paired with swept structural span $s_0 = s / \cos\Lambda$.
* **Exact Polynomial Integration:** 12-point Gauss–Legendre quadrature over $u = y_0 / s_0 \in [0, 1]$ for all system matrices in the v5 solver.
* **Clean Mode Tracking & Stability Detection:** Smooth eigenvalue branch tracking via linear assignment (`matchpairs` in v5; complex-distance permutation matching in `swept_2dof.m`), $\mathrm{NaN}$ divergence-jump masking, round-off-protected flutter detection, and automatic rejection of unphysical post-divergence flutter ($V_F \ge V_D$).
* **Publication-Ready Exports:** One-click export of 300 DPI `.png`, vector `.svg`/`.pdf`, `workspace_export.txt`, unified 2-page ISO A4 LaTeX formula/matrix PDFs, and Overleaf-ready `.tex` source files into an auto-managed `Export DynamicApp/` folder.

## Getting Started

### Requirements

* **MATLAB:** R2020b or later recommended (R2024b+ ideal for full `uifigure` light theme and `exportgraphics` PDF append support).
* **Toolboxes:** None required. Uses core MATLAB functions (`eig`, `matchpairs`, `exportgraphics`).

### How to Run

#### Option A — Interactive 5-Tab App (Recommended)

1. Clone or download the repository and open MATLAB.
2. Navigate to [`dynamicapp/`](dynamicapp/).
3. Open or run [`dynamicapp.m`](dynamicapp/dynamicapp.m) from the Command Window:

   ```matlab
   dynamicapp
   ```

   *(Note: Ensure the file name matches the `classdef` name if your MATLAB version requires it.)*

4. The app opens at **Step 2** by default and computes all tabs automatically. Use the left panel to switch presets (**Steps 1–4**), customize any model assumption, or adjust the $\vert\Lambda\vert$ slider.

#### Option B — Standalone CLI Solver (v5)

1. Navigate to [`dynamicapp/base_code/`](dynamicapp/base_code/).
2. Run [`FinalAeroelasticityCodeV5.m`](dynamicapp/base_code/FinalAeroelasticityCodeV5.m) in the Command Window and answer the 6 interactive model-assumption prompts. It produces bit-for-bit identical results to the interactive app.

#### Option C — Progressive Standalone Coursework Scripts

1. Navigate to [`standalone_scripts/`](standalone_scripts/).
2. Run any of the three progressive scripts directly in MATLAB:
   * [`unswept.m`](standalone_scripts/unswept.m) — straight-wing 2-DoF baseline ($\Lambda = 0^\circ$)
   * [`swept_2dof.m`](standalone_scripts/swept_2dof.m) — swept-wing 2-DoF binary model ($\Lambda \in [-30^\circ, +30^\circ]$)
   * [`swept_3dof.m`](standalone_scripts/swept_3dof.m) — swept-wing 3-DoF Rayleigh–Ritz model adding cubic bending ($u^3$)

### Input Parameters & Assigned Data

**Fixed Wing & Flow Parameters:**

| Parameter | Symbol | Value | Description |
| ----- | ----- | ----- | ----- |
| Reference semi-span | $s_{\mathrm{ref}}$ | $7.5~\mathrm{m}$ | Projected semi-span held constant by default |
| Chord | $c$ | $2.0~\mathrm{m}$ | Constant chord ($S = 2sc = 30~\mathrm{m}^2$, $\mathrm{AR} = 7.5$) |
| Areal wing mass | $m$ | $100~\mathrm{kg/m}^2$ | Semi-wing mass $M_{\mathrm{semiwing}} = msc = 1500~\mathrm{kg}$ |
| Air density | $\rho$ | $1.225~\mathrm{kg/m}^3$ | Standard sea-level density |
| Unsteady pitch-rate term | $M_{\dot\theta}$ | $-1.2$ | Constant unsteady pitch-damping derivative |
| Structural damping ratio | $\zeta_1, \zeta_2$ | $1\%$ | Rayleigh proportional damping (first two wind-off modes) |
| Airspeed sweep | $V$ | $1.0 : 0.1 : 250.0~\mathrm{m/s}$ | Captures divergence up to $+30^\circ$ sweep |
| Sweep angle range | $\Lambda$ | $-30^\circ : 5^\circ : +30^\circ$ | Negative = forward sweep, Positive = backward sweep |

**Group T Registration-Derived Structural Parameters:**

Derived from the highest group registration number (`2211346` $\rightarrow d_1 = 6, d_2 = 4, d_3 = 3$):

$$
x_f = (0.400 + 0.015 d_1) c = 0.98~\mathrm{m}, \qquad x_A = x_f - \frac{c}{4} = 0.48~\mathrm{m} \quad (e = 0.24)
$$

$$
EI = (0.75 + 0.06 d_3) \cdot 6.0\times 10^{7} = 5.58\times 10^{7}~\mathrm{N\cdot m^2}, \qquad GJ = (0.75 + 0.06 d_2) \cdot 2.0\times 10^{6} = 1.98\times 10^{6}~\mathrm{N\cdot m^2}
$$

*(In [`dynamicapp.m`](dynamicapp/dynamicapp.m), you can switch between group member registration numbers or enter any custom registration number live.)*

### Outputs & Export Folder

Every export action in [`dynamicapp.m`](dynamicapp/dynamicapp.m) automatically creates (if absent) an **`Export DynamicApp/`** directory **next to the `.m` file** and **overwrites** same-named files on re-export:

| File | Triggered By | Description |
| ----- | ----- | ----- |
| `workspace_export[_StepK].txt` | **Export All** / **Export All 4 Steps** | Active model settings and full $V_D$, $V_F$ sweep table |
| `Critical_Speeds_vs_Sweep_Angle[_StepK].png` | Tab 1 / **Export All** | 300 DPI plot of $V_D$ and $V_F$ vs. $\Lambda$ (+ `.svg` if enabled) |
| `Vf_Sweep_Comparison[_StepK].png` | Tab 2 / **Export All** | 300 DPI $1\times 3$ $V\text{--}f$ comparison (+ `.svg` if enabled) |
| `Vg_Sweep_Comparison[_StepK].png` | Tab 3 / **Export All** | 300 DPI $1\times 3$ $V\text{--}g$ comparison (+ `.svg` if enabled) |
| `Model_Formulas_and_Matrices[_StepK].pdf` | Tab 5 / **Export All** | Unified 2-page ISO A4 vector PDF of active equations & matrices |
| `Model_Formulas_and_Matrices[_StepK].tex` | Tab 5 / **Export All** | Live Overleaf-ready LaTeX source code |
| `Model_Assumptions_and_Tradeoffs.txt` | Tab 4 | Formatted plain-text summary of all 15 engineering trade-offs |

## Interactive App (`dynamicapp.m`)

### 4-Step Model Refinement Progression

The left control panel includes one-click preset buttons (**Step 1** through **Step 4**), a **Next Step** cycler, and a batch **Export All 4 Steps** button. All four presets maintain $\zeta = 1\%$ structural damping, fixed projected span $s = 7.5~\mathrm{m}$, and consistent swept aerodynamic damping $\mathbf{B}$:

| Step | Preset Label | Aero Damping | Lift Slope $a$ | Mode Shapes | Purpose |
| ----- | ----- | ----- | ----- | ----- | ----- |
| **1** | Coarse 2-DoF QS | Quasi-steady ($M_{\dot\theta} = 0$) | 2D ($2\pi$) | 2-DoF ($u^2, u$) | Coarsest velocity-damped baseline |
| **2** | + Unsteady *(Default)* | Unsteady ($M_{\dot\theta} = -1.2$) | 2D ($2\pi$) | 2-DoF ($u^2, u$) | Adds unsteady pitch-rate damping (matches `swept_2dof.m`) |
| **3** | + 3-DoF $u^3$ | Unsteady ($M_{\dot\theta} = -1.2$) | 2D ($2\pi$) | 3-DoF ($u^2 + u^3, u$) | Restores $f_{\mathrm{bend}} < f_{\mathrm{tors}}$ and captures flutter everywhere (matches `swept_3dof.m`) |
| **4** | + 3D $a_w$ | Unsteady ($M_{\dot\theta} = -1.2$) | 3D Finite Wing ($a_w$) | 3-DoF ($u^2 + u^3, u$) | Incorporates finite aspect-ratio Prandtl tip-relief correction |

### 5-Tab Workspace Overview

1. **Critical Speeds vs Sweep:** Plots $V_D(\Lambda)$ and $V_F(\Lambda)$ across $[-30^\circ, +30^\circ]$ with a dedicated single-plot export button.
2. **Frequency vs Speed ($V\text{--}f$):** $1\times 3$ comparison at $[-\vert\Lambda\vert, 0^\circ, +\vert\Lambda\vert]$ controlled instantaneously by the $\vert\Lambda\vert$ slider, with a **Mode Colors** toggle (conjugate-pair coloring vs. monochrome) and per-subplot export buttons.
3. **Damping Ratio vs Speed ($V\text{--}g$):** $1\times 3$ damping evolution with flutter circles, divergence markers, $\mathrm{NaN}$ jump masking across static divergence, and per-subplot export buttons.
4. **Assumptions & Trade-offs:** Live conservatism banner, **All (15) / Active Only (7)** filter, adjustable text size, and a scrollable multi-line native card/table view detailing how every model option shifts $V_D$ and $V_F$.
5. **Formulas & Matrices:** High-legibility scrollable LaTeX cards dynamically displaying the active governing equations and **complete closed-form symbolic matrices** ($\mathbf{A}, \mathbf{E}, \mathbf{D}, \mathbf{B}, \mathbf{C}_{\mathrm{aero}}$), paired with a font-size scaler, unified 2-page A4 PDF export, and a live copyable `.tex` code viewer.

## Numerical Methodology

### Equations of Motion

Applying Lagrange's equations to the assumed-modes cantilever wing yields the linear aeroelastic system:

$$
\mathbf{A}\ddot{\mathbf{q}} + \left(\rho V \mathbf{B} + \mathbf{D}\right)\dot{\mathbf{q}} + \left(\rho V^{2}\mathbf{C}_{\mathrm{aero}} + \mathbf{E}\right)\mathbf{q} = \mathbf{0}
$$

where $\mathbf{q}$ is the vector of generalized coordinates, $\mathbf{A}$ and $\mathbf{E}$ are the structural inertia and stiffness matrices, $\mathbf{D} = \alpha\mathbf{A} + \beta\mathbf{E}$ is the proportional structural damping matrix, and $\mathbf{B}$, $\mathbf{C}_{\mathrm{aero}}$ are the aerodynamic damping and stiffness matrices (with $\mathbf{C}_{\mathrm{eff}} = \rho V\mathbf{B} + \mathbf{D}$ and $\mathbf{K}_{\mathrm{eff}} = \rho V^2\mathbf{C}_{\mathrm{aero}} + \mathbf{E}$).

Rewritten in first-order state-space form with $\mathbf{x} = [\mathbf{q}^T, \dot{\mathbf{q}}^T]^T$:

$$
\dot{\mathbf{x}} = \mathbf{M}_{\mathrm{ss}}\mathbf{x}, \qquad \mathbf{M}_{\mathrm{ss}} = \begin{bmatrix} \mathbf{0} & \mathbf{I} \cr -\mathbf{A}^{-1}\mathbf{K}_{\mathrm{eff}} & -\mathbf{A}^{-1}\mathbf{C}_{\mathrm{eff}} \end{bmatrix}
$$

### Assumed Mode Shapes & Span Definitions

Defining the dimensionless coordinate along the swept elastic axis $u = y_0 / s_0 \in [0, 1]$, the displacement field $z(x, y_0, t) = w(u, t) + (x - x_f)\theta(u, t)$ supports three polynomial bases:

* **2-DoF** ([`unswept.m`](standalone_scripts/unswept.m), [`swept_2dof.m`](standalone_scripts/swept_2dof.m), v5 Option 1): $w = u^2 q_{b1}$, $\theta = u q_{t1}$
* **3-DoF** ([`swept_3dof.m`](standalone_scripts/swept_3dof.m), v5 Option 2): $w = u^2 q_{b1} + u^3 q_{b2}$, $\theta = u q_{t1}$
* **4-DoF** (v5 Option 3): $w = u^2 q_{b1} + u^3 q_{b2}$, $\theta = u q_{t1} + u^2 q_{t2}$

By default, the **projected semi-span** $s = 7.5~\mathrm{m}$ is held constant across sweep so that planform area $S = 2sc$ and aspect ratio $\mathrm{AR} = 2s/c$ remain invariant, while the structural beam length extends as:

$$
s_0 = \frac{s}{\cos\Lambda}, \qquad r = \frac{x_A \sin\Lambda}{s_0}
$$

### Structural & Aerodynamic Matrices

For the 2-DoF baseline (and generalized via 12-point Gauss–Legendre quadrature for 3-DoF and 4-DoF in v5):

$$
\mathbf{A} = m \begin{bmatrix} \dfrac{sc}{5} & \dfrac{s}{4}\left(\dfrac{c^2}{2} - c x_f\right) \cr \dfrac{s}{4}\left(\dfrac{c^2}{2} - c x_f\right) & \dfrac{s}{3}\left(\dfrac{c^3}{3} - c^2 x_f + x_f^2 c\right) \end{bmatrix}
$$

$$
\mathbf{E} = \begin{bmatrix} \dfrac{4EI}{s_0^3} & 0 \cr 0 & \dfrac{GJ}{s_0} \end{bmatrix}
$$

$$
\mathbf{B} = \begin{bmatrix} \dfrac{1}{2} c a s \left(\dfrac{1}{5} - \dfrac{r}{2} + \dfrac{r^2}{3}\right) & 0 \cr -\dfrac{1}{2} c a s x_A \cos\Lambda \left(\dfrac{1}{4} - \dfrac{r}{3}\right) & -\dfrac{c^3 s_0 \cos^3\Lambda M_{\dot\theta}}{24} \end{bmatrix}
$$

$$
\mathbf{C}_{\mathrm{aero}} = \frac{1}{2} c a \cos\Lambda \begin{bmatrix} 2\sin\Lambda\left(\dfrac{1}{4} - \dfrac{2r}{3} + \dfrac{r^2}{2}\right) & s_0\cos\Lambda\left(\dfrac{1}{4} - \dfrac{2r}{3} + \dfrac{r^2}{2}\right) \cr -2x_A\cos\Lambda\sin\Lambda\left(\dfrac{1}{3} - \dfrac{r}{2}\right) & -x_A s_0\cos^2\Lambda\left(\dfrac{1}{3} - \dfrac{r}{2}\right) \end{bmatrix}
$$

At $\Lambda = 0^\circ$, $\mathbf{B}$ and $\mathbf{C}_{\mathrm{aero}}$ reduce exactly to the straight-wing formulation (Wright & Cooper, Ch. 10). The optional 3D finite-wing lift-curve slope applies Prandtl's correction $a_w = \frac{2\pi}{1 + 2/\mathrm{AR}}$.

### Rayleigh Structural Damping

When structural damping is enabled ($\zeta_1 = \zeta_2 = 1\%$), $\mathbf{D} = \alpha\mathbf{A} + \beta\mathbf{E}$ is calibrated to the first two wind-off natural frequencies $\omega_1, \omega_2$ obtained from $\mathbf{A}^{-1}\mathbf{E}$:

$$
\alpha = \frac{2\omega_1\omega_2(\zeta_1\omega_2 - \zeta_2\omega_1)}{\omega_2^2 - \omega_1^2}, \qquad \beta = \frac{2(\zeta_2\omega_2 - \zeta_1\omega_1)}{\omega_2^2 - \omega_1^2}
$$

### Divergence & Flutter Criteria

* **Static Divergence ($V_D$):** First airspeed where $\det(\rho V^2 \mathbf{C}_{\mathrm{aero}} + \mathbf{E}) / \det(\mathbf{E})$ crosses zero from positive to negative, refined via linear interpolation.
* **Dynamic Flutter ($V_F$):** From the complex eigenvalues $\lambda_k = \sigma_k + i\omega_k$, modal frequency and damping ratio are $f_k = \vert\omega_k\vert/(2\pi)$ and $\zeta_k = -100 \sigma_k / \vert\lambda_k\vert$. Flutter is identified at the first airspeed where an oscillatory mode ($f_k > 0.1~\mathrm{Hz}$) crosses $\zeta = 0\%$ from above (with a $10^{-6}\%$ round-off tolerance so undamped runs do not trigger false low-speed flutter). Any crossing with $V_F \ge V_D$ is discarded as physically unreachable past static failure.

### Notation

| Symbol | Meaning | Symbol | Meaning |
| ----- | ----- | ----- | ----- |
| $w, \theta$ | Bending deflection and torsional twist | $s, s_0$ | Projected semi-span ($7.5~\mathrm{m}$) and structural span ($s/\cos\Lambda$) |
| $V$ | Free-stream airspeed [$\mathrm{m/s}$] | $c$ | Wing chord [$2.0~\mathrm{m}$] |
| $V_D, V_F$ | Static divergence and flutter speeds [$\mathrm{m/s}$] | $a, a_w$ | Lift-curve slope ($2\pi$ or 3D finite-wing $a_w$) |
| $f, \zeta$ | Modal frequency [$\mathrm{Hz}$] and damping ratio [$\%$] | $x_f, x_A$ | Elastic axis from L.E. and offset aft of A.C. ($x_f - c/4$) |
| $\Lambda$ | Sweep angle [$\mathrm{deg}$] ($+$ = backward, $-$ = forward) | $EI, GJ$ | Bending and torsional rigidities [$\mathrm{N\cdot m^2}$] |
| $m, \rho$ | Wing areal mass [$\mathrm{kg/m^2}$] and air density [$\mathrm{kg/m^3}$] | $M_{\dot\theta}$ | Unsteady pitch-rate damping derivative ($-1.2$) |

### Assumptions & Limitations

* Cantilever (fixed-root) uniform rectangular wing; no taper, root flexibility, or rigid-body aircraft modes.
* Linear Euler–Bernoulli bending and Saint-Venant torsion; small deformations.
* Incompressible strip-theory aerodynamics with constant $M_{\dot\theta} = -1.2$ (neglecting reduced-frequency $k = \omega c / (2V)$ and compressibility effects).
* A full interactive comparison of all 15 modelling choices (and whether each overestimates or underestimates $V_D$ and $V_F$) is built directly into **Tab 4** of [`dynamicapp.m`](dynamicapp/dynamicapp.m).

## Verification & Benchmark Results

### Zero-Sweep Validation

At $\Lambda = 0^\circ$, the swept-wing 2-DoF formulation ([`swept_2dof.m`](standalone_scripts/swept_2dof.m) and [`dynamicapp.m`](dynamicapp/dynamicapp.m) Step 2) recovers the straight-wing baseline ([`unswept.m`](standalone_scripts/unswept.m)) and matches the analytical static divergence speed exactly:

| Formulation | $f_1$ [$\mathrm{Hz}$] | $f_2$ [$\mathrm{Hz}$] | $V_D$ [$\mathrm{m/s}$] | $V_F$ [$\mathrm{m/s}$] |
| ----- | ----- | ----- | ----- | ----- |
| Straight-wing baseline ([`unswept.m`](standalone_scripts/unswept.m)) | $6.302$ | $6.717$ | $169.06$ | — |
| Swept-wing 2-DoF at $\Lambda = 0^\circ$ ([`swept_2dof.m`](standalone_scripts/swept_2dof.m)) | $6.302$ | $6.717$ | $169.06$ | — |
| Analytical solution | $6.313$ | $6.953$ | $169.06$ | — |

### 2-DoF vs. 3-DoF Sweep Comparison

In the 2-DoF baseline ($\zeta = 1\%$), the quadratic bending shape ($u^2$) over-stiffens bending by $\sim 27\%$, inverting the natural frequency ordering ($f_{\mathrm{bend}} > f_{\mathrm{tors}}$) and masking flutter across $-20^\circ \le \Lambda \le +20^\circ$. Adding the cubic bending coordinate $u^3$ in the 3-DoF model ([`swept_3dof.m`](standalone_scripts/swept_3dof.m) / App **Step 3**) restores $f_{\mathrm{bend}} < f_{\mathrm{tors}}$ and captures bending–torsion flutter across the entire sweep envelope ($a = 2\pi$, $M_{\dot\theta} = -1.2$, $\zeta = 1\%$):

| $\Lambda$ [$\mathrm{deg}$] | 2-DoF $V_D$ [$\mathrm{m/s}$] | 2-DoF $V_F$ [$\mathrm{m/s}$] | 3-DoF $V_D$ [$\mathrm{m/s}$] | 3-DoF $V_F$ [$\mathrm{m/s}$] |
| ----- | ----- | ----- | ----- | ----- |
| $-30^\circ$ | $164.90$ | $57.88$ | $161.15$ | $83.22$ |
| $-25^\circ$ | $164.70$ | $55.21$ | $161.78$ | $78.85$ |
| $-20^\circ$ | $164.70$ | — | $162.49$ | $74.89$ |
| $-15^\circ$ | $165.05$ | — | $163.45$ | $71.51$ |
| $-10^\circ$ | $165.84$ | — | $164.79$ | $68.89$ |
| $-5^\circ$ | $167.15$ | — | $166.63$ | $67.16$ |
| $0^\circ$ | $169.06$ | — | $169.06$ | $66.38$ |
| $+5^\circ$ | $171.67$ | — | $172.23$ | $66.58$ |
| $+10^\circ$ | $175.08$ | — | $176.30$ | $67.73$ |
| $+15^\circ$ | $179.46$ | — | $181.50$ | $69.74$ |
| $+20^\circ$ | $185.07$ | — | $188.21$ | $72.49$ |
| $+25^\circ$ | $192.31$ | $49.51$ | $197.05$ | $75.80$ |
| $+30^\circ$ | $201.86$ | $53.25$ | $209.13$ | $79.50$ |

## Repository Structure

```text
Effect-of-sweep-on-divergence-and-flutter-speed/
├── README.md                                  # Project overview, methodology, benchmarks & navigation
├── dynamicapp/                                # Main interactive MATLAB application
│   ├── dynamicapp.m                           # 5-tab App Designer GUI (DynamicApp_Aeroelasticity)
│   └── base_code/
│       └── FinalAeroelasticityCodeV5.m        # Standalone CLI v5 solver powering the app
├── standalone_scripts/                        # Progressive coursework scripts
│   ├── unswept.m                              # Straight-wing 2-DoF baseline (Lambda = 0 deg)
│   ├── swept_2dof.m                           # Swept-wing 2-DoF binary model (-30..+30 deg)
│   └── swept_3dof.m                           # Swept-wing 3-DoF Rayleigh-Ritz model (+u^3 bend)
└── future_updates/                            # Post-submission development sandbox
    └── PostSubmission_updates.md              # Update log & post-deadline changelog
```

**Direct Folder Links:**

* [`dynamicapp/`](dynamicapp/) — Interactive 5-tab application ([`dynamicapp.m`](dynamicapp/dynamicapp.m)) & [`base_code/`](dynamicapp/base_code/) ([`FinalAeroelasticityCodeV5.m`](dynamicapp/base_code/FinalAeroelasticityCodeV5.m))
* [`standalone_scripts/`](standalone_scripts/) — Progressive coursework scripts ([`unswept.m`](standalone_scripts/unswept.m), [`swept_2dof.m`](standalone_scripts/swept_2dof.m), [`swept_3dof.m`](standalone_scripts/swept_3dof.m))
* [`future_updates/`](future_updates/) — Post-submission updates ([`PostSubmission_updates.md`](future_updates/PostSubmission_updates.md))

## References

* J. R. Wright and J. E. Cooper, *Introduction to Aircraft Aeroelasticity and Loads*, 2nd Edition, John Wiley & Sons, 2015 (Section 7.4, Chapter 10, Chapter 11, and Appendix G).
* Lecture notes from *Structural Dynamics and Aeroelasticity*, Department of Industrial Engineering, University of Padova.

## License

This code is developed for academic coursework use only, as part of the **Structural Dynamics and Aeroelasticity** course within the Master's Degree programme in Aerospace Engineering at the **University of Padova** (Group T).
