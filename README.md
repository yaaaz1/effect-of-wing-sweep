# Effect of Wing Sweep on Aeroelastic Stability

MATLAB framework for aeroelastic stability analysis of straight and swept wings, including divergence and flutter speed predictions using reduced-order models.

## Repository Structure

| Component | Description | Documentation |
| :--- | :--- | :--- |
| [`unswept.m`](./unswept.m) | 2-DOF straight-wing binary model ($V$-$f$ and $V$-$g$ plots). | [Details](./docs/unswept.txt) |
| [`swept_2dof.m`](./swept_2dof.m) | 2-DOF swept-wing binary model with divergence and flutter prediction. | [Details](./docs/swept_2dof.txt) |
| [`swept_3dof.m`](./swept_3dof.m) | 3-DOF swept-wing model adding a second bending mode. | [Details](./docs/swept_3dof.txt) |
| [`dynamicapp/`](./dynamicapp/) | Interactive App Designer UI (`dynamicapp.m`, v5): 2–4 DOF, Gauss-Legendre quadrature and exports. | [Details](./docs/dynamicapp.txt) |

Full folder overview: [`docs/README.txt`](./docs/README.txt)

## Scripts & Application Overview

<details>
<summary><b>unswept.m</b> — Straight-wing 2-DOF binary aeroelastic model</summary>

Analyses the aeroelastic behaviour of a straight, unswept wing using a 2-DOF binary model.

- **Generalised coordinates:** bending $(y_0 / s_0)^2$ and torsion.
- **Method:** assembles the $4\times 4$ state-space matrix across airspeed; eigenvalues are tracked by minimising complex distance over all permutations to obtain modal frequencies and damping ratios.
- **Output:** $V$-$f$ plot (frequency vs airspeed) and $V$-$g$ plot (damping ratio vs airspeed).
- **Notes:** structural damping is toggled via `damping_Y_N`; aerodynamic damping includes the unsteady term `Mthetadot = -1.2`. Analyses only the straight-wing configuration (no sweep study or critical speeds).
- **Full notes:** [`docs/unswept.txt`](./docs/unswept.txt)

</details>

<details>
<summary><b>swept_2dof.m</b> — Swept-wing 2-DOF binary aeroelastic model</summary>

Analyses the aeroelastic behaviour of a swept wing across a range of sweep angles using a 2-DOF binary model.

- **Generalised coordinates:** bending $(y_0 / s_0)^2$ and torsion, with fixed projected semi-span $s$ and structural length $s_0 = s / \cos(\Lambda)$.
- **Method:** assembles the $4\times 4$ state-space matrix at each airspeed and sweep angle; eigenvalues are tracked by minimising complex distance over all permutations.
- **Output:** summary table of divergence and flutter speeds vs sweep angle, $V$-$f$ and $V$-$g$ plots (with flutter and divergence markers), and critical speeds vs sweep angle plot.
- **Notes:** divergence is identified from the first sign change of $\det(\rho V^2 C + E)$; flutter from the first positive-to-negative damping zero-crossing of an oscillatory mode ($f > 0.1\text{ Hz}$) below divergence; structural damping via `damping_Y_N`; `Mthetadot = -1.2`.
- **Full notes:** [`docs/swept_2dof.txt`](./docs/swept_2dof.txt)

</details>

<details>
<summary><b>swept_3dof.m</b> — Swept-wing 3-DOF aeroelastic model</summary>

Analyses the aeroelastic behaviour of a swept wing across a range of sweep angles using a 3-DOF model.

- **Generalised coordinates:** bending mode 1 $(y_0 / s_0)^2$, bending mode 2 $(y_0 / s_0)^3$, and torsion, with $s_0 = s / \cos(\Lambda)$.
- **Method:** assembles the $6\times 6$ state-space matrix at each airspeed and sweep angle; eigenvalues are tracked by minimising complex distance over all permutations.
- **Output:** summary table of divergence and flutter speeds vs sweep angle, $V$-$f$ and $V$-$g$ plots (with flutter and divergence markers), and critical speeds vs sweep angle plot.
- **Notes:** same divergence, flutter, `damping_Y_N` and `Mthetadot = -1.2` conventions as `swept_2dof.m`.
- **Full notes:** [`docs/swept_3dof.txt`](./docs/swept_3dof.txt)

</details>

<details>
<summary><b>dynamicapp.m</b> — Interactive swept-wing aeroelasticity application (v5)</summary>

Interactive MATLAB App Designer interface for analysing straight and swept wings across a range of modelling assumptions.

- **Method:** fixed planform-mass inertia matrix and 12-point Gauss-Legendre quadrature for 2-DOF, 3-DOF and 4-DOF assumed-shape models; eigenvalues tracked via `matchpairs` with NaN masking for divergence-related jumps; $V_{\text{div}}$ and $V_{\text{flu}}$ via linear interpolation.
- **Configuration:** student/registration-derived or custom parameters, aerodynamic damping, lift-curve slope, structural damping, span convention, sweep terms in $B$, and mode shapes. Opens at Step 2 of a 4-step refinement progression ($z = 1\%$) with batch export for all four steps.
- **Interface tabs:**
  - Critical Speeds vs Sweep
  - Frequency vs Speed ($V$-$f$) with adjustable $|\Lambda|$ slider
  - Damping Ratio vs Speed ($V$-$g$) with adjustable $|\Lambda|$ slider
  - Assumptions & Trade-offs (scrollable, filterable 6-column table)
  - LaTeX Formulas & Complete Closed-Form Matrices (live LaTeX code and unified 2-page A4 vector PDF export)
- **Export:** PNG plots (with optional SVG toggle) saved in `Export DynamicApp` alongside `dynamicapp.m`.
- **Full notes:** [`docs/dynamicapp.txt`](./docs/dynamicapp.txt)

</details>

## Requirements

- **MATLAB** (tested with App Designer support for `dynamicapp.m`)
- No additional toolboxes are required for the standalone scripts (`unswept.m`, `swept_2dof.m`, `swept_3dof.m`)
- For `dynamicapp.m`: standard MATLAB release supporting `matchpairs` (R2019a or later) and App Designer UI components

## Usage

Run the standalone scripts separately from the MATLAB Command Window:

```matlab
run('unswept.m')
run('swept_2dof.m')
run('swept_3dof.m')
