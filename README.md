# Effect of Wing Sweep on Aeroelastic Stability

MATLAB framework for aeroelastic stability analysis of straight and swept wings, including divergence and flutter speed predictions using reduced-order models.

## Repository Structure

```text
Effect-of-sweep-on-divergence-and-flutter-speed/
├── README.md                                  # Project overview, methodology & navigation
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

| Component | Path | Description |
| :--- | :--- | :--- |
| App Designer GUI | [`dynamicapp/dynamicapp.m`](./dynamicapp/dynamicapp.m) | 5-tab interactive application (`DynamicApp_Aeroelasticity`, v5): 2–4 DoF, Gauss-Legendre quadrature and exports. |
| Core CLI solver | [`dynamicapp/base_code/FinalAeroelasticityCodeV5.m`](./dynamicapp/base_code/FinalAeroelasticityCodeV5.m) | Standalone v5 solver powering the interactive app. |
| Unswept baseline | [`standalone_scripts/unswept.m`](./standalone_scripts/unswept.m) | Straight-wing 2-DoF binary model ($V$-$f$ and $V$-$g$ plots). |
| Swept 2-DoF | [`standalone_scripts/swept_2dof.m`](./standalone_scripts/swept_2dof.m) | Swept-wing 2-DoF binary model ($\Lambda \in [-30^\circ, +30^\circ]$). |
| Swept 3-DoF | [`standalone_scripts/swept_3dof.m`](./standalone_scripts/swept_3dof.m) | Swept-wing 3-DoF Rayleigh-Ritz model adding a second bending mode. |
| Post-submission log | [`future_updates/PostSubmission_updates.md`](./future_updates/PostSubmission_updates.md) | Update log and post-deadline changelog. |

## Scripts & Application Overview

<details>
<summary><b>standalone_scripts/unswept.m</b> — Straight-wing 2-DoF binary aeroelastic model</summary>

Analyses the aeroelastic behaviour of a straight, unswept wing using a 2-DoF binary model ($\Lambda = 0^\circ$).

- **Generalised coordinates:** bending $(y_0 / s_0)^2$ and torsion.
- **Method:** assembles the $4\times 4$ state-space matrix across airspeed; eigenvalues are tracked by minimising complex distance over all permutations to obtain modal frequencies and damping ratios.
- **Output:** $V$-$f$ plot (frequency vs airspeed) and $V$-$g$ plot (damping ratio vs airspeed).
- **Notes:** structural damping is toggled via `damping_Y_N`; aerodynamic damping includes the unsteady term `Mthetadot = -1.2`. Analyses only the straight-wing configuration (no sweep study or critical speeds).

</details>

<details>
<summary><b>standalone_scripts/swept_2dof.m</b> — Swept-wing 2-DoF binary aeroelastic model</summary>

Analyses the aeroelastic behaviour of a swept wing across $\Lambda \in [-30^\circ, +30^\circ]$ using a 2-DoF binary model.

- **Generalised coordinates:** bending $(y_0 / s_0)^2$ and torsion, with fixed projected semi-span $s$ and structural length $s_0 = s / \cos(\Lambda)$.
- **Method:** assembles the $4\times 4$ state-space matrix at each airspeed and sweep angle; eigenvalues are tracked by minimising complex distance over all permutations.
- **Output:** summary table of divergence and flutter speeds vs sweep angle, $V$-$f$ and $V$-$g$ plots (with flutter and divergence markers), and critical speeds vs sweep angle plot.
- **Notes:** divergence is identified from the first sign change of $\det(\rho V^2 C + E)$; flutter from the first positive-to-negative damping zero-crossing of an oscillatory mode ($f > 0.1\text{ Hz}$) below divergence; structural damping via `damping_Y_N`; `Mthetadot = -1.2`.

</details>

<details>
<summary><b>standalone_scripts/swept_3dof.m</b> — Swept-wing 3-DoF Rayleigh-Ritz aeroelastic model</summary>

Analyses the aeroelastic behaviour of a swept wing across $\Lambda \in [-30^\circ, +30^\circ]$ using a 3-DoF model.

- **Generalised coordinates:** bending mode 1 $(y_0 / s_0)^2$, bending mode 2 $(y_0 / s_0)^3$, and torsion, with $s_0 = s / \cos(\Lambda)$.
- **Method:** assembles the $6\times 6$ state-space matrix at each airspeed and sweep angle; eigenvalues are tracked by minimising complex distance over all permutations.
- **Output:** summary table of divergence and flutter speeds vs sweep angle, $V$-$f$ and $V$-$g$ plots (with flutter and divergence markers), and critical speeds vs sweep angle plot.
- **Notes:** same divergence, flutter, `damping_Y_N` and `Mthetadot = -1.2` conventions as `swept_2dof.m`.

</details>

<details>
<summary><b>dynamicapp/dynamicapp.m</b> — Interactive swept-wing aeroelasticity application (v5)</summary>

Interactive MATLAB App Designer interface (`DynamicApp_Aeroelasticity`) powered by [`FinalAeroelasticityCodeV5.m`](./dynamicapp/base_code/FinalAeroelasticityCodeV5.m).

- **Method:** fixed planform-mass inertia matrix and 12-point Gauss-Legendre quadrature for 2-DoF, 3-DoF and 4-DoF assumed-shape models; eigenvalues tracked via `matchpairs` with NaN masking for divergence-related jumps; $V_{\text{div}}$ and $V_{\text{flu}}$ via linear interpolation.
- **Configuration:** student/registration-derived or custom parameters, aerodynamic damping, lift-curve slope, structural damping, span convention, sweep terms in $B$, and mode shapes. Opens at Step 2 of a 4-step refinement progression ($z = 1\%$) with batch export for all four steps.
- **Interface tabs:**
  - Critical Speeds vs Sweep
  - Frequency vs Speed ($V$-$f$) with adjustable $|\Lambda|$ slider
  - Damping Ratio vs Speed ($V$-$g$) with adjustable $|\Lambda|$ slider
  - Assumptions & Trade-offs (scrollable, filterable 6-column table)
  - LaTeX Formulas & Complete Closed-Form Matrices (live LaTeX code and unified 2-page A4 vector PDF export)
- **Export:** PNG plots (with optional SVG toggle) saved in `Export DynamicApp` alongside `dynamicapp.m`.

</details>

## Requirements

- **MATLAB** (with App Designer support for `dynamicapp.m`)
- No additional toolboxes are required for the standalone scripts (`unswept.m`, `swept_2dof.m`, `swept_3dof.m`)
- For `dynamicapp.m`: standard MATLAB release supporting `matchpairs` (R2019a or later) and App Designer UI components

## Usage

Run the standalone scripts separately from the MATLAB Command Window:

```matlab
run('standalone_scripts/unswept.m')
run('standalone_scripts/swept_2dof.m')
run('standalone_scripts/swept_3dof.m')
```

Launch the interactive application (or run the underlying CLI solver):

```matlab
run('dynamicapp/dynamicapp.m')
run('dynamicapp/base_code/FinalAeroelasticityCodeV5.m')
```
