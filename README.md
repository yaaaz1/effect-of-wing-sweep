# Effect of wing sweep on divergence and flutter speeds

Computational framework for the aeroelastic stability analysis of straight and swept wings. It computes static divergence and dynamic flutter speeds for sweep angles from $-30^\circ$ to $+30^\circ$ in $5^\circ$ steps, using reduced-order bending-torsion models with explicitly stated assumptions. Positive angles denote backward sweep and negative angles denote forward sweep. The projected semi-span $s$ is held constant across all angles, so the planform area is the same for every configuration and the comparison isolates the effect of sweep itself.

The project pursues two objectives:
- **Primary**: quantify how sweep changes divergence and flutter speeds for a cantilevered wing whose structural properties are held constant across sweep angles;
- **Additional**: assess how sensitive the predictions are to the assumed bending mode shape, by extending the 2-DOF model to 3-DOF.

## Features

- **2-DOF bending-torsion model** of a uniform, untapered cantilever wing with a clamped root;
- **Validation** against the straight-wing formulation and the closed-form divergence speed at zero sweep;
- **3-DOF extension** with an additional cubic bending shape, to test how sensitive the results are to the assumed mode shape;
- **Interactive App Designer GUI** for 2- to 4-DOF analysis and side-by-side comparison of modelling assumptions. The 4-DOF option is implemented but not validated;
- **Plot export** as 300 dpi PNG and vector SVG, and as PDF from the application.

## The study in short

**Wing sweep** changes the coupling between bending and torsion, thereby affecting the stability boundaries of a cantilevered wing. The project asks how forward and backward sweep move the divergence and flutter speeds and how much of that answer depends on the bending representation.

**Key finding:** divergence is comparatively insensitive to the bending representation, whereas flutter is not. Flutter predictions are significantly affected by the assumed bending representation. Higher-order models should therefore be investigated before the results are used quantitatively.

## Results

Speeds are in m/s, with structural damping $\zeta = 1\\%$, where $V_D$ denotes the divergence speed and $V_F$ the flutter speed. A dash (–) indicates that no flutter condition was identified within the analysed airspeed range (1–250 m/s).

| Model | Speed | −30° | −25° | −20° | −15° | −10° | −5° | 0° | +5° | +10° | +15° | +20° | +25° | +30° |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 2-DOF | $V_D$ | 164.90 | 164.70 | 164.70 | 165.05 | 165.84 | 167.15 | 169.06 | 171.67 | 175.08 | 179.46 | 185.07 | 192.31 | 201.86 |
| 2-DOF | $V_F$ | 57.88 | 55.21 | – | – | – | – | – | – | – | – | – | 49.51 | 53.25 |
| 3-DOF | $V_D$ | 161.15 | 161.78 | 162.49 | 163.45 | 164.79 | 166.63 | 169.06 | 172.23 | 176.30 | 181.50 | 188.21 | 197.05 | 209.13 |
| 3-DOF | $V_F$ | 83.22 | 78.85 | 74.89 | 71.51 | 68.89 | 67.16 | 66.38 | 66.58 | 67.73 | 69.74 | 72.49 | 75.80 | 79.50 |

- **Divergence** falls slightly with forward sweep in the 2-DOF model, reaching a minimum of 164.70 m/s at both $-25^\circ$ and $-20^\circ$, then rises steadily with backward sweep to about 202 m/s at $+30^\circ$, whereas in the 3-DOF model the divergence speed increases monotonically from 161.15 m/s at $-30^\circ$ to 209.13 m/s at $+30^\circ$. In both models, the asymmetry follows from the $\sin\Lambda$-dependent off-diagonal terms of the aerodynamic stiffness matrix $\mathbf{C}$;
- **Flutter** in the 2-DOF model appears at $-30^\circ$, $-25^\circ$, $+25^\circ$ and $+30^\circ$. The 3-DOF model predicts flutter at every sweep angle, with the lowest speed at zero sweep (66.38 m/s). The absence of flutter at zero sweep in the 2-DOF model may be related to the limitations of its assumed bending representation. It should not be interpreted as proof of dynamic stability.

These values indicate sweep trends rather than exact speeds, given the strip-theory and low-order assumptions.

## Method

**Geometry.** The projected semi-span $s$ is held fixed, so the planform area $S = 2sc$ does not change with sweep. The structural semi-span along the elastic axis is $s_0 = s/\cos\Lambda$. For this untapered rectangular planform, the leading edge, quarter-chord and elastic axis are parallel and share the same sweep angle $\Lambda$.

**Model.** The 2-DOF model describes the wing using two generalised coordinates, $\mathbf{q} = [q_b, q_t]^T$, representing heave and pitch, respectively. The bending displacement is described by a quadratic shape function, $(y_0/s_0)^2$, while the torsional rotation follows a linear shape function, $y_0/s_0$. Accordingly, $q_b$ represents the wing-tip heave displacement due to bending, whereas $q_t$ represents the wing-tip pitch rotation due to torsion about the elastic axis. Applying Lagrange's equations gives:

$$
\mathbf{A}\ddot{\mathbf{q}} +
\left(\rho V \mathbf{B} + \mathbf{D}\right)\dot{\mathbf{q}} +
\left(\rho V^2 \mathbf{C} + \mathbf{E}\right)\mathbf{q}
= \mathbf{0}
$$

where $\mathbf{A}$ is the inertia (or mass) matrix, $\mathbf{E}$ the structural stiffness matrix, $\mathbf{D}$ the structural damping matrix, $\mathbf{B}$ the aerodynamic damping matrix and $\mathbf{C}$ the aerodynamic stiffness matrix. The matrix $\mathbf{A}$ is independent of sweep, whereas $\mathbf{E}$ depends on $s_0$. The aerodynamic matrices $\mathbf{B}$ and $\mathbf{C}$ depend on the sweep angle $\Lambda$ through $\sin\Lambda$, $\cos\Lambda$ and $s_0$.

Structural damping is modelled using Rayleigh proportional damping (Wright and Cooper, 2015, Section 10.5.6):

$$
\mathbf{D} = \alpha\mathbf{A} + \beta\mathbf{E}
$$

where $\alpha$ and $\beta$ are recomputed at each sweep angle. Consequently, $\mathbf{D}$ also depends on $\Lambda$.

**Critical speeds.** At each airspeed, the eigenvalues $\lambda_j = \sigma_j \pm i\omega_j$ of the first-order state-space system give the frequency and damping ratio of each mode:

$$
f_j = \frac{|\omega_j|}{2\pi} \qquad \qquad \zeta_j = -\frac{\sigma_j}{\sqrt{\sigma_j^2 + \omega_j^2}}\times100\\%
$$

- **Flutter $V_F$:** the lowest airspeed at which the damping of an oscillatory mode reaches zero, for a mode with frequency above 0.1 Hz.
- **Divergence $V_D$:** the first airspeed at which $\det(\rho V^2\mathbf{C} + \mathbf{E})$ changes sign. If the flutter speed found is not below the divergence speed, $V_F$ is reported as not identified.

**3-DOF extension.** `swept_3dof.m` adds a cubic bending term, $(y_0/s_0)^3\\, q_{b2}(t)$, to the quadratic shape of the 2-DOF model. The matrices become $3 \times 3$ and the state-space system $6 \times 6$. The critical-speed criteria are unchanged.

## Validation

At $\Lambda = 0^\circ$ the swept formulation must reduce to the straight-wing model. The closed-form divergence speed of a straight rectangular wing with linear torsion (Wright and Cooper, 2015, Section 7.2.1) gives an independent check:

$$
V_D = \sqrt{\frac{6\\,GJ}{\rho\\, c\\, x_A\\, a\\, s^2}} = \sqrt{\frac{6 \times 1.98\times 10^6}{1.225 \times 2.0 \times 0.480 \times 2\pi \times 7.5^2}} = 169.06 \text{ m/s}
$$

<div align="center">
    
| Formulation | <i>f</i><sub>1</sub> [Hz] | <i>f</i><sub>2</sub> [Hz] | <i>V</i><sub>D</sub> [m/s] | <i>V</i><sub>F</sub> [m/s] |
| :--- | :---: | :---: | :---: | :---: |
| Straight-wing baseline (`unswept.m`) | 6.302 | 6.717 | 169.06 | - |
| Swept model at Λ = 0° (`swept_2dof.m`) | 6.302 | 6.717 | 169.06 | - |
| Analytical solution | 6.313 | 6.953 | 169.06 | - |

</div>

The two numerical formulations agree exactly, and the divergence speed matches the analytical value. The first natural frequency differs from the analytical value by 0.17%, while the second differs by approximately 3.4%. No flutter condition is identified. Since `unswept.m` and `swept_2dof.m` share the same modelling assumptions, their agreement at $\Lambda = 0^\circ$ confirms implementation consistency rather than providing independent physical validation.

## Assumptions

- **Wing geometry and airfoil**: rectangular cantilevered planform (fixed root, free tip) with a symmetric airfoil section;
- **2D strip theory and lift slope**: independent 2-D aerodynamic sections with thin-airfoil slope $a = 2 \pi$ rad⁻¹. Spanwise flow, inter-section coupling and 3-D finite-wing effects are neglected;
- **Flow regime and speed range**: incompressible, subsonic flow, analysed up to a computational limit of 250 m/s;
- **Linearised aerodynamics**: small, fixed initial incidence $\theta_0$. Linear loads including the pitch-rate moment $M_{\dot\theta} = -1.2$;
- **Linear structure and damping**: small linear-elastic deformations with Rayleigh structural damping ($\zeta = 1\\%$), giving linear inertia, stiffness and proportional damping matrices;
- **Uniform structure**: bending rigidity $EI$, torsional rigidity $GJ$ and mass per unit area $m$ are kept constant across sweep angles $\Lambda$;
- **Parameters**: structural properties and the elastic-axis position $x_f$ are derived from the last three digits of the student registration number (default: `2211346`), which can be set in the parameter block of each standalone script or through the `dynamicapp.m` interface. Changing the registration number therefore affects the predicted results;
- **Assumed mode shapes**: 2-DOF with one bending and one torsion mode, 3-DOF with two bending and one torsion mode.

Different defensible assumptions lead to different results, and the interactive application is built to make that dependence visible.

## Repository structure

```text
effect-of-wing-sweep/
├── README.md
├── docs/                                  # Documentation for the scripts and application
│   ├── README.md                          # General overview of the documentation
│   ├── unswept.md                         # Documentation for unswept.m
│   ├── swept_2dof.md                      # Documentation for swept_2dof.m
│   ├── swept_3dof.md                      # Documentation for swept_3dof.m
│   └── dynamicapp.md                      # Documentation for dynamicapp.m
├── future_updates/                        # Post-submission developments (not part of the original graded deliverables)
│   ├── README.md                          # Overview and organisation of future developments
│   ├── CHANGELOG.md                       # Chronological record of post-submission updates
│   └── .../                               # Individual folders for future developments
├── standalone_scripts/
│   ├── unswept.m                          # Straight-wing 2-DOF baseline (Λ = 0°)
│   ├── swept_2dof.m                       # Swept-wing 2-DOF model (Λ ∈ [−30°, +30°])
│   └── swept_3dof.m                       # Swept-wing 3-DOF model (Λ ∈ [−30°, +30°])
└── dynamicapp/
    ├── dynamicapp.m                       # Interactive App Designer GUI (v5)
    └── base_code/
        └── FinalAeroelasticityCodeV5.m    # Command-line solver used by the app
```

## Requirements

- **MATLAB** R2020a or later;
- **App Designer** UI components for `dynamicapp.m`;
- The standalone scripts need no additional toolboxes.

## Run it

Run the standalone analyses from the MATLAB Command Window:

```matlab
run('standalone_scripts/unswept.m')
run('standalone_scripts/swept_2dof.m')
run('standalone_scripts/swept_3dof.m')
```

Launch the interactive application, or the underlying solver directly:

```matlab
run('dynamicapp/dynamicapp.m')
run('dynamicapp/base_code/FinalAeroelasticityCodeV5.m')
```

Per-script notes are in [docs](docs/).

> **⚠ WARNING**
> - The standalone scripts and `FinalAeroelasticityCodeV5.m` begin with `clear`, `clc` and `close all`. Running them with `run()` clears your current workspace and closes open figures. Save any variables you need before running them;
> - `FinalAeroelasticityCodeV5.m` writes `workspace_export.txt` and PNG/SVG copies of all open figures into the current folder. Existing files with the same names are overwritten without confirmation.

## Post-submission updates

Developments carried out after the submission deadline are kept in [`future_updates/`](future_updates/), so the graded deliverables (`dynamicapp/` and `standalone_scripts/`) remain unchanged. The [changelog](future_updates/CHANGELOG.md) records each extension and any later update to it, with dates and contributors.

Two extensions are currently included:

- **Web and desktop ports** ([`webapp_developement/`](future_updates/webapp_developement/)): Python versions of `dynamicapp.m`, with later refinements to the web app, available as an [interactive web application](https://dynamicapp-aeroelasticity-pylaunchable.streamlit.app/) and as a downloadable desktop application;
- **Convergence study** ([`convergence/`](future_updates/convergence/)): analysis of how the predicted critical speeds change as the number of bending and torsion coordinates increases.

## References

1. J. R. Wright and J. E. Cooper, *Introduction to Aircraft Aeroelasticity and Loads*, 2nd ed., Chichester, UK: John Wiley & Sons, 2015. The MATLAB programme `Prg_G1_Calcs.m` (Appendix G) is used as the reference for the implementation of the straight-wing aeroelastic model;
2. F. Scabbia, *Structural Dynamics and Aeroelasticity*, lecture notes, Department of Industrial Engineering, University of Padova, Padova, Italy, 2026.

<sub>Developed for the *Structural Dynamics and Aeroelasticity* course, Master's Degree in Aerospace Engineering, University of Padova.</sub>

