# Effect of Wing Sweep on Aeroelastic Stability

[![MATLAB](https://img.shields.io/badge/MATLAB-R2019a%2B-orange)](https://www.mathworks.com/products/matlab.html)
[![Version](https://img.shields.io/badge/version-v5-blue)](#version-history)
[![Licence](https://img.shields.io/badge/licence-TBD-lightgrey)](#licence)

MATLAB framework for the aeroelastic stability analysis of straight and swept wings. It computes static divergence and dynamic flutter speeds as functions of sweep angle, using reduced-order bending-torsion models with explicit aerodynamic and structural assumptions.

---

## Table of Contents

1. [Overview](#overview)
2. [Theoretical Background](#theoretical-background)
3. [Repository Structure](#repository-structure)
4. [Models and Scripts](#models-and-scripts)
5. [Interactive Application](#interactive-application)
6. [Assumptions and Limitations](#assumptions-and-limitations)
7. [Verification](#verification)
8. [Requirements](#requirements)
9. [Usage](#usage)
10. [Version History](#version-history)
11. [References](#references)
12. [Citation](#citation)
13. [Licence](#licence)

---

## Overview

Sweep is one of the most effective design parameters for transonic and high-subsonic aircraft, but it changes the aeroelastic behaviour of a wing in ways that are not captured by straight-wing intuition. Swept wings couple bending and torsion through the aerodynamic forces and through the geometry of the elastic axis, and both static divergence and dynamic flutter depend on the sweep angle.

This repository addresses the question directly: **how does wing sweep affect divergence and flutter speeds, and which modelling assumptions control the answer?** It is built around a progression of models:

- a straight-wing 2-DoF binary baseline;
- swept-wing 2-DoF and 3-DoF extensions, evaluated over $\Lambda \in [-30^\circ, +30^\circ]$;
- an interactive application that exposes each modelling choice (aerodynamic damping, lift-curve slope, structural damping, span convention, sweep terms, mode shapes) and compares the resulting predictions.

The code was developed as part of an aeroelasticity course project. The goal is not a single "correct" answer but a transparent model in which every assumption can be changed, justified and assessed.

---

## Theoretical Background

The wing is idealised as a cantilever with a fixed root, carrying a two-dimensional aerofoil section at each spanwise station (strip theory). Generalised coordinates are introduced through assumed mode shapes in the normalised spanwise coordinate $u = y_0/s_0 \in [0,1]$:

- **Bending:** $w(u,t) = \sum_i u^{i+1}\, q_{b,i}(t)$, with $i = 1$ (2-DoF) or $i = 1, 2$ (3-DoF).
- **Torsion:** $\theta(u,t) = u\, q_{t,1}(t)$.

The equations of motion take the standard form

$$
\mathbf{A}\ddot{\mathbf{q}} + \left(\rho V \mathbf{B} + \mathbf{D}\right)\dot{\mathbf{q}} + \left(\rho V^2 \mathbf{C} + \mathbf{E}\right)\mathbf{q} = \mathbf{0},
$$

where $\mathbf{A}$ is the structural inertia matrix, $\mathbf{E}$ the structural stiffness matrix, $\mathbf{D}$ the structural damping matrix, and $\mathbf{B}$ and $\mathbf{C}$ the aerodynamic damping and stiffness matrices from strip theory. Writing the system in first-order form gives the state-space matrix

$$
\dot{\mathbf{x}} = \mathbf{M}_{\text{ss}}\,\mathbf{x}, \qquad
\mathbf{M}_{\text{ss}} =
\begin{bmatrix}
\mathbf{0} & \mathbf{I} \\
-\mathbf{A}^{-1}\mathbf{K}_{\text{eff}} & -\mathbf{A}^{-1}\mathbf{C}_{\text{eff}}
\end{bmatrix},
$$

with $\mathbf{K}_{\text{eff}} = \rho V^2 \mathbf{C} + \mathbf{E}$ and $\mathbf{C}_{\text{eff}} = \rho V \mathbf{B} + \mathbf{D}$.

**Critical speeds**

- **Static divergence:** the speed at which $\det(\rho V^2 \mathbf{C} + \mathbf{E}) = 0$, identified by the first sign change of the determinant.
- **Dynamic flutter:** the speed at which the damping ratio $\zeta = -100\,\mathrm{Re}(\lambda)/|\lambda|$ of an oscillatory mode ($f > 0.1$ Hz) first crosses zero from above. Flutter is accepted only if $V_{\text{flu}} < V_{\text{div}}$.

Modal branches are tracked between consecutive speeds by minimising the complex distance between eigenvalues, so that frequency and damping curves remain continuous.

---

## Repository Structure

```text
effect-of-wing-sweep/
├── README.md                                  # Project overview and documentation
├── dynamicapp/
│   ├── dynamicapp.m                           # Interactive App Designer GUI (v5)
│   └── base_code/
│       └── FinalAeroelasticityCodeV5.m        # Standalone CLI solver used by the app
├── standalone_scripts/
│   ├── unswept.m                              # Straight-wing 2-DoF baseline (Λ = 0°)
│   ├── swept_2dof.m                           # Swept-wing 2-DoF model (Λ ∈ [−30°, +30°])
│   └── swept_3dof.m                           # Swept-wing 3-DoF Rayleigh–Ritz model
├── docs/                                      # Extended documentation and notes
└── future_updates/
    └── PostSubmission_updates.md              # Changelog and post-submission development
```

| Component | Path | Purpose |
| :--- | :--- | :--- |
| Interactive application | [`dynamicapp/dynamicapp.m`](./dynamicapp/dynamicapp.m) | GUI for 2- to 4-DoF analysis, assumption comparison and export |
| Core solver | [`dynamicapp/base_code/FinalAeroelasticityCodeV5.m`](./dynamicapp/base_code/FinalAeroelasticityCodeV5.m) | Command-line implementation of the v5 solver |
| Straight-wing baseline | [`standalone_scripts/unswept.m`](./standalone_scripts/unswept.m) | 2-DoF straight-wing $V$-$f$ and $V$-$g$ analysis |
| Swept, 2-DoF | [`standalone_scripts/swept_2dof.m`](./standalone_scripts/swept_2dof.m) | Swept-wing analysis with divergence and flutter prediction |
| Swept, 3-DoF | [`standalone_scripts/swept_3dof.m`](./standalone_scripts/swept_3dof.m) | Adds a second bending mode to the swept-wing model |
| Change log | [`future_updates/PostSubmission_updates.md`](./future_updates/PostSubmission_updates.md) | Development history after the submission deadline |

---

## Models and Scripts

The scripts form a progression. Each adds one physical ingredient to the previous one, so the effect of each assumption can be isolated.

<details>
<summary><b>unswept.m</b>: straight-wing 2-DoF binary model (Λ = 0°)</summary>

**Purpose.** Baseline straight-wing analysis, against which the swept models are verified.

**Generalised coordinates.** Bending $(y_0/s_0)^2$ and torsion.

**Method.** Assembles the $4 \times 4$ state-space matrix over the airspeed range. Eigenvalues are tracked by minimising complex distance over all permutations.

**Outputs.** $V$-$f$ plot (frequency versus airspeed) and $V$-$g$ plot (damping ratio versus airspeed).

**Options.** Structural damping is toggled with `damping_Y_N` and defined through Rayleigh coefficients from $z_1$ and $z_2$. The unsteady aerodynamic damping term is `Mthetadot = -1.2`.

**Scope.** Straight wing only. No sweep study and no critical speeds.

</details>

<details>
<summary><b>swept_2dof.m</b>: swept-wing 2-DoF binary model</summary>

**Purpose.** Introduces sweep into the 2-DoF formulation and computes critical speeds as functions of sweep angle.

**Generalised coordinates.** Bending $(y_0/s_0)^2$ and torsion. The projected semi-span $s$ is fixed, and the structural length is $s_0 = s/\cos\Lambda$.

**Method.** Assembles the $4 \times 4$ state-space matrix at each airspeed and sweep angle, with eigenvalue tracking as in `unswept.m`.

**Critical speeds.**
- *Divergence:* first sign change of $\det(\rho V^2 \mathbf{C} + \mathbf{E})$.
- *Flutter:* first zero-crossing of the damping ratio of an oscillatory mode ($f > 0.1$ Hz), accepted only below the divergence speed.

**Outputs.** Summary table of $V_{\text{div}}$ and $V_{\text{flu}}$ against $\Lambda$, $V$-$f$ and $V$-$g$ plots with critical-speed markers, and a plot of critical speeds versus sweep angle.

</details>

<details>
<summary><b>swept_3dof.m</b>: swept-wing 3-DoF Rayleigh–Ritz model</summary>

**Purpose.** Tests whether the 2-DoF prediction is sensitive to the bending shape. A second bending mode is added, following the Rayleigh–Ritz approach.

**Generalised coordinates.** Bending mode 1 $(y_0/s_0)^2$, bending mode 2 $(y_0/s_0)^3$, and torsion.

**Method.** Assembles the $6 \times 6$ state-space matrix. The divergence and flutter criteria, the damping conventions and the eigenvalue tracking are the same as in `swept_2dof.m`.

**Outputs.** Same set as `swept_2dof.m`.

**Purpose of the comparison.** Differences between the 2-DoF and 3-DoF results indicate how much of the predicted trend depends on the assumed shape functions.

</details>

<details>
<summary><b>dynamicapp.m</b>: interactive application (v5)</summary>

**Purpose.** Exposes every modelling assumption as a control, so that their effect on $V_{\text{div}}$ and $V_{\text{flu}}$ can be compared directly. Details are in the next section.

</details>

---

## Interactive Application

`dynamicapp.m` is an App Designer interface (`DynamicApp_Aeroelasticity`) built on [`FinalAeroelasticityCodeV5.m`](./dynamicapp/base_code/FinalAeroelasticityCodeV5.m).

**Numerical method**
- Fixed planform-mass inertia matrix, $\mathbf{A} = m\,s\,\hat{\mathbf{A}}$, so that the semi-wing mass is independent of sweep.
- 12-point Gauss–Legendre quadrature for all assumed-shape integrals (2-, 3- and 4-DoF).
- Eigenvalue tracking with `matchpairs`, with masking of round-off jumps.
- $V_{\text{div}}$ and $V_{\text{flu}}$ refined by linear interpolation.

**Configurable assumptions**

| Assumption | Options |
| :--- | :--- |
| Aerodynamic damping | None ($\mathbf{B} = \mathbf{0}$), quasi-steady ($M_{\dot\theta} = 0$), unsteady ($M_{\dot\theta} = -1.2$) |
| Lift-curve slope | 2-D thin-aerofoil ($a = 2\pi$), 3-D finite wing ($a_w$) |
| Structural damping | None ($\zeta = 0\%$), proportional Rayleigh ($\zeta = 1\%$) |
| Span convention | Projected span fixed, or structural span fixed |
| Sweep terms in $\mathbf{B}$ | Consistent swept form, or straight-wing form with $s_0$ |
| Mode shapes | 2-DoF, 3-DoF, 4-DoF |

**Refinement sequence.** The app opens at Step 2 of a four-step progression, from a coarse quasi-steady 2-DoF model to a 3-D finite-wing 3-DoF model, all with $\zeta = 1\%$. Each step can be run and exported in one batch.

**Interface tabs**
1. Critical speeds versus sweep angle.
2. $V$-$f$ with adjustable $|\Lambda|$.
3. $V$-$g$ with adjustable $|\Lambda|$.
4. Assumptions and trade-offs, with a filterable table of the alternatives and their effect on $V_{\text{div}}$ and $V_{\text{flu}}$.
5. Closed-form matrices and live LaTeX source, with export to a two-page A4 vector PDF.

**Export.** Plots are saved as 300 dpi PNG, with optional vector SVG, to `Export DynamicApp` beside `dynamicapp.m`.

---

## Assumptions and Limitations

The predictions depend on the modelling choices below. Each one is a deliberate simplification, and each has a known effect on the results.

| Assumption | Justification | Principal limitation |
| :--- | :--- | :--- |
| Fixed-root cantilever | Isolates the wing dynamics from fuselage flexibility | Fuselage-wing coupling and rigid-body modes are neglected; the fixed-root frequencies are therefore higher than in a free-root model |
| Strip theory with 2-D aerofoil loads | Standard reduced-order approach, consistent with the course | Ignores finite-span effects in the unsteady loads; the 3-D finite-wing option only scales the lift-curve slope |
| Unsteady damping $M_{\dot\theta} = -1.2$ | Captures the pitch-rate aerodynamic damping | Assumes a fixed reduced frequency; no dependence on $k = \omega c/2V$ |
| Assumed polynomial mode shapes | Keeps the model low-dimensional | The shape is fixed a priori; results can change if the true modes differ (the 2- and 3-DoF comparison quantifies this) |
| Proportional (Rayleigh) structural damping | Simple, widely used | Calibrated only to the first two wind-off modes |
| Projected span fixed, or structural span fixed | Two physically distinct conventions for sweep | Changes the planform area and aspect ratio with $\Lambda$; the choice must be stated when comparing results |
| Linear aeroelastic model | Gives the classical divergence and flutter speeds | Neglects transonic effects, stall, buffeting and structural nonlinearities, which can change the flutter boundary |
| Critical-speed criteria | Divergence from the static determinant; flutter from the damping zero-crossing | The flutter threshold $f > 0.1$ Hz is a numerical filter, and flutter is accepted only below divergence |

---

## Verification

- **Zero-sweep consistency.** At $\Lambda = 0^\circ$, the swept formulations reduce to the straight-wing model in `unswept.m` for identical input data. This is the baseline check for every swept result.
- **Mode-shape sensitivity.** The 2-DoF and 3-DoF results are compared to quantify the influence of the assumed bending shape.
- **Assumption sensitivity.** The application allows each assumption to be switched independently, so the contribution of each can be isolated.

Results and error estimates are reported in the project report. Quantitative verification data are not included in this repository.

---

## Requirements

- **MATLAB** R2019a or later. The function `matchpairs` is required by the interactive application.
- **App Designer** UI components for `dynamicapp.m`.
- The standalone scripts (`unswept.m`, `swept_2dof.m`, `swept_3dof.m`) need no additional toolboxes.

---

## Usage

Run the standalone analyses from the MATLAB Command Window:

```matlab
run('standalone_scripts/unswept.m')
run('standalone_scripts/swept_2dof.m')
run('standalone_scripts/swept_3dof.m')
```

Launch the interactive application, or the underlying solver:

```matlab
run('dynamicapp/dynamicapp.m')
run('dynamicapp/base_code/FinalAeroelasticityCodeV5.m')
```

The default parameters are set in the scripts and can be changed in the parameter block at the top of each file. The application reads them from its own configuration panel.

---

## Version History

| Version | Scope |
| :--- | :--- |
| v5 | Interactive application with fixed planform-mass inertia, 2- to 4-DoF models, Gauss–Legendre quadrature and full export. Current release. |
| v4 and earlier | Development versions; see [`future_updates/PostSubmission_updates.md`](./future_updates/PostSubmission_updates.md). |

Further details are in [`docs/`](./docs/).

---

## References

1. Wright, J. R. and Cooper, J. E. (2015). *Introduction to Aircraft Aeroelasticity and Loads*, 2nd ed. Chichester: John Wiley & Sons. Relevant sections: Section 7.4 (swept-strip formulation), Chapter 10 (binary flutter model) and Chapter 11 (flutter characteristics). The MATLAB programs in Appendix G were used as the starting point for the straight-wing model.

2. Scabbia, F. *Aeroelasticity lecture notes*, University of Padua, academic year 2026/2027.


---



---

## Licence

[To be defined.]
