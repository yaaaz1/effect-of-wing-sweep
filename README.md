# Effect of Wing Sweep on Divergence and Flutter Speeds

[![MATLAB](https://img.shields.io/badge/MATLAB-R2019a%2B-orange)](https://www.mathworks.com/products/matlab.html)

MATLAB framework for the aeroelastic stability analysis of straight and swept wings. It computes static divergence and dynamic flutter speeds for sweep angles from $\Lambda = -30^\circ$ to $+30^\circ$, using reduced-order bending-torsion models with explicit aerodynamic and structural assumptions.

---

## Table of Contents

1. [Overview](#overview)
2. [Repository Structure](#repository-structure)
3. [Mathematical Model](#mathematical-model)
4. [Validation](#validation)
5. [Numerical Results](#numerical-results)
6. [3-DOF Extension](#3-dof-extension)
7. [Interactive Application](#interactive-application)
8. [Assumptions and Limitations](#assumptions-and-limitations)
9. [Requirements](#requirements)
10. [Usage](#usage)
11. [Conclusions](#conclusions)
12. [References](#references)

---

## Overview

Wing sweep changes the coupling between bending and torsion, and therefore the stability boundaries of a cantilevered wing. This repository models a uniform, untapered wing with fixed root and studies how forward and backward sweep, from $\Lambda = -30^\circ$ to $+30^\circ$, affect divergence and flutter speeds.

The analysis has two goals:

- **Primary:** quantify the effect of sweep on divergence and flutter speeds for a fixed-root wing with fixed structural parameters.
- **Additional:** assess how sensitive the predictions are to the assumed bending shape, by extending the 2-DOF model to 3-DOF.

The analysis starts from a 2-DOF bending-torsion model, verifies it against the straight-wing formulation and the analytical divergence speed at zero sweep, then adds a second bending mode. Divergence is comparatively insensitive to the bending representation; flutter is not.

---

## Repository Structure

```text
effect-of-wing-sweep/
├── README.md
├── docs/                                  # Notes for each script and the application
│   ├── unswept.txt
│   ├── swept_2dof.txt
│   ├── swept_3dof.txt
│   └── dynamicapp.txt
├── future_updates/                        # Post-submission developments 
│    └── PostSubmission_updates.md         # Update log and post-submission changelog
├── standalone_scripts/
│   ├── unswept.m                          # Straight-wing 2-DOF baseline (Λ = 0°)
│   ├── swept_2dof.m                       # Swept-wing 2-DOF model (Λ ∈ [−30°, +30°])
│   └── swept_3dof.m                       # Swept-wing 3-DOF model
└── dynamicapp/
    ├── dynamicapp.m                       # Interactive App Designer GUI (v5)
    └── base_code/
        └── FinalAeroelasticityCodeV5.m    # Command-line solver used by the app
```

| Component | Path | Purpose | Notes |
| :--- | :--- | :--- | :--- |
| Straight-wing baseline | [`standalone_scripts/unswept.m`](./standalone_scripts/unswept.m) | 2-DOF $V$-$f$ and $V$-$g$ analysis at $\Lambda = 0^\circ$ | [`docs/unswept.txt`](./docs/unswept.txt) |
| Swept, 2-DOF | [`standalone_scripts/swept_2dof.m`](./standalone_scripts/swept_2dof.m) | Critical speeds versus sweep angle | [`docs/swept_2dof.txt`](./docs/swept_2dof.txt) |
| Swept, 3-DOF | [`standalone_scripts/swept_3dof.m`](./standalone_scripts/swept_3dof.m) | Adds a cubic bending shape to the 2-DOF model | [`docs/swept_3dof.txt`](./docs/swept_3dof.txt) |
| Interactive application | [`dynamicapp/dynamicapp.m`](./dynamicapp/dynamicapp.m) | GUI for 2- to 4-DOF analysis and assumption comparison | [`docs/dynamicapp.txt`](./docs/dynamicapp.txt) |
| Core solver | [`dynamicapp/base_code/FinalAeroelasticityCodeV5.m`](./dynamicapp/base_code/FinalAeroelasticityCodeV5.m) | Command-line implementation of the v5 solver | Used by the application |

---

## Mathematical Model

### Geometry and kinematics

The wing is a uniform cantilever of chord $c$ with fixed root. For sweep angle $\Lambda$, the projected semi-span $s$ is held constant, so the planform area $S = 2sc$ does not change with sweep. The structural semi-span along the elastic axis is

$$
s_0 = \frac{s}{\cos\Lambda}, \qquad y = y_0 \cos\Lambda.
$$

For the 2-DOF model the generalised coordinates are $\mathbf{q} = [q_b, q_t]^T$, with displacement field

$$
z(x, y_0, t) = \left(\frac{y_0}{s_0}\right)^2 q_b(t) + \left(\frac{y_0}{s_0}\right)(x - x_f)\, q_t(t),
$$

where $q_b$ is the wing-tip bending displacement and $q_t$ the wing-tip torsional rotation about the elastic axis. The effective incidence of each strip includes the bending slope:

$$
\alpha(y_0) = \theta_0 + \frac{y_0}{s_0}\, q_t \cos\Lambda + \frac{2y_0}{s_0^2}\, q_b \sin\Lambda.
$$

### Equations of motion

Lagrange's equations give

$$
\mathbf{A}\ddot{\mathbf{q}} + \left(\rho V \mathbf{B} + \mathbf{D}\right)\dot{\mathbf{q}} + \left(\rho V^2 \mathbf{C} + \mathbf{E}\right)\mathbf{q} = \mathbf{0},
$$

where $\mathbf{A}$ is the inertia matrix, $\mathbf{E}$ the structural stiffness, $\mathbf{D}$ the structural damping, and $\mathbf{B}$, $\mathbf{C}$ the aerodynamic damping and stiffness matrices. Structural damping is Rayleigh, $\mathbf{D} = \alpha\mathbf{A} + \beta\mathbf{E}$ (Wright and Cooper, 2015, Section 10.5.6), with modal damping ratios $\zeta_1 = \zeta_2 = 1\%$.

The inertia matrix is independent of sweep because $s$ is fixed. The stiffness matrix depends on $s_0$, because bending and torsion develop along the actual length of the swept elastic axis. The aerodynamic matrices $\mathbf{B}$ and $\mathbf{C}$ depend on $\Lambda$ through $\sin\Lambda$ and $\cos\Lambda$; their leading terms in $\sin\Lambda$ change sign with the direction of sweep. The unsteady pitch-rate term is $M_{\dot\theta} = -1.2$.

### Eigenvalue problem and critical speeds

The second-order system is written in first-order form, $\dot{\mathbf{x}} = \mathbf{M}_{\text{ss}}\mathbf{x}$, with $\mathbf{x} = [\mathbf{q}^T, \dot{\mathbf{q}}^T]^T$. At each airspeed the eigenvalues $\lambda_j = \sigma_j \pm i\omega_j$ give the frequency and damping ratio of each mode:

$$
f_j = \frac{|\omega_j|}{2\pi}, \qquad \zeta_j = -\frac{\sigma_j}{\sqrt{\sigma_j^2 + \omega_j^2}}.
$$

- **Flutter speed $V_F$:** the lowest airspeed at which the damping ratio of an oscillatory mode ($f > 0.1$ Hz) falls to zero.
- **Divergence speed $V_D$:** the first airspeed at which $\det(\rho V^2\mathbf{C} + \mathbf{E})$ changes sign.

Flutter is accepted only if $V_F < V_D$. Eigenvalues are tracked between consecutive airspeeds to keep each modal branch continuous.

---

## Validation

The swept-wing formulation is verified at $\Lambda = 0^\circ$, where it must reduce to the straight-wing model for identical input data. The analytical divergence speed of a straight rectangular wing with linear torsional deformation (Wright and Cooper, 2015, Section 7.2.1) provides an independent check:

$$
V_D = \sqrt{\frac{6\,GJ}{\rho\, c\, x_A\, a\, s^2}} = \sqrt{\frac{6 \times 1.98\times 10^6}{1.225 \times 2.0 \times 0.480 \times 2\pi \times 7.5^2}} = 169.06 \text{ m/s}.
$$

| Formulation | $f_1$ [Hz] | $f_2$ [Hz] | $V_D$ [m/s] | $V_F$ [m/s] |
| :--- | :---: | :---: | :---: | :---: |
| Straight-wing baseline (`unswept.m`) | 6.302 | 6.717 | 169.06 | – |
| Swept-wing model at $\Lambda = 0^\circ$ (`swept_2dof.m`) | 6.302 | 6.717 | 169.06 | – |
| Analytical solution | 6.313 | 6.953 | 169.06 | – |

The two numerical formulations agree exactly, and the divergence speed agrees with the analytical value. The first natural frequency differs from the analytical value by about 0.2%, the second by about 3.5%. The 2-DOF model identifies no flutter at zero sweep.

---

## Numerical Results

Sweep angles range from $-30^\circ$ to $+30^\circ$ in steps of $5^\circ$, with airspeeds from 1 to 250 m/s in steps of 0.1 m/s. Negative $\Lambda$ is forward sweep, positive $\Lambda$ is backward sweep. Damping is $\zeta = 1\%$ throughout.

**Table 1.** Divergence and flutter speeds [m/s]. A dash indicates no flutter within the speed range.

| Model | Speed | −30 | −25 | −20 | −15 | −10 | −5 | 0 | +5 | +10 | +15 | +20 | +25 | +30 |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2-DOF | $V_D$ | 164.90 | 164.70 | 164.70 | 165.05 | 165.84 | 167.15 | 169.06 | 171.67 | 175.08 | 179.46 | 185.07 | 192.31 | 201.86 |
| 2-DOF | $V_F$ | 57.88 | 55.21 | – | – | – | – | – | – | – | – | – | 49.51 | 53.25 |
| 3-DOF | $V_D$ | 161.15 | 161.78 | 162.49 | 163.45 | 164.79 | 166.63 | 169.06 | 172.23 | 176.30 | 181.50 | 188.21 | 197.05 | 209.13 |
| 3-DOF | $V_F$ | 83.22 | 78.85 | 74.89 | 71.51 | 68.89 | 67.16 | 66.38 | 66.58 | 67.73 | 69.74 | 72.49 | 75.80 | 79.50 |

### Divergence

Divergence falls slightly with forward sweep, reaching a minimum of 164.70 m/s between $\Lambda = -25^\circ$ and $-20^\circ$. It then rises steadily with backward sweep, to about 202 m/s at $\Lambda = +30^\circ$. The asymmetry comes from the sign-dependent terms of the aerodynamic stiffness matrix $\mathbf{C}$.

### Flutter

In the 2-DOF model, flutter appears only at $\Lambda = -30^\circ$, $-25^\circ$, $+25^\circ$ and $+30^\circ$, with different speeds for forward and backward sweep. At $\Lambda = -30^\circ$ and $+30^\circ$ the torsion-mode damping falls to zero at 57.88 m/s and 53.25 m/s respectively. Its onset depends on the combined effect of $\mathbf{B}$, $\mathbf{C}$ and the structural matrices on the damping of the coupled modes.

### Modal behaviour with airspeed

At $\Lambda = 0^\circ$ the two modal frequencies stay separated and both damping ratios remain positive. At $\Lambda = \pm 30^\circ$ the frequencies approach each other as airspeed increases. The sweep therefore changes not only the critical speed but also how the modes interact before instability.

These predictions should be read as trends rather than exact values, given the strip-theory and two-mode assumptions.

---

## 3-DOF Extension

The 2-DOF model restricts bending to the single quadratic shape $(y_0/s_0)^2$, which fixes the spanwise bending slope that drives bend-twist coupling. `swept_3dof.m` adds a cubic bending term $(y_0/s_0)^3$ with coordinate $q_{b2}$:

$$
z(x, y_0, t) = \left(\frac{y_0}{s_0}\right)^2 q_{b1}(t) + \left(\frac{y_0}{s_0}\right)^3 q_{b2}(t) + \left(\frac{y_0}{s_0}\right)(x - x_f)\, q_t(t).
$$

The generalised coordinates become $\mathbf{q} = [q_{b1}, q_{b2}, q_t]^T$, the matrices are $3\times 3$, and the state-space system is $6\times 6$. The critical-speed criteria are unchanged.

Key differences from the 2-DOF results:

- **Zero sweep.** The 2-DOF model predicts no flutter below 250 m/s; the 3-DOF model predicts flutter at 66.38 m/s. The absence of flutter in the 2-DOF baseline comes from the stiffness imposed by the quadratic shape, not from true dynamic stability.
- **Full sweep range.** The 3-DOF model predicts flutter at every sweep angle, whereas the 2-DOF model detects it only at $\Lambda = \pm 25^\circ$ and $\pm 30^\circ$.
- **Divergence.** The two models agree closely, differing slightly at high $|\Lambda|$.

Flutter is therefore much more sensitive to the assumed bending shape than divergence is.

A four-coordinate extension (cubic bending plus quadratic twist) is implemented in the interactive application, but its results are not reported here. Convergence with respect to the number of bending coordinates is left to future work.

---

## Interactive Application

`dynamicapp/dynamicapp.m` is an App Designer interface (`DynamicApp_Aeroelasticity`) built on [`FinalAeroelasticityCodeV5.m`](./dynamicapp/base_code/FinalAeroelasticityCodeV5.m). It exposes each modelling assumption as a control, so their effect on $V_D$ and $V_F$ can be compared directly. Detailed notes are in [`docs/dynamicapp.txt`](./docs/dynamicapp.txt).

**Numerical method**

- Fixed planform-mass inertia matrix, $\mathbf{A} = m\,s\,\hat{\mathbf{A}}$.
- 12-point Gauss-Legendre quadrature for all assumed-shape integrals (2-, 3- and 4-DOF).
- Eigenvalue tracking with `matchpairs`, with NaN masking of round-off jumps.
- $V_D$ and $V_F$ refined by linear interpolation.

**Configurable assumptions**

| Assumption | Options |
| :--- | :--- |
| Aerodynamic damping | None ($\mathbf{B} = \mathbf{0}$); quasi-steady ($M_{\dot\theta} = 0$); unsteady ($M_{\dot\theta} = -1.2$) |
| Lift-curve slope | 2-D thin-aerofoil ($a = 2\pi$); 3-D finite wing ($a_w$) |
| Structural damping | None ($\zeta = 0\%$); proportional Rayleigh ($\zeta = 1\%$) |
| Span convention | Projected span fixed, or structural span fixed |
| Sweep terms in $\mathbf{B}$ | Consistent swept form, or straight-wing form with $s_0$ |
| Mode shapes | 2-DOF, 3-DOF, 4-DOF |

The app opens at Step 2 of a four-step refinement sequence, from a coarse quasi-steady 2-DOF model to a 3-D finite-wing 3-DOF model, all with $\zeta = 1\%$. Each step can be run and exported in one batch.

**Tabs:** critical speeds versus sweep; $V$-$f$ and $V$-$g$ at an adjustable $|\Lambda|$; a filterable table of assumptions and trade-offs; and the closed-form matrices with live LaTeX source and a two-page A4 vector PDF export.

**Export:** plots as 300 dpi PNG, with optional vector SVG, saved to a `Export DynamicApp` folder beside `dynamicapp.m`.

---

## Assumptions and Limitations

| Assumption | Justification | Principal limitation |
| :--- | :--- | :--- |
| Fixed-root cantilever with a symmetric aerofoil | Isolates wing dynamics and removes camber zero-lift effects | Fuselage flexibility and rigid-body modes are neglected |
| Strip theory with 2-D loads, $a = 2\pi$ | Standard reduced-order approach | No spanwise flow or inter-section coupling; the 3-D option only scales the lift-curve slope |
| Incompressible, subsonic flow up to 250 m/s | Classical theory covers the speed range of interest | No compressibility, transonic or stall effects |
| Linearised aerodynamics, $M_{\dot\theta} = -1.2$ | Captures pitch-rate aerodynamic damping | Fixed reduced frequency; no dependence on $k = \omega c / 2V$ |
| Uniform structure, invariant with sweep | Attributes stability changes primarily to sweep | Real wings are tapered and non-uniform |
| Assumed polynomial mode shapes | Keeps the model low-dimensional | Results depend on the shape (see [3-DOF Extension](#3-dof-extension)) |
| Rayleigh damping, $\zeta = 1\%$ | Simple and widely used | Calibrated only to the first two wind-off modes |
| Projected span fixed | Keeps planform area and mass constant | Structural span changes with sweep; the alternative convention is available in the app |
| Divergence from a sign change of $\det(\rho V^2\mathbf{C} + \mathbf{E})$; flutter from zero damping of an oscillatory mode | Standard criteria for the linear model | The 0.1 Hz frequency threshold is a numerical filter; flutter is accepted only below divergence |

The predictions depend on these choices, and different defensible assumptions lead to different results. The application is designed to make that dependence visible.

---

## Requirements

- **MATLAB** R2019a or later. `matchpairs` is required by the interactive application.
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

Launch the interactive application or the underlying solver:

```matlab
run('dynamicapp/dynamicapp.m')
run('dynamicapp/base_code/FinalAeroelasticityCodeV5.m')
```

Parameters are set in the block at the top of each script. The application reads them from its configuration panel.

Per-script notes: [`unswept.txt`](./docs/unswept.txt), [`swept_2dof.txt`](./docs/swept_2dof.txt), [`swept_3dof.txt`](./docs/swept_3dof.txt), [`dynamicapp.txt`](./docs/dynamicapp.txt).

---

## Conclusions

- Forward and backward sweep affect divergence and flutter differently. Divergence rises steadily with backward sweep and falls only slightly with forward sweep.
- Flutter in the 2-DOF model appears only at the largest sweep magnitudes. The 3-DOF model predicts flutter across the whole sweep range, including zero sweep.
- The sensitivity of flutter to the bending representation is much larger than that of divergence. Convergence with respect to the number of bending coordinates should be checked before drawing quantitative conclusions.
- Future work: convergence study with the four-coordinate model, relaxation of the strip-theory assumption, and inclusion of a rigid-body mode.

---

## References

1. Wright, J. R. and Cooper, J. E. (2015). *Introduction to Aircraft Aeroelasticity and Loads*, 2nd ed. Chichester, UK: John Wiley & Sons. Appendix G provided the MATLAB program on which the straight-wing model is based.
2. Scabbia, F. (2026). *Structural Dynamics and Aeroelasticity*, lecture notes. Department of Industrial Engineering, University of Padua, Padua, Italy.

<sub>Developed for the Structural Dynamics and Aeroelasticity course, Master's Degree in Aerospace Engineering, University of Padua.</sub>
