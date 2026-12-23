# Effect of Wing Sweep on Divergence and Flutter Speeds

[![MATLAB](https://img.shields.io/badge/MATLAB-R2019a%2B-orange)](https://www.mathworks.com/products/matlab.html)
[![Version](https://img.shields.io/badge/version-v5-blue)](#version-history)

MATLAB framework for the aeroelastic stability analysis of straight and swept wings. It computes static divergence and dynamic flutter speeds over sweep angles from $-30^\circ$ to $+30^\circ$, using reduced-order bending-torsion models with explicit aerodynamic and structural assumptions.

Developed as the aeroelasticity project for the Master's Degree in Aerospace Engineering, University of Padua (Structural Dynamics and Aeroelasticity, 2026).

---

## Table of Contents

1. [Abstract](#abstract)
2. [Introduction](#introduction)
3. [Repository Structure](#repository-structure)
4. [Mathematical Model](#mathematical-model)
5. [Validation](#validation)
6. [Numerical Results](#numerical-results)
7. [Model Refinement: 3-DOF Extension](#model-refinement-3-dof-extension)
8. [Interactive Application](#interactive-application)
9. [Assumptions and Limitations](#assumptions-and-limitations)
10. [Requirements](#requirements)
11. [Usage](#usage)
12. [Conclusions](#conclusions)
13. [References](#references)
14. [Citation](#citation)
15. [Licence](#licence)

---

## Abstract

Wing sweep changes the coupling between bending and torsion and therefore the stability boundaries of a cantilevered wing. This repository models a uniform, untapered wing with fixed root and analyses how forward and backward sweep, from $\Lambda = -30^\circ$ to $+30^\circ$, affect divergence and flutter speeds. The analysis starts from a 2-DOF bending-torsion model, verifies it against the straight-wing formulation and the analytical divergence speed at zero sweep, and then adds a second bending mode to test the sensitivity of the predictions to the assumed bending shape. Divergence is comparatively insensitive to the bending representation; flutter is not.

---

## Introduction

Flutter is a dynamic instability in which aerodynamic forces feed energy into a coupled structural mode, causing its damping to fall to zero. Divergence is a static instability in which aerodynamic loading increases torsional deformation until the structure loses stiffness. Sweep matters for both because it introduces odd-in-$\sin\Lambda$ terms into the aerodynamic stiffness matrix, so forward and backward sweep couple bending and torsion differently.

The repository has two goals:

- **Primary:** quantify the effect of sweep on divergence and flutter speeds for a fixed-root wing with fixed structural parameters.
- **Additional:** assess how sensitive the predictions are to the assumed bending shape, by extending the 2-DOF model to 3-DOF.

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
│   ├── unswept.m                              # Straight-wing 2-DOF baseline (Λ = 0°)
│   ├── swept_2dof.m                           # Swept-wing 2-DOF model (Λ ∈ [−30°, +30°])
│   └── swept_3dof.m                           # Swept-wing 3-DOF model (additional bending mode)
├── docs/                                      # Extended documentation for each script
└── future_updates/
    └── PostSubmission_updates.md              # Changelog after the submission deadline
```

| Component | Path | Purpose |
| :--- | :--- | :--- |
| Straight-wing baseline | [`standalone_scripts/unswept.m`](./standalone_scripts/unswept.m) | 2-DOF $V$-$f$ and $V$-$g$ analysis at $\Lambda = 0^\circ$ |
| Swept, 2-DOF | [`standalone_scripts/swept_2dof.m`](./standalone_scripts/swept_2dof.m) | Critical speeds versus sweep angle |
| Swept, 3-DOF | [`standalone_scripts/swept_3dof.m`](./standalone_scripts/swept_3dof.m) | Adds a cubic bending shape to the 2-DOF model |
| Interactive application | [`dynamicapp/dynamicapp.m`](./dynamicapp/dynamicapp.m) | GUI for 2- to 4-DOF analysis and assumption comparison |
| Core solver | [`dynamicapp/base_code/FinalAeroelasticityCodeV5.m`](./dynamicapp/base_code/FinalAeroelasticityCodeV5.m) | Command-line implementation of the v5 solver |
| Change log | [`future_updates/PostSubmission_updates.md`](./future_updates/PostSubmission_updates.md) | Development history after submission |

Detailed notes for each script are in [`docs/`](./docs/).

---

## Mathematical Model

### Geometry and kinematics

The wing is a uniform cantilever of chord $c$ with fixed root. For sweep angle $\Lambda$, the projected semi-span $s$ is held constant, so the planform area $S = 2sc$ does not change with sweep. The structural semi-span along the elastic axis is

$$
s_0 = \frac{s}{\cos\Lambda}, \qquad y = y_0 \cos\Lambda.
$$

The generalised coordinates are $\mathbf{q} = [q_b, q_t]^T$ for the 2-DOF model, with the displacement field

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

where $\mathbf{A}$ is the inertia matrix, $\mathbf{E}$ the stiffness matrix, $\mathbf{D}$ the structural damping matrix, and $\mathbf{B}$, $\mathbf{C}$ the aerodynamic damping and stiffness matrices. Structural damping is Rayleigh, $\mathbf{D} = \alpha\mathbf{A} + \beta\mathbf{E}$ (Wright and Cooper, 2015, Section 10.5.6), with modal damping ratios $\zeta_1 = \zeta_2 = 1\%$.

For the 2-DOF model:

$$
\mathbf{A} = m \begin{bmatrix}
\dfrac{sc}{5} & \dfrac{s}{4}\left(\dfrac{c^2}{2} - c\,x_f\right) \\[10pt]
\dfrac{s}{4}\left(\dfrac{c^2}{2} - c\,x_f\right) & \dfrac{s}{3}\left(\dfrac{c^3}{3} - c^2 x_f + x_f^2 c\right)
\end{bmatrix},
\qquad
\mathbf{E} = \begin{bmatrix}
\dfrac{4EI}{s_0^3} & 0 \\[10pt]
0 & \dfrac{GJ}{s_0}
\end{bmatrix}.
$$

The inertia matrix is independent of sweep because $s$ is fixed. The stiffness matrix depends on $s_0$, because bending and torsion develop along the actual length of the swept elastic axis.

The aerodynamic stiffness matrix is

$$
\mathbf{C} = \frac{1}{2}\, c\, a \cos\Lambda
\begin{bmatrix}
2\sin\Lambda\!\left(\dfrac{1}{4} - \dfrac{2r}{3} + \dfrac{r^2}{2}\right) & s_0\cos\Lambda\!\left(\dfrac{1}{4} - \dfrac{2r}{3} + \dfrac{r^2}{2}\right) \\[12pt]
-2x_A\cos\Lambda\sin\Lambda\!\left(\dfrac{1}{3} - \dfrac{r}{2}\right) & -x_A s_0\cos^2\Lambda\!\left(\dfrac{1}{3} - \dfrac{r}{2}\right)
\end{bmatrix},
$$

with $r = x_A \sin\Lambda / s_0$, $x_A = x_f - c/4$, and $a$ the lift-curve slope. The aerodynamic damping matrix includes the unsteady pitch-rate term $M_{\dot\theta} = -1.2$:

$$
\mathbf{B} = \begin{bmatrix}
\dfrac{1}{2}\,c\,a\,s_0\cos\Lambda\!\left(\dfrac{1}{5} - \dfrac{r}{2} + \dfrac{r^2}{3}\right) & 0 \\[12pt]
-\dfrac{1}{2}\,c\,a\,x_A s_0\cos^2\Lambda\!\left(\dfrac{1}{4} - \dfrac{r}{3}\right) & -\dfrac{c^3 s_0\cos^3\Lambda\, M_{\dot\theta}}{24}
\end{bmatrix}.
$$

### Eigenvalue problem and critical speeds

The second-order system is written in first-order form, $\dot{\mathbf{x}} = \mathbf{M}_{\text{ss}}\mathbf{x}$, with $\mathbf{x} = [\mathbf{q}^T, \dot{\mathbf{q}}^T]^T$ and

$$
\mathbf{M}_{\text{ss}} = \begin{bmatrix}
\mathbf{0} & \mathbf{I} \\
-\mathbf{A}^{-1}\left(\rho V^2\mathbf{C} + \mathbf{E}\right) & -\mathbf{A}^{-1}\left(\rho V\mathbf{B} + \mathbf{D}\right)
\end{bmatrix}.
$$

At each airspeed, the eigenvalues $\lambda_j = \sigma_j \pm i\omega_j$ give the frequency and damping ratio of each mode:

$$
f_j = \frac{|\omega_j|}{2\pi}, \qquad \zeta_j = -\frac{\sigma_j}{\sqrt{\sigma_j^2 + \omega_j^2}} \times 100\%.
$$

- **Flutter** speed $V_F$: the lowest airspeed at which the damping ratio of an oscillatory mode reaches zero. Oscillatory modes are those with $f > 0.1$ Hz.
- **Divergence** speed $V_D$: the first airspeed at which $\det(\rho V^2\mathbf{C} + \mathbf{E}) = 0$, detected as a sign change of the determinant.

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

The two numerical formulations agree exactly, and the divergence speed agrees with the analytical value. The first natural frequency differs from the analytical value by about 0.17%, and the second by about 3.5%. No flutter condition is identified at zero sweep in the 2-DOF model.

---

## Numerical Results

Sweep angles range from $-30^\circ$ to $+30^\circ$ in steps of $5^\circ$, with airspeeds from 1 to 250 m/s in steps of 0.1 m/s. Negative $\Lambda$ is forward sweep, positive $\Lambda$ is backward sweep.

**Figure 2.** Divergence and flutter speeds versus sweep angle, 2-DOF model. Settings are those used in `dynamicapp.m` (2-DOF, unsteady damping, 2D lift slope, $\zeta = 1\%$).

![Critical speeds versus sweep angle, 2-DOF model](./docs/figures/critical_speeds_2dof.png)

**Table 1.** Divergence and flutter speeds, 2-DOF and 3-DOF models, $\zeta = 1\%$. A dash indicates no flutter within the speed range.

| Model | Speed [m/s] | −30 | −25 | −20 | −15 | −10 | −5 | 0 | +5 | +10 | +15 | +20 | +25 | +30 |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2-DOF | Divergence $V_D$ | 164.90 | 164.70 | 164.70 | 165.05 | 165.84 | 167.15 | 169.06 | 171.67 | 175.08 | 179.46 | 185.07 | 192.31 | 201.86 |
| 2-DOF | Flutter $V_F$ | 57.88 | 55.21 | – | – | – | – | – | – | – | – | – | 49.51 | 53.25 |
| 3-DOF | Divergence $V_D$ | 161.15 | 161.78 | 162.49 | 163.45 | 164.79 | 166.63 | 169.06 | 172.23 | 176.30 | 181.50 | 188.21 | 197.05 | 209.13 |
| 3-DOF | Flutter $V_F$ | 83.22 | 78.85 | 74.89 | 71.51 | 68.89 | 67.16 | 66.38 | 66.58 | 67.73 | 69.74 | 72.49 | 75.80 | 79.50 |

### Divergence

Divergence varies moderately with forward sweep, falling from about 170 m/s at $\Lambda = 0^\circ$ to a minimum of 164.70 m/s between $\Lambda = -25^\circ$ and $-20^\circ$. It then rises steadily with backward sweep to about 202 m/s at $\Lambda = 30^\circ$.

The asymmetry comes from the aerodynamic stiffness matrix $\mathbf{C}$. Its leading terms are proportional to $\sin\Lambda$, which changes sign with the sweep direction. Forward and backward sweep therefore couple bending and torsion differently, and the sign of this coupling sets whether the divergence speed rises or falls.

### Flutter

Flutter depends on sweep in a less regular way. In the 2-DOF model it appears only at $\Lambda = -30^\circ$ and $-25^\circ$, and at $+25^\circ$ and $+30^\circ$, with different speeds for forward and backward sweep. Flutter is a dynamic instability governed by the eigenvalues, so its onset depends on the combined effect of $\mathbf{B}$, $\mathbf{C}$ and the structural matrices on the damping of the coupled modes.

### Modal behaviour with airspeed

**Figure 3.** 2-DOF $V$-$f$ (top) and $V$-$g$ (bottom) diagrams at $\Lambda = -30^\circ$, $0^\circ$ and $+30^\circ$.

![V-f and V-g diagrams at three sweep angles, 2-DOF model](./docs/figures/vf_vg_2dof.png)

At $\Lambda = 0^\circ$ the two modal frequencies stay separated and both damping ratios remain positive. At $\Lambda = \pm 30^\circ$ the frequencies approach each other as airspeed increases, and the damping of the torsion mode falls to zero at about 57.88 m/s for $\Lambda = -30^\circ$ and 53.25 m/s for $\Lambda = +30^\circ$. This is the dynamic counterpart of the critical speeds in Figure 2. The sweep does not only change the critical value; it also changes how the modes interact before instability.

Given the strip-theory and two-mode assumptions, these predictions should be read as trends rather than exact values.

---

## Model Refinement: 3-DOF Extension

The 2-DOF model restricts bending to a single quadratic shape $(y_0/s_0)^2$, which fixes the spanwise bending slope that drives bend-twist coupling. `swept_3dof.m` adds a cubic bending term $(y_0/s_0)^3$ with coordinate $q_{b2}$:

$$
z(x, y_0, t) = \left(\frac{y_0}{s_0}\right)^2 q_{b1}(t) + \left(\frac{y_0}{s_0}\right)^3 q_{b2}(t) + \left(\frac{y_0}{s_0}\right)(x - x_f)\, q_t(t).
$$

The generalised coordinates become $\mathbf{q} = [q_{b1}, q_{b2}, q_t]^T$, the matrices are $3\times 3$, and the state-space system has six eigenvalues. The critical-speed criteria are unchanged.

The 3-DOF results differ from the 2-DOF results in an important way:

- **Zero sweep.** The 2-DOF model predicts no flutter below 250 m/s. The 3-DOF model predicts flutter at 66.38 m/s. The absence of flutter in the 2-DOF baseline is therefore caused by the stiffness of the quadratic shape, not by true dynamic stability.
- **Full sweep range.** The 3-DOF model predicts flutter at every sweep angle, whereas the 2-DOF model detects it only at $\Lambda = \pm 25^\circ$ and $\pm 30^\circ$.
- **Divergence.** Predictions remain close between the two models, differing slightly at high $|\Lambda|$.

Flutter is therefore much more sensitive to the assumed bending shape than divergence is.

**Figure 4.** $V$-$f$ (left) and $V$-$g$ (right) comparison at zero sweep for the 2-DOF (left) and 3-DOF (right) models.

![Zero-sweep comparison, 2-DOF and 3-DOF models](./docs/figures/zero_sweep_2dof_vs_3dof.png)

A four-coordinate extension (cubic bending plus quadratic twist) is implemented in the interactive application but its results are not reported here. Convergence with respect to the number of bending coordinates is left to future work.

---

## Interactive Application

`dynamicapp/dynamicapp.m` is an App Designer interface (`DynamicApp_Aeroelasticity`) built on [`FinalAeroelasticityCodeV5.m`](./dynamicapp/base_code/FinalAeroelasticityCodeV5.m). It exposes each modelling assumption as a control, so their effect on $V_D$ and $V_F$ can be compared directly.

**Numerical method**
- Fixed planform-mass inertia matrix, $\mathbf{A} = m\,s\,\hat{\mathbf{A}}$.
- 12-point Gauss-Legendre quadrature for all assumed-shape integrals (2-, 3- and 4-DOF).
- Eigenvalue tracking with `matchpairs`, with masking of round-off jumps.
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

**Tabs:** critical speeds versus sweep; $V$-$f$ and $V$-$g$ with an adjustable $|\Lambda|$; a filterable table of assumptions and trade-offs; and closed-form matrices with live LaTeX source and two-page A4 vector PDF export.

**Export:** plots as 300 dpi PNG, with optional vector SVG, saved to `Export DynamicApp` beside `dynamicapp.m`.

---

## Assumptions and Limitations

| Assumption | Justification | Principal limitation |
| :--- | :--- | :--- |
| Fixed-root cantilever with a symmetric aerofoil | Isolates wing dynamics and removes camber zero-lift effects | Fuselage flexibility and rigid-body modes are neglected |
| Strip theory with 2-D loads, $a = 2\pi$ | Standard reduced-order approach | No spanwise flow or inter-section coupling; the 3-D option only scales the lift-curve slope |
| Incompressible, subsonic flow up to 250 m/s | Classical theory covers the full speed range of interest | No compressibility, transonic or stall effects |
| Linearised aerodynamics, $M_{\dot\theta} = -1.2$ | Captures pitch-rate aerodynamic damping | Fixed reduced frequency; no dependence on $k = \omega c / 2V$ |
| Uniform structure, invariant with sweep | Attributes stability changes primarily to sweep | Real wings are tapered and non-uniform |
| Assumed polynomial mode shapes | Keeps the model low-dimensional | Results depend on the shape; the 2-DOF/3-DOF comparison shows the effect |
| Rayleigh damping, $\zeta = 1\%$ | Simple and widely used | Calibrated only to the first two wind-off modes |
| Projected span fixed | Keeps planform area and mass constant | Structural span changes with sweep; the alternative convention is available in the app |
| Divergence from $\det(\rho V^2\mathbf{C} + \mathbf{E}) = 0$; flutter from zero damping of an oscillatory mode | Standard criteria for the linear model | The 0.1 Hz frequency threshold is a numerical filter; flutter is accepted only below divergence |

The predictions depend on these choices. Different defensible assumptions lead to different results, and the application is designed to make that dependence visible.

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

