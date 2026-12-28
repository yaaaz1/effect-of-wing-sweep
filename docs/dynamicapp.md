# Interactive swept-wing aeroelasticity application

## Overview

The [`dynamicapp.m`](../dynamicapp/dynamicapp.m) MATLAB App Designer application (v5) provides an interactive environment for analysing the aeroelastic stability of straight and swept wings under different modelling assumptions.

The application extends the standalone analyses by supporting multiple assumed-shape formulations, configurable model parameters, interactive visualisation and export functionality. It supports 2-DOF, 3-DOF and 4-DOF models.

## Model formulation

The application uses a fixed planform-mass inertia matrix and 12-point Gauss-Legendre quadrature to evaluate the structural and aerodynamic contributions of the assumed-shape models.

The available formulations include different combinations of bending and torsional coordinates, allowing the user to investigate the effects of increasing model complexity. The assembled state-space system is evaluated over a range of airspeeds to determine its eigenvalues and assess the aeroelastic response.

## Eigenvalue tracking and critical speeds

Eigenvalues are tracked across consecutive airspeed values using MATLAB's `matchpairs` function to maintain consistent modal branches.
NaN masking is applied to divergence-related eigenvalue jumps to avoid introducing misleading modal connections.

The application calculates:
- **Static divergence speed V<sub>div</sub>**;
- **Flutter speed V<sub>flu</sub>**.

Both critical speeds are determined through linear interpolation.

## User configuration

The application provides several options for configuring the aeroelastic model.

These include:
- Student or registration-derived parameters, with the possibility of entering a custom registration number;
- Aerodynamic damping;
- Lift-curve slope;
- Structural damping;
- Span convention;
- Inclusion of sweep terms in the aerodynamic damping matrix \(B\);
- Assumed mode shapes.

The application is organised around a four-step model refinement progression. It opens at **Step 2**, with \(z=1\%\), and allows the user to move between the refinement steps or export results for all four steps in a batch.

## Interface and outputs

The application interface is organised into five tabs:

| Tab | Description |
| :--- | :--- |
| **Critical speeds vs sweep** | Displays the predicted divergence and flutter speeds as functions of the wing sweep angle. |
| **Frequency vs speed (V-f)** | Shows the evolution of modal frequencies with airspeed, with an adjustable \(|\Lambda|\) slider to select the sweep-angle magnitude. |
| **Damping ratio vs speed (V-g)** | Shows the evolution of modal damping ratios with airspeed, with an adjustable \(|\Lambda|\) slider to select the sweep-angle magnitude. |
| **Assumptions & trade-offs** | Provides a scrollable and filterable six-column table presenting the modelling assumptions and associated trade-offs. |
| **LaTeX formulas & complete closed-form matrices** | Displays the mathematical formulations and complete closed-form matrices, including live LaTeX code, with export to a unified two-page A4 vector PDF. |

## Export capabilities

The application supports the export of graphical and mathematical outputs.

- **Plot export:** figures can be saved as PNG files, with an optional SVG export;
- **Export location:** exported plots are saved in an `Export DynamicApp` folder located alongside the MATLAB application file;
- **LaTeX/PDF export:** mathematical formulations and complete closed-form matrices can be exported as a unified two-page A4 vector PDF;
- **Batch export:** results from all four model refinement steps can be exported.

## Run it

Open [`dynamicapp.m`](../dynamicapp/dynamicapp.m) in MATLAB or App Designer and run the application.
