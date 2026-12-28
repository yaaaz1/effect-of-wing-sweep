# Documentation

This directory contains the technical documentation for the MATLAB scripts and interactive application developed for the aeroelastic analysis of straight and swept wings. Each document describes the corresponding implementation, including its modelling approach, main features and outputs.

| Document | MATLAB implementation | Description |
| :--- | :--- | :--- |
| [`unswept.md`](unswept.md) | [`unswept.m`](../standalone_scripts/unswept.m) | **Straight-wing 2-DOF model.** Baseline binary aeroelastic model for the unswept configuration, including modal analysis and V-f and V-g plots. |
| [`swept_2dof.md`](swept_2dof.md) | [`swept_2dof.m`](../standalone_scripts/swept_2dof.m) | **Swept-wing 2-DOF model.** Binary aeroelastic analysis across different sweep angles, including divergence and flutter predictions. |
| [`swept_3dof.md`](swept_3dof.md) | [`swept_3dof.m`](../standalone_scripts/swept_3dof.m) | **Swept-wing 3-DOF model.** Extension of the 2-DOF formulation through the introduction of a second bending coordinate. |
| [`dynamicapp.md`](dynamicapp.md) | [`dynamicapp.m`](../dynamicapp/dynamicapp.m) | **DynamicApp (v5).** Interactive MATLAB App Designer application supporting 2-DOF, 3-DOF and 4-DOF models, configurable modelling options, visualisation and export capabilities. |

---

<sub>Documentation for the project of the *Structural Dynamics and Aeroelasticity* course, Master's Degree in Aerospace Engineering, University of Padova.</sub>
