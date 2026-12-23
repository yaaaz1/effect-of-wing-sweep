AEROELASTIC STABILITY MODELS

This folder contains MATLAB implementations of reduced-order models for a
cantilevered wing, covering standalone 2-DOF and 3-DOF scripts together
with an interactive App Designer application (dynamicapp.m).

The models use structural and aerodynamic matrices to assemble a
state-space system. Its eigenvalues are evaluated over a range of airspeeds
to obtain the modal frequencies and damping ratios.


FILES

1. unswept.m
   A 2-DOF model of a straight, unswept wing.
   The generalised coordinates describe one bending deformation and one
   torsional deformation. The script calculates the eigenvalues as airspeed
   varies and produces V-f (frequency-vs-speed) and V-g (damping-ratio-
   vs-speed) plots.

2. swept_2dof.m
   A 2-DOF model of a swept wing.
   The generalised coordinates describe one bending deformation and one
   torsional deformation. The script evaluates a range of sweep angles and
   airspeeds, tracks the eigenvalues, calculates modal frequencies and
   damping ratios, and estimates divergence and flutter speeds. It produces
   V-f and V-g plots for selected sweep angles, together with a plot of
   critical speeds against sweep angle.

3. swept_3dof.m
   A 3-DOF model of a swept wing.
   The generalised coordinates describe two bending deformations and one
   torsional deformation. The script evaluates a range of sweep angles and
   airspeeds, tracks the eigenvalues, calculates modal frequencies and
   damping ratios, and estimates divergence and flutter speeds. It produces
   V-f and V-g plots for selected sweep angles, together with a plot of
   critical speeds against sweep angle.

4. dynamicapp.m
   An interactive MATLAB App Designer application (v5) for 2-DOF, 3-DOF and
   4-DOF assumed-shape models using 12-point Gauss-Legendre quadrature and
   matchpairs eigenvalue tracking. It provides tabs for critical speeds vs
   sweep, V-f and V-g plots (with |Lambda| sliders), assumptions and
   trade-offs, and LaTeX/PDF export, alongside PNG/SVG figure export.

The standalone scripts include structural damping, which can be switched
on or off using the damping_Y_N parameter, and their aerodynamic damping
formulation includes the unsteady aerodynamic term Mthetadot.

Run the standalone scripts separately; launch dynamicapp.m from MATLAB or
App Designer.