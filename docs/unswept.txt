unswept.m


STRAIGHT-WING 2-DOF BINARY AEROELASTIC MODEL

This MATLAB script analyses the aeroelastic behaviour of a straight,
unswept wing using a 2-DOF binary model.

The two generalised coordinates represent:
- bending, through the assumed bending shape (y0 / s0)^2;
- torsion, through the torsional coordinate.

The script defines the structural inertia, structural stiffness and
proportional structural damping matrices, together with the aerodynamic
damping and aerodynamic stiffness matrices for the unswept
configuration. The 4x4 state-space matrix is assembled at each
airspeed, and its eigenvalues are calculated.

The eigenvalues are tracked between consecutive airspeed values by
minimising the complex eigenvalue distance over all permutations to
maintain consistent modal branches. Their imaginary and real parts are
then used to calculate the modal frequencies and damping ratios.


OUTPUT

The script generates:
- V-f plot (frequency vs airspeed);
- V-g plot (damping ratio vs airspeed).


NOTES

- Structural damping can be enabled or disabled using damping_Y_N;
- The aerodynamic damping formulation includes the unsteady term
  Mthetadot = -1.2;
- The script analyses only the straight-wing configuration; it does not
  perform a sweep-angle study or calculate critical flutter and
  divergence speeds.
