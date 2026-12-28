# Straight-wing 2-DOF aeroelastic model

The [`unswept.m`](../standalone_scripts/unswept.m) script performs an aeroelastic stability analysis of a straight, unswept cantilevered wing using a 2-DOF binary model.

The code investigates the response of the wing over a range of airspeeds, considering one bending coordinate, described by the assumed shape $(y_0/s_0)^2$, and one torsional coordinate. 

At each airspeed, the script assembles the structural and aerodynamic matrices, constructs the corresponding $4\times4$ state-space matrix and calculates its eigenvalues. The eigenvalues are tracked between consecutive airspeed values to ensure consistent identification of the modal branches. Their real and imaginary parts are subsequently used to obtain the modal frequencies and damping ratios.

## Outputs

Once the calculations are completed, the script generates two types of plots:

| Output | Description |
| :--- | :--- |
| **V-f diagram** | Modal frequencies plotted against airspeed. |
| **V-g diagram** | Modal damping ratios plotted against airspeed. |

## Model settings

Structural damping can be enabled or disabled through the `damping_Y_N` parameter. The aerodynamic damping formulation also includes the unsteady aerodynamic term $M_{\dot\theta} = -1.2$.

**NOTE:** The script is limited to the straight-wing configuration. It does not investigate the effect of sweep angle or calculate critical flutter and divergence speeds.

## Run it

Open `unswept.m` directly in MATLAB and run the script.

> **⚠ WARNING.**
> The script begins with `clear`, `clc` and `close all`. Running it clears the current workspace and closes all open figures. Save any variables or figures you need before execution.
