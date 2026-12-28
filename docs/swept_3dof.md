# Swept-wing 3-DOF aeroelastic model

The [`swept_3dof.m`](../standalone_scripts/swept_3dof.m) script performs an aeroelastic stability analysis of a swept cantilevered wing using a three-degree-of-freedom (3-DOF) model.

The code investigates the response of the wing over a range of airspeeds and sweep angles, considering two bending coordinates, described by the assumed shapes $(y_0/s_0)^2$ and $(y_0/s_0)^3$, and one torsional coordinate. The additional bending coordinate allows the model to account for a more flexible representation of the wing deformation compared with the 2-DOF formulation.

For each sweep angle and airspeed, the script assembles the structural and aerodynamic matrices, constructs the corresponding $6\times6$ state-space matrix and calculates its eigenvalues. The eigenvalues are tracked between consecutive airspeed values to ensure consistent identification of the modal branches. Their real and imaginary parts are subsequently used to obtain the modal frequencies and damping ratios. 

Based on these results, the script identifies the predicted static divergence and dynamic flutter speeds. Divergence is detected through the first sign change of $\det(\rho V^2C + E)$, whereas flutter is identified from the first transition of an oscillatory mode's damping ratio from positive to negative. Only modes with a frequency above 0.1 Hz are considered, and flutter is accepted only when it occurs below divergence.

## Outputs

Once the calculations are completed, the script generates a summary table reporting the predicted divergence and flutter speeds for each investigated sweep angle.

Three types of plots are also produced:

| Output | Description |
| :--- | :--- |
| **V-f diagrams** | Modal frequencies plotted against airspeed. |
| **V-g diagrams** | Modal damping ratios plotted against airspeed, including flutter and divergence markers. |
| **Critical speeds vs sweep** | Predicted divergence and flutter speeds plotted against wing sweep angle. |

## Model settings

The script uses a fixed projected semi-span $s$, with the structural length defined as $s=s_0/\cos\Lambda$, where $\Lambda$ is the sweep angle.

Structural damping can be enabled or disabled through the `damping_Y_N` parameter. The aerodynamic damping formulation also includes the unsteady aerodynamic term $M_{\dot\theta} = -1.2$.

## Run it

Open `swept_3dof.m` directly in MATLAB and run the script.

> **⚠ WARNING.**
> The script begins with `clear`, `clc` and `close all`. Running it clears the current workspace and closes all open figures. Save any variables or figures you need before execution.

