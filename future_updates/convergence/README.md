# Convergence study

**Research question.** Do the predicted divergence and flutter speeds converge as the number of bending and torsional coordinates included in the structural model increases?

The original report addressed this question only partially, by comparing the 2-DOF and 3-DOF configurations, which differ by the addition of a single bending coordinate. The investigation of convergence was therefore left as a topic for future work.

The present study extends the original analysis by considering a broader sequence of structural models, progressively increasing both bending and torsional coordinates. This approach makes it possible to assess the contribution of each type of coordinate to the predicted aeroelastic behaviour and to evaluate the convergence of the numerical results.

## Features

- **Seven models** from 2 to 8 degrees of freedom, each step changing one coordinate count;
- **Bending and torsion tested separately**, so each step shows the effect of one kind of coordinate;
- **Speed plot against sweep angle**, with one curve per number of degrees of freedom;
- **Convergence results (`convergence_results.csv`)**, containing divergence and flutter speeds for all seven models and sweep angles;
- **Successive-model differences (`convergence_diffs.csv`)**, containing the percentage changes in divergence and flutter speeds between consecutive models, for each sweep angle.

## Setup

Each model is written as $(n_b, n_t)$, the number of bending and torsion coordinates. Bending uses the shapes $u^2, \ldots, u^{n_b+1}$, and torsion uses $u, \ldots, u^{n_t}$, where $u = y_0/s_0$ is the dimensionless spanwise coordinate introduced to simplify the mathematical formulation. The number of degrees of freedom is $n_b + n_t$.

The sequence changes one count per step, so each change can be attributed to one kind of coordinate:
<div align="center">
  
| Step | Change | DOF |
| :--- | :--- | :---: |
| (1,1) → (2,1) | bending, 1 → 2 | 2 → 3 |
| (2,1) → (2,2) | torsion, 1 → 2 | 3 → 4 |
| (2,2) → (2,3) | torsion, 2 → 3 | 4 → 5 |
| (2,3) → (3,3) | bending, 2 → 3 | 5 → 6 |
| (3,3) → (3,4) | torsion, 3 → 4 | 6 → 7 |
| (3,4) → (4,4) | bending, 3 → 4 | 7 → 8 |
</div>
The (1,1) model is the 2-DOF baseline of the original project. Quadrature uses 12 Gauss-Legendre points and the speeds are searched from 1 to 250 m/s in steps of 0.1 m/s.

## Results and interpretation

The table reports the maximum percentage change in divergence ($V_D$) and flutter ($V_F$) speeds between successive models, over sweep angles from $-30^\circ$ to $+30^\circ$.

<div align="center">

| Step | max change in <i>V</i><sub>D</sub> [%] | max change in <i>V</i><sub>F</sub> [%] |
| :--- | :---: | :---: |
| (1,1) → (2,1) | 3.60 | 53.12 |
| (2,1) → (2,2) | 11.96 | 24.63 |
| (2,2) → (2,3) | 0.41 | 1.57 |
| (2,3) → (3,3) | 0.13 | 0.93 |
| (3,3) → (3,4) | 0.02 | 0.01 |
| (3,4) → (4,4) | 0.00 | 0.09 |

</div>

The first step, adding a second bending coordinate (2 → 3 DOF), was already examined in the submitted analysis and produces the largest flutter change: the 2-DOF model predicts no flutter at zero sweep, although it does at $\pm 25^\circ$ and $\pm 30^\circ$. The second step, adding a second torsional coordinate (3 → 4 DOF), not previously covered, produces the largest divergence change (11.96%), corresponding to an 8.97% reduction at zero sweep (see `convergence_diffs.csv`). This shows that the 4-DOF model, with two bending and two torsional coordinates, is not yet converged in torsion, as adding a third torsional coordinate changes flutter speed by up to 1.57%. Although the 5 → 6 DOF step still produces a 0.93% change in flutter speed, all subsequent changes (6 → 7 and 7 → 8 DOF) remain below 0.1%, indicating that the predicted divergence and flutter speeds have effectively stabilised with further model enrichment within the adopted shape-function family.

## Requirements

- MATLAB R2019a or later.
- Statistics and Machine Learning Toolbox.

No external input files are required. The script generates the convergence results, CSV files and plots automatically.

## Run it

From this folder, in MATLAB:

```matlab
run('convergence_study.m')
```

The CSV files list every speed for every model and angle, and the percentage change between successive models.

> **⚠ WARNING**
> - This script begins with `clear`, `clc` and `close all`. Running it with `run()` clears your current workspace and closes open figures. Save any variables you need before running it;
> - The script writes `convergence_results.csv` and `convergence_diffs.csv` to the current folder. Existing files with the same names are overwritten without confirmation.

## Limitations

- The reference used for the error estimates is the richest model $(4,4)$. It is not the exact solution and the data alone cannot show that the sequence has converged;
- All shape functions are powers of $u$. Convergence within this family does not show that the shapes are physically correct.

## References

1. J. R. Wright and J. E. Cooper, *Introduction to Aircraft Aeroelasticity and Loads*, 2nd ed., Chichester, UK: John Wiley & Sons, 2015;

2. F. Scabbia, *Structural Dynamics and Aeroelasticity*, lecture notes, Department of Industrial Engineering, University of Padova, Padova, Italy, 2026;

3. G. H. Golub and J. H. Welsch, "Calculation of Gauss Quadrature Rules," *Mathematics of Computation*, vol. 23, no. 106, pp. 221–230, 1969.
