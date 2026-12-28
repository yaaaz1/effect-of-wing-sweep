# Convergence study

**Research question.** Do the predicted divergence and flutter speeds converge as the number of bending and torsional coordinates included in the structural model increases?

The original report addressed this question only partially, by comparing the 2-DOF and 3-DOF configurations, which differ by the addition of a single bending coordinate. The investigation of convergence was therefore left as a topic for future work.

The present study extends the original analysis by considering a broader sequence of structural models, progressively increasing both bending and torsional coordinates. This approach makes it possible to assess the contribution of each type of coordinate to the predicted aeroelastic behaviour and to evaluate the convergence of the numerical results.

## Features

- **Seven models** from 2 to 8 degrees of freedom, each step changing one coordinate count;
- **Bending and torsion tested separately**, so each step shows the effect of one kind of coordinate;
- **Speed plot against sweep angle**, with one curve per number of degrees of freedom;
- **Table of the largest change** between successive models, printed at the end of the run and saved as CSV.

## Setup

Each model is written as $(n_b, n_t)$, the number of bending and torsion coordinates. Bending uses the shapes $u^2, \ldots, u^{n_b+1}$, and torsion uses $u, \ldots, u^{n_t}$, where $u = y_0/s_0$ is the dimensionless spanwise coordinate introduced to simplify the mathematical formulation. The number of degrees of freedom is $n_b + n_t$.

The sequence changes one count per step, so each change can be attributed to one kind of coordinate:

| Step | Change | DOF |
| :--- | :--- | :---: |
| (1,1) → (2,1) | bending, 1 → 2 | 2 → 3 |
| (2,1) → (2,2) | torsion, 1 → 2 | 3 → 4 |
| (2,2) → (2,3) | torsion, 2 → 3 | 4 → 5 |
| (2,3) → (3,3) | bending, 2 → 3 | 5 → 6 |
| (3,3) → (3,4) | torsion, 3 → 4 | 6 → 7 |
| (3,4) → (4,4) | bending, 3 → 4 | 7 → 8 |

The (1,1) model is the 2-DOF baseline of the report. Quadrature uses 12 Gauss-Legendre points and the speeds are searched from 1 to 250 m/s in steps of 0.1 m/s.

## Results

The table gives the largest change between successive models, over sweep angles from $-30^\circ$ to $+30^\circ$.

| Step | max change in $V_D$ [%] | max change in $V_F$ [%] |
| :--- | :---: | :---: |
| (1,1) → (2,1) | 3.60 | 53.12 |
| (2,1) → (2,2) | 11.96 | 24.63 |
| (2,2) → (2,3) | 0.41 | 1.57 |
| (2,3) → (3,3) | 0.13 | 0.93 |
| (3,3) → (3,4) | 0.02 | 0.01 |
| (3,4) → (4,4) | 0.00 | 0.09 |

## Reading the results

- **Bending, 2 → 3 coordinates (first step).** This is the step the report already studied. Flutter changes most here. At zero sweep the 2-DOF model finds no flutter, although it does find flutter at $\pm 25^\circ$ and $\pm 30^\circ$.
- **Torsion, 1 → 2 coordinates (second step).** This is the largest change in divergence: at zero sweep the divergence speed falls by about 9%. The report did not test this step.
- **From 6 DOF on.** Every change is below 0.1%.
- **The 4-DOF model** with two bending and two torsion coordinates is not converged in torsion. A third torsion coordinate changes the flutter speed by up to 1.6%.

## Run it

From this folder, in MATLAB:

```matlab
run('convergence_study.m')
```

The CSV files list every speed for every model and angle, and the percentage change between successive models.

> **⚠ Warning.** The script overwrites `convergence_results.csv` and `convergence_diffs.csv` in this folder without confirmation.

## Limitations

- The reference used for the error estimates is the richest model, $(4,4)$. It is not the exact solution, and the data alone cannot show that the sequence has converged.
- All shape functions are powers of $u$. Convergence within this family does not show that the shapes are physically correct.
