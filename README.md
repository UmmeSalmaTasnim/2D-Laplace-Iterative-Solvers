# Numerical Solution of the 2D Laplace Equation Using Iterative Methods

## Project Overview

This project investigates the numerical solution of the two-dimensional Laplace equation using the finite difference method (FDM). Three iterative numerical techniques—Jacobi, Gauss–Seidel, and Successive Over-Relaxation (SOR)—are implemented in MATLAB and compared in terms of their convergence behavior and accuracy.

The main objective is to understand how different iterative schemes solve the same elliptic partial differential equation and how their computational convergence rates differ.

## 1. Mathematical Formulation

The two-dimensional Laplace equation is given by

$$
\boxed{\frac{\partial^2 u}{\partial x^2}
+ \frac{\partial^2 u}{\partial y^2}
= 0}
$$

in a unit square domain:

$$
0 \leq x \leq 1,
\qquad
0 \leq y \leq 1
$$

The boundary conditions are:

- Top boundary: \(u(x,1)=1\), except at the two top corners.
- Bottom boundary: \(u(x,0)=0\).
- Left boundary: \(u(0,y)=0\).
- Right boundary: \(u(1,y)=0\).

The interior grid points are initially assigned zero values.

## 2. Numerical Method: Finite Difference Discretization

The computational domain is discretized using a uniform \(101\times101\) grid, with grid spacing

$$
h=\frac{1}{101-1}=0.01
$$

Using the central finite difference approximation, the Laplace equation is transformed into the five-point stencil:

$$
u_{i,j}
=\frac{1}{4}
\left(
u_{i+1,j}+u_{i-1,j}
+u_{i,j+1}+u_{i,j-1}
\right)
$$

This relation is applied repeatedly to update the interior grid values until the prescribed convergence criterion is satisfied.

## 3. Iterative Methods

Three iterative methods are implemented and compared.

**Jacobi Method**

All interior values are updated using the values from the previous iteration. The newly calculated values are stored separately before updating the solution grid.

**Gauss–Seidel Method**

The solution grid is updated in place. Newly calculated values are immediately used in subsequent updates within the same iteration.

**Successive Over-Relaxation (SOR)**

SOR improves upon the Gauss–Seidel update by introducing a relaxation parameter:

$$
u_{i,j}^{\,\mathrm{new}}
=(1-\omega)\,u_{i,j}^{\,\mathrm{old}}
+\omega\,u_{i,j}^{\,\mathrm{GS}}
$$

A relaxation factor of \(\omega=1.5\) is used in this study.

## 4. Convergence Criterion

The iterations are continued until the sum of the absolute changes between successive iterations at all interior grid points becomes less than or equal to \(10^{-6}\):

$$
E^{(k)}
=\sum_{i=2}^{N-1}\sum_{j=2}^{N-1}
\left|
u_{i,j}^{(k+1)}-u_{i,j}^{(k)}
\right|
\leq 10^{-6}
$$

This quantity measures the change between successive iterates and is used as the stopping criterion.

## 5. Analytical Solution and Validation

To assess the numerical solutions, an analytical reference solution is obtained using a Fourier sine series:

$$
u(x,y)
=\frac{4}{\pi}
\sum_{\substack{n=1\\n\ \mathrm{odd}}}^{101}
\frac{\sin(n\pi x)\,\sinh(n\pi y)}
{n\,\sinh(n\pi)}
$$

The series is truncated at the 101st odd term and used as an approximation to the analytical solution.

The numerical solutions are compared with this reference through maximum absolute error calculations and centerline solution profiles.

## 6. Results and Performance Comparison

The following table summarizes the numerical results.

| Performance Measure | Jacobi | Gauss–Seidel | SOR |
|---|---:|---:|---:|
| Number of iterations | 27,567 | 14,511 | 5,216 |
| Final iteration-change measure | \(9.996\times10^{-7}\) | \(9.994\times10^{-7}\) | \(9.999\times10^{-7}\) |
| Maximum absolute error | 0.007119 | 0.007119 | 0.007119 |
| Center value | 0.24999950 | 0.24999975 | 0.24999992 |

### Key Observations

- The three methods produce nearly identical numerical solutions.
- Gauss–Seidel requires approximately 47.36% fewer iterations than Jacobi.
- SOR, with a relaxation factor of 1.5, requires approximately 81.08% fewer iterations than Jacobi.
- The numerical center values are very close to the analytical center value of 0.25.
- All three methods achieve nearly the same maximum absolute error on the selected grid.

These results demonstrate the faster convergence of SOR in terms of iteration count for the chosen grid and relaxation parameter.

## 7. Results Visualization

The project includes contour plots of the numerical solutions, error distributions, convergence histories, and comparisons with the analytical reference solution.

### Numerical Solutions

| Jacobi | Gauss–Seidel | SOR |
|---|---|---|
| ![Jacobi numerical solution](Laplace_2D_Jacobi_Solution.png) | ![Gauss-Seidel numerical solution](Laplace_2D_Gauss_Seidel_Solution.png) | ![SOR numerical solution](Laplace_2D_SOR_Solution.png) |

### Exact Solution and Numerical Comparison

| Exact solution | Numerical vs. exact |
|---|---|
| ![Exact solution](Laplace_2D_Exact_Solution.png) | ![Numerical versus exact solution](Laplace_2D_Numerical_vs_Exact.png) |

### Error Distributions

| Jacobi error | Gauss–Seidel error | SOR error |
|---|---|---|
| ![Jacobi error distribution](Laplace_2D_Jacobi_Error.png) | ![Gauss-Seidel error distribution](Laplace_2D_Gauss_Seidel_Error.png) | ![SOR error distribution](Laplace_2D_SOR_Error.png) |

### Convergence Comparison

![Convergence comparison](Laplace_2D_Convergence_Comparison.png)

The corresponding PDF reports are stored alongside the source files in this repository.

## 8. Tools and Implementation

- **Programming Language:** MATLAB
- **Numerical Technique:** Finite Difference Method
- **Iterative Solvers:** Jacobi, Gauss–Seidel, and SOR
- **Validation:** Truncated Fourier Series
- **Visualization:** MATLAB contour and convergence plots

## 9. Key Learning Outcomes

Through this project, I explored:

- Discretization of elliptic partial differential equations using finite differences.
- Implementation of iterative numerical solvers.
- Differences between simultaneous and in-place iterative updates.
- The influence of relaxation parameters on convergence.
- Numerical solution validation using an analytical reference.
- Error analysis and convergence comparison of numerical methods.

## Repository Structure

```text
2D-Laplace-Iterative-Solvers/
│
├── README.md
├── diffusion_2D_comparison.m
├── *.png
└── *.pdf
```

