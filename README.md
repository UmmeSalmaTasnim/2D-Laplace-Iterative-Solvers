# 2D Laplace Iterative Solvers

MATLAB implementation that solves the two-dimensional Laplace equation using the Jacobi, Gauss-Seidel, and Successive Over-Relaxation (SOR) methods. The program compares the iterative solutions with an exact series solution and plots convergence and error results.

## Problem

The project solves

```text
∂²u/∂x² + ∂²u/∂y² = 0
```

on a unit square with these boundary conditions:

- Bottom boundary: `u(x, 0) = 0`
- Top boundary: `u(x, 1) = 1`
- Left boundary: `u(0, y) = 0`
- Right boundary: `u(1, y) = 0`

The top-left and top-right corner values are treated as `0` to match the boundary discontinuities.

## Methods

The implementation compares:

- **Jacobi method** — uses values from the previous iteration.
- **Gauss-Seidel method** — uses newly updated neighboring values within the current iteration.
- **SOR method** — applies Gauss-Seidel updates with a relaxation factor of `omega = 1.5`.

Each iterative method continues until the sum of absolute differences between successive grids is below `1e-6`.

## Requirements

- MATLAB
- MATLAB plotting functions

No additional toolbox or external package is used.

## Usage

1. Clone or download this repository.
2. Open MATLAB and set the repository directory as the current folder.
3. Run:

```matlab
diffusion_2D_comparison
```

The script prints iteration counts, convergence errors, center values, and maximum errors. It also opens the following figures:

- Jacobi, Gauss-Seidel, SOR, and exact solutions
- Error distributions for the three iterative methods
- Convergence comparison
- Numerical-solution comparison across the center row

## Configuration

The main settings are at the beginning of `diffusion_2D_comparison.m`:

| Parameter | Default | Description |
|---|---:|---|
| `n_points` | `101` | Number of grid points along each axis |
| `domain_size` | `1` | Unit-square domain length |
| `error_req` | `1e-6` | Convergence tolerance |
| `omega` | `1.5` | SOR relaxation factor |

## Exact Solution

The exact reference solution is evaluated with an odd-term Fourier sine series:

```text
u(x,y) = (4/pi) * sum(sin(n*pi*x) * sinh(n*pi*y) / (n * sinh(n*pi)))
```

where `n = 1, 3, 5, ..., 101`.

## Repository Files

- `diffusion_2D_comparison.m` — MATLAB implementation and plotting script
- `Laplace_2D_*.pdf` — plots for solutions, errors, convergence, and exact-solution comparisons
- `Lalace_2D_SOR.pdf` — SOR-related result report

## License

No license file is currently included in this repository.
