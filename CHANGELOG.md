# Changelog

## Unreleased

- `fortnum_tensor_bspline`: batches below 64 points are evaluated without a
  thread team; a single-point call took 1.1e-4 s on 8 threads and now takes
  6e-7 s.
- `fortnum_tensor_bspline`: tensor-product B-spline interpolation of odd degree
  on 2D and 3D grids with clamped or periodic axes, several components, and
  analytical gradients and Hessians. `local = J` gives the local
  quasi-interpolant on uniform grids, whose coefficients depend on 2J+1 nodes,
  for data with features the grid does not resolve.
- `fortnum_minimize` (dense BFGS, stationary-point refinement) and
  `fortnum_newton_mr` moved to [fortopt](https://github.com/lazy-fortran/fortopt)
  as `fortopt_bfgs`, `fortopt_stationary` and `fortopt_newton_mr`.

## 0.2.0 (2026-11-14)

- Special functions, quadrature and adaptive integration, FFTs, ODE and
  root solvers, interpolation, splines, dense linear algebra, random numbers and
  sampling, with derivative products (autodiff, analytical and hybrid
  candidates) and rigorous enclosures where stated.
- Citation metadata; the roadmap and process notes are replaced by the issue
  tracker. BLAS and LAPACK remain the only external libraries (see README).
