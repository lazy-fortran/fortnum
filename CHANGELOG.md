# Changelog

## Unreleased

- `fortnum_tensor_bspline`: gradients of two quintic components in three
  dimensions, the field of a tracing loop, have a kernel with constant loop
  bounds. On one thread of an EPYC 9455 a point of a batch of 32 takes 0.12
  instead of 0.39 us on 32 x 40 x 14 nodes and 0.16 instead of 0.44 us on
  64 x 128 x 128.
- `fortnum_tensor_bspline`: batches below 64 points no longer enter a parallel
  region. A single-point gradient of six components takes 0.87 instead of
  1.99 us on one thread of a Ryzen 9 5950X, 1.3 instead of 3.0 us on each of 8.
- `fortnum_matmul`: the intrinsic `matmul` on GEMM and GEMV for double
  precision, reading a transpose in place.
- `fortnum_dgemv` without a parallel region for one thread, which took about
  200 ns per call: `n = 16` on a Ryzen 9 5950X at 11 instead of 1.2 GFLOP/s.
  Transposed products of `n = 256` run at 15 instead of 9 GFLOP/s.
- `fortnum_dgemm`: small products run on 4 x 4 blocks, on Apple's AMX up to
  4096 multiply-adds. `n = 12` on an M3 Ultra: 28 instead of 4 GFLOP/s.
- `fortnum_ode_bdf`: the option `atol_each` gives every unknown its own
  absolute tolerance, for unknowns of different size.
- `fortnum_ode_rkc`: second-order Runge-Kutta-Chebyshev steps with `s`
  stages and damping `eps` for complex systems, the formulas of Sommeijer,
  Shampine and Verwer's RKC; real stability interval `[-beta, 0]` with
  `beta = 0.6534 (s^2 - 1)` at `eps = 2/13`.
- `fortnum_lapack_band_chol`: `pbtrs` solves a single right-hand side column by
  column at every bandwidth, 2 to 2.6 times faster than with packed panels at
  `n = 6500`, `kd = 100` to `2000` on 8 threads of an M3 Ultra.
- `fortnum_lapack_lu`: from `kl = 64` on, `gbtrf` factors panels of 128
  columns in a dense window with one GEMM per panel; `gbtf2` is the unblocked
  factorisation. Complex, `n = 40000`, `kl = ku = 768`, 16 threads of an M3
  Ultra: 2.1 s instead of 12.6 s, with the same interchanges.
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
