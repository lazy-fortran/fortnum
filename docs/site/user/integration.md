---
title: Integration
---

## Example

```fortran
{!examples/doc/integration.f90!}
```

```text
{!build/doc-media/integration.txt!}
```

![Gauss-Legendre error for the integral of exp(x) over [-1, 1] against the number of nodes](|media|/gauss_legendre.png)

An n-point Gauss-Legendre rule integrates polynomials of degree 2n - 1
exactly, so the error for the analytic integrand exp(x) falls faster than
any power of n until it reaches rounding level at n = 7. The singular
integrand log(x)/sqrt(x) has the exact integral -4. `integrate_qags` reaches
it by adaptive bisection with Wynn epsilon extrapolation.

## Routines

| Routine | Module | Use |
| --- | --- | --- |
| `gauss_legendre`, `gauss_legendre_ab` | `fortnum_quadrature` | fixed Gauss-Legendre rule on [-1, 1] or [a, b] |
| `gauss_lobatto_legendre`, `gauss_gen_laguerre` | `fortnum_quadrature` | Lobatto and generalized Laguerre rules |
| `integrate` | `fortnum_integrate` | adaptive Gauss-Kronrod, allocating convenience wrapper |
| `integrate_qag` | `fortnum_integrate` | finite interval, selectable Gauss-Kronrod rule |
| `integrate_qags` | `fortnum_integrate` | finite interval with endpoint singularities |
| `integrate_qagp` | `fortnum_integrate` | finite interval with known breakpoints |
| `integrate_qagiu` | `fortnum_integrate` | semi-infinite or infinite interval |
| `integrate_cquad` | `fortnum_cquad` | CQUAD, tolerates non-finite samples at integrable singularities |
| `levin_u_accel` | `fortnum_levin` | Levin u-transform of slowly converging series |

The adaptive drivers keep their state in caller-owned
`integrate_workspace_t`, `integrate_epstab_t` and `integrate_result_t`, so
repeated calls do not allocate. Their JVP products are listed in the
[module guide](modules.html#quadrature-and-integration).
