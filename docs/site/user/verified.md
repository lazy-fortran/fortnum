---
title: Verified arithmetic
---

## Example

```fortran
{!examples/doc/verified.f90!}
```

```text
{!build/doc-media/verified.txt!}
```

The interval sum contains the exact value of the partial sum, and the
floating-point sum lies inside it. Adding the enclosure of the tail
1/1001 < sum over k > 1000 of 1/k² < 1/1000 gives an interval that provably
contains pi²/6.

## Enclosures

Every result of the verified modules contains the exact real or complex
result for all inputs in the argument enclosures. Endpoints are computed with
correctly rounded IEEE operations in round-to-nearest and then rounded
outward. Neither a rounding-mode change nor an accuracy claim of the system
math library enters. Elementary functions are enclosed by Taylor
polynomials with Lagrange remainders.

| Module | Content |
| --- | --- |
| `fortnum_rounding` | directed rounding: `add_up`, `mul_down`, `sum_up`, ... |
| `fortnum_interval` | real and rectangular complex intervals `interval_t`, `cinterval_t` with arithmetic and elementary functions |
| `fortnum_interval_qp` | binary128 intervals `qinterval_t` |
| `fortnum_ball` | complex midpoint-radius balls `ball_t` |
| `fortnum_idual`, `fortnum_cdual` | forward derivatives over intervals and complex boxes |
| `fortnum_taylor_series` | Taylor arithmetic over interval coefficients |
| `fortnum_bernstein` | rigorous polynomial evaluation on real and complex boxes |
| `fortnum_validated_ode` | validated ODE enclosures (Lohner method, Taylor predictor, Poincare sections) |
| `fortnum_ode_residual_certificate` | a posteriori error bounds for a stored ODE trajectory |
| `fortnum_cfft_rigorous`, `fortnum_fseries` | FFTs with certified error bounds, Fourier series with l1 tails |
| `fortnum_verified_linalg` | matrix balls, norm bounds, verified inverses, eigenvalue bounds |
| `fortnum_verified_quadrature` | composite midpoint rule with rigorous remainder |

The [module guide](modules.html#verified-computing) lists every routine. The
[verified design](https://github.com/lazy-fortran/fortnum/blob/main/docs/design/verified.md)
states the semantics, trust assumptions and error models.

## Formal proofs

The coefficients of the DOP853 Runge-Kutta tableau are checked by machine
proof. [`why3/`](https://github.com/lazy-fortran/fortnum/tree/main/why3)
states 40 identities over the exact values in Q(sqrt 6): explicitness, stage
consistency, the order conditions sum_i b_i c_i^(k-1) = 1/k for k = 1..8, and
the conditions on the error estimators. `why3/discharge.sh` proves them with
Why3 and an SMT solver (Z3 or cvc5). The proofs are not part of the default
build. The remaining order-8 conditions and the rounded double-precision
coefficients are checked by the test suite.
