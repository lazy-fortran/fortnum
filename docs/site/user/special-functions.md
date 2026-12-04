---
title: Special functions
---

## Example

```fortran
{!examples/doc/special_functions.f90!}
```

```text
{!build/doc-media/special_functions.txt!}
```

![Complete elliptic integrals K(m) and E(m) for 0 <= m < 1](|media|/elliptic.png)

![Regular and irregular S-wave Coulomb functions for eta = 0.25](|media|/coulomb.png)

`fortnum_special` re-exports the common families: Bessel (real and complex
argument), gamma and incomplete gamma, error and Faddeeva functions, Dawson,
complete elliptic integrals, Legendre and toroidal functions, Jacobi
polynomials, spherical harmonics, confluent hypergeometric 1F1 and digamma.
The [module guide](modules.html#special-functions) lists every family with its
derivative products.

## Coulomb functions

`coulomb_fg0(eta, rho, f, g, fp, gp, ok)` in `fortnum_special_coulomb` returns
the regular and irregular Coulomb functions F₀ and G₀ of angular momentum
l = 0 and their derivatives in rho, as defined in
[DLMF 33.2](https://dlmf.nist.gov/33.2). They solve

$$ y'' + \left(1 - \frac{2\eta}{\rho}\right) y = 0 $$

with Wronskian F₀'G₀ - F₀G₀' = 1. For eta = 0, F₀ = sin(rho) and G₀ = cos(rho).

Domain: |eta| <= 30, 0 < rho <= 8, |eta rho| <= 2. Outside it `ok` is false
and all outputs are zero. `ok` means the series converged in floating point,
not a proved error bound.

The evaluation uses the power series ([DLMF 33.6](https://dlmf.nist.gov/33.6))

$$ F_0 = C \rho \sum_n a_n \rho^n, \qquad
   G_0 = \frac{1}{C}\left[\sum_n b_n \rho^n + 2\eta\rho \log(2\rho) \sum_n a_n \rho^n\right], \qquad
   C^2 = \frac{2\pi\eta}{e^{2\pi\eta} - 1}, $$

with a₀ = b₀ = 1, a₁ = eta, b₁ = 2 eta [Re psi(1 + i eta) + 2 gamma_E - 1],
where psi is the digamma function and gamma_E Euler's constant, and

$$ a_n = \frac{2\eta a_{n-1} - a_{n-2}}{n(n+1)}, \qquad
   b_n = \frac{2\eta b_{n-1} - b_{n-2} - 2\eta(2n-1) a_{n-1}}{n(n-1)}. $$

- The sum stops when two consecutive terms are negligible, so a single zero
  term at eta = 0 does not end it. Reaching the iteration cap sets `ok` false.
- The series is accumulated in binary128, so the module is built only with
  compilers that provide it (not nvfortran).
- Reference values from mpmath cover both signs of eta, eta = 0, small rho and
  barrier parameters up to 30. The test tolerance is 2e-10, scaled
  absolute/relative.
- Derivatives in eta are not provided.
