---
title: User guide
ordered_subpage: special-functions.md
                 integration.md
                 ode.md
                 roots.md
                 eigenproblems.md
                 derivatives.md
                 random-numbers.md
                 verified.md
                 precision.md
                 modules.md
                 libneo.md
                 libneo-derivatives.md
---

## Install

fpm:

```toml
[dependencies]
fortnum = { git = "https://github.com/lazy-fortran/fortnum.git" }
```

CMake, as a subproject or installed package: see
[Building](../developer/building.html). Interfaces may still change between
releases.

## First program

```fortran
{!examples/doc/quickstart.f90!}
```

```text
{!build/doc-media/quickstart.txt!}
```

`dawson` evaluates Dawson's integral F(x) = exp(-x²) ∫₀ˣ exp(t²) dt.
`dawson_jvp` returns the Jacobian-vector product F'(x) v, here with v = 1.

## Conventions

- Real kind `dp` (binary64) from `fortnum_kinds`, which also exports `sp`,
  `i4` and `i8`.
- Procedures that can fail return a `fortnum_status_t` or an `info` code.
  `status_ok(status)` is true on success. There is no global error state.

| Code | Meaning |
| --- | --- |
| `FORTNUM_OK` | success |
| `FORTNUM_DOMAIN_ERROR` | invalid input or undefined operation |
| `FORTNUM_CONVERGENCE_ERROR` | iteration stopped without convergence |
| `FORTNUM_NOT_IMPLEMENTED` | requested case not implemented |

- Callbacks take an optional `class(*)` context argument for caller data.
- All state, including random-number streams, is owned by the caller.

## Examples by area

| Page | Example |
| --- | --- |
| [Special functions](special-functions.html) | elliptic integrals, Coulomb functions |
| [Integration](integration.html) | Gauss-Legendre convergence, adaptive integration of a singular integrand |
| [ODEs](ode.html) | Van der Pol oscillator |
| [Roots](roots.html) | scalar root, all solutions of a polynomial system |
| [Eigenproblems](eigenproblems.html) | smallest eigenvalues of a matrix-free operator |
| [Derivatives](derivatives.html) | analytical derivative against finite differences |
| [Random numbers](random-numbers.html) | normal samples |
| [Verified arithmetic](verified.html) | rigorous enclosure of a sum |
| [Mixed precision](precision.html) | precision policies and mixed refinement |
| [Modules](modules.html) | module families and call patterns |
| [Migrating from libneo](libneo.html) | routine mapping, [derivatives](libneo-derivatives.html) |

Sampling and Gaussian processes are in
[fortinfer](https://github.com/lazy-fortran/fortinfer) and
[fortgp](https://github.com/lazy-fortran/fortgp).
