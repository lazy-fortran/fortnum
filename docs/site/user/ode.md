---
title: ODEs
---

## Example

```fortran
{!examples/doc/ode.f90!}
```

```text
{!build/doc-media/ode.txt!}
```

![Van der Pol oscillator with mu = 2: y and y' against t](|media|/van_der_pol.png)

`ode_solve(rhs, t0, t1, y0, t, y, status, rtol, atol)` integrates
y' = f(t, y) with adaptive steps and returns every accepted step: `t(k)` and
the state `y(:, k)`.

## Interfaces

- `ode_integrate(problem, workspace, solution, status)` in `fortnum_ode` is
  the stateful form. `ode_problem_t` holds the right-hand side, interval,
  tolerances, step limits and an optional event function. `ode_solution_t`
  holds the accepted steps and the event, if one was found.
- `ode_at` in `fortnum_ode_wrapper` returns the solution at requested times.
- Method modules provide DOP853, RK8PD, Adams (DDEABM), VODE,
  Gauss-Radau, Gragg-Bulirsch-Stoer extrapolation, geometric integrators,
  matrix-free BDF2 for mass-matrix systems and exponential Rosenbrock methods.
  The [module guide](modules.html#odes) lists them.
- Forward (`ode_integrate_jvp`) and reverse (`ode_integrate_vjp`,
  checkpointed and recomputed variants) sensitivities take JVP or transposed
  actions of the right-hand side from the caller.
