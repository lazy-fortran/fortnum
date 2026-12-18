---
title: Roots
---

## Example

```fortran
{!examples/doc/roots.f90!}
```

```text
{!build/doc-media/roots.txt!}
```

## Scalar roots

`fortnum_roots` provides `root_bisect`, `root_newton` and `root_brent` for a
function of one variable, with implicit derivative products of the root
(`root_jvp`, `root_vjp`, `root_grad`). `root_brent` needs a bracket [a, b]
with a sign change. Multidimensional roots are in `fortnum_multiroot`, large
matrix-free systems in `fortnum_newton_krylov`, roots of complex polynomials
in `fortnum_roots_complex`.

## Polynomial systems

`fortnum_homotopy` finds all isolated solutions of a square polynomial system
F(x; c) = 0 in n complex unknowns x. Equation i is a sum of terms, each a
coefficient times a monomial:

$$ F_i(x; c) = \sum_{k \in \text{terms}(i)} c_{\mathrm{coef}(k)} \prod_j x_{\mathrm{vars}_k(j)} $$

`poly_system_add_term(sys, i, vars, coef)` adds one term. `vars` lists
variable indices with multiplicity, so `[1, 1, 2]` is x₁²x₂ and an empty list
is a constant. A term may contain at most 32 distinct variables. Every
equation needs at least one term.

Solving takes two steps. Monodromy fills the solution set for random
coefficients c0, then a straight parameter homotopy moves it to the
coefficients of interest. Tracking runs in double precision and stays accurate
for solutions whose coordinates span many orders of magnitude.

- `poly_system_eval(sys, x, c, dc, f, jac, ft, rowscale)` returns F(x; c),
  the Jacobian dF/dx, the derivative along c(t) = ca + t dc and the largest
  term magnitude of each equation.
- `homotopy_plant(sys, x0, c0, seed)` draws x0 on the unit torus and complex
  Gaussian coefficients, then solves the coefficient of the first term of
  each equation so that F(x0; c0) = 0. That coefficient index must not occur
  in another equation.
- `homotopy_monodromy(sys, x0, c0, opts, sols, nsol, status, stats)` starts
  from one solution x0 of F(x; c0) = 0. Each loop draws fresh random c1, c2
  and tracks every known solution along c0 -> c1 -> c2 -> c0 in parallel.
  New endpoints are added. It stops when `opts%target` solutions are known
  (0 for an unknown count) or after `opts%stagnant_loops` loops without a new
  solution. The second rule also applies when the target is set, so raise
  `stagnant_loops` then, as in the example. `sols(n, nsol)` is allocated on
  return.
- `homotopy_move(sys, sols, nsol, ca, cb, opts, out, ok, acc, stats)` tracks
  every column of `sols` from ca to cb in parallel. `ok(i)` reports whether
  path i reached cb, and `acc(i)` is its final relative Newton correction.
- `homotopy_track(sys, x, ca, cb, opts, ok, nsteps, acc)` tracks one solution
  along the segment.

`status` from `homotopy_monodromy` is `FORTNUM_OK` when the target count was
reached exactly or, with an unknown target, when the search stagnated. It is
`FORTNUM_CONVERGENCE_ERROR` when the target was missed or exceeded or
`max_loops` ran out while new solutions still appeared, and
`FORTNUM_DOMAIN_ERROR` when x0 is not a regular solution. The optional
`homotopy_stats_t` counts loops, segment tracks, failed paths, predictor-
corrector steps, LU factorizations and path jumps.

Monodromy and `homotopy_move` give identical results for every thread count:
paths are independent and deduplication is serial. Random draws come from
`fortnum_rng` streams derived from `opts%seed`.

## Method

Every linear solve is equilibrated. Rows are scaled by the largest term
magnitude of their equation and columns by the current |x_j|, so corrections
are relative, and convergence is measured in max_j |dx_j| / |x_j|. This keeps
solutions whose coordinates span many orders of magnitude, with unscaled
Jacobian condition numbers far beyond 1/eps, trackable in double precision.

The predictor is a coordinatewise Pade [7/1] approximant of the order-8
Taylor polynomial of the path at the accepted point. The Taylor coefficients
come from truncated power-series evaluation of the terms, which keeps partial
products per term so that each order costs O(j) per factor, and from back
substitutions with the LU factors of the last corrector iteration. When the
Pade pole lies within twice the step, the Taylor polynomial is used. A step
therefore costs about two factorizations, one per Newton iteration.

The corrector is Newton with a hand-written column-oriented LU with partial
pivoting. A step is accepted only when the first relative correction is below
`max_first_correction` (1e-3), which keeps path jumping rare, and Newton then
either converges to `tol`, predicts its next correction below `tol`, or stops
contracting once the previous correction was below 1e-7 (roundoff). The step
size aims at a first correction of `step_target`, assuming an error of order
h^9. A path fails when the step falls below `h_min` times the distance in t
to the nearer end of the segment, or after `max_steps` steps. So a start fibre
at a very different coefficient scale can be left with tiny steps, and an
endpoint can be approached over many orders of magnitude: the tracker keeps
t in the first half of a segment and the remaining distance 1 - t in the
second, and forms the coefficients from the nearer end. At the end of each
segment Newton refines the point to `final_tol`, and the last relative
correction is reported as its accuracy.

Near an ill-conditioned point the residual formed in double precision is
dominated by roundoff, so Newton stalls above roundoff level or, worse, sees a
residual that has rounded to zero. When Newton stalls, the tracker therefore
forms every further residual of that path with all products and sums in quad
precision (`real128`) and keeps the double Jacobian and its LU factors. This
is iterative refinement, so the point reaches double accuracy as long as the
scaled condition number stays well below 1/epsilon. The final refinement of
every segment uses the quad-precision residual, so the reported accuracy is
not an artefact of a residual that rounded to zero.

Where the scaled condition number approaches 1/epsilon, even the double Jacobian
and LU factors are too inaccurate. `homotopy_move` then resumes a path that
failed in double precision from its last accepted point with a tracker whose
every operation is in quad precision (RK4 predictor, scaled Newton corrector).
`quad_fallback = .false.` turns this off. The fallback is slower but runs only
on the paths that need it.

A straight coefficient segment maps the start solutions one to one onto the
end solutions, so two coinciding endpoints mean that a path jumped to another
branch. `homotopy_move` detects coinciding endpoints by sorting (as the
monodromy deduplication does) and tracks every member of such a group again
with a step target 100 times smaller, for up to three rounds. Endpoints that
still coincide are counted in `stats%jumps`.

Monodromy accepts a loop endpoint only if its final correction is below
`dup_tol`. Two points are one solution when every coordinate agrees to the
relative distance `dup_tol`. Deduplication sorts by a real key, a fixed
random combination of log|x_j| and the phases x_j/|x_j|, which moves by at
most a known multiple of `dup_tol` for equal solutions, and compares
coordinates only within that key window. Its cost is O(N log N) per loop.
Within one loop the endpoints must be distinct, because a loop permutes the
fibre, and coinciding endpoints are counted as path jumps in `stats%jumps`.

## Limits

- Solutions are computed in double precision only.
- Monodromy finds the solutions in the complex torus of the generic member of
  the family. Solutions with a coordinate fixed at zero for all coefficients
  are not reached.
- Singular target solutions (multiple roots, roots at infinity, or exact
  zeros of a coordinate, where relative coordinates break down) end with a
  large `acc` or `ok = .false.`. There is no endgame.
