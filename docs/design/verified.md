# Verified computing layer

`fortnum` provides a generic certified-computing runtime: arithmetic whose
every result is a mathematical enclosure of the exact real or complex result,
plus series, transforms, and linear algebra built on it. Two applications
motivate the layer. Both carried private copies of the same machinery:

- `kinetic-compression`: certified neoclassical transport (complex balls,
  ball Fourier series with l1 tails, FFT convolution with a rigorous error
  bound, Wiener-algebra reciprocals, verified linear algebra, quad intervals,
  complementary variational bounds, Lean package `KineticCert`).
- `gc-loss-certificate`: certified alpha-particle loss (real intervals,
  rectangular complex intervals, interval dual numbers, Lohner/Taylor
  validated ODE enclosures, analytic Bernstein field models, strip decay,
  Lean package `LossCert`).

This document records the inventory of both projects, the semantics adopted
by `fortnum`, the module layout, the split between `fortnum`, `fortsym`,
`libneo`, and a shared Lean package, and the migration order.

## Inventory

Line counts are from the project sources at the time of the inventory.
"Generic" means the code has no physics or file-format dependence.

| Area | kinetic-compression | gc-loss-certificate | Overlap |
| --- | --- | --- | --- |
| Directed rounding primitives | 15 private `up`/`dn` copies (about 90 lines), `nearest` except `kc_ball` and `kc_fseries` (successor formula) | 2 in `interval.f90`, `nearest` | same function, two methods |
| Real interval | `ivl_t` in `kc_collop` (about 90 lines) | `interval.f90` (322) | full |
| Quad-precision interval | `kc_qivl` (138) plus a private copy in `kc_linlandau` | none | internal duplicate |
| Complex enclosure | `kc_ball` (212, midpoint-radius disc) | `cint_t` in `cinterval.f90` (about 200, rectangle) | same role, two representations |
| First-order interval AD | none | `idual.f90` (237), `cdual_t` in `cinterval.f90` (about 165) | generic, one user |
| Taylor-series arithmetic | none | `taylor_c.f90` (80) | generic, one user |
| Fourier series with tails | `kc_fseries` (288), `kc_fseries2d` (448), `kc_fourier` (65) | aliasing bounds in Lean only | generic, one user |
| Rigorous FFT convolution | `kc_cfft` (378) | none | generic, one user |
| Wiener-algebra reciprocal | inside `kc_neo_geom` and `kc_neo_geom3d` (about 60 lines each) | none | internal duplicate |
| Verified linear algebra | `kc_verified_la` (229), Cholesky checks in `kc_fullop_mat` | `mm`, `mv`, `qr_frame`, `inverse_enclosure`, `step_jacobian` in `lohner7.f90`, repeated for n = 8 in `lohner8.f90` (about 110 each) | partial, plus internal duplicate |
| Validated ODE | none | `lohner7`, `lohner8`, `lohner_taylor`, `lohner_time`, `flow_enclosure` (1252 total, about half generic) | generic core, one user |
| Polynomial field models | none | Bernstein evaluation, `bezier_hull`, local re-expansion in `cheb_field.f90` (342, about 150 generic) | generic core |
| Boozer input | `kc_boozer_bc` (425, `.bc` reader) | `boozer_field.f90` (379), `booz_*` | both belong in `libneo` |
| Lean | `DiscLemma`, `StieltjesConvex`, `VariationalBounds`, `WienerInverse` (487) | `StripDecay`, `Aliasing`, `Lohner` (1332) | same toolchain and Mathlib revision |

About 2900 lines of generic Fortran and 1800 lines of generic Lean live in the
two projects. Roughly 800 Fortran lines are direct duplicates (rounding
primitives, real intervals, complex enclosure arithmetic, the n = 7/n = 8
Lohner helpers, the two Wiener reciprocals).

## Semantics

### Directed rounding without libm

All enclosures run in IEEE binary64 round-to-nearest, without changing the
rounding mode. After each correctly rounded operation the result is moved
outward by the successor formula of Rump, Zimmermann, Boldo, and Melquiond
("Computing predecessor and successor in rounding to nearest", BIT 49, 2009,
Algorithm 2):

```text
up(x) = fl(x + fl(phi |x| + eta)),  phi = u (1 + 2u),  u = 2^-53,
eta = 2^-1074
```

For every finite `x` without flush-to-zero, `up(x)` is `succ(x)` or
`succ(succ(x))`, hence `up(x) >= nearest(x, +1)`. `dn(x) = -up(-x)`.
`kinetic-compression` uses this formula. `gc-loss-certificate` uses the
`nearest` intrinsic, which is exact (one ulp) but branches on exceptional
values and does not vectorize. `fortnum` adopts the successor formula as the
default because it is branch-free and needs no library call; both are
rigorous. Infinite inputs stay infinite and NaN propagates, so an overflowed
enclosure degrades to the whole line instead of becoming wrong.

The build must keep IEEE semantics: no `-ffast-math`, no
`-funsafe-math-optimizations`, no flush-to-zero. Fused multiply-add
contraction does not break the enclosures: the proof of `up(x) >= x` only
needs `fl(phi |x| + eta) > ulp(x)/2`, which holds whether the inner
expression is rounded once (fused) or twice, and a fused final addition
`fl(a b + c)` with `c > ulp(a b)/2` is still at least `a b`.

### Trust assumptions

`fortnum` verified modules use only IEEE `+`, `-`, `*`, `/`, and `sqrt`
(binary64, and binary128 for twiddles and `fortnum_interval_qp`), which are
correctly rounded. Transcendental functions (`exp`, `log`, `sin`,
`cos`, `sinh`, `cosh`) and the constant pi are enclosed by Taylor series with
explicit Lagrange remainders evaluated in interval arithmetic, after exact
argument reduction against two-word enclosures of `ln 2` and `pi/2`. `log`
uses the libm value only as a starting guess and verifies it through the
rigorous `exp` (or evaluates `2 atanh((x - 1)/(x + 1))` near 1). No libm
accuracy claim enters. Point enclosures of the transcendental functions are
within 32 ulps; interval arguments add the exact range (extrema of `sin` and
`cos` are detected against the `pi` enclosure).

`call sincos(a, s, c)` is a pure elemental paired real-interval operation.
It reuses the existing certified endpoint argument reductions and Taylor
polynomials, then includes sine and cosine interior extrema separately.
Each output has the same enclosure as its separate `sin(a)` or `cos(a)` call;
pairing changes the schedule, not the rounding or remainder argument. The
endpoint hull contains a continuous trigonometric function unless its derivative
vanishes inside the argument interval. Including every extremum whose certified
pi interval may intersect the argument therefore closes each range enclosure.
Uncertain extremum membership widens the range safely. Empty, NaN/nonfinite,
very large and sufficiently wide arguments retain the conservative `[-1,1]`
fallback. Both outputs remain separate ranges; no joint correlation is claimed.

`linear_interpolation_remainder(x_left, x_right, curvature_bound)` is a pure
elemental real-interval function enclosing `M*(x_right-x_left)**2/8`. Inputs
must be finite nonempty intervals, with `x_left%hi <= x_right%lo` and a
nonnegative curvature interval. Invalid inputs and nonfinite intermediate or
final arithmetic return quiet-NaN endpoints, hence `is_empty(result)` is true.
Exact zero curvature or equal point endpoints return `[0,0]`. Overflow may
reject an otherwise mathematically finite remainder; callers must check the
result before using its upper endpoint as a radius.

For a function `g` in `C2([a,b])` with `abs(g'') <= M`, the linear chord `L`
through its endpoint values satisfies
`abs(g(x)-L(x)) <= M*(x-a)*(b-x)/2 <= M*(b-a)**2/8`.
One proof compares `g-L` with both signs of the quadratic
`M*(x-a)*(b-x)/2`: the resulting convex/concave functions vanish at both
endpoints and have the required sign throughout the interval. A quadratic
with constant second derivative of magnitude `M` attains the bound at the
midpoint. The helper only encloses this arithmetic expression; the caller
supplies and justifies the curvature bound and the C2 hypothesis.

Subtraction, dependency-aware square, multiplication, and division use the
existing outward interval operations, so the result encloses every permitted
endpoint and curvature value, including gradual underflow. Clamping its lower
endpoint to zero preserves the nonnegative exact expression. Rounded endpoint
enclosures may be interpolated and widened by this remainder, but endpoint
interpolation rounding must also be enclosed. If `g` is a numerical candidate,
this bounds the candidate's chord error; a bound on its difference from an
unknown solution remains a separate obligation and must be added separately.

The projects currently trust libm in these places, which the migration
removes:

- `gc-loss-certificate`: `exp`, `cos`, `sin`, `sinh`, `cosh`, `acos(-1)` to
  within one ulp (widened by two `nearest` steps).
- `kinetic-compression`: `cos`/`sin` twiddle factors to within four units of
  roundoff in `kc_cfft`, `exp` for the sigma weights in `kc_fseries2d`, and
  `hypot` (`abs` of a complex number) to within one ulp outside the safe
  exponent range in `kc_ball`.

### Findings from the review

These gaps do not invalidate current project results in practice (margins
dominate), but each one is an unproved step. The `fortnum` versions close
them.

1. `kc_cfft::rconv_pow2` bounds an l1 norm by `up(sum(aa))`. A floating sum of
   `n` terms can undershoot the exact sum by `(n - 1) u` relative, which one
   upward step does not cover. `fortnum` accumulates with an upward step per
   addition.
2. `kc_cfft::compose_conv_err` forms `rho = up(a)/dn(b)` without rounding the
   quotient upward.
3. `kc_fseries::fs_mul_fast` feeds `abs(c)` (round-to-nearest `hypot`) into
   the nonnegative radius convolution, which needs an upper bound of `|c|`.
4. `kc_verified_la::verified_inverse` forms `R Z - I` with an unanalysed
   floating subtraction on the diagonal; `norm2_tight` factors
   `fl(tau + marg - h_ii)` and certifies a matrix that differs from the
   intended one by that rounding.
5. `gc-loss-certificate` `lohner7::inverse_enclosure` and `step_jacobian`
   round `eps` and `x` with fixed factors `1 + 1e-10` and `1 + 1e-12` instead
   of directed rounding.
6. `kc_fseries2d::wgt` rounds a libm `exp` upward once; tail estimates that
   divide by the weight need a lower bound instead.

## Representations

| Type | Module | Set | Use |
| --- | --- | --- | --- |
| `interval_t` | `fortnum_interval` | `[lo, hi]` real | scalar enclosures, interval Newton, a priori boxes |
| `cinterval_t` | `fortnum_interval` | `re + i im`, both intervals | complex boxes for strip bounds (`gc-loss-certificate` `cint_t`) |
| `ball_t` | `fortnum_ball` | disc `abs(z - c) <= r` | Fourier coefficients, complex linear algebra (`kc_ball`) |
| `idual_t` | `fortnum_idual` | interval value plus interval gradient | box Jacobians for Lohner steps (`gc-loss-certificate` `idual_t`) |
| `fseries_t` | `fortnum_fseries` | 1D ball Fourier series plus l1 tail | `kc_fseries` |
| `fseries2d_t` | `fortnum_fseries` | 2D series with sigma-weighted l1 tail | `kc_fseries2d` |

Rectangles and discs are both kept. A disc is the natural object for
products and reciprocals (exact disc image under inversion, `DiscLemma`);
a rectangle is tighter for separable functions such as `sin(x + iy)`.
Conversion in both directions is provided.

`idual_t` carries a fixed-capacity gradient (`idual_max_vars = 8`) and an
active count `n`. The capacity avoids allocation in hot loops;
`gc-loss-certificate` uses four and eight variables. `fortnum_cdual` follows
the same pattern for the complex box `cinterval_t`: `cdual_t` carries the
holomorphic derivative with respect to up to `cdual_max_vars` seeded complex
variables. It is `fortnum_idual`'s combinators (chain rule, arithmetic
overloads) with `cinterval_t` in place of `interval_t`, since a holomorphic
chain rule has the same form regardless of the underlying real or complex
enclosure. Its first consumer is the validated ODE module's complex-dual
Taylor coefficients.

## Module layout

All verified sources live under `src/verified/`.

| Module | Content | Stage |
| --- | --- | --- |
| `fortnum_rounding` | `round_up`, `round_down` (successor formula), `sum_up`, `gamma_up` (Higham `gamma_k`) | implemented |
| `fortnum_interval` | `interval_t`, `cinterval_t`; `+ - * /`, `sqr`, `sqrt`, `pow`, `exp`, `log`, `sin`, `cos`, `sinh`, `cosh`, `pi`; hull, midpoint, width, magnitude, containment | implemented |
| `fortnum_interval_qp` | binary128 intervals for closed-form Gaussian integrals (`kc_qivl`) and certified twiddles | implemented |
| `fortnum_ball` | `ball_t`; `+ - * /`, real scaling, exact-disc reciprocal, modulus bounds, conversions | implemented |
| `fortnum_idual` | `idual_t` interval forward AD | implemented |
| `fortnum_cdual` | `cdual_t` complex-box forward AD (holomorphic derivative) | implemented |
| `fortnum_cfft_rigorous` | radix-2 FFT with certified twiddles, Higham error factor, 1D/2D convolution error bounds, upper-bound convolution of nonnegative sequences | implemented |
| `fortnum_fseries` | 1D/2D ball Fourier series with tails: add, scale, product (direct and FFT), derivative, weighted inner products, Wiener reciprocal | implemented |
| `fortnum_verified_linalg` | matrix balls, rigorous norm bounds, product error bounds, verified inverse, Cholesky-certified eigenvalue bounds (real symmetric, Hermitian by real embedding), interval matrix products | implemented |
| `fortnum_taylor_series` | order-by-order Taylor arithmetic over `interval_t`, `idual_t`, `cdual_t` coefficients | implemented |
| `fortnum_validated_ode` | Lohner QR enclosure and an order-q Taylor-Lohner predictor with an abstract right-hand side (`ode_rhs_t` deferred binding), Picard a priori boxes, Gronwall variational bounds, order-q variational step Jacobian, interval Newton event crossings, validated first-return section crossing (`section_crossing`), stopping-function enclosure (`stopping_enclosure`) | implemented |
| `fortnum_bernstein` | interval Bernstein evaluation, convex-hull bounds, local re-expansion, grid caching, least-squares fit | implemented |
| `fortnum_stieltjes` | Stieltjes/Pick bounds: Pade-type two-sided bounds for `c^T (A + z B)^-1 c` from moments, convexity and monotonicity certificates | planned after `kinetic-compression` settles the algorithm |

### Rigorous twiddle factors

`kc_cfft` trusts libm `cos`/`sin` to four units of roundoff. `fortnum`
removes the assumption. For `n = 2^p`, each `k` is reduced exactly by the
quarter- and eighth-turn symmetries to `0 <= m <= n/8`, so
`phi = 2 pi m/n` lies in `[0, pi/4]`. `cos phi` and `sin phi` are enclosed in
binary128 interval arithmetic by Taylor polynomials of degree 32 and 33 with
Lagrange remainders, with `pi` enclosed by the binary128 value nearest `pi`
widened by one ulp. The stored binary64 twiddle is the enclosure midpoint and
the per-twiddle error `mu` is the maximum of `abs(w_stored - w_exact)`,
bounded from the enclosure radii: about `0.7 u` for every tested length,
instead of the assumed `4u`. binary128 `+ - * /` are correctly rounded
(software IEEE arithmetic); `nearest` is exact. A plan holds the twiddles,
so the one-time binary128 cost (about 0.3 s for `n = 2^16`) is reused.

### FFT convolution bound

The non-asymptotic bound of Higham, *Accuracy and Stability of Numerical
Algorithms*, 2nd ed., Theorem 24.2, for the radix-2 transform with
per-twiddle error `mu`:

```text
||fl(F x) - F x||_2 <= kappa ||F x||_2,
kappa = p eta / (1 - p eta),  eta = mu + gamma_4 (sqrt 2 + mu),  p = log2 n
```

composed through two forward transforms, the pointwise product (complex
multiplication error `sqrt 5 u`, Brent, Percival, Zimmermann 2007), and the
inverse transform, bounds every entry of a computed linear convolution by
`Gamma(n) ||a||_1 ||b||_1`. The 2D bound composes row and column stages:
`kappa2 = kappa_m + kappa_n + kappa_m kappa_n`. The derivation is in the
source header of `fortnum_cfft_rigorous` and is the one from `kc_cfft`, with
the rounding gaps listed above closed.

### Eigenvalue and inverse certificates

For a symmetric `A` and a trial shift `s` (placed below an untrusted LAPACK
estimate with growing margins), a completed floating Cholesky factorization
`R` of `B = fl(A - s I)` satisfies `R^T R = B + dB` with
`abs(dB) <= gamma_(n+1) abs(R^T) abs(R)` (Higham, Theorem 10.3), hence

```text
lambda_min(A) >= s - gamma_(n+1) sum r_ij^2 - 2 u max abs(b_ii) - rho,
```

where the diagonal term covers the rounding of the shift and `rho` the
radius of a matrix ball. The rigorous Gershgorin bound is the fallback.
Hermitian matrices use the real embedding `[[X, -Y], [Y, X]]`. A verified
inverse uses `theta >= norm2(R Z - I)` including the rounding of the
diagonal subtraction, and returns the ball `(R, norm2(R) q/(1 - q))` for
`q = theta + norm2(R) (eta + zerr) < 1`.

## Library split

| Capability | Owner | Notes |
| --- | --- | --- |
| Interval, ball, dual arithmetic, rounding | `fortnum` | runtime interface targeted by `fortsym` emission |
| Series with tails, rigorous FFT, Wiener reciprocal | `fortnum` | generic Banach-algebra operations |
| Verified linear algebra, eigenvalue certificates | `fortnum` | |
| Validated ODE, Taylor arithmetic, Bernstein models | `fortnum` | abstract right-hand side; the physics system stays in the project |
| Emission of interval and ball kernels | `fortsym` | the `interval-emit` target emits code against `fortnum_interval` and `fortnum_ball` |
| Symbolic bracket mechanism | `fortsym` | from an operator specification derive the primal and complementary functionals, their constraints, and the proof obligations; emit the evaluation kernels |
| Rigorous Boozer field enclosures | `libneo` | interval/ball evaluation of Boozer spectra, spline profiles with enclosure |
| `.bc` and `booz_xform` readers | `libneo` | with round-trip tests (read, write, read, compare bitwise) |
| Guiding-centre and drift-kinetic systems, collision operators, certificates | projects | |

`fortsym` owns symbolic derivation and code emission only. A particular
kernel (for example the guiding-centre right-hand side on a Bernstein field)
is generated in the project against a `fortsym` build and linked against
`fortnum`.

### Runtime interface for emitted code

`fortsym` (branch `interval-emit`, `doc/rigorous-runtime.md` there) emits a
rigorous kernel against a runtime descriptor: a module, an enclosure type,
and one pure elemental procedure per operation (`add`, `sub`, `mul`, `div`,
`neg`, `inv`, `sqrt`, `powi`, `scale`, `point`, `cpoint`, `enclose`). Its
reference names are implemented verbatim by `fortnum`, so an emitted kernel
links against `fortnum` by naming the module only:

| Operation | `fortnum_interval` (`interval_t`) | `fortnum_ball` (`ball_t`) |
| --- | --- | --- |
| add, sub, mul, div, neg, inv | `iadd`, `isub`, `imul`, `idiv`, `ineg`, `iinv` | `badd`, `bsub`, `bmul`, `bdiv`, `bneg`, `binv` |
| sqrt, powi, scale | `isqrt`, `ipowi`, `iscale` | `bsqrt`, `bpowi`, `bscale` |
| point, cpoint, enclose | `ipoint`, none, `ienclose` | `bpoint`, `bcpoint`, `benclose` |

A kernel emitted by that branch with `interval_runtime("fortnum_interval")`
or `ball_runtime("fortnum_ball")` compiles and links against the `fortnum`
build unchanged and encloses real128 values of the source expression.
Differences from the `fortsym` reference runtimes, all on the side of
rigour or generality: both use the same successor-formula rounding, but
`fortnum` does not need `-ffp-contract=off` (the enclosure argument holds
with fused operations, and the tests pass at `-O3 -march=native`); `bsqrt` accepts every centre off
the branch cut `(-inf, 0]` with an a posteriori certified centre (the
reference accepts only positive real centres); `bpowi` uses binary
powering of balls rather than a centre power with a propagated radius, which
is wider for large exponents; `bpoint` and `benclose` are generic in real
and complex arguments. `isqrt` follows the `fortsym` domain rule (entire line
for an argument with a negative part) while the generic `sqrt` intersects
the argument with the domain. The intrinsic-extending generic names (`sqrt`,
`exp`, `log`, `sin`, `cos`, `sinh`, `cosh`, `abs`) and the arithmetic
operators serve hand-written code.

## Shared Lean package

A `CertCore` Lake library, required by both `KineticCert` and `LossCert`
(same toolchain and Mathlib revision today), holds the generic theorems:

| File | From | Statement |
| --- | --- | --- |
| `StripDecay` | `LossCert` | exponential Fourier decay of functions analytic in a strip, sup bounds |
| `Aliasing` | `LossCert` | DFT aliasing error of sampled series with exponential decay |
| `WienerInverse` | `KineticCert` | Neumann-series inverse in a Banach algebra |
| `DiscLemma` | `KineticCert` | disc images under affine maps and inversion |
| `VariationalBounds` | `KineticCert` | Ritz lower and complementary upper bounds, polarisation |
| `StieltjesConvex` | `KineticCert` | monotonicity and convexity of Stieltjes resolvent forms |
| `Lohner` | `LossCert` | step confinement, Taylor-Lagrange step, mean-value update, Gronwall |
| `FFTBound` | new | Higham Theorem 24.2 composition used by `fortnum_cfft_rigorous` |
| `Rounding` | new | successor-formula lemma as an axiom over a stated IEEE model |

Project-specific files (`Barrier`, `Tube`, `Grazing`, `Collisions`,
`Hermite`, and the certificates) stay in the projects.

## Migration

Each project migrates module by module. Every step keeps the project's own
certificate tests green and compares the certificate numbers before and after
(new bounds must contain the old enclosures' exact targets and be no wider
than the old bounds plus the documented rounding fixes).

`kinetic-compression`:

1. `kc_ball` -> `fortnum_ball`. Guard: `test_fseries_fast`,
   `test_fseries2d`, `test_cfft_bound`.
2. Private `up`/`dn` copies and `ivl_t` -> `fortnum_rounding`,
   `fortnum_interval`. Guard: `test_collop`, `test_weights`, full `fo test`.
3. `kc_cfft` -> `fortnum_cfft_rigorous` (drops the libm twiddle assumption).
   Guard: `test_cfft_bound`, `test_fseries_fast`, `test_fseries2d_fast`.
4. `kc_fseries`, `kc_fseries2d`, Wiener parts of `kc_neo_geom*` ->
   `fortnum_fseries`. Guard: `test_neo_geom3d`, `test_neo_bz3d`,
   `test_neo_full`.
5. `kc_verified_la` -> `fortnum_verified_linalg`. Guard: `test_realeq`,
   `test_ntv_realeq`, `test_linlandau`.
6. `kc_qivl` and the `kc_linlandau` copy -> `fortnum_interval_qp`. Guard:
   `test_linlandau`, `test_landau_capped`.
7. `kc_boozer_bc` -> `libneo` reader. Guard: `test_boozer_bc`,
   `test_neo_bz3d_bc`.

`gc-loss-certificate` (after its current work lands):

1. `interval` -> `fortnum_interval`. Guard: `test_model`, `test_boozer`.
2. `cinterval` (`cint_t`) -> `fortnum_interval` (`cinterval_t`); `idual` ->
   `fortnum_idual`. Guard: `test_taylor`, `test_corrected`.
3. `lohner7`/`lohner8` helpers -> `fortnum_verified_linalg` (`mm`/`mv` ->
   `interval_matmul`/`interval_matvec`; `inverse_enclosure` -> the general
   complex matrix-ball `verified_inverse`, embedding the real frame with
   zero input error) and `fortnum_validated_ode` (`qr_frame` ->
   `lohner_qr_frame`, `step_jacobian` -> `lohner_step_jacobian`, `apriori` ->
   `picard_apriori`, `flow7`/`flow8` -> `lohner_state_t`/`lohner_step`/
   `lohner_integrate`, arbitrary n instead of one hand-written copy per
   dimension). `flow7`'s hand-derived order-2 centre predictor generalizes to
   `taylor_lohner_predictor` at any order q using `fortnum_idual` Taylor
   coefficients; the propagated linear part (frame A, B) now also has a
   full order-q variational path, following `lohner_taylor`'s
   Q = sum_k D y_k(Y) h^k + D y_{q+1}(Y) M h^(q+1) (`taylor_lohner_predictor`'s
   optional `q_jac` output, selected by default in `lohner_step` via the
   `variational` flag, with `lohner_step_jacobian`'s first-order
   `flow7`/`flow8`-style Q = I + h A (1 + eps) kept as the opt-out
   fallback). `lohner_time`'s event handling
   generalizes to the standalone `event_crossing_newton` (interval Newton on
   a scalar event function of t) and, for its section-crossing driver
   (`bounce_return_v`'s adaptive step, sign-change state machine, and
   interval-Newton crossing localization on the local Taylor polynomial), to
   `section_fn_if`/`section_crossing`: an abstract scalar section g(y) with
   its gradient in place of `lohner_time`'s fixed xi = 0 coordinate, and
   `lohner_step`'s new `apriori_y`/`apriori_f`/`ybx_out` pass-through outputs
   (the step's a priori box, right-hand side there, and box Taylor
   coefficients) in place of the hand-written `one_step`/`local_state`.
   Unlike `lohner_time`'s `local_state` (tight centre polynomial plus a
   top-order box remainder, adequate for a single physical orbit carried
   with interval bookkeeping), `section_crossing`'s localization uses the
   box Taylor coefficients at every order, so the returned crossing
   enclosure is rigorous for a genuinely wide `cell0`, not just a
   near-point one (see `section_crossing`'s docstring for the resulting
   "last point of the box" caveat on tightness). `flow_enclosure::
   enclose_cell`'s generic core (fixed-step Lohner propagation, an upper
   bound on m_T = max_{t<=T} g from each step's a priori box, a lower bound
   from each step's refined grid-time box, crossed/safe/unresolved
   classification) generalizes to `stopping_enclosure`, an abstract
   `section_fn_if` in place of `gc_system_t::wall_box`; its remaining
   physics-specific glue (`wall_box`, `gc_system_t` itself) and
   `lohner_taylor`'s physics-specific drivers stay project-side work.
   Guard: `test_enclosure_slow`, `test_taylor_time_slow`.
4. Bernstein core of `cheb_field` -> `fortnum_bernstein`; Boozer parts ->
   `libneo`. Guard: `test_bern`, `test_boozer`.

## Cellwise verified midpoint quadrature

`fortnum_verified_quadrature` integrates a scalar callback over exact stored,
strictly increasing finite binary64 cell endpoints. The callback must enclose
its integrand at the mathematical midpoint and return a nonnegative bound `M2`
on `abs(f'')` throughout the cell. An absolutely continuous first derivative
with essentially bounded second derivative suffices; derivative jumps must be
separated by the caller's cell endpoints. Parameter uncertainty may remain in
the callback's value and derivative packets.

For a cell of width `h`, Taylor's integral remainder about its midpoint bounds
`abs(f(x)-f(mid)-f'(mid)*(x-mid)) <= M2*(x-mid)^2/2`. The linear term integrates
to zero, giving `abs(integral(f)-h*f(mid)) <= M2*h^3/24`. Summing this enclosure
cellwise is valid for nonuniform partitions and uses local curvature rather
than a global maximum. The retained FortSym generator emits midpoint geometry
and the outward accumulated lower/upper expressions. Geometry, callback value,
weight multiplication, remainder and accumulation rounding are included.

The execution loop does not allocate or select an adaptive tolerance. It rejects
invalid or nonfinite inputs, callback failures, negative curvature bounds and
nonfinite arithmetic with an empty result and false status. It cannot verify
an arbitrary callback's mathematical enclosure contract. Improper tails,
refinement and certified residual/root decisions belong to the caller; solver
estimates alone do not establish a derivative bound. Independent polynomial,
nonuniform-cell, binary128, cancellation and fail-closed fixtures cover this API.

## A posteriori ODE residual certificate

`fortnum_ode_residual_certificate` certifies a stored candidate trajectory of
`y' = f(t, y)` without trusting the integrator that produced it and without an
exact solution. Strictly increasing finite binary64 nodes `t_k` are exact cell
endpoints. Values `y_k` and slopes `f_k` (normally the candidate's right-hand
side at the nodes; any finite data are admitted) define on each cell of exact
length `h` the cubic Hermite `p(s)`, `s in [0, 1]`, with power coefficients
`y_k`, `h f_k`, `3(y_{k+1} - y_k) - h(2 f_k + f_{k+1})` and
`2(y_k - y_{k+1}) + h(f_k + f_{k+1})`, enclosed in outward interval arithmetic.
The reconstruction is C1 across nodes, so it is absolutely continuous and the
error `e = y - p` satisfies `e' = f(y) - f(p) - r` with defect
`r(s) = p'(s)/h - f(t_k + h s, p(s))`.

For `f = A y + b(s)` with a cubic forcing `b`, `r` is a cubic vector
polynomial. The caller encloses `A x` for interval vectors `x`; the checker
forms the four residual power coefficient vectors, converts them exactly in
interval arithmetic to Bernstein controls `R_j`, and returns
`max_j ||R_j||_2` with upward rounding. Since `r(s)` is a convex combination
of the controls, this bounds `sup_s ||r(s)||_2` over the complete closed cell.
For a smooth solution the bound is `O(h^3)`, so the accumulated radius is
`O(h^3)`; the test confirms the factor eight on halving `h`.

For general `f`, the cell is split into `nsub` parts. On each part the
Bernstein hulls of `p` and `p'` give boxes `X` and `D`; the caller encloses
`f` on the time box and `X`; the bound is `max ||D/h - f(T, X)||_2`. This is
valid but only first order, roughly `L h ||y'|| / nsub`, because box
evaluation loses the cancellation between `p'/h` and `f(p)`. A mean-value or
Taylor-model residual would restore higher order when a consumer needs it.

The stability model is an upper bound `mu` (the upper endpoint of an
interval) on the logarithmic 2-norm of `f_y`, i.e. a one-sided Lipschitz
constant on a convex set containing both the exact and the reconstructed
trajectories. The caller owns this premise; for nonlinear `f` it is typically
closed a posteriori by checking that the certified tube stays inside the set.
Duhamel and Gronwall give `||e(t_k + tau)|| <= exp(mu tau) e_k + R phi(tau)`
with `phi(tau) = (exp(mu tau) - 1)/mu`. For `mu <= 0` (unitary, skew-adjoint
or contractive generators) the checker uses amplification one,
`e_{k+1} = e_k + h R_k`, without exploiting contraction. For `mu > 0` it uses
the rigorous `exp` upper bound and `phi(h) <= h min(exp(z), (exp(z) - 1)/z)`,
`z = mu h`. Both bounds are nondecreasing in `tau`, so `e_{k+1}` covers the
whole closed cell, not only its right endpoint. The initial radius is the
caller's bound on the initial-data mismatch.

Complex systems use the real/imaginary split of length `2n`, whose Euclidean
norm is the Hilbert norm. The per-cell routines and drivers use caller
scratch, keep no module state and do not allocate. Corrupted finite data yield
a large radius rather than a false small one. Nonfinite data, nonincreasing
nodes, invalid stability or initial radius, callback failure and nonfinite
bounds return `FORTNUM_DOMAIN_ERROR` with infinite radii. The test oracles are
binary128 matrix exponentials (a complex Hermitian generator and a non-normal
dissipative matrix with `mu > 0`), the closed-form harmonic oscillator and
logistic solutions, evaluated at nodes and interior points of every cell,
plus refinement-order, corruption and fail-closed checks. The cost per cell is
four caller actions plus `O(n)` interval work; a dense interval action makes
it `O(n^2)`.

## Vector post-processing reductions

`dot_enclosure` encloses the exact sum of products of represented finite
binary64 vector inputs. `weighted_norm2_enclosure` encloses the sum of
nonnegative point weights times squared vector entries. The vector `norm2_up`
overload bounds the exact Euclidean norm. Empty inputs return exact zero.
Invalid inputs return the entire line or positive infinity, as specified in
[the API](../site/user/modules.md#verified-vector-reductions).

Each primitive multiplication, square, sum and final square root uses the
existing outward-rounded interval/rounding runtime. OpenMP combines partial
interval sums with the same outward operation; its unspecified tree cannot
invalidate containment. An indeterminate infinite endpoint fails closed to
the entire line. Nonnegative energies may then intersect that enclosure with
[0,infinity). The implementation has constant per-thread scratch, no allocated
array of intervals, and no global rounding-mode changes. The existing strict
IEEE, gradual-underflow, no-fast-math and no-contraction compilation contract
is required. Independent binary128 dyadic oracles cover cancellation, mixed
scales, subnormal products, overflow, invalid input and parallel reductions.
