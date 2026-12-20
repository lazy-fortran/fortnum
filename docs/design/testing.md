# Testing support

Status: `fortnum_oracle` implemented, the items under Roadmap planned.

`src/testing` holds the procedures that tests of fortnum and of its consumers
share. A test compares behaviour with an independent oracle
([CONTRIBUTING.md](../../CONTRIBUTING.md)). These procedures make the common
oracles cheap to state and hard to weaken.

## Reference tables

`fortnum_oracle` reads a table of inputs $x_i$, reference values $y_i$ and
optional derivatives, and checks a primal $f$ against it:

$$|f(x_i) - y_i| \le \mathrm{atol} + \mathrm{rtol}\,|y_i| \quad \text{for all } i.$$

## Roadmap

A computation is verified in three layers: the physics, an exact
specification over the reals, and the floating-point implementation.
Proofs and generated contracts ([fortsym roadmap](https://github.com/lazy-fortran/fortsym/blob/main/doc/roadmap.md))
connect the last two. The tests below check what remains empirical: the
convergence of a discretisation to the physics, behaviour on inputs nobody
wrote down, and agreement with reference codes.

| Item | Result | Issue |
|---|---|---|
| Convergence study | one call over several resolutions, observed order $p_k = \log(e_k/e_{k+1}) / \log(h_k/h_{k+1})$ asserted against the expected order, table on failure | [#199](https://github.com/lazy-fortran/fortnum/issues/199) |
| Property-based testing | random inputs from `fortnum_rng`, shrinking to a small counterexample, replay from one seed | [#200](https://github.com/lazy-fortran/fortnum/issues/200) |
| Reference provenance | reference code, version, input, who ran it and the tolerance with its justification stored in the table, loosening refused in the test | [#201](https://github.com/lazy-fortran/fortnum/issues/201) |

A failing check is fixed in the code, never by a wider tolerance, a lower
expected order or fewer cases.
