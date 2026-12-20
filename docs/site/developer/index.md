---
title: Developer guide
ordered_subpage: building.md
                 architecture.md
---

## Build and test

```bash
fo                      # static checks, build and tests
fo test <name>          # one test
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build --output-on-failure
```

[Building](building.html) lists the CMake options, GPU backends, quad
precision and WebAssembly. The rules for a change, its tests and its review
are in [CONTRIBUTING.md](https://github.com/lazy-fortran/fortnum/blob/main/CONTRIBUTING.md)
and [AGENTS.md](https://github.com/lazy-fortran/fortnum/blob/main/AGENTS.md).

## Documentation

```bash
fo doc                  # site in build/doc
```

| Source | Content |
| --- | --- |
| `README.md` | front page |
| `docs/site/user`, `docs/site/developer` | guide pages |
| `examples/doc/*.f90` | example programs, listed under `[extra.fo.doc]` in `fpm.toml` |
| doc comments `!>` and `!!` in `src/` | API reference |

`fo doc` runs every example in `build/doc-media`. Each example's output goes
to `<name>.txt` and its figures to PNG files there. Pages include both, so code,
output and figures come from the same build. The CTest
`documentation_current` checks local links, terminology, generated-kernel
provenance and the benchmark report.

## Generated code

Kernels under `src/generated` are generated with
[fortsym](https://github.com/lazy-fortran/fortsym) at the revisions in
`tools/codegen/*.lock`. Each generator reads its output back with fortsym's
Fortran parser and stops unless every emitted expression equals the one it
was rendered from and every table constant is the intended double. The
header manifest of each source records the result under `checks.readback`:
`exact` when the expression reads back node for node, `probe` when it agrees
in value at 64 fixed points. Every constant of the DOP853 and RK54 tables is
certified to be the binary64 value nearest to its exact value, within half an
ulp of an 80-digit MPFR evaluation, and recorded under
`checks.correct_rounding`. Kernels whose operations are all correctly
rounded by IEEE 754 (+, -, *, /, sqrt) can carry an `accuracy` block: the
maximum and RMS ulp error of the emitted expression in binary64 against an
80-digit MPFR reference on a declared grid, with the worst input and the
condition number there. The `sqrt(1+x) - 1` pair records it.
`tools/codegen/check_generated.sh` regenerates them and compares byte for
byte, and `tools/codegen/check_readback_mutation.sh` shows that every
generator rejects an altered expression or a constant one ulp off. [fortgen](https://github.com/lazy-fortran/fortgen)
generates the register tiles of the native BLAS.

## Design contracts

| Contract | Scope |
| --- | --- |
| [Architecture](architecture.html) | module boundaries and repository invariants |
| [Derivatives](https://github.com/lazy-fortran/fortnum/blob/main/docs/design/ad.md) | terminology, products, candidate selection, generated-source ownership |
| [Adaptive integration](https://github.com/lazy-fortran/fortnum/blob/main/docs/design/integrate.md) | integration state, status, traces, derivative semantics |
| [ODEs](https://github.com/lazy-fortran/fortnum/blob/main/docs/design/ode.md) | solver state, events, traces, sensitivities |
| [Geometric time integration](https://github.com/lazy-fortran/fortnum/blob/main/docs/design/geometric_time.md) | structure-preserving integrators and their products |
| [Random numbers](https://github.com/lazy-fortran/fortnum/blob/main/docs/design/rng.md) | explicit state, stream splitting, reproducibility |
| [Testing support](https://github.com/lazy-fortran/fortnum/blob/main/docs/design/testing.md) | reference tables, convergence studies, property-based tests |
| [Verified computing](https://github.com/lazy-fortran/fortnum/blob/main/docs/design/verified.md) | enclosure semantics, inventory, module layout |
| [Error-control primitives](https://github.com/lazy-fortran/fortnum/blob/main/docs/design/error-control-primitives.md) | interval matrix actions, sampled norm bounds |
| [Gram factors](https://github.com/lazy-fortran/fortnum/blob/main/docs/design/gram_factors.md) | rectangular roots and semidefinite reconstruction |
| [Optimizer API](https://github.com/lazy-fortran/fortnum/blob/main/docs/design/optimizer_api.md) | flat active vectors, backend-independent callbacks |
| [Downstream active kernels](https://github.com/lazy-fortran/fortnum/blob/main/docs/design/downstream_ad.md) | packing and composing downstream differentiable kernels |
| [CPU/GPU](https://github.com/lazy-fortran/fortnum/blob/main/docs/design/gpu.md) | device leaves, supported mechanisms, offload gates |
| [CPU multiversioning](https://github.com/lazy-fortran/fortnum/blob/main/docs/design/cpu_multiversioning.md) | compiler function multiversioning |
| [Machine counts](https://github.com/lazy-fortran/fortnum/blob/main/docs/design/machine_count.md) | floating-point instruction counts from disassembly |
| [Array temporaries](https://github.com/lazy-fortran/fortnum/blob/main/docs/design/array_temporaries.md) | compiler-warning baseline |
| [Enzyme](https://github.com/lazy-fortran/fortnum/blob/main/docs/design/enzyme_toolchain.md) | Enzyme as a test oracle |
| [fortad](https://github.com/lazy-fortran/fortnum/blob/main/docs/design/fortad_testbed.md) | the fortad derivative path |

## Benchmarks

Benchmark records are under `benchmark/reference`, with the derivative
mechanism comparison in
[the evidence report](https://github.com/lazy-fortran/fortnum/blob/main/docs/design/differentiation_report.md),
[the evidence catalog](https://github.com/lazy-fortran/fortnum/blob/main/docs/design/differentiation_benchmarks.md),
[the strategy paper](https://github.com/lazy-fortran/fortnum/blob/main/docs/performance_optimal_differentiation.md)
and [benchmark/README.md](https://github.com/lazy-fortran/fortnum/blob/main/benchmark/README.md).
The kernel ownership inventory is
[derivative_kernel_inventory.csv](https://github.com/lazy-fortran/fortnum/blob/main/docs/design/derivative_kernel_inventory.csv).
