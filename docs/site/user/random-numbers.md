---
title: Random numbers
---

## Example

```fortran
{!examples/doc/random_numbers.f90!}
```

```text
{!build/doc-media/random_numbers.txt!}
```

![Histogram of 100000 standard normal draws with the N(0,1) density](|media|/normal_histogram.png)

## Interfaces

`fortnum_rng` keeps the generator state in a caller-owned `rng_t`, so
threads with separate generators never share state.

| Routine | Result |
| --- | --- |
| `rng_seed(g, seed, status)` | state from a 64-bit seed |
| `rng_uniform(g, u)` | uniform draw in [0, 1) |
| `rng_normal(g, z)` | standard normal draw |
| `rng_split(parent, stream, child, status)` | independent child stream, parent unchanged |
| `rng_next_u64(g, word)` | raw 64-bit word |

The generator is counter-based (Threefry-2x64), and equal seeds give equal
streams. `fortnum_sobol` provides Sobol low-discrepancy
points through `sobol_t`.
