# Machine-code operation counts (N_machine)

Status: implemented.

`N_machine` is the third level of the four-count cost chain:

| Level | Meaning | Source |
| --- | --- | --- |
| `N_sym` | symbolic DAG as first built | `fortsym` |
| `N_emit` | what the generator wrote (post-CSE roots) | `fortsym` `count_operations` |
| `N_machine` | what the compiler produced | this collector, from disassembly |
| measured time | end-to-end wall clock and peak memory | benchmark harness |

`N_emit` is what the generator wrote; `N_machine` is what the compiler
produced. The gap is the compiler's doing and moves in both directions:

- **down**, when FMA fusion turns two floating-point operations into one
  instruction;
- **up**, when register pressure forces spills, adding loads and stores that
  never appeared in the source.

That second case is the observable consequence of over-aggressive CSE
(lazy-fortran/fortsym#64), and it is invisible at every level above the
machine code.

## Tool

`benchmark/collect_machine_count.py` counts floating-point instructions in
the compiled artifact, per target:

- **CPU**: `objdump -d` on the object file
- **CUDA**: `cuobjdump -sass` / `nvdisasm` for SASS. SASS, not PTX: PTX is not
  the machine code and ptxas changes it substantially. Both single-precision
  (`FADD`, `FFMA`, ...) and double-precision (`DADD`, `DMUL`, `DFMA`, `DMNMX`)
  opcodes are counted, matched without modifiers such as `.FTZ` or `.RM`;
  fortnum's `real64` kernels compile to the `D*` forms.

```bash
python3 benchmark/collect_machine_count.py \
  --object /path/to/kernel.o \
  --source src/generated/fortnum_det2_jvp_kernel.f90 \
  --target cpu \
  --output benchmark/reference/xeon_e5_2630v4_det2_machine_count.json
```

`--source` supplies `N_emit` from the emitted Fortran source so the side-by-side
comparison is one command and does not depend on a separate `fortsym` run.
`N_emit` and `N_machine` are kept in separate manifest blocks and never
conflated.

## Reported numbers

Reported separately, never conflated:

- **instruction count** and **FLOP count**. One FMA is one instruction and two
  FLOPs. Conflating them is the standard error in this measurement and makes
  every derived number wrong.
- **spill loads and stores**, counted apart from ordinary memory traffic. On
  x86-64 a spill is a floating-point load or store through the stack frame
  (`%rsp`/`%rbp`); in SASS it is an `LDL`/`STL` local-memory access.
- **register count**, where the tool reports it. `nvdisasm` reports it;
  `objdump` and `cuobjdump -sass` do not, so the field is absent on those
  targets.

## Opt-in

The binary utilities are not present everywhere. When a tool is absent the
level is simply not measured: the manifest field is absent, never `"skipped"`,
never zero. Absence is the honest encoding of "no evidence" and keeps the
record from asserting more than it knows. CI stays portable; local runs and
the benchmark machine get full attribution.

## Acceptance demonstration

For the generated determinant-2 JVP kernel
(`src/generated/fortnum_det2_jvp_kernel.f90`), compiled with
`gfortran -O3 -march=x86-64-v3`:

```
jvp = a*vd - b*vc - c*vb + d*va
```

- `N_emit`: 4 multiplies + 3 add/subtract = 7 instructions, 7 FLOPs
- `N_machine`: 1 multiply + 3 FMA = 4 instructions, 7 FLOPs

The FMA fusion is visible as a reduction (7 instructions to 4) and the FLOP
count is preserved (7 to 7). The committed record
`benchmark/reference/xeon_e5_2630v4_det2_machine_count.json` captures this.

For kernels with division or transcendental calls the compiler additionally
reassociates and folds constants, so the machine FLOP count may diverge from
the emitted source count even without spills; the collector reports the
measured `flop_count_preserved` verdict rather than asserting one. Spill
traffic is the separate signal that register pressure is the bottleneck.

## Four counts of SIMPLE's spline leaf

The first kernel measured end to end is the one every guiding-centre step of
[SIMPLE](https://github.com/itpplasma/SIMPLE) calls: the quintic tensor
spline with first derivatives that libneo generates
(`spline3d_o555_d1_nqn`), on SIMPLE's open NCSX workload (62 x 63 x 64
points, 7 quantities). `benchmark/four_counts/run.sh` reproduces every number
below from a SIMPLE Release build.

Measured on one core of an AMD EPYC 9455 (Zen 5, 4.4 GHz) with GNU Fortran
16.2, SIMPLE e1cb7f18 and the libneo it pins:

| Level | Per quantity | Per evaluation (7 quantities) |
| --- | --- | --- |
| `N_sym`, nested Horner, value and 3 derivatives | 427 add + 427 mul = 854 flops | 5978 flops |
| `N_emit`, counted in the generated source | 854 flops, 216 coefficient loads | 5978 flops, 12096 bytes |
| `N_machine`, libneo flags (`-march=x86-64-v2`) | 811 SSE2 instructions per pass of 2 quantities, 0 FMA, 510 stack moves | 4 passes |
| `N_machine`, `-march=native` | 437 AVX-512 instructions per pass of 8 quantities, 417 FMA, 204 stack moves | 1 pass |

`N_sym` is the count of the nested Horner schedule (value: 36 x 5 + 6 x 5 + 5
FMA; derivatives: 179, 29 and 4 FMA). It equals `N_emit`, so the generator adds
no arithmetic.

Empirical roofs of the same core:

| Roof | Value |
| --- | --- |
| FMA throughput, AVX-512 / SSE2 (`benchmark/four_counts/peak.f90`) | 119 / 27 GFLOP/s |
| triad bandwidth, 24 KiB / 0.4 MiB / 6 MiB / 100 MiB / 1.5 GiB | 364 / 213 / 105 / 45 / 38 GB/s |

The leaf alone (`benchmark/four_counts/leafbench.f90`, best of 5 x 2e6
calls) against the roofline, with
$T_\mathrm{ideal} = \max(F/P,\ B/W)$ for the 5978 flops $F$ and 12096 bytes
$B$ of one evaluation:

| Points | $T_\mathrm{meas}$ | $T_\mathrm{ideal}$ | Ratio |
| --- | --- | --- | --- |
| random, cells from DRAM ($W$ = 38 GB/s) | 1.15 us | 0.32 us (memory) | 3.6 |
| slow track, cells in L3 ($W$ = 45 GB/s) | 0.59 us | 0.27 us (memory) | 2.2 |

$T_\mathrm{ideal}$ is the time for the algebraic form chosen, not a lower bound
over all equivalent forms. SIMPLE's full field evaluation with derivatives
takes 3.0 us at random NCSX points, so the leaf is 20 to 40 % of it. The rest
is the cell search and the coordinate basis.

Findings:

- libneo builds the leaf for `x86-64-v2`. On a machine with FMA the compiler
  then emits no FMA, processes 2 of the 7 quantities per pass and moves 510
  values through the stack per pass. `-march=native` turns the same source
  into one AVX-512 pass with 417 FMA.
- At random points the leaf is memory-bound and 3.6 times above the memory
  roof; at tracked points it is 2.2 times above it. Both ratios leave room
  that wider vectors alone cannot close.
