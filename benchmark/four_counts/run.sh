#!/usr/bin/env bash
# Four counts of SIMPLE's generated spline leaf (libneo spline3d_o555_d1_nqn)
# on one core: N_emit from the generated source, N_machine per loop pass
# from the disassembly, empirical roofs (triad bandwidth, FMA throughput)
# and the leaf time at random and tracked points.
#
# Usage: benchmark/four_counts/run.sh SIMPLE_BUILD_DIR LIBNEO_LEAVES_INC
# SIMPLE_BUILD_DIR is a Release build of SIMPLE (it carries libneo in
# _deps); LIBNEO_LEAVES_INC is libneo's src/generated/spline3d_horner_leaves.inc.
set -euo pipefail
build=$(cd "$1" && pwd)
leaves=$(cd "$(dirname "$2")" && pwd)/$(basename "$2")
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
fc=${FC:-gfortran}
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
cpu=$(python3 -c 'import os; print(min(os.sched_getaffinity(0)))')
cd "$work"

# libneo's own Release flags, from SIMPLE's build.
flags=$(sed -n '/build .*batch_interpolate_3d\.f90\.o:/,/FLAGS/p' "$build/build.ninja" |
    sed -n 's/^ *FLAGS = //p' | tr ' ' '\n' |
    grep -E '^-(O|march|mtune|f(fast|fp-contract|unroll|tree-vector))' | tr '\n' ' ')
echo "libneo flags: $flags"

python3 - "$leaves" <<'PY'
import re, sys
s = open(sys.argv[1]).read()
m = re.search(r'(pure subroutine spline3d_o555_d1_nqn\(.*?end subroutine spline3d_o555_d1_nqn)', s, re.S)
open('leaf.f90', 'w').write(m.group(1) + '\n')
body = re.search(r'do iq = 1, nq\n(.*?)\n\s*end do', m.group(1), re.S).group(1)
rhs = ' '.join(l.split('=', 1)[1] for l in body.split('\n') if '=' in l)
rhs = re.sub(r'c\(iq,[^)]*\)', 'C', rhs)
print('N_emit per quantity: %d flops (%d add, %d mul), %d coefficient loads'
      % (len(re.findall(r'[+-]', rhs)) + rhs.count('*'), len(re.findall(r'[+-]', rhs)),
         rhs.count('*'), body.count('c(iq')))
PY

for march in "" "-march=native"; do
    f="$flags"
    [ -n "$march" ] && f=$(echo "$flags" | sed -E 's/-march=[^ ]+//')" $march"
    "$fc" $f -c leaf.f90 -o leaf.o
    objdump -d --no-show-raw-insn leaf.o > leaf.dis
    echo "N_machine per loop pass, flags: $f"
    python3 - <<'PY'
import re
fp = re.compile(r'\s(v?(add|sub|mul|div)\w*(sd|pd)|vfn?m(add|sub)\d+[sp]d)\b')
lines = [l for l in open('leaf.dis') if re.match(r'\s+[0-9a-f]+:', l)]
addr = [int(l.split(':')[0], 16) for l in lines]
for i, l in enumerate(lines):
    m = re.search(r'\sj\w+\s+([0-9a-f]+)\s', l)
    if not m or int(m.group(1), 16) >= addr[i]:
        continue
    body = [x for a, x in zip(addr, lines) if int(m.group(1), 16) <= a <= addr[i]]
    n = sum(1 for x in body if fp.search(x))
    if n < 50:
        continue
    fma = sum(1 for x in body if re.search(r'vfn?m(add|sub)', x))
    reg = next((r for r in ('zmm', 'ymm') if any(r in x for x in body)), 'xmm')
    packed = sum(1 for x in body if fp.search(x) and re.search(r'pd\b', x)) > 0
    stack = sum(1 for x in body if re.search(r'\(%r[sb]p\)', x) and re.search(r'\smov', x))
    print('  %s %s loop: %d FP instructions, %d FMA, %d stack moves'
          % ('vector' if packed else 'scalar', reg, n, fma, stack))
PY
done

"$fc" -O3 -march=native -fno-loop-interchange -o peak "$here/peak.f90"
"$fc" -O3 -march=native -o triad "$here/triad.f90"
taskset -c "$cpu" ./peak
taskset -c "$cpu" ./triad
inc=$(find "$build/_deps" -name 'batch_interpolate_3d.mod' -printf '%h\n' | sort -u | sed 's/^/-I/' | tr '\n' ' ')
libs=$(find "$build/_deps/libneo-build" -name 'libinterpolate.a' -o -name 'libneo_util.a' | tr '\n' ' ')
"$fc" $flags $inc -o leafbench "$here/leafbench.f90" $libs $libs
taskset -c "$cpu" ./leafbench
