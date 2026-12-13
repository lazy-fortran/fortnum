#!/usr/bin/env bash
# Every generator must reject its own output once one emitted expression is
# altered, and a table generator once one constant is one ulp off
# (FORTNUM_CODEGEN_READBACK_MUTATE in fortnum_codegen_readback.f90). A
# generator that still succeeds would not notice an emitter that writes a
# wrong value.
set -euo pipefail

codegen_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
temporary_dir=$(mktemp -d)
trap 'rm -rf -- "$temporary_dir"' EXIT

cd "$codegen_dir"
fo build
status=0
for generator in gen_special_outer gen_determinant_products \
    gen_inverse_products gen_multi_input_scalar gen_implicit_root_residual \
    gen_lagrange4_interpolation gen_dawson_jvp_variants gen_erf_products \
    gen_stable_sqrt_difference gen_special_region_candidates \
    gen_jacobi_recurrence gen_rk54_device gen_coulomb_series gen_eigen_bounds \
    gen_dnestrovskii gen_bdf2 gen_exprb gen_rk54_cpu_tableau gen_dop853_tableau; do
    if FORTNUM_CODEGEN_READBACK_MUTATE=1 FORTNUM_CODEGEN_OUTPUT_DIR="$temporary_dir" \
        fo exec --no-build "$generator" > "$temporary_dir/$generator.log" 2>&1; then
        echo "$generator accepted an altered expression" >&2
        status=1
    elif ! grep -q '^readback of ' "$temporary_dir/$generator.log"; then
        echo "$generator failed for another reason:" >&2
        tail -5 "$temporary_dir/$generator.log" >&2
        status=1
    fi
done
[ "$status" -eq 0 ] && echo "every generator rejects an altered value"
exit "$status"
