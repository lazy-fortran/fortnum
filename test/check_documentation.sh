#!/usr/bin/env bash
set -euo pipefail

# Portable in-place edit (GNU and BSD sed).
sed_inplace() { local file="${@: -1}"; sed -i.bak "$@" && rm -f "$file.bak"; }

source_root=${1:?repository root is required}
temp_dir=$(mktemp -d)
trap 'rm -rf "${temp_dir}"' EXIT
base="${temp_dir}/base"

mkdir -p "${base}/benchmark/report" "${base}/tools/codegen/app" "${base}/examples"
cp "${source_root}/README.md" "${source_root}/CONTRIBUTING.md" \
    "${source_root}/AGENTS.md" \
    "${source_root}/LICENSE" "${base}/"
cp -a "${source_root}/docs" "${source_root}/src" "${source_root}/scripts" \
    "${source_root}/.github" "${source_root}/include" "${base}/"
cp -a "${source_root}/examples/doc" "${base}/examples/"
cp "${source_root}/benchmark/README.md" "${base}/benchmark/"
cp "${source_root}/benchmark/certified_reductions.md" "${base}/benchmark/"
cp -a "${source_root}/benchmark/reference" "${base}/benchmark/"
cp -a "${source_root}/benchmark/report/data" "${base}/benchmark/report/"
cp "${source_root}/tools/codegen/checkout_fortsym.sh" "${base}/tools/codegen/"
cp "${source_root}/tools/codegen/"*.lock "${base}/tools/codegen/"
cp "${source_root}/tools/codegen/app/"*.f90 "${base}/tools/codegen/app/"

# Mutations below apply only to disposable copies, including immutable sources.
chmod -R u+w "${base}"

checker="${base}/scripts/check_documentation.sh"
"${checker}" "${base}"

expect_failure() {
    local name=$1
    local case_root=$2
    if "${case_root}/scripts/check_documentation.sh" "${case_root}" \
            >/dev/null 2>&1; then
        echo "documentation checker accepted ${name}" >&2
        exit 1
    fi
}

case_root="${temp_dir}/broken-link"
cp -a "${base}" "${case_root}"
printf '\n[missing](absent.md)\n' >> "${case_root}/README.md"
expect_failure "a broken link" "${case_root}"

case_root="${temp_dir}/broken-page-link"
cp -a "${base}" "${case_root}"
printf '\n[missing](absent.html)\n' >> "${case_root}/docs/site/user/index.md"
expect_failure "a broken page link" "${case_root}"

case_root="${temp_dir}/legacy-term"
cp -a "${base}" "${case_root}"
printf '\nanalytic_rule\n' >> "${case_root}/docs/design/ad.md"
expect_failure "legacy derivative terminology" "${case_root}"

case_root="${temp_dir}/hard-coded-revision"
cp -a "${base}" "${case_root}"
printf '\n0123456789abcdef0123456789abcdef01234567\n' \
    >> "${case_root}/docs/design/ad.md"
expect_failure "a hard-coded dependency revision" "${case_root}"

case_root="${temp_dir}/stale-claim"
cp -a "${base}" "${case_root}"
printf '\nNo derivative code ships now.\n' >> "${case_root}/docs/site/user/modules.md"
expect_failure "a stale future-tense claim" "${case_root}"

case_root="${temp_dir}/readme-example"
cp -a "${base}" "${case_root}"
sed_inplace 's/0.5_dp/0.25_dp/' "${case_root}/examples/doc/quickstart.f90"
expect_failure "a README example that differs from its program" "${case_root}"

case_root="${temp_dir}/committed-figure"
cp -a "${base}" "${case_root}"
printf 'png' > "${case_root}/docs/site/user/figure.png"
expect_failure "a committed figure" "${case_root}"

case_root="${temp_dir}/report-count"
cp -a "${base}" "${case_root}"
sed_inplace 's/contains [0-9][0-9]* derivative/contains 0 derivative/' \
    "${case_root}/docs/design/differentiation_report.md"
expect_failure "stale aggregate benchmark statistics" "${case_root}"

case_root="${temp_dir}/report-ratio"
cp -a "${base}" "${case_root}"
sed_inplace 's/Its median is [0-9.]*/Its median is 9.999/' \
    "${case_root}/docs/design/differentiation_report.md"
expect_failure "a stale median ratio" "${case_root}"

case_root="${temp_dir}/generator-lock"
cp -a "${base}" "${case_root}"
sed_inplace 's/Generator revision: fortsym@[0-9a-f]*/Generator revision: fortsym@0000000000000000000000000000000000000000/' \
    "${case_root}/src/generated/fortnum_dawson_outer_kernel.f90"
expect_failure "a generated revision mismatch" "${case_root}"

case_root="${temp_dir}/cost-block"
cp -a "${base}" "${case_root}"
sed_inplace 's/"n_emit"/"n_other"/' \
    "${case_root}/src/generated/fortnum_dawson_outer_kernel.f90"
expect_failure "a cost block without n_emit" "${case_root}"
