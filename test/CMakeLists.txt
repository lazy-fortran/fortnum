# fortnum test suite. Each test is one self-contained block: build an
# executable, link fortnum, register with add_test. Downstream agents append
# one block per new test below.

# Tests whose oracle or subject needs binary128 (real128). NVHPC's nvfortran has
# no quad precision (FORTNUM_HAVE_REAL128, top-level CMakeLists.txt); there they
# are excluded from the build and reported by CTest as Disabled, not dropped.
function(fortnum_require_real128)
    if(FORTNUM_HAVE_REAL128)
        return()
    endif()
    foreach(spec IN LISTS ARGN)
        string(REPLACE ":" ";" pair "${spec}")
        list(GET pair 0 target)
        list(LENGTH pair npair)
        set(test_name "")
        if(npair GREATER 1)
            list(GET pair 1 test_name)
        endif()
        set_target_properties(${target} PROPERTIES EXCLUDE_FROM_ALL TRUE)
        if(test_name)
            set_tests_properties(${test_name} PROPERTIES DISABLED TRUE)
        endif()
    endforeach()
endfunction()

add_executable(test_fortnum_verified_quadrature
    verified/test_fortnum_verified_quadrature.f90)
target_link_libraries(test_fortnum_verified_quadrature PRIVATE fortnum)
add_test(NAME fortnum_verified_quadrature COMMAND test_fortnum_verified_quadrature)

add_executable(bench_verified_midpoint
    "${PROJECT_SOURCE_DIR}/benchmark/bench_verified_midpoint.f90")
target_link_libraries(bench_verified_midpoint PRIVATE fortnum)

# OpenMP is required only by the M5 concurrency tests (thread-safety checks).
# WebAssembly has no OpenMP runtime and runs on one thread; there the tests
# link the serial runtime functions of tools/wasm/omp_serial.c.
if(CMAKE_SYSTEM_NAME STREQUAL "Emscripten")
    add_library(fortnum_omp_serial STATIC
        "${PROJECT_SOURCE_DIR}/tools/wasm/omp_serial.c")
    add_library(OpenMP::OpenMP_Fortran ALIAS fortnum_omp_serial)
else()
    find_package(OpenMP REQUIRED COMPONENTS Fortran)
endif()

add_test(
    NAME gpu_backend_configure
    COMMAND "${CMAKE_COMMAND}"
        "-DFORTNUM_SOURCE_DIR=${PROJECT_SOURCE_DIR}"
        "-DTEST_BINARY_ROOT=${PROJECT_BINARY_DIR}/gpu-backend-configure"
        "-DTEST_Fortran_COMPILER=${CMAKE_Fortran_COMPILER}"
        "-DTEST_C_COMPILER=${CMAKE_C_COMPILER}"
        "-DTEST_Fortran_COMPILER_ID=${CMAKE_Fortran_COMPILER_ID}"
        "-DTEST_Fortran_COMPILER_VERSION=${CMAKE_Fortran_COMPILER_VERSION}"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/test_gpu_backend_configure.cmake")

add_test(
    NAME gpu_backend_host_only_cxx_link
    COMMAND "${CMAKE_COMMAND}"
        "-DFORTNUM_SOURCE_DIR=${PROJECT_SOURCE_DIR}"
        "-DTEST_BINARY_ROOT=${PROJECT_BINARY_DIR}/gpu-backend-configure"
        "-DTEST_Fortran_COMPILER=${CMAKE_Fortran_COMPILER}"
        "-DTEST_C_COMPILER=${CMAKE_C_COMPILER}"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/test_host_only_cxx_link.cmake")

add_test(
    NAME derivative_kernel_inventory
    COMMAND "${CMAKE_CURRENT_SOURCE_DIR}/ad/check_derivative_kernel_inventory.sh"
        "${PROJECT_SOURCE_DIR}")

add_test(
    NAME documentation_current
    COMMAND "${CMAKE_CURRENT_SOURCE_DIR}/check_documentation.sh"
        "${PROJECT_SOURCE_DIR}")

add_test(
    NAME contracted_codegen
    COMMAND "${CMAKE_CURRENT_SOURCE_DIR}/check_contracted_codegen.sh"
        "${PROJECT_SOURCE_DIR}")

add_test(
    NAME machine_count_oracle
    COMMAND "${CMAKE_CURRENT_SOURCE_DIR}/test_machine_count.sh"
        "${PROJECT_SOURCE_DIR}")

add_executable(
    test_gpu_batch_wrappers
    "${PROJECT_SOURCE_DIR}/benchmark/gpu/fortnum_gpu_batch_wrappers.f90"
    "${PROJECT_SOURCE_DIR}/benchmark/gpu/test_gpu_batch_wrappers.f90")
target_link_libraries(test_gpu_batch_wrappers PRIVATE fortnum)
add_test(NAME gpu_batch_wrappers COMMAND test_gpu_batch_wrappers)

# Metal device test: reported as skipped (exit 77) without a Metal device or
# with FORTNUM_METAL=OFF.
add_library(fortnum_metal_marker_rhs OBJECT
    "${PROJECT_SOURCE_DIR}/benchmark/gpu/fortnum_metal_marker_rhs.f90")
target_link_libraries(fortnum_metal_marker_rhs PUBLIC fortnum OpenMP::OpenMP_Fortran)
add_executable(test_metal_marker_rhs
    "${PROJECT_SOURCE_DIR}/benchmark/gpu/test_metal_marker_rhs.f90")
target_link_libraries(test_metal_marker_rhs PRIVATE fortnum_metal_marker_rhs)
add_test(NAME metal_marker_rhs COMMAND test_metal_marker_rhs)
set_tests_properties(metal_marker_rhs PROPERTIES SKIP_RETURN_CODE 77)
add_executable(bench_metal_marker_rhs
    "${PROJECT_SOURCE_DIR}/benchmark/gpu/bench_metal_marker_rhs.f90")
target_link_libraries(bench_metal_marker_rhs PRIVATE fortnum_metal_marker_rhs)

add_executable(test_fortnum_smoke test_fortnum_smoke.f90)
target_link_libraries(test_fortnum_smoke PRIVATE fortnum)
add_test(NAME fortnum_smoke COMMAND test_fortnum_smoke)

add_executable(test_fortnum_kinds test_fortnum_kinds.f90)
target_link_libraries(test_fortnum_kinds PRIVATE fortnum)
add_test(NAME fortnum_kinds COMMAND test_fortnum_kinds)

add_executable(test_fortnum_status test_fortnum_status.f90)
target_link_libraries(test_fortnum_status PRIVATE fortnum)
add_test(NAME fortnum_status COMMAND test_fortnum_status)

# Oracle harness self-test. The seeded reference table lives in the source
# tree (regenerated by test/oracle/gen_oracle.py); pass its absolute path so
# the test is independent of the ctest working directory.
add_executable(test_oracle_selftest oracle/test_oracle_selftest.f90)
target_link_libraries(test_oracle_selftest PRIVATE fortnum)
add_test(NAME oracle_selftest
    COMMAND test_oracle_selftest
        ${CMAKE_CURRENT_SOURCE_DIR}/oracle/data/gamma.csv)

# --- M1 special functions ---
add_executable(test_fortnum_special_bessel special/test_fortnum_special_bessel.f90)
target_link_libraries(test_fortnum_special_bessel PRIVATE fortnum)
add_test(NAME fortnum_special_bessel COMMAND test_fortnum_special_bessel)

add_executable(test_fortnum_special_bessel_oracle oracle/test_fortnum_special_bessel_oracle.f90)
target_link_libraries(test_fortnum_special_bessel_oracle PRIVATE fortnum)
add_test(NAME fortnum_special_bessel_oracle
    COMMAND test_fortnum_special_bessel_oracle
        ${CMAKE_CURRENT_SOURCE_DIR}/oracle/data/bessel.csv)

add_executable(test_fortnum_special_dawson special/test_fortnum_special_dawson.f90)
target_link_libraries(test_fortnum_special_dawson PRIVATE fortnum)
add_test(NAME fortnum_special_dawson COMMAND test_fortnum_special_dawson)

add_executable(test_fortnum_special_dawson_oracle oracle/test_fortnum_special_dawson_oracle.f90)
target_link_libraries(test_fortnum_special_dawson_oracle PRIVATE fortnum)
add_test(NAME fortnum_special_dawson_oracle
    COMMAND test_fortnum_special_dawson_oracle
        ${CMAKE_CURRENT_SOURCE_DIR}/oracle/data/dawson.csv)

add_executable(test_fortnum_special_complex_bessel special/test_fortnum_special_complex_bessel.f90)
target_link_libraries(test_fortnum_special_complex_bessel PRIVATE fortnum)
add_test(NAME fortnum_special_complex_bessel COMMAND test_fortnum_special_complex_bessel)

add_executable(test_fortnum_special_complex_bessel_oracle oracle/test_fortnum_special_complex_bessel_oracle.f90)
target_link_libraries(test_fortnum_special_complex_bessel_oracle PRIVATE fortnum)
add_test(NAME fortnum_special_complex_bessel_oracle
    COMMAND test_fortnum_special_complex_bessel_oracle
        ${CMAKE_CURRENT_SOURCE_DIR}/oracle/data/complex_bessel.csv)

add_executable(test_fortnum_complex_bessel_halfplane special/test_fortnum_complex_bessel_halfplane.f90)
target_link_libraries(test_fortnum_complex_bessel_halfplane PRIVATE fortnum)
add_test(NAME fortnum_complex_bessel_halfplane
    COMMAND test_fortnum_complex_bessel_halfplane
        ${CMAKE_CURRENT_SOURCE_DIR}/oracle/data/complex_bessel_halfplane.csv)

add_executable(test_fortnum_special_erf_cbind_oracle oracle/test_fortnum_special_erf_cbind_oracle.f90)
target_link_libraries(test_fortnum_special_erf_cbind_oracle PRIVATE fortnum)
add_test(NAME fortnum_special_erf_cbind_oracle
    COMMAND test_fortnum_special_erf_cbind_oracle
        ${CMAKE_CURRENT_SOURCE_DIR}/oracle/data/erf.csv
        ${CMAKE_CURRENT_SOURCE_DIR}/oracle/data/erfc.csv)

add_executable(test_fortnum_special_hyperg_oracle oracle/test_fortnum_special_hyperg_oracle.f90)
target_link_libraries(test_fortnum_special_hyperg_oracle PRIVATE fortnum)
add_test(NAME special_hyperg_oracle
    COMMAND test_fortnum_special_hyperg_oracle
        ${CMAKE_CURRENT_SOURCE_DIR}/oracle/data/hyperg_1f1.csv)

add_executable(test_fortnum_hyperg_1f1m special/test_fortnum_hyperg_1f1m.f90)
target_link_libraries(test_fortnum_hyperg_1f1m PRIVATE fortnum)
add_test(NAME special_hyperg_1f1m COMMAND test_fortnum_hyperg_1f1m)

add_executable(test_fortnum_special_gamma special/test_fortnum_special_gamma.f90)
target_link_libraries(test_fortnum_special_gamma PRIVATE fortnum)
add_test(NAME fortnum_special_gamma COMMAND test_fortnum_special_gamma)

add_executable(test_fortnum_special_legendre special/test_fortnum_special_legendre.f90)
target_link_libraries(test_fortnum_special_legendre PRIVATE fortnum)
add_test(NAME fortnum_special_legendre COMMAND test_fortnum_special_legendre)

add_executable(test_fortnum_special_legendre_q_large_degree
    special/test_fortnum_special_legendre_q_large_degree.f90)
target_link_libraries(test_fortnum_special_legendre_q_large_degree PRIVATE fortnum)
add_test(NAME fortnum_special_legendre_q_large_degree
    COMMAND test_fortnum_special_legendre_q_large_degree)

add_executable(test_fortnum_special_digamma_complex
    special/test_fortnum_special_digamma_complex.f90)
target_link_libraries(test_fortnum_special_digamma_complex PRIVATE fortnum)
add_test(NAME fortnum_special_digamma_complex
    COMMAND test_fortnum_special_digamma_complex)

add_executable(test_fortnum_special_faddeeva
    special/test_fortnum_special_faddeeva.f90)
target_link_libraries(test_fortnum_special_faddeeva PRIVATE fortnum)
add_test(NAME fortnum_special_faddeeva
    COMMAND test_fortnum_special_faddeeva)

add_executable(test_fortnum_special_riccati_bessel
    special/test_fortnum_special_riccati_bessel.f90)
target_link_libraries(test_fortnum_special_riccati_bessel PRIVATE fortnum)
add_test(NAME fortnum_special_riccati_bessel
    COMMAND test_fortnum_special_riccati_bessel)

add_executable(test_fortnum_special_legendre_normalized
    special/test_fortnum_special_legendre_normalized.f90)
target_link_libraries(test_fortnum_special_legendre_normalized PRIVATE fortnum)
add_test(NAME fortnum_special_legendre_normalized
    COMMAND test_fortnum_special_legendre_normalized)

add_executable(test_fortnum_special_second_derivatives
    special/test_fortnum_special_second_derivatives.f90)
target_link_libraries(test_fortnum_special_second_derivatives PRIVATE fortnum)
add_test(NAME fortnum_special_second_derivatives
    COMMAND test_fortnum_special_second_derivatives)

add_executable(test_fortnum_special_jacobi special/test_fortnum_special_jacobi.f90)
target_link_libraries(test_fortnum_special_jacobi PRIVATE fortnum)
add_test(NAME fortnum_special_jacobi COMMAND test_fortnum_special_jacobi)

add_executable(test_fortnum_special_spherical special/test_fortnum_special_spherical.f90)
target_link_libraries(test_fortnum_special_spherical PRIVATE fortnum)
add_test(NAME fortnum_special_spherical COMMAND test_fortnum_special_spherical)

add_executable(test_fortnum_special_toroidal special/test_fortnum_special_toroidal.f90)
target_link_libraries(test_fortnum_special_toroidal PRIVATE fortnum)
add_test(NAME fortnum_special_toroidal COMMAND test_fortnum_special_toroidal)

add_executable(test_fortnum_special_toroidal_sequence special/test_fortnum_special_toroidal_sequence.f90)
target_link_libraries(test_fortnum_special_toroidal_sequence PRIVATE fortnum)
add_test(NAME fortnum_special_toroidal_sequence COMMAND test_fortnum_special_toroidal_sequence)
add_executable(test_fortnum_special_toroidal_split_derivatives special/test_fortnum_special_toroidal_split_derivatives.f90)
target_link_libraries(test_fortnum_special_toroidal_split_derivatives PRIVATE fortnum)
add_test(NAME fortnum_special_toroidal_split_derivatives COMMAND test_fortnum_special_toroidal_split_derivatives)
add_executable(test_fortnum_special_toroidal_split_jet special/test_fortnum_special_toroidal_split_jet.f90)
target_link_libraries(test_fortnum_special_toroidal_split_jet PRIVATE fortnum)
add_test(NAME fortnum_special_toroidal_split_jet COMMAND test_fortnum_special_toroidal_split_jet)

add_executable(test_fortnum_special_elliptic special/test_fortnum_special_elliptic.f90)
target_link_libraries(test_fortnum_special_elliptic PRIVATE fortnum)
add_test(NAME fortnum_special_elliptic COMMAND test_fortnum_special_elliptic)

add_executable(test_fortnum_special_gamma_oracle oracle/test_fortnum_special_gamma_oracle.f90)
target_link_libraries(test_fortnum_special_gamma_oracle PRIVATE fortnum)
add_test(NAME fortnum_special_gamma_oracle
    COMMAND test_fortnum_special_gamma_oracle
        ${CMAKE_CURRENT_SOURCE_DIR}/oracle/data/lower_incomplete_gamma.csv)

add_executable(test_fortnum_special_reexport special/test_fortnum_special_reexport.f90)
target_link_libraries(test_fortnum_special_reexport PRIVATE fortnum)
add_test(NAME fortnum_special_reexport COMMAND test_fortnum_special_reexport)

# --- M1 quadrature ---
add_executable(test_fortnum_integrate_gk quadrature/test_fortnum_integrate_gk.f90)
target_link_libraries(test_fortnum_integrate_gk PRIVATE fortnum)
add_test(NAME fortnum_integrate_gk COMMAND test_fortnum_integrate_gk)

add_executable(test_fortnum_integrate_gk_oracle oracle/test_fortnum_integrate_gk_oracle.f90)
target_link_libraries(test_fortnum_integrate_gk_oracle PRIVATE fortnum)
add_test(NAME fortnum_integrate_gk_oracle
    COMMAND test_fortnum_integrate_gk_oracle
        ${CMAKE_CURRENT_SOURCE_DIR}/oracle/data/integrate_gk.csv)

add_executable(test_fortnum_quadrature quadrature/test_fortnum_quadrature.f90)
target_link_libraries(test_fortnum_quadrature PRIVATE fortnum)
add_test(NAME fortnum_quadrature COMMAND test_fortnum_quadrature)

add_executable(test_fortnum_gauss_lobatto quadrature/test_fortnum_gauss_lobatto.f90)
target_link_libraries(test_fortnum_gauss_lobatto PRIVATE fortnum)
add_test(NAME fortnum_gauss_lobatto COMMAND test_fortnum_gauss_lobatto)

add_executable(test_fortnum_quadrature_oracle oracle/test_fortnum_quadrature_oracle.f90)
target_link_libraries(test_fortnum_quadrature_oracle PRIVATE fortnum)
add_test(NAME fortnum_quadrature_oracle
    COMMAND test_fortnum_quadrature_oracle
        ${CMAKE_CURRENT_SOURCE_DIR}/oracle/data/gauss_legendre.csv)

add_executable(test_fortnum_gauss_hermite oracle/test_fortnum_gauss_hermite.f90)
target_link_libraries(test_fortnum_gauss_hermite PRIVATE fortnum)
add_test(NAME fortnum_gauss_hermite COMMAND test_fortnum_gauss_hermite)
add_executable(test_fortnum_gen_laguerre_oracle oracle/test_fortnum_gen_laguerre_oracle.f90)
target_link_libraries(test_fortnum_gen_laguerre_oracle PRIVATE fortnum)
add_test(NAME fortnum_gen_laguerre_oracle
    COMMAND test_fortnum_gen_laguerre_oracle
        ${CMAKE_CURRENT_SOURCE_DIR}/oracle/data/gauss_gen_laguerre.csv)

# --- M1 fft ---
add_executable(test_fortnum_fft fft/test_fortnum_fft.f90)
target_link_libraries(test_fortnum_fft PRIVATE fortnum)
add_test(NAME fortnum_fft COMMAND test_fortnum_fft)

add_executable(test_fortnum_fourier fft/test_fortnum_fourier.f90)
target_link_libraries(test_fortnum_fourier PRIVATE fortnum)
add_test(NAME fortnum_fourier COMMAND test_fortnum_fourier)

add_executable(test_fortnum_fft_oracle oracle/test_fortnum_fft_oracle.f90)
target_link_libraries(test_fortnum_fft_oracle PRIVATE fortnum)
add_test(NAME fortnum_fft_oracle
    COMMAND test_fortnum_fft_oracle
        ${CMAKE_CURRENT_SOURCE_DIR}/oracle/data/fft_c2c.csv)

# --- M2 ode ---
add_executable(test_fortnum_ode_cash_karp ode/test_fortnum_ode_cash_karp.f90)
target_link_libraries(test_fortnum_ode_cash_karp PRIVATE fortnum)
add_test(NAME fortnum_ode_cash_karp COMMAND test_fortnum_ode_cash_karp)

add_executable(test_fortnum_ode_context_writes ode/test_fortnum_ode_context_writes.f90)
target_link_libraries(test_fortnum_ode_context_writes PRIVATE fortnum)
add_test(NAME fortnum_ode_context_writes COMMAND test_fortnum_ode_context_writes)

add_executable(test_fortnum_ode_rk54_device ode/test_fortnum_ode_rk54_device.f90)
target_link_libraries(test_fortnum_ode_rk54_device PRIVATE fortnum)
add_test(NAME fortnum_ode_rk54_device COMMAND test_fortnum_ode_rk54_device)

add_executable(test_fortnum_ode_events ode/test_fortnum_ode_events.f90)
target_link_libraries(test_fortnum_ode_events PRIVATE fortnum)
add_test(NAME fortnum_ode_events COMMAND test_fortnum_ode_events)

add_executable(test_fortnum_ode_wrapper ode/test_fortnum_ode_wrapper.f90)
target_link_libraries(test_fortnum_ode_wrapper PRIVATE fortnum)
add_test(NAME fortnum_ode_wrapper COMMAND test_fortnum_ode_wrapper)

add_executable(test_fortnum_ode_oracle oracle/test_fortnum_ode_oracle.f90)
target_link_libraries(test_fortnum_ode_oracle PRIVATE fortnum)
add_test(NAME fortnum_ode_oracle
    COMMAND test_fortnum_ode_oracle
        ${CMAKE_CURRENT_SOURCE_DIR}/oracle/data)

add_executable(test_fortnum_ode_dop853 ode/test_fortnum_ode_dop853.f90)
target_link_libraries(test_fortnum_ode_dop853 PRIVATE fortnum)
add_test(NAME fortnum_ode_dop853 COMMAND test_fortnum_ode_dop853)

add_executable(test_fortnum_ode_tdrk ode/test_fortnum_ode_tdrk.f90)
target_link_libraries(test_fortnum_ode_tdrk PRIVATE fortnum)
add_test(NAME fortnum_ode_tdrk COMMAND test_fortnum_ode_tdrk)
add_executable(test_fortnum_ode_rkc ode/test_fortnum_ode_rkc.f90)
target_link_libraries(test_fortnum_ode_rkc PRIVATE fortnum)
add_test(NAME fortnum_ode_rkc COMMAND test_fortnum_ode_rkc)

add_executable(test_fortnum_ode_extrapolation ode/test_fortnum_ode_extrapolation.f90)
target_link_libraries(test_fortnum_ode_extrapolation PRIVATE fortnum)
add_test(NAME fortnum_ode_extrapolation COMMAND test_fortnum_ode_extrapolation)

add_executable(test_fortnum_ode_gauss_radau ode/test_fortnum_ode_gauss_radau.f90)
target_link_libraries(test_fortnum_ode_gauss_radau PRIVATE fortnum)
add_test(NAME fortnum_ode_gauss_radau COMMAND test_fortnum_ode_gauss_radau)

add_executable(test_fortnum_ode_rk8pd ode/test_fortnum_ode_rk8pd.f90)
target_link_libraries(test_fortnum_ode_rk8pd PRIVATE fortnum)
add_test(NAME fortnum_ode_rk8pd COMMAND test_fortnum_ode_rk8pd)

add_executable(test_fortnum_ode_vode ode/test_fortnum_ode_vode.f90)
target_link_libraries(test_fortnum_ode_vode PRIVATE fortnum)
add_test(NAME fortnum_ode_vode COMMAND test_fortnum_ode_vode)

add_executable(test_fortnum_ode_bdf ode/test_fortnum_ode_bdf.f90)
target_link_libraries(test_fortnum_ode_bdf PRIVATE fortnum)
add_test(NAME fortnum_ode_bdf COMMAND test_fortnum_ode_bdf)

add_executable(test_fortnum_ode_ddeabm ode/test_fortnum_ode_ddeabm.f90)
target_link_libraries(test_fortnum_ode_ddeabm PRIVATE fortnum)
add_test(NAME fortnum_ode_ddeabm COMMAND test_fortnum_ode_ddeabm)

add_executable(test_fortnum_dop853_oracle oracle/test_fortnum_dop853_oracle.f90)
target_link_libraries(test_fortnum_dop853_oracle PRIVATE fortnum)
add_test(NAME fortnum_dop853_oracle
    COMMAND test_fortnum_dop853_oracle
        ${CMAKE_CURRENT_SOURCE_DIR}/oracle/data)

# Spec-derived order-condition check on the generated DOP853 tableau: the
# generated coefficients must satisfy the Butcher order conditions up to
# order 8 and the stage/weight consistency identities.
add_executable(test_fortnum_dop853_order_conditions
    ode/test_fortnum_dop853_order_conditions.f90)
target_link_libraries(test_fortnum_dop853_order_conditions PRIVATE fortnum)
add_test(NAME fortnum_dop853_order_conditions
    COMMAND test_fortnum_dop853_order_conditions)

# --- M3 roots ---
add_executable(test_fortnum_roots roots/test_fortnum_roots.f90)
target_link_libraries(test_fortnum_roots PRIVATE fortnum)
add_test(NAME fortnum_roots COMMAND test_fortnum_roots)

add_executable(test_fortnum_roots_oracle oracle/test_fortnum_roots_oracle.f90)
target_link_libraries(test_fortnum_roots_oracle PRIVATE fortnum)
add_test(NAME fortnum_roots_oracle
    COMMAND test_fortnum_roots_oracle
        ${CMAKE_CURRENT_SOURCE_DIR}/oracle/data/roots.csv)

add_executable(test_fortnum_roots_brent roots/test_fortnum_roots_brent.f90)
target_link_libraries(test_fortnum_roots_brent PRIVATE fortnum)
add_test(NAME fortnum_roots_brent COMMAND test_fortnum_roots_brent)

add_executable(test_fortnum_roots_brent_oracle oracle/test_fortnum_roots_brent_oracle.f90)
target_link_libraries(test_fortnum_roots_brent_oracle PRIVATE fortnum)
add_test(NAME fortnum_roots_brent_oracle
    COMMAND test_fortnum_roots_brent_oracle
        ${CMAKE_CURRENT_SOURCE_DIR}/oracle/data/roots_brent.csv)

add_executable(test_fortnum_multiroot_oracle oracle/test_fortnum_multiroot_oracle.f90)
target_link_libraries(test_fortnum_multiroot_oracle PRIVATE fortnum)
add_test(NAME fortnum_multiroot_oracle
    COMMAND test_fortnum_multiroot_oracle
        ${CMAKE_CURRENT_SOURCE_DIR}/oracle/data/multiroot.csv
        ${CMAKE_CURRENT_SOURCE_DIR}/oracle/data/deriv_central.csv
        ${CMAKE_CURRENT_SOURCE_DIR}/oracle/data/argsort.csv)

add_executable(test_fortnum_complex_roots_oracle oracle/test_fortnum_complex_roots_oracle.f90)
target_link_libraries(test_fortnum_complex_roots_oracle PRIVATE fortnum)
add_test(NAME fortnum_complex_roots_oracle
    COMMAND test_fortnum_complex_roots_oracle
        ${CMAKE_CURRENT_SOURCE_DIR}/oracle/data/complex_roots.csv)

add_executable(test_fortnum_roots_multiplicity roots/test_fortnum_roots_multiplicity.f90)
target_link_libraries(test_fortnum_roots_multiplicity PRIVATE fortnum)
add_test(NAME fortnum_roots_multiplicity COMMAND test_fortnum_roots_multiplicity)

# A returned region root must be a real zero of f (|f| <= 1e-10), never a
# midpoint estimate of an unresolved near-double accepted on the step/iteration
# guard alone.
add_executable(test_fortnum_region_roots_converge roots/test_fortnum_region_roots_converge.f90)
target_link_libraries(test_fortnum_region_roots_converge PRIVATE fortnum)
add_test(NAME fortnum_region_roots_converge COMMAND test_fortnum_region_roots_converge)
add_executable(test_fortnum_region_roots_noisy roots/test_fortnum_region_roots_noisy.f90)
target_link_libraries(test_fortnum_region_roots_noisy PRIVATE fortnum)
add_test(NAME fortnum_region_roots_noisy COMMAND test_fortnum_region_roots_noisy)

# Generated residual/JVP/VJP/Jacobian kernels must equal the hand-written
# analytic derivatives of the symbolic residual (the synthesis equivalence
# proof for the root residual slice).
# The generated root-residual kernels are already part of the fortnum library
# (see src/CMakeLists.txt), so the test only needs to use their modules.
add_executable(test_fortnum_generated_residual_equivalence
    roots/test_fortnum_generated_residual_equivalence.f90)
target_link_libraries(test_fortnum_generated_residual_equivalence PRIVATE fortnum)
add_test(NAME fortnum_generated_residual_equivalence
    COMMAND test_fortnum_generated_residual_equivalence)

# reverse-communication device-style multiroot stepper (matches host hybrid)
add_executable(test_fortnum_multiroot_rc roots/test_fortnum_multiroot_rc.f90)
target_link_libraries(test_fortnum_multiroot_rc PRIVATE fortnum)
add_test(NAME fortnum_multiroot_rc COMMAND test_fortnum_multiroot_rc)

# multiroot_hybrids against MINPACK hybrd1 evaluation counts
add_executable(test_fortnum_multiroot_hybrids_minpack roots/test_fortnum_multiroot_hybrids_minpack.f90)
target_link_libraries(test_fortnum_multiroot_hybrids_minpack PRIVATE fortnum)
add_test(NAME fortnum_multiroot_hybrids_minpack COMMAND test_fortnum_multiroot_hybrids_minpack)

# multiroot_hybrids warm start from the previous solve's Jacobian
add_executable(test_fortnum_multiroot_hybrids_warm roots/test_fortnum_multiroot_hybrids_warm.f90)
target_link_libraries(test_fortnum_multiroot_hybrids_warm PRIVATE fortnum)
add_test(NAME fortnum_multiroot_hybrids_warm COMMAND test_fortnum_multiroot_hybrids_warm)

# multiroot_hybrids convergence on the step size (step_tol)
add_executable(test_fortnum_multiroot_hybrids_step_tol roots/test_fortnum_multiroot_hybrids_step_tol.f90)
target_link_libraries(test_fortnum_multiroot_hybrids_step_tol PRIVATE fortnum)
add_test(NAME fortnum_multiroot_hybrids_step_tol COMMAND test_fortnum_multiroot_hybrids_step_tol)

# polynomial homotopy continuation: closed-form roots, Bezout and Vieta counts,
# an ill-scaled target, and identical results on 1 and 4 threads
add_executable(test_fortnum_homotopy roots/test_fortnum_homotopy.f90)
target_link_libraries(test_fortnum_homotopy PRIVATE fortnum OpenMP::OpenMP_Fortran)
add_test(NAME fortnum_homotopy COMMAND test_fortnum_homotopy)

# Matrix-free Newton-Krylov on a semilinear boundary value problem with a
# prescribed root: convergence, quadratic rate and status codes.
add_executable(test_fortnum_newton_krylov roots/test_fortnum_newton_krylov.f90)
target_link_libraries(test_fortnum_newton_krylov PRIVATE fortnum)
add_test(NAME fortnum_newton_krylov COMMAND test_fortnum_newton_krylov)

# --- small dense linalg (host + !$acc routine seq) ---
add_executable(test_fortnum_linalg linalg/test_fortnum_linalg.f90)
target_link_libraries(test_fortnum_linalg PRIVATE fortnum)
add_test(NAME fortnum_linalg COMMAND test_fortnum_linalg)

add_executable(test_fortnum_cholesky test_cholesky.f90)
target_link_libraries(test_fortnum_cholesky PRIVATE fortnum)
add_test(NAME fortnum_cholesky COMMAND test_fortnum_cholesky)

add_executable(test_fortnum_krylov linalg/test_fortnum_krylov.f90)
target_link_libraries(test_fortnum_krylov PRIVATE fortnum)
add_test(NAME fortnum_krylov COMMAND test_fortnum_krylov)

# Resolvent norms and pseudospectrum certificates against a dense SVD oracle.
add_executable(test_fortnum_pseudospectra linalg/test_fortnum_pseudospectra.f90)
target_link_libraries(test_fortnum_pseudospectra PRIVATE fortnum)
add_test(NAME fortnum_pseudospectra COMMAND test_fortnum_pseudospectra)
add_executable(test_fortnum_krylov_operator linalg/test_fortnum_krylov_operator.f90)
target_link_libraries(test_fortnum_krylov_operator PRIVATE fortnum)
add_test(NAME fortnum_krylov_operator COMMAND test_fortnum_krylov_operator)
add_executable(test_fortnum_minres linalg/test_fortnum_minres.f90)
target_link_libraries(test_fortnum_minres PRIVATE fortnum)
add_test(NAME fortnum_minres COMMAND test_fortnum_minres)
add_executable(test_fortnum_fgmres linalg/test_fortnum_fgmres.f90)
target_link_libraries(test_fortnum_fgmres PRIVATE fortnum)
add_test(NAME fortnum_fgmres COMMAND test_fortnum_fgmres)

add_executable(test_fortnum_parallel_vector linalg/test_fortnum_parallel_vector.f90)
target_link_libraries(test_fortnum_parallel_vector PRIVATE fortnum)
add_test(NAME fortnum_parallel_vector COMMAND test_fortnum_parallel_vector)

add_executable(test_fortnum_bvls linalg/test_fortnum_bvls.f90)
target_link_libraries(test_fortnum_bvls PRIVATE fortnum)
add_test(NAME fortnum_bvls COMMAND test_fortnum_bvls)

add_executable(test_fortnum_symmetric_eigen linalg/test_fortnum_symmetric_eigen.f90)
target_link_libraries(test_fortnum_symmetric_eigen PRIVATE fortnum)
add_test(NAME fortnum_symmetric_eigen COMMAND test_fortnum_symmetric_eigen)

add_executable(test_fortnum_tensor_product linalg/test_fortnum_tensor_product.f90)
target_link_libraries(test_fortnum_tensor_product PRIVATE fortnum)
add_test(NAME fortnum_tensor_product COMMAND test_fortnum_tensor_product)

add_executable(test_fortnum_tensor_product_device linalg/test_fortnum_tensor_product_device.f90)
target_link_libraries(test_fortnum_tensor_product_device PRIVATE fortnum)
add_test(NAME fortnum_tensor_product_device COMMAND test_fortnum_tensor_product_device)

add_executable(test_fortnum_toeplitz linalg/test_fortnum_toeplitz.f90)
target_link_libraries(test_fortnum_toeplitz PRIVATE fortnum)
add_test(NAME fortnum_toeplitz COMMAND test_fortnum_toeplitz)

# --- M3 interp ---
add_executable(test_fortnum_polynomial interp/test_fortnum_polynomial.f90)
target_link_libraries(test_fortnum_polynomial PRIVATE fortnum)
add_test(NAME fortnum_polynomial COMMAND test_fortnum_polynomial)

add_executable(test_fortnum_cubic_spline interp/test_fortnum_cubic_spline.f90)
target_link_libraries(test_fortnum_cubic_spline PRIVATE fortnum)
add_test(NAME fortnum_cubic_spline COMMAND test_fortnum_cubic_spline)

add_executable(test_fortnum_periodize interp/test_fortnum_periodize.f90)
target_link_libraries(test_fortnum_periodize PRIVATE fortnum)
add_test(NAME fortnum_periodize COMMAND test_fortnum_periodize)

add_executable(test_fortnum_interp interp/test_fortnum_interp.f90)
target_link_libraries(test_fortnum_interp PRIVATE fortnum)
add_test(NAME fortnum_interp COMMAND test_fortnum_interp)

add_executable(test_fortnum_bspline_oracle oracle/test_fortnum_bspline_oracle.f90)
target_link_libraries(test_fortnum_bspline_oracle PRIVATE fortnum)
add_test(NAME fortnum_bspline_oracle
    COMMAND test_fortnum_bspline_oracle
        ${CMAKE_CURRENT_SOURCE_DIR}/oracle/data/bspline.csv)

add_executable(test_fortnum_bspline_lsq interp/test_fortnum_bspline_lsq.f90)
target_link_libraries(test_fortnum_bspline_lsq PRIVATE fortnum)
add_test(NAME fortnum_bspline_lsq COMMAND test_fortnum_bspline_lsq)

add_executable(test_fortnum_tensor_bspline interp/test_fortnum_tensor_bspline.f90)
target_link_libraries(test_fortnum_tensor_bspline PRIVATE fortnum)
add_test(NAME fortnum_tensor_bspline COMMAND test_fortnum_tensor_bspline)

# --- M3 rng ---
add_executable(test_fortnum_rng rng/test_fortnum_rng.f90)
target_link_libraries(test_fortnum_rng PRIVATE fortnum)
add_test(NAME fortnum_rng COMMAND test_fortnum_rng)

# --- M4 adaptive integration (QAG/QAGS) ---
add_executable(test_fortnum_integrate quadrature/test_fortnum_integrate.f90)
target_link_libraries(test_fortnum_integrate PRIVATE fortnum)
add_test(NAME fortnum_integrate COMMAND test_fortnum_integrate)

add_executable(test_fortnum_cquad quadrature/test_fortnum_cquad.f90)
target_link_libraries(test_fortnum_cquad PRIVATE fortnum)
add_test(NAME fortnum_cquad COMMAND test_fortnum_cquad)

add_executable(test_fortnum_cquad_oracle oracle/test_fortnum_cquad_oracle.f90)
target_link_libraries(test_fortnum_cquad_oracle PRIVATE fortnum)
add_test(NAME fortnum_cquad_oracle
    COMMAND test_fortnum_cquad_oracle
        ${CMAKE_CURRENT_SOURCE_DIR}/oracle/data/cquad.csv)

add_executable(test_fortnum_integrate_oracle oracle/test_fortnum_integrate_oracle.f90)
target_link_libraries(test_fortnum_integrate_oracle PRIVATE fortnum)
add_test(NAME fortnum_integrate_oracle
    COMMAND test_fortnum_integrate_oracle
        ${CMAKE_CURRENT_SOURCE_DIR}/oracle/data/integrate_qag_smooth.csv
        ${CMAKE_CURRENT_SOURCE_DIR}/oracle/data/integrate_qags_singular.csv)

# --- M4 singular / infinite-interval (QAGP/QAGIU) ---
add_executable(test_fortnum_integrate_singular quadrature/test_fortnum_integrate_singular.f90)
target_link_libraries(test_fortnum_integrate_singular PRIVATE fortnum)
add_test(NAME fortnum_integrate_singular COMMAND test_fortnum_integrate_singular)

add_executable(test_fortnum_integrate_singular_oracle oracle/test_fortnum_integrate_singular_oracle.f90)
target_link_libraries(test_fortnum_integrate_singular_oracle PRIVATE fortnum)
add_test(NAME fortnum_integrate_singular_oracle
    COMMAND test_fortnum_integrate_singular_oracle
        ${CMAKE_CURRENT_SOURCE_DIR}/oracle/data/integrate_qagp_singular.csv
        ${CMAKE_CURRENT_SOURCE_DIR}/oracle/data/integrate_qagiu_infinite.csv)

# --- M4 Levin oscillatory-integral acceleration ---
add_executable(test_fortnum_levin_oracle oracle/test_fortnum_levin_oracle.f90)
target_link_libraries(test_fortnum_levin_oracle PRIVATE fortnum)
add_test(NAME fortnum_levin_oracle
    COMMAND test_fortnum_levin_oracle
        ${CMAKE_CURRENT_SOURCE_DIR}/oracle/data/levin_u.csv)

# --- M5.1 OpenMP concurrency tests ---
add_executable(test_concurrency_special concurrency/test_concurrency_special.f90)
target_link_libraries(test_concurrency_special PRIVATE fortnum OpenMP::OpenMP_Fortran)
add_test(NAME concurrency_special COMMAND test_concurrency_special)

add_executable(test_concurrency_fft concurrency/test_concurrency_fft.f90)
target_link_libraries(test_concurrency_fft PRIVATE fortnum OpenMP::OpenMP_Fortran)
add_test(NAME concurrency_fft COMMAND test_concurrency_fft)

add_executable(test_concurrency_integrate concurrency/test_concurrency_integrate.f90)
target_link_libraries(test_concurrency_integrate PRIVATE fortnum OpenMP::OpenMP_Fortran)
add_test(NAME concurrency_integrate COMMAND test_concurrency_integrate)

add_executable(test_concurrency_ode concurrency/test_concurrency_ode.f90)
target_link_libraries(test_concurrency_ode PRIVATE fortnum OpenMP::OpenMP_Fortran)
add_test(NAME concurrency_ode COMMAND test_concurrency_ode)

add_executable(test_concurrency_roots_interp concurrency/test_concurrency_roots_interp.f90)
target_link_libraries(test_concurrency_roots_interp PRIVATE fortnum OpenMP::OpenMP_Fortran)
add_test(NAME concurrency_roots_interp COMMAND test_concurrency_roots_interp)

add_executable(test_concurrency_rng concurrency/test_concurrency_rng.f90)
target_link_libraries(test_concurrency_rng PRIVATE fortnum OpenMP::OpenMP_Fortran)
add_test(NAME concurrency_rng COMMAND test_concurrency_rng)

# --- verified computing ---
foreach(verified_test IN ITEMS rounding interval sincos chord interval_qp ball idual
        cdual bernstein cfft_rigorous fseries taylor_series validated_ode
        ode_residual_certificate
        verified_linalg)
    add_executable(test_fortnum_${verified_test}
        verified/test_fortnum_${verified_test}.f90)
    target_link_libraries(test_fortnum_${verified_test} PRIVATE fortnum)
    add_test(NAME fortnum_${verified_test} COMMAND test_fortnum_${verified_test})
endforeach()

# --- M5.4 module visibility audit ---
add_test(NAME module_visibility_audit
    COMMAND python3 ${PROJECT_SOURCE_DIR}/scripts/audit_modules.py
        --src ${PROJECT_SOURCE_DIR}/src
        --api ${PROJECT_SOURCE_DIR}/docs/site/user/modules.md)

add_test(NAME nightly_triage_guards
    COMMAND python3 ${PROJECT_SOURCE_DIR}/scripts/test_nightly_triage.py)

add_test(NAME enzyme_fixture_duplication_guard
    COMMAND ${PROJECT_SOURCE_DIR}/test/ad/check_enzyme_fixture_guard.sh
        ${PROJECT_SOURCE_DIR})

# --- C ABI smoke test ---
add_executable(test_capi_smoke capi/smoke.c)
target_include_directories(test_capi_smoke PRIVATE ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(test_capi_smoke PRIVATE fortnum)
add_test(NAME capi_smoke COMMAND test_capi_smoke)

# --- M6 AD harness + optional Enzyme path ---
add_subdirectory(ad)

add_test(
    NAME benchmark_selection_cmake
    COMMAND ${CMAKE_COMMAND}
        -DFORTNUM_SOURCE_DIR=${PROJECT_SOURCE_DIR}
        -P ${CMAKE_CURRENT_SOURCE_DIR}/cmake/test_benchmark_selection.cmake)

foreach(fixture verified_matvec sampled_norm)
    add_executable(test_${fixture} test_${fixture}.f90)
    target_link_libraries(test_${fixture} PRIVATE fortnum)
    add_test(NAME ${fixture} COMMAND test_${fixture})
endforeach()

# Multi-target Lagrange-4 JVP kernel: one expression, four artifacts. The
# fortran_cpu artifact is compiled and checked against the independent
# oracle; the OpenMP-offload and OpenACC artifacts are emitted and committed
# but recorded as not run on runners without those toolchains. The CUDA leaf
# is host-compiled with g++ against the same oracle, and compiled and run
# with nvcc when a toolkit and device are present.
add_executable(
    test_lagrange4_multi_target
    "${PROJECT_SOURCE_DIR}/test/lagrange4/test_lagrange4_multi_target.f90"
    "${PROJECT_SOURCE_DIR}/src/generated/fortnum_lagrange4_jvp_kernel_cpu.f90")
add_test(NAME lagrange4_multi_target COMMAND test_lagrange4_multi_target)
add_test(NAME lagrange4_cuda_leaf
    COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/lagrange4/check_cuda_leaf.sh)

fortnum_require_real128(
    test_fortnum_ball:fortnum_ball
    test_fortnum_bernstein:fortnum_bernstein
    test_fortnum_cdual:fortnum_cdual
    test_fortnum_chord:fortnum_chord
    test_fortnum_idual:fortnum_idual
    test_fortnum_interval:fortnum_interval
    test_fortnum_interval_qp:fortnum_interval_qp
    test_fortnum_ode_residual_certificate:fortnum_ode_residual_certificate
    test_fortnum_rounding:fortnum_rounding
    test_fortnum_sincos:fortnum_sincos
    test_fortnum_taylor_series:fortnum_taylor_series
    test_fortnum_validated_ode:fortnum_validated_ode
    test_fortnum_verified_linalg:fortnum_verified_linalg
    test_fortnum_verified_quadrature:fortnum_verified_quadrature
    test_fortnum_cfft_rigorous:fortnum_cfft_rigorous
    test_fortnum_fseries:fortnum_fseries
    test_fortnum_gauss_lobatto:fortnum_gauss_lobatto
    test_fortnum_homotopy:fortnum_homotopy
    test_fortnum_parallel_vector:fortnum_parallel_vector
    test_fortnum_special_digamma_complex:fortnum_special_digamma_complex
    test_fortnum_special_faddeeva:fortnum_special_faddeeva
    test_fortnum_special_legendre_q_large_degree:fortnum_special_legendre_q_large_degree
    test_fortnum_special_riccati_bessel:fortnum_special_riccati_bessel
    test_sampled_norm:sampled_norm
    test_verified_matvec:verified_matvec
    bench_verified_midpoint:
)

if(FORTNUM_HAVE_REAL128)
    add_executable(test_fortnum_coulomb test_fortnum_coulomb.f90)
    target_link_libraries(test_fortnum_coulomb PRIVATE fortnum)
    add_test(NAME fortnum_coulomb COMMAND test_fortnum_coulomb
        ${CMAKE_CURRENT_SOURCE_DIR}/oracle/data/coulomb_fg0.dat)
endif()

add_executable(test_fortnum_precision linalg/test_fortnum_precision.f90)
target_link_libraries(test_fortnum_precision PRIVATE fortnum)
add_test(NAME fortnum_precision COMMAND test_fortnum_precision)

if(FORTNUM_HAVE_REAL128)
    add_executable(test_fortnum_verified_reductions
        verified/test_fortnum_verified_reductions.f90)
    target_link_libraries(test_fortnum_verified_reductions PRIVATE fortnum)
    add_test(NAME fortnum_verified_reductions COMMAND test_fortnum_verified_reductions)
endif()

add_executable(test_fortnum_eigen linalg/test_fortnum_eigen.f90)
target_link_libraries(test_fortnum_eigen PRIVATE fortnum)
add_test(NAME fortnum_eigen COMMAND test_fortnum_eigen)

add_executable(test_fortnum_eigen_disc linalg/test_fortnum_eigen_disc.f90)
target_link_libraries(test_fortnum_eigen_disc PRIVATE fortnum)
add_test(NAME fortnum_eigen_disc COMMAND test_fortnum_eigen_disc)
add_test(NAME fortnum_eigen_disc_large COMMAND test_fortnum_eigen_disc 32768)
set_tests_properties(fortnum_eigen_disc_large PROPERTIES PROCESSORS 2
    ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1")

add_executable(test_callback_context linalg/test_callback_context.f90)
target_link_libraries(test_callback_context PRIVATE fortnum)
add_test(NAME fortnum_callback_context COMMAND test_callback_context)

add_executable(test_fortnum_special_dnestrovskii special/test_fortnum_special_dnestrovskii.f90)
target_link_libraries(test_fortnum_special_dnestrovskii PRIVATE fortnum)
add_test(NAME fortnum_special_dnestrovskii COMMAND test_fortnum_special_dnestrovskii
    ${CMAKE_CURRENT_SOURCE_DIR}/oracle/data/dnestrovskii.dat)




add_executable(test_fortnum_lapack77_null_space linalg/test_fortnum_lapack77_null_space.f90)
target_link_libraries(test_fortnum_lapack77_null_space PRIVATE fortnum_lapack77)
add_test(NAME fortnum_lapack77_null_space COMMAND test_fortnum_lapack77_null_space)
add_executable(test_fortnum_lapack_qr linalg/test_fortnum_lapack_qr.f90)
target_link_libraries(test_fortnum_lapack_qr PRIVATE fortnum)
add_test(NAME fortnum_lapack_qr COMMAND test_fortnum_lapack_qr)
fortnum_require_real128(test_fortnum_lapack_qr:fortnum_lapack_qr)

add_executable(test_fortnum_lapack_syev linalg/test_fortnum_lapack_syev.f90)
target_link_libraries(test_fortnum_lapack_syev PRIVATE fortnum)
add_test(NAME fortnum_lapack_syev COMMAND test_fortnum_lapack_syev)
fortnum_require_real128(test_fortnum_lapack_syev:fortnum_lapack_syev)
add_executable(test_fortnum_lapack_stedc linalg/test_fortnum_lapack_stedc.f90)
target_link_libraries(test_fortnum_lapack_stedc PRIVATE fortnum)
add_test(NAME fortnum_lapack_stedc COMMAND test_fortnum_lapack_stedc)
fortnum_require_real128(test_fortnum_lapack_stedc:fortnum_lapack_stedc)
add_executable(test_fortnum_lapack_geev linalg/test_fortnum_lapack_geev.f90)
target_link_libraries(test_fortnum_lapack_geev PRIVATE fortnum)
add_test(NAME fortnum_lapack_geev COMMAND test_fortnum_lapack_geev)
fortnum_require_real128(test_fortnum_lapack_geev:fortnum_lapack_geev)
add_executable(test_fortnum_lapack_gees linalg/test_fortnum_lapack_gees.f90)
target_link_libraries(test_fortnum_lapack_gees PRIVATE fortnum)
add_test(NAME fortnum_lapack_gees COMMAND test_fortnum_lapack_gees)
fortnum_require_real128(test_fortnum_lapack_gees:fortnum_lapack_gees)
add_executable(test_fortnum_lapack_ggev linalg/test_fortnum_lapack_ggev.f90)
target_link_libraries(test_fortnum_lapack_ggev PRIVATE fortnum)
add_test(NAME fortnum_lapack_ggev COMMAND test_fortnum_lapack_ggev)
fortnum_require_real128(test_fortnum_lapack_ggev:fortnum_lapack_ggev)
add_executable(test_fortnum_lapack_gsvd linalg/test_fortnum_lapack_gsvd.f90)
target_link_libraries(test_fortnum_lapack_gsvd PRIVATE fortnum)
add_test(NAME fortnum_lapack_gsvd COMMAND test_fortnum_lapack_gsvd)
fortnum_require_real128(test_fortnum_lapack_gsvd:fortnum_lapack_gsvd)
add_executable(test_fortnum_lapack_svd linalg/test_fortnum_lapack_svd.f90)
target_link_libraries(test_fortnum_lapack_svd PRIVATE fortnum)
add_test(NAME fortnum_lapack_svd COMMAND test_fortnum_lapack_svd)
fortnum_require_real128(test_fortnum_lapack_svd:fortnum_lapack_svd)
add_executable(test_fortnum_lapack_zgesvd linalg/test_fortnum_lapack_zgesvd.f90)
target_link_libraries(test_fortnum_lapack_zgesvd PRIVATE fortnum)
add_test(NAME fortnum_lapack_zgesvd COMMAND test_fortnum_lapack_zgesvd)
add_executable(test_fortnum_lapack_gtsv linalg/test_fortnum_lapack_gtsv.f90)
target_link_libraries(test_fortnum_lapack_gtsv PRIVATE fortnum)
add_test(NAME fortnum_lapack_gtsv COMMAND test_fortnum_lapack_gtsv)
add_executable(test_fortnum_lapack77 linalg/test_fortnum_lapack77.f90)
target_link_libraries(test_fortnum_lapack77 PRIVATE fortnum_lapack77)
add_test(NAME fortnum_lapack77 COMMAND test_fortnum_lapack77)
add_executable(test_fortnum_lapack77_xerbla linalg/test_fortnum_lapack77_xerbla.f90)
target_link_libraries(test_fortnum_lapack77_xerbla PRIVATE fortnum_lapack77)
add_test(NAME fortnum_lapack77_xerbla COMMAND test_fortnum_lapack77_xerbla)

add_executable(test_fortnum_lapack_ldlt linalg/test_fortnum_lapack_ldlt.f90)
target_link_libraries(test_fortnum_lapack_ldlt PRIVATE fortnum)
add_test(NAME fortnum_lapack_ldlt COMMAND test_fortnum_lapack_ldlt)

# ZHSEIN by eigenvector residuals, DPTTRF/DPTTRS, ZLASCL and ZLACPY.
add_executable(test_fortnum_lapack_hsein linalg/test_fortnum_lapack_hsein.f90)
target_link_libraries(test_fortnum_lapack_hsein PRIVATE fortnum)
add_test(NAME fortnum_lapack_hsein COMMAND test_fortnum_lapack_hsein)
fortnum_require_real128(test_fortnum_lapack_ldlt:fortnum_lapack_ldlt)

add_executable(test_fortnum_lapack_refine linalg/test_fortnum_lapack_refine.f90)
target_link_libraries(test_fortnum_lapack_refine PRIVATE fortnum)
add_test(NAME fortnum_lapack_refine COMMAND test_fortnum_lapack_refine)
fortnum_require_real128(test_fortnum_lapack_refine:fortnum_lapack_refine)

add_executable(test_fortnum_lapack_band_chol linalg/test_fortnum_lapack_band_chol.f90)
target_link_libraries(test_fortnum_lapack_band_chol PRIVATE fortnum)
add_test(NAME fortnum_lapack_band_chol COMMAND test_fortnum_lapack_band_chol)

add_executable(test_fortnum_lapack_chol linalg/test_fortnum_lapack_chol.f90)
target_link_libraries(test_fortnum_lapack_chol PRIVATE fortnum)
add_test(NAME fortnum_lapack_chol COMMAND test_fortnum_lapack_chol)
fortnum_require_real128(test_fortnum_lapack_chol:fortnum_lapack_chol)

add_executable(test_fortnum_lapack_lu linalg/test_fortnum_lapack_lu.f90)
target_link_libraries(test_fortnum_lapack_lu PRIVATE fortnum)
add_test(NAME fortnum_lapack_lu COMMAND test_fortnum_lapack_lu)
fortnum_require_real128(test_fortnum_lapack_lu:fortnum_lapack_lu)

add_executable(test_fortnum_blas12 linalg/test_fortnum_blas12.f90)
target_link_libraries(test_fortnum_blas12 PRIVATE fortnum)
add_test(NAME fortnum_blas12 COMMAND test_fortnum_blas12)
fortnum_require_real128(test_fortnum_blas12:fortnum_blas12)

add_executable(test_fortnum_matmul linalg/test_fortnum_matmul.f90)
target_link_libraries(test_fortnum_matmul PRIVATE fortnum)
add_test(NAME fortnum_matmul COMMAND test_fortnum_matmul)
fortnum_require_real128(test_fortnum_matmul:fortnum_matmul)

add_executable(test_fortnum_blas3_threaded linalg/test_fortnum_blas3_threaded.f90)
target_link_libraries(test_fortnum_blas3_threaded PRIVATE fortnum)
add_test(NAME fortnum_blas3_threaded COMMAND test_fortnum_blas3_threaded)
set_tests_properties(fortnum_blas3_threaded PROPERTIES ENVIRONMENT OMP_NUM_THREADS=4)

add_executable(test_fortnum_blas3 linalg/test_fortnum_blas3.f90)
target_link_libraries(test_fortnum_blas3 PRIVATE fortnum)
add_test(NAME fortnum_blas3 COMMAND test_fortnum_blas3)
fortnum_require_real128(test_fortnum_blas3:fortnum_blas3)

# the allocator is counted where GNU ld or lld can wrap malloc
if(CMAKE_SYSTEM_NAME STREQUAL "Linux" AND CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
    add_executable(test_fortnum_blas_workspace_slow linalg/test_fortnum_blas_workspace_slow.f90
        linalg/count_allocations.c)
    target_link_options(test_fortnum_blas_workspace_slow PRIVATE
        "LINKER:--wrap=malloc" "LINKER:--wrap=calloc" "LINKER:--wrap=realloc")
else()
    add_executable(test_fortnum_blas_workspace_slow linalg/test_fortnum_blas_workspace_slow.f90
        linalg/count_allocations_none.c)
endif()
target_link_libraries(test_fortnum_blas_workspace_slow PRIVATE fortnum)
add_test(NAME fortnum_blas_workspace_slow COMMAND test_fortnum_blas_workspace_slow)
set_tests_properties(fortnum_blas_workspace_slow PROPERTIES ENVIRONMENT OMP_NUM_THREADS=4)
fortnum_require_real128(test_fortnum_blas_workspace_slow:fortnum_blas_workspace_slow)

add_executable(test_fortnum_blas linalg/test_fortnum_blas.f90)
target_link_libraries(test_fortnum_blas PRIVATE fortnum)
add_test(NAME fortnum_blas COMMAND test_fortnum_blas)
# the AVX2 tile on CPUs that would pick AVX-512
add_test(NAME fortnum_blas_avx2 COMMAND test_fortnum_blas)
set_tests_properties(fortnum_blas_avx2 PROPERTIES ENVIRONMENT FORTNUM_BLAS_ISA=avx2)
# the NEON tile on Apple CPUs that would pick AMX
add_test(NAME fortnum_blas_neon COMMAND test_fortnum_blas)
set_tests_properties(fortnum_blas_neon PROPERTIES ENVIRONMENT FORTNUM_BLAS_ISA=neon)
add_test(NAME fortnum_blas_slow COMMAND test_fortnum_blas full)
set_tests_properties(fortnum_blas_slow PROPERTIES ENVIRONMENT OMP_NUM_THREADS=4)
fortnum_require_real128(test_fortnum_blas:fortnum_blas test_fortnum_blas:fortnum_blas_avx2
    test_fortnum_blas:fortnum_blas_neon test_fortnum_blas:fortnum_blas_slow)

add_executable(test_gram_factor linalg/test_gram_factor.f90)
target_link_libraries(test_gram_factor PRIVATE fortnum)
add_test(NAME fortnum_gram_factor COMMAND test_gram_factor)
fortnum_require_real128(test_gram_factor:fortnum_gram_factor)

add_executable(bench_gram_factor "${PROJECT_SOURCE_DIR}/benchmark/bench_gram_factor.f90")
target_link_libraries(bench_gram_factor PRIVATE fortnum)

add_executable(test_fortnum_matrix_exponential linalg/test_fortnum_matrix_exponential.f90)
target_link_libraries(test_fortnum_matrix_exponential PRIVATE fortnum)
add_test(NAME fortnum_matrix_exponential COMMAND test_fortnum_matrix_exponential)

add_executable(test_fortnum_phi linalg/test_fortnum_phi.f90)
target_link_libraries(test_fortnum_phi PRIVATE fortnum)
add_test(NAME fortnum_phi COMMAND test_fortnum_phi)
fortnum_require_real128(test_fortnum_phi:fortnum_phi)

add_executable(test_fortnum_phi_matrix_free linalg/test_fortnum_phi_matrix_free.f90)
target_link_libraries(test_fortnum_phi_matrix_free PRIVATE fortnum OpenMP::OpenMP_Fortran)
add_test(NAME fortnum_phi_matrix_free COMMAND test_fortnum_phi_matrix_free)
set_tests_properties(fortnum_phi_matrix_free PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=8")

add_executable(test_fortnum_ode_exprb ode/test_fortnum_ode_exprb.f90)
target_link_libraries(test_fortnum_ode_exprb PRIVATE fortnum)
add_test(NAME fortnum_ode_exprb COMMAND test_fortnum_ode_exprb)
set_tests_properties(fortnum_ode_exprb PROPERTIES
    ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1" LABELS ode TIMEOUT 180)
