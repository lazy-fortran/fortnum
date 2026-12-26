# fortnum core library. Downstream agents append one module source per line
# under the "module sources" block below, kept alphabetical and one-per-line
# to minimise merge conflicts.
add_library(fortnum STATIC)
target_sources(fortnum PRIVATE
    generated/fortnum_eigen_radius_sp.f90
    generated/fortnum_eigen_radius_dp.f90
    generated/fortnum_eigen_temple_sp.f90
    generated/fortnum_eigen_temple_dp.f90
    generated/fortnum_eigen_temple_products_sp.f90
    generated/fortnum_eigen_temple_products_dp.f90
    linalg/fortnum_eigen_types.f90
    linalg/fortnum_eigen_dense_sp.f90
    linalg/fortnum_eigen_sp.F90
    linalg/fortnum_eigen_dp.F90
    linalg/fortnum_eigen.f90
    linalg/fortnum_phi.f90
    linalg/fortnum_precision.f90
    linalg/fortnum_precision_vector.f90
    linalg/fortnum_refinement.f90)
target_link_libraries(fortnum PUBLIC fortgen_runtime)

target_sources(fortnum PRIVATE gpu/fortnum_metal.f90)
if(FORTNUM_METAL)
    target_sources(fortnum PRIVATE gpu/fortnum_metal.m)
    set_source_files_properties(gpu/fortnum_metal.m PROPERTIES
        COMPILE_OPTIONS "-fobjc-arc")
    target_link_options(fortnum PUBLIC "LINKER:-framework,Metal"
        "LINKER:-framework,Foundation")
else()
    target_sources(fortnum PRIVATE gpu/fortnum_metal_absent.c)
endif()

target_sources(fortnum PRIVATE
    ${FORTNUM_BUILD_SELECTION_SOURCE}
    # module sources (alphabetical, one per line; append here)
    blas/fortnum_blas.f90
    blas/fortnum_blas12.f90
    blas/fortnum_blas3.F90
    blas/fortnum_matmul.f90
    lapack/fortnum_lapack_lu.F90
    lapack/fortnum_lapack_chol.F90
    lapack/fortnum_lapack_band_chol.f90
    lapack/fortnum_lapack_ldlt.f90
    lapack/fortnum_lapack_refine.f90
    lapack/fortnum_lapack_qr.F90
    lapack/fortnum_lapack_syev.F90
    lapack/fortnum_lapack_geev.f90
    lapack/fortnum_lapack_gees.f90
    lapack/fortnum_lapack_ggev.f90
    lapack/fortnum_lapack_gsvd.f90
    lapack/fortnum_lapack_svd.f90
    lapack/fortnum_lapack_gtsv.f90
    lapack/fortnum_lapack_hsein.f90
    blas/fortnum_blas_cpu.c
    special/fortnum_special_lgamma.c
    generated/fortnum_dtile_avx2_8x6.c
    generated/fortnum_dtrsm_avx2_8x6.c
    generated/fortnum_dtile_avx512_24x8.c
    generated/fortnum_dtile_neon_8x6.c
    generated/fortnum_dtile_avx2_8x6_c.c
    generated/fortnum_dtile_avx512_24x8_c.c
    generated/fortnum_dtile_neon_8x6_c.c
    generated/fortnum_dtile_avx2_8x6_sa.c
    generated/fortnum_dtile_avx2_8x6_sc.c
    generated/fortnum_dtile_avx512_24x8_sa.c
    generated/fortnum_dtile_avx512_24x8_sc.c
    generated/fortnum_dtile_neon_8x6_sa.c
    generated/fortnum_dtile_neon_8x6_sc.c
    generated/fortnum_dtile_avx2_8x6_ba.c
    generated/fortnum_dtile_avx2_8x6_bc.c
    generated/fortnum_dtile_avx512_24x8_ba.c
    generated/fortnum_dtile_avx512_24x8_bc.c
    generated/fortnum_dtile_neon_8x6_ba.c
    generated/fortnum_dtile_neon_8x6_bc.c
    generated/fortnum_dtile_amx_32x16.c
    generated/fortnum_dtile_amx_32x16_c.c
    generated/fortnum_dtile_amx_32x16_sa.c
    generated/fortnum_dtile_amx_32x16_sc.c
    generated/fortnum_dtile_wasm_8x4.c
    generated/fortnum_dtile_wasm_8x4_c.c
    generated/fortnum_dtile_wasm_8x4_sa.c
    generated/fortnum_dtile_wasm_8x4_sc.c
    generated/fortnum_dtile_wasm_8x4_ba.c
    generated/fortnum_dtile_wasm_8x4_bc.c
    ad/fortnum_active_vector.f90
    ad/fortnum_ad_interfaces.f90
    ad/fortnum_derivative_registry.f90
    bindings/fortnum_capi.f90
    bindings/fortnum_capi_bspline.f90
    bindings/fortnum_capi_rk8pd.f90
    fft/fortnum_fft.f90
    fft/fortnum_fourier.f90
    fft/fortnum_fft8_kernel.f90
    fortnum_ad_backend.f90
    fortnum_kinds.f90
    fortnum_status.f90
    fortnum_version.f90
    generated/fortad/dawson_outer_value.f90
    generated/fortad/det2.f90
    generated/fortad/det3.f90
    generated/fortad/erf.f90
    generated/fortad/erfc.f90
    generated/fortad/fortnum_dawson_outer_value_jvp_fortad.f90
    generated/fortad/fortnum_dawson_outer_value_vjp_fortad.f90
    generated/fortad/fortnum_det2_jvp_fortad.f90
    generated/fortad/fortnum_det2_vjp_fortad.f90
    generated/fortad/fortnum_det3_jvp_fortad.f90
    generated/fortad/fortnum_det3_vjp_fortad.f90
    generated/fortad/fortnum_dot_sin_primal.f90
    generated/fortad/fortnum_erf_jvp_fortad.f90
    generated/fortad/fortnum_erf_vjp_fortad.f90
    generated/fortad/fortnum_erfc_jvp_fortad.f90
    generated/fortad/fortnum_erfc_vjp_fortad.f90
    generated/fortad/fortnum_hypergeom_2f1_term_jvp_fortad.f90
    generated/fortad/fortnum_hypergeom_2f1_term_vjp_fortad.f90
    generated/fortad/fortnum_implicit_root_residual_jvp_fortad.f90
    generated/fortad/fortnum_implicit_root_residual_vjp_fortad.f90
    generated/fortad/fortnum_inv2_jvp_fortad.f90
    generated/fortad/fortnum_lagrange4_jvp_fortad.f90
    generated/fortad/fortnum_lagrange4_vjp_fortad.f90
    generated/fortad/fortnum_legendre_recurrence_derivative_jvp_fortad.f90
    generated/fortad/fortnum_legendre_recurrence_derivative_vjp_fortad.f90
    generated/fortad/fortnum_legendre_recurrence_jvp_fortad.f90
    generated/fortad/fortnum_legendre_recurrence_vjp_fortad.f90
    generated/fortad/fortnum_multi_input_p16_jvp_fortad.f90
    generated/fortad/fortnum_multi_input_p16_vjp_fortad.f90
    generated/fortad/fortnum_multi_input_p2_jvp_fortad.f90
    generated/fortad/fortnum_multi_input_p2_vjp_fortad.f90
    generated/fortad/fortnum_multi_input_p4_jvp_fortad.f90
    generated/fortad/fortnum_multi_input_p4_vjp_fortad.f90
    generated/fortad/fortnum_multi_input_p8_jvp_fortad.f90
    generated/fortad/fortnum_multi_input_p8_vjp_fortad.f90
    generated/fortad/fortnum_scalar_root_residual_jvp_fortad.f90
    generated/fortad/fortnum_scalar_root_residual_vjp_fortad.f90
    generated/fortad/fortnum_scaled_jacobi_recurrence_jvp_fortad.f90
    generated/fortad/fortnum_scaled_jacobi_recurrence_vjp_fortad.f90
    generated/fortad/fortnum_sqrt1pm1_raw_jvp_fortad.f90
    generated/fortad/fortnum_sqrt1pm1_raw_vjp_fortad.f90
    generated/fortad/fortnum_sqrt1pm1_stable_jvp_fortad.f90
    generated/fortad/fortnum_sqrt1pm1_stable_vjp_fortad.f90
    generated/fortad/fortnum_toroidal_order_jvp_fortad.f90
    generated/fortad/fortnum_toroidal_order_vjp_fortad.f90
    generated/fortad/hypergeom_2f1_term.f90
    generated/fortad/implicit_root_residual.f90
    generated/fortad/inv2.f90
    generated/fortad/lagrange4.f90
    generated/fortad/legendre_recurrence.f90
    generated/fortad/multi_input_p16.f90
    generated/fortad/multi_input_p2.f90
    generated/fortad/multi_input_p4.f90
    generated/fortad/multi_input_p8.f90
    generated/fortad/scalar_root_residual.f90
    generated/fortad/scaled_jacobi_recurrence.f90
    generated/fortad/sqrt1pm1_raw.f90
    generated/fortad/sqrt1pm1_stable.f90
    generated/fortad/toroidal_order.f90
    generated/fortnum_bessel_outer_jvp_kernel.f90
    generated/fortnum_dnestro_pos_5_1.f90
    generated/fortnum_dnestro_pos_5_2.f90
    generated/fortnum_dnestro_pos_5_3.f90
    generated/fortnum_dnestro_pos_5_4.f90
    generated/fortnum_dnestro_pos_5_5.f90
    generated/fortnum_dnestro_pos_5_6.f90
    generated/fortnum_dnestro_pos_5_7.f90
    generated/fortnum_dnestro_pos_5_8.f90
    generated/fortnum_dnestro_pos_7_1.f90
    generated/fortnum_dnestro_pos_7_2.f90
    generated/fortnum_dnestro_pos_7_3.f90
    generated/fortnum_dnestro_pos_7_4.f90
    generated/fortnum_dnestro_pos_7_5.f90
    generated/fortnum_dnestro_pos_7_6.f90
    generated/fortnum_dnestro_pos_7_7.f90
    generated/fortnum_dnestro_pos_7_8.f90
    generated/fortnum_dnestro_pos_tail_5.f90
    generated/fortnum_dnestro_pos_tail_7.f90
    generated/fortnum_dnestro_im_5.f90
    generated/fortnum_dnestro_im_7.f90
    generated/fortnum_dnestro_re_5_1.f90
    generated/fortnum_dnestro_re_5_2.f90
    generated/fortnum_dnestro_re_5_3.f90
    generated/fortnum_dnestro_re_5_4.f90
    generated/fortnum_dnestro_re_5_5.f90
    generated/fortnum_dnestro_re_5_6.f90
    generated/fortnum_dnestro_re_5_7.f90
    generated/fortnum_dnestro_re_5_8.f90
    generated/fortnum_dnestro_re_7_1.f90
    generated/fortnum_dnestro_re_7_2.f90
    generated/fortnum_dnestro_re_7_3.f90
    generated/fortnum_dnestro_re_7_4.f90
    generated/fortnum_dnestro_re_7_5.f90
    generated/fortnum_dnestro_re_7_6.f90
    generated/fortnum_dnestro_re_7_7.f90
    generated/fortnum_dnestro_re_7_8.f90
    generated/fortnum_dnestro_tail_5.f90
    generated/fortnum_dnestro_tail_7.f90
    generated/fortnum_dawson_outer_kernel.f90
    generated/fortnum_dawson_outer_jvp_kernel.f90
    generated/fortnum_dawson_outer_value_kernel.f90
    generated/fortnum_dawson_outer_value_vjp_kernel.f90
    generated/fortnum_dawson_outer_vjp_kernel.f90
    generated/fortnum_det2_jvp_kernel.f90
    generated/fortnum_det2_vjp_kernel.f90
    generated/fortnum_det3_jvp_kernel.f90
    generated/fortnum_det3_vjp_kernel.f90
    generated/fortnum_erf_jvp_kernel.f90
    generated/fortnum_erf_vjp_kernel.f90
    generated/fortnum_erfc_jvp_kernel.f90
    generated/fortnum_erfc_vjp_kernel.f90
    generated/fortnum_hyperg_asymptotic_outer_jvp_kernel.f90
    generated/fortnum_hyperg_asymptotic_outer_vjp_kernel.f90
    generated/fortnum_hypergeom_2f1_term_kernel.f90
    generated/fortnum_inv2_jvp_kernel.f90
    generated/fortnum_inv2_vjp_kernel.f90
    generated/fortnum_inv3_jvp_kernel.f90
    generated/fortnum_inv3_vjp_kernel.f90
    generated/fortnum_implicit_root_residual_kernel.f90
    generated/fortnum_legendre_recurrence_kernel.f90
    generated/fortnum_dop853_tableau.f90
    generated/fortnum_rk54_ck_tableau.f90
    generated/fortnum_rk54_ck_finish_kernel.f90
    generated/fortnum_rk54_ck_stage2_kernel.f90
    generated/fortnum_rk54_ck_stage3_kernel.f90
    generated/fortnum_rk54_ck_stage4_kernel.f90
    generated/fortnum_rk54_ck_stage5_kernel.f90
    generated/fortnum_rk54_ck_stage6_kernel.f90
    generated/fortnum_rk54_dp_finish_kernel.f90
    generated/fortnum_rk54_dp_stage2_kernel.f90
    generated/fortnum_rk54_dp_stage3_kernel.f90
    generated/fortnum_rk54_dp_stage4_kernel.f90
    generated/fortnum_rk54_dp_stage5_kernel.f90
    generated/fortnum_rk54_dp_stage6_kernel.f90
    generated/fortnum_rk54_dp_stage7_kernel.f90
    generated/fortnum_jacobi_recurrence_kernel.f90
    generated/fortnum_scaled_jacobi_recurrence_kernel.f90
    generated/fortnum_scaled_jacobi_gradient_recurrence_kernel.f90
    generated/fortnum_scaled_jacobi_hessian_recurrence_kernel.f90
    generated/fortnum_scalar_root_residual_jvp_kernel.f90
    generated/fortnum_scalar_root_residual_vjp_kernel.f90
    generated/fortnum_sqrt1pm1_raw_kernel.f90
    generated/fortnum_sqrt1pm1_stable_kernel.f90
    generated/fortnum_toroidal_order_kernel.f90
    generated/fortnum_vector_root_residual_jacobian_kernel.f90
    generated/fortnum_vector_root_residual_jvp_kernel.f90
    generated/fortnum_vector_root_residual_vjp_kernel.f90
    generated/fortnum_verified_midpoint_kernel.f90
    interp/fortnum_bspline.f90
    interp/fortnum_bspline_lsq.f90
    interp/fortnum_interp.f90
    interp/fortnum_polynomial.f90
    interp/fortnum_cubic_spline.f90
    interp/fortnum_periodize.f90
    interp/fortnum_tensor_bspline.f90
    linalg/fortnum_bvls.f90
    linalg/fortnum_cholesky.f90
    linalg/fortnum_gram_factor.f90
    linalg/fortnum_psd_factor.f90
    linalg/fortnum_gsvd.f90
    linalg/fortnum_krylov.f90
    linalg/fortnum_pseudospectra.f90
    linalg/fortnum_matrix_exponential.f90
    linalg/fortnum_parallel_vector.f90
    linalg/fortnum_symmetric_eigen.f90
    linalg/fortnum_linalg.f90
    linalg/fortnum_tensor_product.f90
    linalg/fortnum_toeplitz.f90
    ode/fortnum_ode.f90
    generated/fortnum_bdf2_leaves.f90
    generated/fortnum_exprb_leaves.f90
    ode/fortnum_ode_bdf.f90
    ode/fortnum_ode_exprb.f90
    ode/fortnum_ode_cash_karp.f90
    ode/fortnum_ode_ddeabm.f90
    ode/fortnum_ode_dop853.f90
    ode/fortnum_ode_tdrk.f90
    ode/fortnum_ode_rkc.f90
    ode/fortnum_ode_extrapolation.f90
    ode/fortnum_ode_gauss_radau.f90
    ode/fortnum_ode_events.f90
    ode/fortnum_ode_rk8pd.f90
    ode/fortnum_ode_rk54_device.f90
    ode/fortnum_ode_vode.f90
    ode/fortnum_ode_wrapper.f90
    quadrature/fortnum_cquad.f90
    quadrature/fortnum_integrate.f90
    quadrature/fortnum_integrate_gk.f90
    quadrature/fortnum_levin.f90
    quadrature/fortnum_quadrature.f90
    rng/fortnum_rng.f90
    roots/fortnum_fixed_point.f90
    roots/fortnum_multiroot.f90
    roots/fortnum_multiroot_rc.f90
    roots/fortnum_newton_krylov.f90
    roots/fortnum_roots.f90
    roots/fortnum_roots_complex.f90
    special/fortnum_special.f90
    special/fortnum_special_bessel.f90
    special/fortnum_special_complex_bessel.f90
    special/fortnum_special_dnestrovskii.f90
    special/fortnum_special_dawson.f90
    special/fortnum_special_erf_cbind.f90
    special/fortnum_special_faddeeva.f90
    special/fortnum_special_lgamma.f90
    special/fortnum_special_gamma.f90
    special/fortnum_special_hypergeometric_1f1.f90
    special/fortnum_special_legendre.f90
    special/fortnum_special_riccati_bessel.f90
    special/fortnum_special_jacobi.f90
    special/fortnum_special_spherical.f90
    special/fortnum_special_elliptic.f90
    special/fortnum_special_toroidal.f90
    testing/fortnum_oracle.f90
    verified/fortnum_ball.f90
    verified/fortnum_bernstein.f90
    verified/fortnum_cdual.f90
    verified/fortnum_idual.f90
    verified/fortnum_interval.f90
    verified/fortnum_ode_residual_certificate.f90
    verified/fortnum_rounding.f90
    verified/fortnum_sampled_norm.f90
    verified/fortnum_taylor_series.f90
    verified/fortnum_validated_ode.f90
    verified/fortnum_verified_linalg.f90
    verified/fortnum_verified_matvec.f90
    verified/fortnum_verified_quadrature.f90
)

# Binary128 modules need real128; see FORTNUM_HAVE_REAL128 in the top-level file.
if(FORTNUM_HAVE_REAL128)
    target_sources(fortnum PRIVATE
        generated/fortnum_coulomb_series_kernel.f90
        roots/fortnum_homotopy.f90
        special/fortnum_special_coulomb.f90
        verified/fortnum_cfft_rigorous.f90
        verified/fortnum_fseries.f90
        verified/fortnum_interval_qp.f90)
endif()

# NVFortran 26.5 can crash in fort2 when this already-preprocessed source is
# passed through -Mpreprocess a second time by an embedding project.  The file
# contains no preprocessor directives, so compile the original source directly.
if(CMAKE_Fortran_COMPILER_ID STREQUAL "NVHPC")
    set_source_files_properties(roots/fortnum_multiroot_rc.f90 PROPERTIES
        Fortran_PREPROCESS OFF)
endif()

# Consumers find .mod files in the module output directory.
target_include_directories(fortnum PUBLIC ${CMAKE_Fortran_MODULE_DIRECTORY})

# Adaptive quadrature, root polishing, and the NaN-sample handling depend on
# IEEE semantics. When fortnum is embedded via add_subdirectory/FetchContent it
# inherits the parent's directory-scope flags; a parent building with
# -ffast-math (finite-math-only, reassociation) silently deletes the NaN
# checks and shifts rule sums. Re-disable fast-math last so it wins on the
# command line, whatever the parent sets.
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(fortnum PRIVATE
        $<$<COMPILE_LANGUAGE:Fortran>:-fno-fast-math>
        $<$<COMPILE_LANGUAGE:Fortran>:-ffp-contract=off>)
elseif(CMAKE_Fortran_COMPILER_ID MATCHES "Intel")
    target_compile_options(fortnum PRIVATE
        $<$<COMPILE_LANGUAGE:Fortran>:-fp-model=precise>)
endif()

target_link_libraries(fortnum PUBLIC fortnum_gpu_backend)

# Host OpenMP for the Krylov vector kernels (fortnum_parallel_vector).  The
# deterministic reductions give the same bits with and without OpenMP.
option(FORTNUM_ENABLE_OPENMP "Build host OpenMP vector kernels" ON)
if(FORTNUM_ENABLE_OPENMP)
    find_package(OpenMP COMPONENTS Fortran)
    if(OpenMP_Fortran_FOUND)
        target_link_libraries(fortnum PUBLIC OpenMP::OpenMP_Fortran)
    else()
        message(STATUS "fortnum: OpenMP not found; building serial kernels")
    endif()
endif()

# fortnum's BLAS and LAPACK under the standard names (dgesv, ...), linked in
# place of a system BLAS and LAPACK; the only one in WebAssembly builds.
# The generated BLAS tiles are top-level __asm__. GCC's link-time optimisation
# does not see symbols defined there, so an LTO build of a consumer (SIMPLE's
# GNU Fast) left every kernel undefined at link time.
if(CMAKE_C_COMPILER_ID STREQUAL "GNU")
    file(GLOB FORTNUM_ASM_KERNELS ${CMAKE_CURRENT_SOURCE_DIR}/generated/*.c)
    set_source_files_properties(${FORTNUM_ASM_KERNELS} PROPERTIES
        COMPILE_OPTIONS "-fno-lto")
endif()

add_library(fortnum_lapack77 STATIC lapack77/fortnum_lapack77.f90
    lapack77/fortnum_lapack77_checks.f90 lapack77/fortnum_xerbla.f90)
target_link_libraries(fortnum_lapack77 PUBLIC fortnum)
# C callers (SuperLU, SuiteSparse) pass no hidden lengths of the character
# arguments; a sibling call from a wrapper would write the length into the
# stack frame of the caller, as known for reference BLAS called from C.
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(fortnum_lapack77 PRIVATE -fno-optimize-sibling-calls)
endif()

# Install the hand-written C ABI header so C/C++ consumers find it.
install(FILES ${PROJECT_SOURCE_DIR}/include/fortnum.h DESTINATION include)
