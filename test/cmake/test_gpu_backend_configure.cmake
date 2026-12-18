if(NOT DEFINED FORTNUM_SOURCE_DIR)
    message(FATAL_ERROR "FORTNUM_SOURCE_DIR is required")
endif()
if(NOT DEFINED TEST_BINARY_ROOT)
    message(FATAL_ERROR "TEST_BINARY_ROOT is required")
endif()

# The outer build's compilers, not the first ones on PATH.
set(outer_compilers)
if(DEFINED TEST_Fortran_COMPILER)
    list(APPEND outer_compilers "-DCMAKE_Fortran_COMPILER=${TEST_Fortran_COMPILER}")
endif()
if(DEFINED TEST_C_COMPILER)
    list(APPEND outer_compilers "-DCMAKE_C_COMPILER=${TEST_C_COMPILER}")
endif()

function(check_configure label expected_result expected_text)
    set(build_dir "${TEST_BINARY_ROOT}/${label}")
    execute_process(
        COMMAND "${CMAKE_COMMAND}"
            -S "${FORTNUM_SOURCE_DIR}"
            -B "${build_dir}"
            -DFORTNUM_BUILD_TESTING=OFF
            -DFORTNUM_BUILD_EXAMPLES=OFF
            ${outer_compilers}
            ${ARGN}
        RESULT_VARIABLE result
        OUTPUT_VARIABLE output
        ERROR_VARIABLE error)
    set(combined "${output}\n${error}")

    if(expected_result STREQUAL "success")
        if(NOT result EQUAL 0)
            message(FATAL_ERROR
                "${label}: configure unexpectedly failed:\n${combined}")
        endif()
    else()
        if(result EQUAL 0)
            message(FATAL_ERROR "${label}: configure unexpectedly succeeded")
        endif()
    endif()
    if(NOT combined MATCHES "${expected_text}")
        message(FATAL_ERROR
            "${label}: expected '${expected_text}' in output:\n${combined}")
    endif()
endfunction()

check_configure(
    none_accepted success "Build files have been written"
    -DFORTNUM_GPU_BACKEND=NONE)
check_configure(
    invalid_rejected failure "must be NONE, OPENACC, or OPENMP"
    -DFORTNUM_GPU_BACKEND=CUDA)
check_configure(
    host_openmp_rejected failure "requires explicit.*offload target"
    -DFORTNUM_GPU_BACKEND=OPENMP
    -DFORTNUM_OPENMP_TARGET_FLAGS=)
if(TEST_Fortran_COMPILER_ID STREQUAL "NVHPC"
        OR (TEST_Fortran_COMPILER_ID STREQUAL "LLVMFlang"
            AND TEST_Fortran_COMPILER_VERSION VERSION_GREATER_EQUAL 23))
    check_configure(
        validated_openmp_compiler_accepted success "Build files have been written"
        -DFORTNUM_GPU_BACKEND=OPENMP
        -DFORTNUM_OPENMP_TARGET_FLAGS=-fopenmp)
else()
    check_configure(
        unvalidated_openmp_compiler_rejected failure
        "requires NVHPC or LLVM Flang 23+"
        -DFORTNUM_GPU_BACKEND=OPENMP
        -DFORTNUM_OPENMP_TARGET_FLAGS=-fopenmp)
endif()
