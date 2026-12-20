module fortnum_lapack_lu
    ! LU factorization and solves on fortnum's BLAS: DGETRF/ZGETRF (recursive),
    ! DGETRF2/ZGETRF2,
    ! DGETRS/ZGETRS, DGESV/ZGESV, DGETRI/ZGETRI, DLASWP/ZLASWP and the band
    ! versions DGBTRF/ZGBTRF, DGBTF2/ZGBTF2, DGBTRS/ZGBTRS, DGBSV/ZGBSV, with
    ! the arguments
    ! and info codes of reference LAPACK (prefix fortnum_).
    use fortnum_kinds, only: dp
    use fortnum_blas, only: fortnum_dgemm, fortnum_zgemm, thread_count
    use fortnum_blas3, only: fortnum_dtrsm, fortnum_ztrsm
    !$ use omp_lib, only: omp_get_thread_num
    implicit none
    private

    public :: fortnum_dgetrf, fortnum_dgetrf2, fortnum_dgetf2, fortnum_dlaswp, fortnum_dgetrs, fortnum_dgesv
    public :: fortnum_dgetri, fortnum_dgbtrf, fortnum_dgbtf2, fortnum_dgbtrs, &
        fortnum_dgbsv
    public :: fortnum_zgetrf, fortnum_zgetrf2, fortnum_zgetf2, fortnum_zlaswp, fortnum_zgetrs, fortnum_zgesv
    public :: fortnum_zgetri, fortnum_zgbtrf, fortnum_zgbtf2, fortnum_zgbtrs, &
        fortnum_zgbsv

    !> Widest panel GETRF2 factors unblocked: narrower ones make TRSM and GEMM
    !> calls too small to pay (order 200 on one core, against OpenBLAS on Zen 3
    !> and Accelerate on M3: 0.35 and 0.11 at 1 column, 0.74 and 0.32 at 16)
    integer, parameter :: GETRF_LEAF = 16
    !> Columns of one thread's share in LASWP.
    integer, parameter :: LASWP_NB = 32
    !> Panel width and column block of the threaded GETRF.
    integer, parameter :: GETRF_NB = 64
    !> Panel width of the blocked GBTRF and the kl from which it is used
    !> (n = 40000, kl = ku = 768, complex, M3 Ultra: 2.1 s with 16 threads,
    !> 2.8 s with panels of 64, 12.6 s unblocked)
    integer, parameter :: GBTRF_NB = 128, GBTRF_KL_MIN = 64
    !> Multiply-adds of one GBTF2 pivot step from which its column updates run
    !> on threads.
    integer, parameter :: GBTRF_OMP_MIN = 65536


contains

#define SCALAR real(dp)
#define ABS1(x) abs(x)
#define CONJ(x) (x)
#define ONE 1.0_dp
#define ZERO 0.0_dp
#define GEMM fortnum_dgemm
#define TRSM fortnum_dtrsm
#define GETRF fortnum_dgetrf
#define GETF2 fortnum_dgetf2
#define GETRF2 fortnum_dgetrf2
#define GETRF_THREADED getrf_threaded_real
#define LASWP fortnum_dlaswp
#define GETRS fortnum_dgetrs
#define GESV fortnum_dgesv
#define GETRI fortnum_dgetri
#define GBTRF fortnum_dgbtrf
#define GBTF2 fortnum_dgbtf2
#define GBTRS fortnum_dgbtrs
#define GBSV fortnum_dgbsv
#include "fortnum_lapack_lu.inc"
#undef SCALAR
#undef ABS1
#undef CONJ
#undef ONE
#undef ZERO
#undef GEMM
#undef TRSM
#undef GETRF
#undef GETF2
#undef GETRF2
#undef GETRF_THREADED
#undef LASWP
#undef GETRS
#undef GESV
#undef GETRI
#undef GBTRF
#undef GBTF2
#undef GBTRS
#undef GBSV
#define SCALAR complex(dp)
#define ABS1(x) (abs(real(x, dp)) + abs(aimag(x)))
#define CONJ(x) conjg(x)
#define ONE (1.0_dp, 0.0_dp)
#define ZERO (0.0_dp, 0.0_dp)
#define GEMM fortnum_zgemm
#define TRSM fortnum_ztrsm
#define GETRF fortnum_zgetrf
#define GETF2 fortnum_zgetf2
#define GETRF2 fortnum_zgetrf2
#define GETRF_THREADED getrf_threaded_complex
#define LASWP fortnum_zlaswp
#define GETRS fortnum_zgetrs
#define GESV fortnum_zgesv
#define GETRI fortnum_zgetri
#define GBTRF fortnum_zgbtrf
#define GBTF2 fortnum_zgbtf2
#define GBTRS fortnum_zgbtrs
#define GBSV fortnum_zgbsv
#include "fortnum_lapack_lu.inc"

end module fortnum_lapack_lu
