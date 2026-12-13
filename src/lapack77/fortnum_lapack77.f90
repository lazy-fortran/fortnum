! The BLAS and LAPACK routines of fortnum under their standard external
! names, for code that calls dgesv rather than fortnum_dgesv: link the
! library fortnum_lapack77 in place of a system BLAS and LAPACK. This is the
! only BLAS and LAPACK there is in the browser (WebAssembly). Each routine
! forwards its reference arguments unchanged.

subroutine dgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: rejected, gemm_info
    use fortnum_blas, only: fortnum_dgemm
    character, intent(in) :: transa, transb
    integer, intent(in) :: m, n, k, lda, ldb, ldc
    real(dp), intent(in) :: alpha, beta, a(lda, *), b(ldb, *)
    real(dp), intent(inout) :: c(ldc, *)
    if (rejected('DGEMM ', gemm_info(transa, transb, m, n, k, lda, ldb, ldc))) return
    call fortnum_dgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
end subroutine dgemm

subroutine zgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: rejected, gemm_info
    use fortnum_blas, only: fortnum_zgemm
    character, intent(in) :: transa, transb
    integer, intent(in) :: m, n, k, lda, ldb, ldc
    complex(dp), intent(in) :: alpha, beta, a(lda, *), b(ldb, *)
    complex(dp), intent(inout) :: c(ldc, *)
    if (rejected('ZGEMM ', gemm_info(transa, transb, m, n, k, lda, ldb, ldc))) return
    call fortnum_zgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
end subroutine zgemm

subroutine dtrsm(side, uplo, transa, diag, m, n, alpha, a, lda, b, ldb)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: rejected, trsm_info
    use fortnum_blas3, only: fortnum_dtrsm
    character, intent(in) :: side, uplo, transa, diag
    integer, intent(in) :: m, n, lda, ldb
    real(dp), intent(in) :: alpha, a(lda, *)
    real(dp), intent(inout) :: b(ldb, *)
    if (rejected('DTRSM ', trsm_info(side, uplo, transa, diag, m, n, lda, ldb))) return
    call fortnum_dtrsm(side, uplo, transa, diag, m, n, alpha, a, lda, b, ldb)
end subroutine dtrsm

real(dp) function dasum(n, x, incx)
    use fortnum_kinds, only: dp
    use fortnum_blas12, only: fortnum_dasum
    integer, intent(in) :: n, incx
    real(dp), intent(in) :: x(*)
    dasum = fortnum_dasum(n, x, incx)
end function dasum

real(dp) function dzasum(n, x, incx)
    use fortnum_kinds, only: dp
    use fortnum_blas12, only: fortnum_dzasum
    integer, intent(in) :: n, incx
    complex(dp), intent(in) :: x(*)
    dzasum = fortnum_dzasum(n, x, incx)
end function dzasum

real(dp) function ddot(n, x, incx, y, incy)
    use fortnum_kinds, only: dp
    use fortnum_blas12, only: fortnum_ddot
    integer, intent(in) :: n, incx, incy
    real(dp), intent(in) :: x(*), y(*)
    ddot = fortnum_ddot(n, x, incx, y, incy)
end function ddot

real(dp) function dnrm2(n, x, incx)
    use fortnum_kinds, only: dp
    use fortnum_blas12, only: fortnum_dnrm2
    integer, intent(in) :: n, incx
    real(dp), intent(in) :: x(*)
    dnrm2 = fortnum_dnrm2(n, x, incx)
end function dnrm2

real(dp) function dznrm2(n, x, incx)
    use fortnum_kinds, only: dp
    use fortnum_blas12, only: fortnum_dznrm2
    integer, intent(in) :: n, incx
    complex(dp), intent(in) :: x(*)
    dznrm2 = fortnum_dznrm2(n, x, incx)
end function dznrm2

integer function idamax(n, x, incx)
    use fortnum_kinds, only: dp
    use fortnum_blas12, only: fortnum_idamax
    integer, intent(in) :: n, incx
    real(dp), intent(in) :: x(*)
    idamax = fortnum_idamax(n, x, incx)
end function idamax

integer function izamax(n, x, incx)
    use fortnum_kinds, only: dp
    use fortnum_blas12, only: fortnum_izamax
    integer, intent(in) :: n, incx
    complex(dp), intent(in) :: x(*)
    izamax = fortnum_izamax(n, x, incx)
end function izamax

subroutine daxpy(n, alpha, x, incx, y, incy)
    use fortnum_kinds, only: dp
    use fortnum_blas12, only: fortnum_daxpy
    integer, intent(in) :: n, incx, incy
    real(dp), intent(in) :: alpha, x(*)
    real(dp), intent(inout) :: y(*)
    call fortnum_daxpy(n, alpha, x, incx, y, incy)
end subroutine daxpy

subroutine zaxpy(n, alpha, x, incx, y, incy)
    use fortnum_kinds, only: dp
    use fortnum_blas12, only: fortnum_zaxpy
    integer, intent(in) :: n, incx, incy
    complex(dp), intent(in) :: alpha, x(*)
    complex(dp), intent(inout) :: y(*)
    call fortnum_zaxpy(n, alpha, x, incx, y, incy)
end subroutine zaxpy

subroutine dscal(n, alpha, x, incx)
    use fortnum_kinds, only: dp
    use fortnum_blas12, only: fortnum_dscal
    integer, intent(in) :: n, incx
    real(dp), intent(in) :: alpha
    real(dp), intent(inout) :: x(*)
    call fortnum_dscal(n, alpha, x, incx)
end subroutine dscal

subroutine zscal(n, alpha, x, incx)
    use fortnum_kinds, only: dp
    use fortnum_blas12, only: fortnum_zscal
    integer, intent(in) :: n, incx
    complex(dp), intent(in) :: alpha
    complex(dp), intent(inout) :: x(*)
    call fortnum_zscal(n, alpha, x, incx)
end subroutine zscal

subroutine zdscal(n, alpha, x, incx)
    use fortnum_kinds, only: dp
    use fortnum_blas12, only: fortnum_zdscal
    integer, intent(in) :: n, incx
    real(dp), intent(in) :: alpha
    complex(dp), intent(inout) :: x(*)
    call fortnum_zdscal(n, alpha, x, incx)
end subroutine zdscal

subroutine dcopy(n, x, incx, y, incy)
    use fortnum_kinds, only: dp
    use fortnum_blas12, only: fortnum_dcopy
    integer, intent(in) :: n, incx, incy
    real(dp), intent(in) :: x(*)
    real(dp), intent(inout) :: y(*)
    call fortnum_dcopy(n, x, incx, y, incy)
end subroutine dcopy

subroutine zcopy(n, x, incx, y, incy)
    use fortnum_kinds, only: dp
    use fortnum_blas12, only: fortnum_zcopy
    integer, intent(in) :: n, incx, incy
    complex(dp), intent(in) :: x(*)
    complex(dp), intent(inout) :: y(*)
    call fortnum_zcopy(n, x, incx, y, incy)
end subroutine zcopy

subroutine dswap(n, x, incx, y, incy)
    use fortnum_kinds, only: dp
    use fortnum_blas12, only: fortnum_dswap
    integer, intent(in) :: n, incx, incy
    real(dp), intent(inout) :: x(*), y(*)
    call fortnum_dswap(n, x, incx, y, incy)
end subroutine dswap

subroutine zswap(n, x, incx, y, incy)
    use fortnum_kinds, only: dp
    use fortnum_blas12, only: fortnum_zswap
    integer, intent(in) :: n, incx, incy
    complex(dp), intent(inout) :: x(*), y(*)
    call fortnum_zswap(n, x, incx, y, incy)
end subroutine zswap

subroutine drot(n, x, incx, y, incy, c, s)
    use fortnum_kinds, only: dp
    use fortnum_blas12, only: fortnum_drot
    integer, intent(in) :: n, incx, incy
    real(dp), intent(inout) :: x(*), y(*)
    real(dp), intent(in) :: c, s
    call fortnum_drot(n, x, incx, y, incy, c, s)
end subroutine drot

subroutine dgemv(trans, m, n, alpha, a, lda, x, incx, beta, y, incy)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: rejected, gemv_info
    use fortnum_blas12, only: fortnum_dgemv
    character, intent(in) :: trans
    integer, intent(in) :: m, n, lda, incx, incy
    real(dp), intent(in) :: alpha, beta, a(lda, *), x(*)
    real(dp), intent(inout) :: y(*)
    if (rejected('DGEMV ', gemv_info(trans, m, n, lda, incx, incy))) return
    call fortnum_dgemv(trans, m, n, alpha, a, lda, x, incx, beta, y, incy)
end subroutine dgemv

subroutine zgemv(trans, m, n, alpha, a, lda, x, incx, beta, y, incy)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: rejected, gemv_info
    use fortnum_blas12, only: fortnum_zgemv
    character, intent(in) :: trans
    integer, intent(in) :: m, n, lda, incx, incy
    complex(dp), intent(in) :: alpha, beta, a(lda, *), x(*)
    complex(dp), intent(inout) :: y(*)
    if (rejected('ZGEMV ', gemv_info(trans, m, n, lda, incx, incy))) return
    call fortnum_zgemv(trans, m, n, alpha, a, lda, x, incx, beta, y, incy)
end subroutine zgemv

subroutine dsymv(uplo, n, alpha, a, lda, x, incx, beta, y, incy)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: rejected, symv_info
    use fortnum_blas12, only: fortnum_dsymv
    character, intent(in) :: uplo
    integer, intent(in) :: n, lda, incx, incy
    real(dp), intent(in) :: alpha, beta, a(lda, *), x(*)
    real(dp), intent(inout) :: y(*)
    if (rejected('DSYMV ', symv_info(uplo, n, lda, incx, incy))) return
    call fortnum_dsymv(uplo, n, alpha, a, lda, x, incx, beta, y, incy)
end subroutine dsymv

subroutine zhemv(uplo, n, alpha, a, lda, x, incx, beta, y, incy)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: rejected, symv_info
    use fortnum_blas12, only: fortnum_zhemv
    character, intent(in) :: uplo
    integer, intent(in) :: n, lda, incx, incy
    complex(dp), intent(in) :: alpha, beta, a(lda, *), x(*)
    complex(dp), intent(inout) :: y(*)
    if (rejected('ZHEMV ', symv_info(uplo, n, lda, incx, incy))) return
    call fortnum_zhemv(uplo, n, alpha, a, lda, x, incx, beta, y, incy)
end subroutine zhemv

subroutine dtrsv(uplo, trans, diag, n, a, lda, x, incx)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: rejected, trsv_info
    use fortnum_blas12, only: fortnum_dtrsv
    character, intent(in) :: uplo, trans, diag
    integer, intent(in) :: n, lda, incx
    real(dp), intent(in) :: a(lda, *)
    real(dp), intent(inout) :: x(*)
    if (rejected('DTRSV ', trsv_info(uplo, trans, diag, n, lda, incx))) return
    call fortnum_dtrsv(uplo, trans, diag, n, a, lda, x, incx)
end subroutine dtrsv

subroutine ztrsv(uplo, trans, diag, n, a, lda, x, incx)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: rejected, trsv_info
    use fortnum_blas12, only: fortnum_ztrsv
    character, intent(in) :: uplo, trans, diag
    integer, intent(in) :: n, lda, incx
    complex(dp), intent(in) :: a(lda, *)
    complex(dp), intent(inout) :: x(*)
    if (rejected('ZTRSV ', trsv_info(uplo, trans, diag, n, lda, incx))) return
    call fortnum_ztrsv(uplo, trans, diag, n, a, lda, x, incx)
end subroutine ztrsv

subroutine dger(m, n, alpha, x, incx, y, incy, a, lda)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: rejected, ger_info
    use fortnum_blas12, only: fortnum_dger
    integer, intent(in) :: m, n, incx, incy, lda
    real(dp), intent(in) :: alpha, x(*), y(*)
    real(dp), intent(inout) :: a(lda, *)
    if (rejected('DGER  ', ger_info(m, n, incx, incy, lda))) return
    call fortnum_dger(m, n, alpha, x, incx, y, incy, a, lda)
end subroutine dger

subroutine zgeru(m, n, alpha, x, incx, y, incy, a, lda)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: rejected, ger_info
    use fortnum_blas12, only: fortnum_zgeru
    integer, intent(in) :: m, n, incx, incy, lda
    complex(dp), intent(in) :: alpha, x(*), y(*)
    complex(dp), intent(inout) :: a(lda, *)
    if (rejected('ZGERU ', ger_info(m, n, incx, incy, lda))) return
    call fortnum_zgeru(m, n, alpha, x, incx, y, incy, a, lda)
end subroutine zgeru

subroutine zgerc(m, n, alpha, x, incx, y, incy, a, lda)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: rejected, ger_info
    use fortnum_blas12, only: fortnum_zgerc
    integer, intent(in) :: m, n, incx, incy, lda
    complex(dp), intent(in) :: alpha, x(*), y(*)
    complex(dp), intent(inout) :: a(lda, *)
    if (rejected('ZGERC ', ger_info(m, n, incx, incy, lda))) return
    call fortnum_zgerc(m, n, alpha, x, incx, y, incy, a, lda)
end subroutine zgerc

subroutine ztrsm(side, uplo, transa, diag, m, n, alpha, a, lda, b, ldb)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: rejected, trsm_info
    use fortnum_blas3, only: fortnum_ztrsm
    character, intent(in) :: side, uplo, transa, diag
    integer, intent(in) :: m, n, lda, ldb
    complex(dp), intent(in) :: alpha, a(lda, *)
    complex(dp), intent(inout) :: b(ldb, *)
    if (rejected('ZTRSM ', trsm_info(side, uplo, transa, diag, m, n, lda, ldb))) return
    call fortnum_ztrsm(side, uplo, transa, diag, m, n, alpha, a, lda, b, ldb)
end subroutine ztrsm

subroutine dtrmm(side, uplo, transa, diag, m, n, alpha, a, lda, b, ldb)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: rejected, trsm_info
    use fortnum_blas3, only: fortnum_dtrmm
    character, intent(in) :: side, uplo, transa, diag
    integer, intent(in) :: m, n, lda, ldb
    real(dp), intent(in) :: alpha, a(lda, *)
    real(dp), intent(inout) :: b(ldb, *)
    if (rejected('DTRMM ', trsm_info(side, uplo, transa, diag, m, n, lda, ldb))) return
    call fortnum_dtrmm(side, uplo, transa, diag, m, n, alpha, a, lda, b, ldb)
end subroutine dtrmm

subroutine ztrmm(side, uplo, transa, diag, m, n, alpha, a, lda, b, ldb)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: rejected, trsm_info
    use fortnum_blas3, only: fortnum_ztrmm
    character, intent(in) :: side, uplo, transa, diag
    integer, intent(in) :: m, n, lda, ldb
    complex(dp), intent(in) :: alpha, a(lda, *)
    complex(dp), intent(inout) :: b(ldb, *)
    if (rejected('ZTRMM ', trsm_info(side, uplo, transa, diag, m, n, lda, ldb))) return
    call fortnum_ztrmm(side, uplo, transa, diag, m, n, alpha, a, lda, b, ldb)
end subroutine ztrmm

subroutine dsyrk(uplo, trans, n, k, alpha, a, lda, beta, c, ldc)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: rejected, rank_k_info
    use fortnum_blas3, only: fortnum_dsyrk
    character, intent(in) :: uplo, trans
    integer, intent(in) :: n, k, lda, ldc
    real(dp), intent(in) :: alpha, beta, a(lda, *)
    real(dp), intent(inout) :: c(ldc, *)
    if (rejected('DSYRK ', rank_k_info(uplo, trans, n, k, lda, ldc, .false.))) return
    call fortnum_dsyrk(uplo, trans, n, k, alpha, a, lda, beta, c, ldc)
end subroutine dsyrk

subroutine dsyr2k(uplo, trans, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: rejected, rank_k_info
    use fortnum_blas3, only: fortnum_dsyr2k
    character, intent(in) :: uplo, trans
    integer, intent(in) :: n, k, lda, ldb, ldc
    real(dp), intent(in) :: alpha, beta, a(lda, *), b(ldb, *)
    real(dp), intent(inout) :: c(ldc, *)
    if (rejected('DSYR2K', rank_k_info(uplo, trans, n, k, lda, ldc, .false., ldb))) return
    call fortnum_dsyr2k(uplo, trans, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
end subroutine dsyr2k

subroutine zherk(uplo, trans, n, k, alpha, a, lda, beta, c, ldc)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: rejected, rank_k_info
    use fortnum_blas3, only: fortnum_zherk
    character, intent(in) :: uplo, trans
    integer, intent(in) :: n, k, lda, ldc
    real(dp), intent(in) :: alpha, beta
    complex(dp), intent(in) :: a(lda, *)
    complex(dp), intent(inout) :: c(ldc, *)
    if (rejected('ZHERK ', rank_k_info(uplo, trans, n, k, lda, ldc, .true.))) return
    call fortnum_zherk(uplo, trans, n, k, alpha, a, lda, beta, c, ldc)
end subroutine zherk

subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_lu, only: fortnum_dgesv
    integer, intent(in) :: n, nrhs, lda, ldb
    real(dp), intent(inout) :: a(lda, *), b(ldb, *)
    integer, intent(out) :: ipiv(*), info
    call fortnum_dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
    if (info < 0) call xerbla('DGESV ', -info)
end subroutine dgesv

subroutine zgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_lu, only: fortnum_zgesv
    integer, intent(in) :: n, nrhs, lda, ldb
    complex(dp), intent(inout) :: a(lda, *), b(ldb, *)
    integer, intent(out) :: ipiv(*), info
    call fortnum_zgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
    if (info < 0) call xerbla('ZGESV ', -info)
end subroutine zgesv

subroutine dgetrf(m, n, a, lda, ipiv, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_lu, only: fortnum_dgetrf
    integer, intent(in) :: m, n, lda
    real(dp), intent(inout) :: a(lda, *)
    integer, intent(out) :: ipiv(*), info
    call fortnum_dgetrf(m, n, a, lda, ipiv, info)
    if (info < 0) call xerbla('DGETRF', -info)
end subroutine dgetrf

subroutine zgetrf(m, n, a, lda, ipiv, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_lu, only: fortnum_zgetrf
    integer, intent(in) :: m, n, lda
    complex(dp), intent(inout) :: a(lda, *)
    integer, intent(out) :: ipiv(*), info
    call fortnum_zgetrf(m, n, a, lda, ipiv, info)
    if (info < 0) call xerbla('ZGETRF', -info)
end subroutine zgetrf

subroutine dgetrs(trans, n, nrhs, a, lda, ipiv, b, ldb, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_lu, only: fortnum_dgetrs
    character, intent(in) :: trans
    integer, intent(in) :: n, nrhs, lda, ldb, ipiv(*)
    real(dp), intent(in) :: a(lda, *)
    real(dp), intent(inout) :: b(ldb, *)
    integer, intent(out) :: info
    call fortnum_dgetrs(trans, n, nrhs, a, lda, ipiv, b, ldb, info)
    if (info < 0) call xerbla('DGETRS', -info)
end subroutine dgetrs

subroutine zgetrs(trans, n, nrhs, a, lda, ipiv, b, ldb, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_lu, only: fortnum_zgetrs
    character, intent(in) :: trans
    integer, intent(in) :: n, nrhs, lda, ldb, ipiv(*)
    complex(dp), intent(in) :: a(lda, *)
    complex(dp), intent(inout) :: b(ldb, *)
    integer, intent(out) :: info
    call fortnum_zgetrs(trans, n, nrhs, a, lda, ipiv, b, ldb, info)
    if (info < 0) call xerbla('ZGETRS', -info)
end subroutine zgetrs

subroutine dpbsv(uplo, n, kd, nrhs, ab, ldab, b, ldb, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_band_chol, only: fortnum_dpbsv
    character, intent(in) :: uplo
    integer, intent(in) :: n, kd, nrhs, ldab, ldb
    real(dp), intent(inout) :: ab(ldab, *), b(ldb, *)
    integer, intent(out) :: info
    call fortnum_dpbsv(uplo, n, kd, nrhs, ab, ldab, b, ldb, info)
    if (info < 0) call xerbla('DPBSV ', -info)
end subroutine dpbsv

subroutine dpbtrf(uplo, n, kd, ab, ldab, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_band_chol, only: fortnum_dpbtrf
    character, intent(in) :: uplo
    integer, intent(in) :: n, kd, ldab
    real(dp), intent(inout) :: ab(ldab, *)
    integer, intent(out) :: info
    call fortnum_dpbtrf(uplo, n, kd, ab, ldab, info)
    if (info < 0) call xerbla('DPBTRF', -info)
end subroutine dpbtrf

subroutine dpbtrs(uplo, n, kd, nrhs, ab, ldab, b, ldb, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_band_chol, only: fortnum_dpbtrs
    character, intent(in) :: uplo
    integer, intent(in) :: n, kd, nrhs, ldab, ldb
    real(dp), intent(in) :: ab(ldab, *)
    real(dp), intent(inout) :: b(ldb, *)
    integer, intent(out) :: info
    call fortnum_dpbtrs(uplo, n, kd, nrhs, ab, ldab, b, ldb, info)
    if (info < 0) call xerbla('DPBTRS', -info)
end subroutine dpbtrs

subroutine dgbsv(n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_lu, only: fortnum_dgbsv
    integer, intent(in) :: n, kl, ku, nrhs, ldab, ldb
    real(dp), intent(inout) :: ab(ldab, *), b(ldb, *)
    integer, intent(out) :: ipiv(*), info
    call fortnum_dgbsv(n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info)
    if (info < 0) call xerbla('DGBSV ', -info)
end subroutine dgbsv

subroutine zgbsv(n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_lu, only: fortnum_zgbsv
    integer, intent(in) :: n, kl, ku, nrhs, ldab, ldb
    complex(dp), intent(inout) :: ab(ldab, *), b(ldb, *)
    integer, intent(out) :: ipiv(*), info
    call fortnum_zgbsv(n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info)
    if (info < 0) call xerbla('ZGBSV ', -info)
end subroutine zgbsv

subroutine dgbtrf(m, n, kl, ku, ab, ldab, ipiv, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_lu, only: fortnum_dgbtrf
    integer, intent(in) :: m, n, kl, ku, ldab
    real(dp), intent(inout) :: ab(ldab, *)
    integer, intent(out) :: ipiv(*), info
    call fortnum_dgbtrf(m, n, kl, ku, ab, ldab, ipiv, info)
    if (info < 0) call xerbla('DGBTRF', -info)
end subroutine dgbtrf

subroutine zgbtrf(m, n, kl, ku, ab, ldab, ipiv, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_lu, only: fortnum_zgbtrf
    integer, intent(in) :: m, n, kl, ku, ldab
    complex(dp), intent(inout) :: ab(ldab, *)
    integer, intent(out) :: ipiv(*), info
    call fortnum_zgbtrf(m, n, kl, ku, ab, ldab, ipiv, info)
    if (info < 0) call xerbla('ZGBTRF', -info)
end subroutine zgbtrf

subroutine dgbtrs(trans, n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_lu, only: fortnum_dgbtrs
    character, intent(in) :: trans
    integer, intent(in) :: n, kl, ku, nrhs, ldab, ldb, ipiv(*)
    real(dp), intent(in) :: ab(ldab, *)
    real(dp), intent(inout) :: b(ldb, *)
    integer, intent(out) :: info
    call fortnum_dgbtrs(trans, n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info)
    if (info < 0) call xerbla('DGBTRS', -info)
end subroutine dgbtrs

subroutine zgbtrs(trans, n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_lu, only: fortnum_zgbtrs
    character, intent(in) :: trans
    integer, intent(in) :: n, kl, ku, nrhs, ldab, ldb, ipiv(*)
    complex(dp), intent(in) :: ab(ldab, *)
    complex(dp), intent(inout) :: b(ldb, *)
    integer, intent(out) :: info
    call fortnum_zgbtrs(trans, n, kl, ku, nrhs, ab, ldab, ipiv, b, ldb, info)
    if (info < 0) call xerbla('ZGBTRS', -info)
end subroutine zgbtrs

subroutine dpotrf(uplo, n, a, lda, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_chol, only: fortnum_dpotrf
    character, intent(in) :: uplo
    integer, intent(in) :: n, lda
    real(dp), intent(inout) :: a(lda, *)
    integer, intent(out) :: info
    call fortnum_dpotrf(uplo, n, a, lda, info)
    if (info < 0) call xerbla('DPOTRF', -info)
end subroutine dpotrf

subroutine dpotrs(uplo, n, nrhs, a, lda, b, ldb, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_chol, only: fortnum_dpotrs
    character, intent(in) :: uplo
    integer, intent(in) :: n, nrhs, lda, ldb
    real(dp), intent(in) :: a(lda, *)
    real(dp), intent(inout) :: b(ldb, *)
    integer, intent(out) :: info
    call fortnum_dpotrs(uplo, n, nrhs, a, lda, b, ldb, info)
    if (info < 0) call xerbla('DPOTRS', -info)
end subroutine dpotrs

subroutine dposv(uplo, n, nrhs, a, lda, b, ldb, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_chol, only: fortnum_dposv
    character, intent(in) :: uplo
    integer, intent(in) :: n, nrhs, lda, ldb
    real(dp), intent(inout) :: a(lda, *), b(ldb, *)
    integer, intent(out) :: info
    call fortnum_dposv(uplo, n, nrhs, a, lda, b, ldb, info)
    if (info < 0) call xerbla('DPOSV ', -info)
end subroutine dposv

subroutine zposv(uplo, n, nrhs, a, lda, b, ldb, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_chol, only: fortnum_zposv
    character, intent(in) :: uplo
    integer, intent(in) :: n, nrhs, lda, ldb
    complex(dp), intent(inout) :: a(lda, *), b(ldb, *)
    integer, intent(out) :: info
    call fortnum_zposv(uplo, n, nrhs, a, lda, b, ldb, info)
    if (info < 0) call xerbla('ZPOSV ', -info)
end subroutine zposv

subroutine dpstrf(uplo, n, a, lda, piv, rank, tol, work, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_chol, only: fortnum_dpstrf
    character, intent(in) :: uplo
    integer, intent(in) :: n, lda
    real(dp), intent(inout) :: a(lda, *)
    integer, intent(out) :: piv(*), rank, info
    real(dp), intent(in) :: tol
    real(dp), intent(out) :: work(*)
    call fortnum_dpstrf(uplo, n, a, lda, piv, rank, tol, work, info)
    if (info < 0) call xerbla('DPSTRF', -info)
end subroutine dpstrf

subroutine dgeqrf(m, n, a, lda, tau, work, lwork, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_qr, only: fortnum_dgeqrf
    integer, intent(in) :: m, n, lda, lwork
    real(dp), intent(inout) :: a(lda, *)
    real(dp), intent(out) :: tau(*), work(*)
    integer, intent(out) :: info
    call fortnum_dgeqrf(m, n, a, lda, tau, work, lwork, info)
    if (info < 0) call xerbla('DGEQRF', -info)
end subroutine dgeqrf

subroutine dgeqp3(m, n, a, lda, jpvt, tau, work, lwork, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_qr, only: fortnum_dgeqp3
    integer, intent(in) :: m, n, lda, lwork
    real(dp), intent(inout) :: a(lda, *), work(*)
    integer, intent(inout) :: jpvt(*)
    real(dp), intent(out) :: tau(*)
    integer, intent(out) :: info
    call fortnum_dgeqp3(m, n, a, lda, jpvt, tau, work, lwork, info)
    if (info < 0) call xerbla('DGEQP3', -info)
end subroutine dgeqp3

subroutine dorgqr(m, n, k, a, lda, tau, work, lwork, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_qr, only: fortnum_dorgqr
    integer, intent(in) :: m, n, k, lda, lwork
    real(dp), intent(inout) :: a(lda, *), work(*)
    real(dp), intent(in) :: tau(*)
    integer, intent(out) :: info
    call fortnum_dorgqr(m, n, k, a, lda, tau, work, lwork, info)
    if (info < 0) call xerbla('DORGQR', -info)
end subroutine dorgqr

subroutine dormqr(side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_qr, only: fortnum_dormqr
    character, intent(in) :: side, trans
    integer, intent(in) :: m, n, k, lda, ldc, lwork
    real(dp), intent(in) :: a(lda, *), tau(*)
    real(dp), intent(inout) :: c(ldc, *)
    real(dp), intent(out) :: work(*)
    integer, intent(out) :: info
    call fortnum_dormqr(side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork, info)
    if (info < 0) call xerbla('DORMQR', -info)
end subroutine dormqr

subroutine dgels(trans, m, n, nrhs, a, lda, b, ldb, work, lwork, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_qr, only: fortnum_dgels
    character, intent(in) :: trans
    integer, intent(in) :: m, n, nrhs, lda, ldb, lwork
    real(dp), intent(inout) :: a(lda, *), b(ldb, *)
    real(dp), intent(out) :: work(*)
    integer, intent(out) :: info
    call fortnum_dgels(trans, m, n, nrhs, a, lda, b, ldb, work, lwork, info)
    if (info < 0) call xerbla('DGELS ', -info)
end subroutine dgels

subroutine dsyev(jobz, uplo, n, a, lda, w, work, lwork, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_syev, only: fortnum_dsyev
    character, intent(in) :: jobz, uplo
    integer, intent(in) :: n, lda, lwork
    real(dp), intent(inout) :: a(lda, *)
    real(dp), intent(out) :: w(*), work(*)
    integer, intent(out) :: info
    call fortnum_dsyev(jobz, uplo, n, a, lda, w, work, lwork, info)
    if (info < 0) call xerbla('DSYEV ', -info)
end subroutine dsyev

subroutine dsyevd(jobz, uplo, n, a, lda, w, work, lwork, iwork, liwork, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_syev, only: fortnum_dsyevd
    character, intent(in) :: jobz, uplo
    integer, intent(in) :: n, lda, lwork, liwork
    real(dp), intent(inout) :: a(lda, *)
    real(dp), intent(out) :: w(*), work(*)
    integer, intent(out) :: iwork(*), info
    call fortnum_dsyevd(jobz, uplo, n, a, lda, w, work, lwork, iwork, liwork, info)
    if (info < 0) call xerbla('DSYEVD', -info)
end subroutine dsyevd

subroutine dstedc(compz, n, d, e, z, ldz, work, lwork, iwork, liwork, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_syev, only: fortnum_dstedc
    character, intent(in) :: compz
    integer, intent(in) :: n, ldz, lwork, liwork
    real(dp), intent(inout) :: d(*), e(*), z(ldz, *)
    real(dp), intent(out) :: work(*)
    integer, intent(out) :: iwork(*), info
    call fortnum_dstedc(compz, n, d, e, z, ldz, work, lwork, iwork, liwork, info)
    if (info < 0) call xerbla('DSTEDC', -info)
end subroutine dstedc

subroutine dsbevd(jobz, uplo, n, kd, ab, ldab, w, z, ldz, work, lwork, iwork, liwork, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_syev, only: fortnum_dsbevd
    character, intent(in) :: jobz, uplo
    integer, intent(in) :: n, kd, ldab, ldz, lwork, liwork
    real(dp), intent(inout) :: ab(ldab, *)
    real(dp), intent(out) :: w(*), z(ldz, *), work(*)
    integer, intent(out) :: iwork(*), info
    call fortnum_dsbevd(jobz, uplo, n, kd, ab, ldab, w, z, ldz, work, lwork, iwork, liwork, info)
    if (info < 0) call xerbla('DSBEVD', -info)
end subroutine dsbevd

subroutine dsbevx(jobz, range, uplo, n, kd, ab, ldab, q, ldq, vl, vu, il, iu, abstol, m, w, &
        z, ldz, work, iwork, ifail, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_syev, only: fortnum_dsbevx
    character, intent(in) :: jobz, range, uplo
    integer, intent(in) :: n, kd, ldab, ldq, il, iu, ldz
    real(dp), intent(inout) :: ab(ldab, *)
    real(dp), intent(out) :: q(ldq, *), w(*), z(ldz, *), work(*)
    real(dp), intent(in) :: vl, vu, abstol
    integer, intent(out) :: m, iwork(*), ifail(*), info
    call fortnum_dsbevx(jobz, range, uplo, n, kd, ab, ldab, q, ldq, vl, vu, il, iu, abstol, m, w, &
        z, ldz, work, iwork, ifail, info)
    if (info < 0) call xerbla('DSBEVX', -info)
end subroutine dsbevx

subroutine dgeev(jobvl, jobvr, n, a, lda, wr, wi, vl, ldvl, vr, ldvr, work, lwork, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_geev, only: fortnum_dgeev
    character, intent(in) :: jobvl, jobvr
    integer, intent(in) :: n, lda, ldvl, ldvr, lwork
    real(dp), intent(inout) :: a(lda, *)
    real(dp), intent(out) :: wr(*), wi(*), vl(ldvl, *), vr(ldvr, *), work(*)
    integer, intent(out) :: info
    call fortnum_dgeev(jobvl, jobvr, n, a, lda, wr, wi, vl, ldvl, vr, ldvr, work, lwork, info)
    if (info < 0) call xerbla('DGEEV ', -info)
end subroutine dgeev

subroutine zgeev(jobvl, jobvr, n, a, lda, w, vl, ldvl, vr, ldvr, work, lwork, rwork, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_geev, only: fortnum_zgeev
    character, intent(in) :: jobvl, jobvr
    integer, intent(in) :: n, lda, ldvl, ldvr, lwork
    complex(dp), intent(inout) :: a(lda, *)
    complex(dp), intent(out) :: w(*), vl(ldvl, *), vr(ldvr, *), work(*)
    real(dp), intent(out) :: rwork(*)
    integer, intent(out) :: info
    call fortnum_zgeev(jobvl, jobvr, n, a, lda, w, vl, ldvl, vr, ldvr, work, lwork, rwork, info)
    if (info < 0) call xerbla('ZGEEV ', -info)
end subroutine zgeev

subroutine dgesvd(jobu, jobvt, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_svd, only: fortnum_dgesvd
    character, intent(in) :: jobu, jobvt
    integer, intent(in) :: m, n, lda, ldu, ldvt, lwork
    real(dp), intent(inout) :: a(lda, *)
    real(dp), intent(out) :: s(*), u(ldu, *), vt(ldvt, *), work(*)
    integer, intent(out) :: info
    call fortnum_dgesvd(jobu, jobvt, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, info)
    if (info < 0) call xerbla('DGESVD', -info)
end subroutine dgesvd

subroutine dgesdd(jobz, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, iwork, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_svd, only: fortnum_dgesdd
    character, intent(in) :: jobz
    integer, intent(in) :: m, n, lda, ldu, ldvt, lwork
    real(dp), intent(inout) :: a(lda, *)
    real(dp), intent(out) :: s(*), u(ldu, *), vt(ldvt, *), work(*)
    integer, intent(out) :: iwork(*), info
    call fortnum_dgesdd(jobz, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, iwork, info)
    if (info < 0) call xerbla('DGESDD', -info)
end subroutine dgesdd

subroutine dgelss(m, n, nrhs, a, lda, b, ldb, s, rcond, rank, work, lwork, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_svd, only: fortnum_dgelss
    integer, intent(in) :: m, n, nrhs, lda, ldb, lwork
    real(dp), intent(inout) :: a(lda, *), b(ldb, *)
    real(dp), intent(out) :: s(*), work(*)
    real(dp), intent(in) :: rcond
    integer, intent(out) :: rank, info
    call fortnum_dgelss(m, n, nrhs, a, lda, b, ldb, s, rcond, rank, work, lwork, info)
    if (info < 0) call xerbla('DGELSS', -info)
end subroutine dgelss

subroutine dgelsd(m, n, nrhs, a, lda, b, ldb, s, rcond, rank, work, lwork, iwork, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_svd, only: fortnum_dgelsd
    integer, intent(in) :: m, n, nrhs, lda, ldb, lwork
    real(dp), intent(inout) :: a(lda, *), b(ldb, *)
    real(dp), intent(out) :: s(*), work(*)
    real(dp), intent(in) :: rcond
    integer, intent(out) :: rank, iwork(*), info
    call fortnum_dgelsd(m, n, nrhs, a, lda, b, ldb, s, rcond, rank, work, lwork, iwork, info)
    if (info < 0) call xerbla('DGELSD', -info)
end subroutine dgelsd

subroutine zpotrf(uplo, n, a, lda, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_chol, only: fortnum_zpotrf
    character, intent(in) :: uplo
    integer, intent(in) :: n, lda
    complex(dp), intent(inout) :: a(lda, *)
    integer, intent(out) :: info
    call fortnum_zpotrf(uplo, n, a, lda, info)
    if (info < 0) call xerbla('ZPOTRF', -info)
end subroutine zpotrf

subroutine dpotri(uplo, n, a, lda, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_chol, only: fortnum_dpotri
    character, intent(in) :: uplo
    integer, intent(in) :: n, lda
    real(dp), intent(inout) :: a(lda, *)
    integer, intent(out) :: info
    call fortnum_dpotri(uplo, n, a, lda, info)
    if (info < 0) call xerbla('DPOTRI', -info)
end subroutine dpotri

subroutine dsytrf(uplo, n, a, lda, ipiv, work, lwork, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_ldlt, only: fortnum_dsytrf
    character, intent(in) :: uplo
    integer, intent(in) :: n, lda, lwork
    real(dp), intent(inout) :: a(lda, *), work(*)
    integer, intent(out) :: ipiv(*), info
    call fortnum_dsytrf(uplo, n, a, lda, ipiv, work, lwork, info)
    if (info < 0) call xerbla('DSYTRF', -info)
end subroutine dsytrf

subroutine dgtsv(n, nrhs, dl, d, du, b, ldb, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_gtsv, only: fortnum_dgtsv
    integer, intent(in) :: n, nrhs, ldb
    real(dp), intent(inout) :: dl(*), d(*), du(*), b(ldb, *)
    integer, intent(out) :: info
    call fortnum_dgtsv(n, nrhs, dl, d, du, b, ldb, info)
    if (info < 0) call xerbla('DGTSV ', -info)
end subroutine dgtsv

subroutine zgtsv(n, nrhs, dl, d, du, b, ldb, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_gtsv, only: fortnum_zgtsv
    integer, intent(in) :: n, nrhs, ldb
    complex(dp), intent(inout) :: dl(*), d(*), du(*), b(ldb, *)
    integer, intent(out) :: info
    call fortnum_zgtsv(n, nrhs, dl, d, du, b, ldb, info)
    if (info < 0) call xerbla('ZGTSV ', -info)
end subroutine zgtsv

subroutine zgecon(norm, n, a, lda, anorm, rcond, work, rwork, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_refine, only: fortnum_zgecon
    character, intent(in) :: norm
    integer, intent(in) :: n, lda
    complex(dp), intent(in) :: a(lda, *)
    real(dp), intent(in) :: anorm
    real(dp), intent(out) :: rcond
    complex(dp), intent(inout) :: work(*)
    real(dp), intent(inout) :: rwork(*)
    integer, intent(out) :: info
    call fortnum_zgecon(norm, n, a, lda, anorm, rcond, work, rwork, info)
    if (info < 0) call xerbla('ZGECON', -info)
end subroutine zgecon

subroutine zgeqrf(m, n, a, lda, tau, work, lwork, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_qr, only: fortnum_zgeqrf
    integer, intent(in) :: m, n, lda, lwork
    complex(dp), intent(inout) :: a(lda, *), work(*)
    complex(dp), intent(out) :: tau(*)
    integer, intent(out) :: info
    call fortnum_zgeqrf(m, n, a, lda, tau, work, lwork, info)
    if (info < 0) call xerbla('ZGEQRF', -info)
end subroutine zgeqrf

subroutine zungqr(m, n, k, a, lda, tau, work, lwork, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_qr, only: fortnum_zungqr
    integer, intent(in) :: m, n, k, lda, lwork
    complex(dp), intent(inout) :: a(lda, *), work(*)
    complex(dp), intent(in) :: tau(*)
    integer, intent(out) :: info
    call fortnum_zungqr(m, n, k, a, lda, tau, work, lwork, info)
    if (info < 0) call xerbla('ZUNGQR', -info)
end subroutine zungqr

subroutine dsygv(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lwork, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_syev, only: fortnum_dsygv
    integer, intent(in) :: itype, n, lda, ldb, lwork
    character, intent(in) :: jobz, uplo
    real(dp), intent(inout) :: a(lda, *), b(ldb, *), work(*)
    real(dp), intent(out) :: w(*)
    integer, intent(out) :: info
    call fortnum_dsygv(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lwork, info)
    if (info < 0) call xerbla('DSYGV ', -info)
end subroutine dsygv

subroutine zheev(jobz, uplo, n, a, lda, w, work, lwork, rwork, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_syev, only: fortnum_zheev
    character, intent(in) :: jobz, uplo
    integer, intent(in) :: n, lda, lwork
    complex(dp), intent(inout) :: a(lda, *), work(*)
    real(dp), intent(out) :: w(*)
    real(dp), intent(inout) :: rwork(*)
    integer, intent(out) :: info
    call fortnum_zheev(jobz, uplo, n, a, lda, w, work, lwork, rwork, info)
    if (info < 0) call xerbla('ZHEEV ', -info)
end subroutine zheev

subroutine zhegv(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lwork, rwork, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_syev, only: fortnum_zhegv
    integer, intent(in) :: itype, n, lda, ldb, lwork
    character, intent(in) :: jobz, uplo
    complex(dp), intent(inout) :: a(lda, *), b(ldb, *), work(*)
    real(dp), intent(out) :: w(*)
    real(dp), intent(inout) :: rwork(*)
    integer, intent(out) :: info
    call fortnum_zhegv(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lwork, rwork, info)
    if (info < 0) call xerbla('ZHEGV ', -info)
end subroutine zhegv

subroutine zggev(jobvl, jobvr, n, a, lda, b, ldb, alpha, beta, vl, ldvl, vr, ldvr, work, lwork, rwork, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_ggev, only: fortnum_zggev
    character, intent(in) :: jobvl, jobvr
    integer, intent(in) :: n, lda, ldb, ldvl, ldvr, lwork
    complex(dp), intent(inout) :: a(lda, *), b(ldb, *)
    complex(dp), intent(out) :: alpha(*), beta(*), vl(ldvl, *), vr(ldvr, *), work(*)
    real(dp), intent(out) :: rwork(*)
    integer, intent(out) :: info
    call fortnum_zggev(jobvl, jobvr, n, a, lda, b, ldb, alpha, beta, vl, ldvl, vr, ldvr, work, lwork, rwork, info)
    if (info < 0) call xerbla('ZGGEV ', -info)
end subroutine zggev

subroutine zgesvd(jobu, jobvt, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, rwork, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_svd, only: fortnum_zgesvd
    character, intent(in) :: jobu, jobvt
    integer, intent(in) :: m, n, lda, ldu, ldvt, lwork
    complex(dp), intent(inout) :: a(lda, *)
    real(dp), intent(out) :: s(*), rwork(*)
    complex(dp), intent(out) :: u(ldu, *), vt(ldvt, *), work(*)
    integer, intent(out) :: info
    call fortnum_zgesvd(jobu, jobvt, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, rwork, info)
    if (info < 0) call xerbla('ZGESVD', -info)
end subroutine zgesvd

subroutine dgetri(n, a, lda, ipiv, work, lwork, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_lu, only: fortnum_dgetri
    integer, intent(in) :: n, lda, lwork
    real(dp), intent(inout) :: a(lda, *)
    integer, intent(in) :: ipiv(*)
    real(dp), intent(out) :: work(*)
    integer, intent(out) :: info
    call fortnum_dgetri(n, a, lda, ipiv, work, lwork, info)
    if (info < 0) call xerbla('DGETRI', -info)
end subroutine dgetri

subroutine zgetri(n, a, lda, ipiv, work, lwork, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_lu, only: fortnum_zgetri
    integer, intent(in) :: n, lda, lwork
    complex(dp), intent(inout) :: a(lda, *)
    integer, intent(in) :: ipiv(*)
    complex(dp), intent(out) :: work(*)
    integer, intent(out) :: info
    call fortnum_zgetri(n, a, lda, ipiv, work, lwork, info)
    if (info < 0) call xerbla('ZGETRI', -info)
end subroutine zgetri

subroutine dtrtri(uplo, diag, n, a, lda, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_chol, only: fortnum_dtrtri
    character, intent(in) :: uplo, diag
    integer, intent(in) :: n, lda
    real(dp), intent(inout) :: a(lda, *)
    integer, intent(out) :: info
    call fortnum_dtrtri(uplo, diag, n, a, lda, info)
    if (info < 0) call xerbla('DTRTRI', -info)
end subroutine dtrtri

subroutine ztrtri(uplo, diag, n, a, lda, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_chol, only: fortnum_ztrtri
    character, intent(in) :: uplo, diag
    integer, intent(in) :: n, lda
    complex(dp), intent(inout) :: a(lda, *)
    integer, intent(out) :: info
    call fortnum_ztrtri(uplo, diag, n, a, lda, info)
    if (info < 0) call xerbla('ZTRTRI', -info)
end subroutine ztrtri

subroutine dtrtrs(uplo, trans, diag, n, nrhs, a, lda, b, ldb, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_chol, only: fortnum_dtrtrs
    character, intent(in) :: uplo, trans, diag
    integer, intent(in) :: n, nrhs, lda, ldb
    real(dp), intent(in) :: a(lda, *)
    real(dp), intent(inout) :: b(ldb, *)
    integer, intent(out) :: info
    call fortnum_dtrtrs(uplo, trans, diag, n, nrhs, a, lda, b, ldb, info)
    if (info < 0) call xerbla('DTRTRS', -info)
end subroutine dtrtrs

subroutine ztrtrs(uplo, trans, diag, n, nrhs, a, lda, b, ldb, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_chol, only: fortnum_ztrtrs
    character, intent(in) :: uplo, trans, diag
    integer, intent(in) :: n, nrhs, lda, ldb
    complex(dp), intent(in) :: a(lda, *)
    complex(dp), intent(inout) :: b(ldb, *)
    integer, intent(out) :: info
    call fortnum_ztrtrs(uplo, trans, diag, n, nrhs, a, lda, b, ldb, info)
    if (info < 0) call xerbla('ZTRTRS', -info)
end subroutine ztrtrs

subroutine dpocon(uplo, n, a, lda, anorm, rcond, work, iwork, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_chol, only: fortnum_dpocon
    character, intent(in) :: uplo
    integer, intent(in) :: n, lda
    real(dp), intent(in) :: a(lda, *), anorm
    real(dp), intent(out) :: rcond, work(*)
    integer, intent(out) :: iwork(*), info
    call fortnum_dpocon(uplo, n, a, lda, anorm, rcond, work, iwork, info)
    if (info < 0) call xerbla('DPOCON', -info)
end subroutine dpocon

subroutine dgebal(job, n, a, lda, ilo, ihi, scale, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_geev, only: fortnum_dgebal
    character, intent(in) :: job
    integer, intent(in) :: n, lda
    real(dp), intent(inout) :: a(lda, *)
    integer, intent(out) :: ilo, ihi, info
    real(dp), intent(out) :: scale(*)
    call fortnum_dgebal(job, n, a, lda, ilo, ihi, scale, info)
    if (info < 0) call xerbla('DGEBAL', -info)
end subroutine dgebal

subroutine zgebal(job, n, a, lda, ilo, ihi, scale, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_geev, only: fortnum_zgebal
    character, intent(in) :: job
    integer, intent(in) :: n, lda
    complex(dp), intent(inout) :: a(lda, *)
    integer, intent(out) :: ilo, ihi, info
    real(dp), intent(out) :: scale(*)
    call fortnum_zgebal(job, n, a, lda, ilo, ihi, scale, info)
    if (info < 0) call xerbla('ZGEBAL', -info)
end subroutine zgebal

subroutine dgebak(job, side, n, ilo, ihi, scale, m, v, ldv, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_geev, only: fortnum_dgebak
    character, intent(in) :: job, side
    integer, intent(in) :: n, ilo, ihi, m, ldv
    real(dp), intent(in) :: scale(*)
    real(dp), intent(inout) :: v(ldv, *)
    integer, intent(out) :: info
    call fortnum_dgebak(job, side, n, ilo, ihi, scale, m, v, ldv, info)
    if (info < 0) call xerbla('DGEBAK', -info)
end subroutine dgebak

subroutine zgebak(job, side, n, ilo, ihi, scale, m, v, ldv, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_geev, only: fortnum_zgebak
    character, intent(in) :: job, side
    integer, intent(in) :: n, ilo, ihi, m, ldv
    real(dp), intent(in) :: scale(*)
    complex(dp), intent(inout) :: v(ldv, *)
    integer, intent(out) :: info
    call fortnum_zgebak(job, side, n, ilo, ihi, scale, m, v, ldv, info)
    if (info < 0) call xerbla('ZGEBAK', -info)
end subroutine zgebak

subroutine dgehrd(n, ilo, ihi, a, lda, tau, work, lwork, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_geev, only: fortnum_dgehrd
    integer, intent(in) :: n, ilo, ihi, lda, lwork
    real(dp), intent(inout) :: a(lda, *)
    real(dp), intent(out) :: tau(*), work(*)
    integer, intent(out) :: info
    call fortnum_dgehrd(n, ilo, ihi, a, lda, tau, work, lwork, info)
    if (info < 0) call xerbla('DGEHRD', -info)
end subroutine dgehrd

subroutine zgehrd(n, ilo, ihi, a, lda, tau, work, lwork, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_geev, only: fortnum_zgehrd
    integer, intent(in) :: n, ilo, ihi, lda, lwork
    complex(dp), intent(inout) :: a(lda, *)
    complex(dp), intent(out) :: tau(*), work(*)
    integer, intent(out) :: info
    call fortnum_zgehrd(n, ilo, ihi, a, lda, tau, work, lwork, info)
    if (info < 0) call xerbla('ZGEHRD', -info)
end subroutine zgehrd

subroutine dorghr(n, ilo, ihi, a, lda, tau, work, lwork, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_geev, only: fortnum_dorghr
    integer, intent(in) :: n, ilo, ihi, lda, lwork
    real(dp), intent(inout) :: a(lda, *)
    real(dp), intent(in) :: tau(*)
    real(dp), intent(out) :: work(*)
    integer, intent(out) :: info
    call fortnum_dorghr(n, ilo, ihi, a, lda, tau, work, lwork, info)
    if (info < 0) call xerbla('DORGHR', -info)
end subroutine dorghr

subroutine zunghr(n, ilo, ihi, a, lda, tau, work, lwork, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_geev, only: fortnum_zunghr
    integer, intent(in) :: n, ilo, ihi, lda, lwork
    complex(dp), intent(inout) :: a(lda, *)
    complex(dp), intent(in) :: tau(*)
    complex(dp), intent(out) :: work(*)
    integer, intent(out) :: info
    call fortnum_zunghr(n, ilo, ihi, a, lda, tau, work, lwork, info)
    if (info < 0) call xerbla('ZUNGHR', -info)
end subroutine zunghr

subroutine dhseqr(job, compz, n, ilo, ihi, h, ldh, wr, wi, z, ldz, work, lwork, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_geev, only: fortnum_dhseqr
    character, intent(in) :: job, compz
    integer, intent(in) :: n, ilo, ihi, ldh, ldz, lwork
    real(dp), intent(inout) :: h(ldh, *), z(ldz, *)
    real(dp), intent(out) :: wr(*), wi(*), work(*)
    integer, intent(out) :: info
    call fortnum_dhseqr(job, compz, n, ilo, ihi, h, ldh, wr, wi, z, ldz, work, lwork, info)
    if (info < 0) call xerbla('DHSEQR', -info)
end subroutine dhseqr

subroutine zhseqr(job, compz, n, ilo, ihi, h, ldh, w, z, ldz, work, lwork, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_geev, only: fortnum_zhseqr
    character, intent(in) :: job, compz
    integer, intent(in) :: n, ilo, ihi, ldh, ldz, lwork
    complex(dp), intent(inout) :: h(ldh, *), z(ldz, *)
    complex(dp), intent(out) :: w(*), work(*)
    integer, intent(out) :: info
    call fortnum_zhseqr(job, compz, n, ilo, ihi, h, ldh, w, z, ldz, work, lwork, info)
    if (info < 0) call xerbla('ZHSEQR', -info)
end subroutine zhseqr

subroutine ztrevc(side, howmny, select, n, t, ldt, vl, ldvl, vr, ldvr, mm, m, work, rwork, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_gees, only: fortnum_ztrevc
    character, intent(in) :: side, howmny
    logical, intent(in) :: select(*)
    integer, intent(in) :: n, ldt, ldvl, ldvr, mm
    complex(dp), intent(in) :: t(ldt, *)
    complex(dp), intent(inout) :: vl(ldvl, *), vr(ldvr, *)
    integer, intent(out) :: m, info
    complex(dp), intent(out) :: work(*)
    real(dp), intent(out) :: rwork(*)
    call fortnum_ztrevc(side, howmny, select, n, t, ldt, vl, ldvl, vr, ldvr, mm, m, work, rwork, info)
    if (info < 0) call xerbla('ZTREVC', -info)
end subroutine ztrevc

subroutine dstev(jobz, n, d, e, z, ldz, work, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_syev, only: fortnum_dstev
    character, intent(in) :: jobz
    integer, intent(in) :: n, ldz
    real(dp), intent(inout) :: d(*), e(*)
    real(dp), intent(out) :: z(ldz, *), work(*)
    integer, intent(out) :: info
    call fortnum_dstev(jobz, n, d, e, z, ldz, work, info)
    if (info < 0) call xerbla('DSTEV ', -info)
end subroutine dstev

subroutine dsygst(itype, uplo, n, a, lda, b, ldb, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_syev, only: fortnum_dsygst
    integer, intent(in) :: itype, n, lda, ldb
    character, intent(in) :: uplo
    real(dp), intent(inout) :: a(lda, *)
    real(dp), intent(in) :: b(ldb, *)
    integer, intent(out) :: info
    call fortnum_dsygst(itype, uplo, n, a, lda, b, ldb, info)
    if (info < 0) call xerbla('DSYGST', -info)
end subroutine dsygst

subroutine dsytrd(uplo, n, a, lda, d, e, tau, work, lwork, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_syev, only: fortnum_dsytrd
    character, intent(in) :: uplo
    integer, intent(in) :: n, lda, lwork
    real(dp), intent(inout) :: a(lda, *)
    real(dp), intent(out) :: d(*), e(*), tau(*), work(*)
    integer, intent(out) :: info
    call fortnum_dsytrd(uplo, n, a, lda, d, e, tau, work, lwork, info)
    if (info < 0) call xerbla('DSYTRD', -info)
end subroutine dsytrd

subroutine dsytrs(uplo, n, nrhs, a, lda, ipiv, b, ldb, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_ldlt, only: fortnum_dsytrs
    character, intent(in) :: uplo
    integer, intent(in) :: n, nrhs, lda, ldb
    real(dp), intent(in) :: a(lda, *)
    integer, intent(in) :: ipiv(*)
    real(dp), intent(inout) :: b(ldb, *)
    integer, intent(out) :: info
    call fortnum_dsytrs(uplo, n, nrhs, a, lda, ipiv, b, ldb, info)
    if (info < 0) call xerbla('DSYTRS', -info)
end subroutine dsytrs

subroutine dgecon(norm, n, a, lda, anorm, rcond, work, iwork, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_refine, only: fortnum_dgecon
    character, intent(in) :: norm
    integer, intent(in) :: n, lda
    real(dp), intent(in) :: a(lda, *), anorm
    real(dp), intent(out) :: rcond, work(*)
    integer, intent(out) :: iwork(*), info
    call fortnum_dgecon(norm, n, a, lda, anorm, rcond, work, iwork, info)
    if (info < 0) call xerbla('DGECON', -info)
end subroutine dgecon

subroutine dgerfs(trans, n, nrhs, a, lda, af, ldaf, ipiv, b, ldb, x, ldx, ferr, berr, work, iwork, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_refine, only: fortnum_dgerfs
    character, intent(in) :: trans
    integer, intent(in) :: n, nrhs, lda, ldaf, ldb, ldx
    real(dp), intent(in) :: a(lda, *), af(ldaf, *), b(ldb, *)
    integer, intent(in) :: ipiv(*)
    real(dp), intent(inout) :: x(ldx, *)
    real(dp), intent(out) :: ferr(*), berr(*)
    real(dp), intent(inout) :: work(*)
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
    call fortnum_dgerfs(trans, n, nrhs, a, lda, af, ldaf, ipiv, b, ldb, x, ldx, ferr, berr, work, iwork, info)
    if (info < 0) call xerbla('DGERFS', -info)
end subroutine dgerfs

subroutine dsyrfs(uplo, n, nrhs, a, lda, af, ldaf, ipiv, b, ldb, x, ldx, ferr, berr, work, iwork, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_refine, only: fortnum_dsyrfs
    character, intent(in) :: uplo
    integer, intent(in) :: n, nrhs, lda, ldaf, ldb, ldx
    real(dp), intent(in) :: a(lda, *), af(ldaf, *), b(ldb, *)
    integer, intent(in) :: ipiv(*)
    real(dp), intent(inout) :: x(ldx, *)
    real(dp), intent(out) :: ferr(*), berr(*)
    real(dp), intent(inout) :: work(*)
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
    call fortnum_dsyrfs(uplo, n, nrhs, a, lda, af, ldaf, ipiv, b, ldb, x, ldx, ferr, berr, work, iwork, info)
    if (info < 0) call xerbla('DSYRFS', -info)
end subroutine dsyrfs

subroutine dgesvx(fact, trans, n, nrhs, a, lda, af, ldaf, ipiv, equed, r, c, b, ldb, x, ldx, rcond, ferr, berr, &
    work, iwork, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_refine, only: fortnum_dgesvx
    character, intent(in) :: fact, trans
    character, intent(inout) :: equed
    integer, intent(in) :: n, nrhs, lda, ldaf, ldb, ldx
    real(dp), intent(inout) :: a(lda, *), af(ldaf, *), r(*), c(*), b(ldb, *)
    integer, intent(inout) :: ipiv(*)
    real(dp), intent(out) :: x(ldx, *), rcond, ferr(*), berr(*)
    real(dp), intent(inout) :: work(*)
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
    call fortnum_dgesvx(fact, trans, n, nrhs, a, lda, af, ldaf, ipiv, equed, r, c, b, ldb, x, ldx, rcond, ferr, berr, &
        work, iwork, info)
    if (info < 0) call xerbla('DGESVX', -info)
end subroutine dgesvx

subroutine zlartg(f, g, c, s, r)
    use fortnum_kinds, only: dp
    use fortnum_lapack_gees, only: fortnum_zlartg
    complex(dp), intent(in) :: f, g
    real(dp), intent(out) :: c
    complex(dp), intent(out) :: s, r
    call fortnum_zlartg(f, g, c, s, r)
end subroutine zlartg

subroutine zhsein(side, eigsrc, initv, select, n, h, ldh, w, vl, ldvl, vr, ldvr, mm, m, work, &
        rwork, ifaill, ifailr, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_hsein, only: fortnum_zhsein
    character, intent(in) :: side, eigsrc, initv
    logical, intent(in) :: select(*)
    integer, intent(in) :: n, ldh, ldvl, ldvr, mm
    complex(dp), intent(in) :: h(ldh, *)
    complex(dp), intent(inout) :: w(*), vl(ldvl, *), vr(ldvr, *)
    integer, intent(out) :: m, ifaill(*), ifailr(*), info
    complex(dp), intent(out) :: work(*)
    real(dp), intent(out) :: rwork(*)
    call fortnum_zhsein(side, eigsrc, initv, select, n, h, ldh, w, vl, ldvl, vr, ldvr, mm, m, &
        work, rwork, ifaill, ifailr, info)
    if (info < 0) call xerbla('ZHSEIN', -info)
end subroutine zhsein

subroutine zlacpy(uplo, m, n, a, lda, b, ldb)
    use fortnum_kinds, only: dp
    use fortnum_lapack_hsein, only: fortnum_zlacpy
    character, intent(in) :: uplo
    integer, intent(in) :: m, n, lda, ldb
    complex(dp), intent(in) :: a(lda, *)
    complex(dp), intent(inout) :: b(ldb, *)
    call fortnum_zlacpy(uplo, m, n, a, lda, b, ldb)
end subroutine zlacpy

subroutine zlascl(type, kl, ku, cfrom, cto, m, n, a, lda, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_hsein, only: fortnum_zlascl
    character, intent(in) :: type
    integer, intent(in) :: kl, ku, m, n, lda
    real(dp), intent(in) :: cfrom, cto
    complex(dp), intent(inout) :: a(lda, *)
    integer, intent(out) :: info
    call fortnum_zlascl(type, kl, ku, cfrom, cto, m, n, a, lda, info)
    if (info < 0) call xerbla('ZLASCL', -info)
end subroutine zlascl

subroutine dlabad(small, large)
    use fortnum_kinds, only: dp
    use fortnum_lapack_hsein, only: fortnum_dlabad
    real(dp), intent(inout) :: small, large
    call fortnum_dlabad(small, large)
end subroutine dlabad

subroutine dpttrf(n, d, e, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_gtsv, only: fortnum_dpttrf
    integer, intent(in) :: n
    real(dp), intent(inout) :: d(*), e(*)
    integer, intent(out) :: info
    call fortnum_dpttrf(n, d, e, info)
    if (info < 0) call xerbla('DPTTRF', -info)
end subroutine dpttrf

subroutine dpttrs(n, nrhs, d, e, b, ldb, info)
    use fortnum_kinds, only: dp
    use fortnum_lapack77_checks, only: xerbla
    use fortnum_lapack_gtsv, only: fortnum_dpttrs
    integer, intent(in) :: n, nrhs, ldb
    real(dp), intent(in) :: d(*), e(*)
    real(dp), intent(inout) :: b(ldb, *)
    integer, intent(out) :: info
    call fortnum_dpttrs(n, nrhs, d, e, b, ldb, info)
    if (info < 0) call xerbla('DPTTRS', -info)
end subroutine dpttrs
