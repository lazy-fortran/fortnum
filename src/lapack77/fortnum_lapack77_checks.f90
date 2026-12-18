!> Argument checks of the reference level-2 and level-3 BLAS, in the order
!> and with the argument numbers that reference BLAS passes to XERBLA. The
!> standard-name wrappers report through XERBLA and return, so that a caller's
!> own XERBLA sees the error; fortnum's native routines stop instead.
module fortnum_lapack77_checks
    implicit none
    private
    public :: rejected, gemv_info, symv_info, trsv_info, ger_info, gemm_info, &
        trsm_info, rank_k_info, xerbla

    !> The external error handler, the library's (fortnum_xerbla.f90) or the
    !> caller's.
    interface
        subroutine xerbla(srname, info)
            character(*), intent(in) :: srname
            integer, intent(in) :: info
        end subroutine xerbla
    end interface

contains

    !> True, after calling XERBLA(name, info), when info is nonzero.
    logical function rejected(name, info)
        character(*), intent(in) :: name
        integer, intent(in) :: info
        rejected = info /= 0
        if (rejected) call xerbla(name, info)
    end function rejected

    pure logical function one_of(c, set)
        character, intent(in) :: c
        character(*), intent(in) :: set
        one_of = scan(set, c) > 0
    end function one_of

    pure integer function gemv_info(trans, m, n, lda, incx, incy) result(info)
        character, intent(in) :: trans
        integer, intent(in) :: m, n, lda, incx, incy
        info = 0
        if (.not. one_of(trans, 'NnTtCc')) then
            info = 1
        else if (m < 0) then
            info = 2
        else if (n < 0) then
            info = 3
        else if (lda < max(1, m)) then
            info = 6
        else if (incx == 0) then
            info = 8
        else if (incy == 0) then
            info = 11
        end if
    end function gemv_info

    pure integer function symv_info(uplo, n, lda, incx, incy) result(info)
        character, intent(in) :: uplo
        integer, intent(in) :: n, lda, incx, incy
        info = 0
        if (.not. one_of(uplo, 'UuLl')) then
            info = 1
        else if (n < 0) then
            info = 2
        else if (lda < max(1, n)) then
            info = 5
        else if (incx == 0) then
            info = 7
        else if (incy == 0) then
            info = 10
        end if
    end function symv_info

    pure integer function trsv_info(uplo, trans, diag, n, lda, incx) result(info)
        character, intent(in) :: uplo, trans, diag
        integer, intent(in) :: n, lda, incx
        info = 0
        if (.not. one_of(uplo, 'UuLl')) then
            info = 1
        else if (.not. one_of(trans, 'NnTtCc')) then
            info = 2
        else if (.not. one_of(diag, 'UuNn')) then
            info = 3
        else if (n < 0) then
            info = 4
        else if (lda < max(1, n)) then
            info = 6
        else if (incx == 0) then
            info = 8
        end if
    end function trsv_info

    pure integer function ger_info(m, n, incx, incy, lda) result(info)
        integer, intent(in) :: m, n, incx, incy, lda
        info = 0
        if (m < 0) then
            info = 1
        else if (n < 0) then
            info = 2
        else if (incx == 0) then
            info = 5
        else if (incy == 0) then
            info = 7
        else if (lda < max(1, m)) then
            info = 9
        end if
    end function ger_info

    pure integer function gemm_info(transa, transb, m, n, k, lda, ldb, ldc) result(info)
        character, intent(in) :: transa, transb
        integer, intent(in) :: m, n, k, lda, ldb, ldc
        info = 0
        if (.not. one_of(transa, 'NnTtCc')) then
            info = 1
        else if (.not. one_of(transb, 'NnTtCc')) then
            info = 2
        else if (m < 0) then
            info = 3
        else if (n < 0) then
            info = 4
        else if (k < 0) then
            info = 5
        else if (lda < max(1, merge(m, k, one_of(transa, 'Nn')))) then
            info = 8
        else if (ldb < max(1, merge(k, n, one_of(transb, 'Nn')))) then
            info = 10
        else if (ldc < max(1, m)) then
            info = 13
        end if
    end function gemm_info

    pure integer function trsm_info(side, uplo, transa, diag, m, n, lda, ldb) result(info)
        character, intent(in) :: side, uplo, transa, diag
        integer, intent(in) :: m, n, lda, ldb
        info = 0
        if (.not. one_of(side, 'LlRr')) then
            info = 1
        else if (.not. one_of(uplo, 'UuLl')) then
            info = 2
        else if (.not. one_of(transa, 'NnTtCc')) then
            info = 3
        else if (.not. one_of(diag, 'UuNn')) then
            info = 4
        else if (m < 0) then
            info = 5
        else if (n < 0) then
            info = 6
        else if (lda < max(1, merge(m, n, one_of(side, 'Ll')))) then
            info = 9
        else if (ldb < max(1, m)) then
            info = 11
        end if
    end function trsm_info

    !> xSYRK (ldb absent), xSYR2K (ldb present) and, with hermitian, ZHERK,
    !> which accepts only trans 'N' and 'C'.
    pure integer function rank_k_info(uplo, trans, n, k, lda, ldc, hermitian, ldb) result(info)
        character, intent(in) :: uplo, trans
        integer, intent(in) :: n, k, lda, ldc
        logical, intent(in) :: hermitian
        integer, intent(in), optional :: ldb
        integer :: nrowa
        nrowa = merge(n, k, one_of(trans, 'Nn'))
        info = 0
        if (.not. one_of(uplo, 'UuLl')) then
            info = 1
        else if (.not. one_of(trans, merge('NnCcNn', 'NnTtCc', hermitian))) then
            info = 2
        else if (n < 0) then
            info = 3
        else if (k < 0) then
            info = 4
        else if (lda < max(1, nrowa)) then
            info = 7
        else if (present(ldb)) then
            if (ldb < max(1, nrowa)) then
                info = 9
            else if (ldc < max(1, n)) then
                info = 12
            end if
        else if (ldc < max(1, n)) then
            info = 10
        end if
    end function rank_k_info

end module fortnum_lapack77_checks
