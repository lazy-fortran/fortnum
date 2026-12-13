module xerbla_log
    implicit none
    character(6) :: last_name = ''
    integer :: last_info = 0
end module xerbla_log

!> The caller's error handler, which replaces the library's: reference BLAS
!> and LAPACK report an illegal argument through it and then return.
subroutine xerbla(srname, info)
    use xerbla_log, only: last_name, last_info
    implicit none
    character(*), intent(in) :: srname
    integer, intent(in) :: info
    last_name = srname
    last_info = info
end subroutine xerbla

program test_fortnum_lapack77_xerbla
    ! Argument numbers are those of reference BLAS and LAPACK 3.12.1.
    use fortnum_kinds, only: dp
    use xerbla_log, only: last_name, last_info
    implicit none
    real(dp) :: a(4, 4), b(4, 4), c(4, 4), x(4), y(4)
    complex(dp) :: z(4, 4), zc(4, 4)
    integer :: ipiv(4), info
    interface
        subroutine dgemm(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
            import :: dp
            character, intent(in) :: transa, transb
            integer, intent(in) :: m, n, k, lda, ldb, ldc
            real(dp), intent(in) :: alpha, beta, a(lda, *), b(ldb, *)
            real(dp), intent(inout) :: c(ldc, *)
        end subroutine dgemm
        subroutine dgemv(trans, m, n, alpha, a, lda, x, incx, beta, y, incy)
            import :: dp
            character, intent(in) :: trans
            integer, intent(in) :: m, n, lda, incx, incy
            real(dp), intent(in) :: alpha, beta, a(lda, *), x(*)
            real(dp), intent(inout) :: y(*)
        end subroutine dgemv
        subroutine dtrsm(side, uplo, transa, diag, m, n, alpha, a, lda, b, ldb)
            import :: dp
            character, intent(in) :: side, uplo, transa, diag
            integer, intent(in) :: m, n, lda, ldb
            real(dp), intent(in) :: alpha, a(lda, *)
            real(dp), intent(inout) :: b(ldb, *)
        end subroutine dtrsm
        subroutine dsyr2k(uplo, trans, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
            import :: dp
            character, intent(in) :: uplo, trans
            integer, intent(in) :: n, k, lda, ldb, ldc
            real(dp), intent(in) :: alpha, beta, a(lda, *), b(ldb, *)
            real(dp), intent(inout) :: c(ldc, *)
        end subroutine dsyr2k
        subroutine dger(m, n, alpha, x, incx, y, incy, a, lda)
            import :: dp
            integer, intent(in) :: m, n, incx, incy, lda
            real(dp), intent(in) :: alpha, x(*), y(*)
            real(dp), intent(inout) :: a(lda, *)
        end subroutine dger
        subroutine zherk(uplo, trans, n, k, alpha, a, lda, beta, c, ldc)
            import :: dp
            character, intent(in) :: uplo, trans
            integer, intent(in) :: n, k, lda, ldc
            real(dp), intent(in) :: alpha, beta
            complex(dp), intent(in) :: a(lda, *)
            complex(dp), intent(inout) :: c(ldc, *)
        end subroutine zherk
        subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
            import :: dp
            integer, intent(in) :: n, nrhs, lda, ldb
            real(dp), intent(inout) :: a(lda, *), b(ldb, *)
            integer, intent(out) :: ipiv(*), info
        end subroutine dgesv
        subroutine dpotrf(uplo, n, a, lda, info)
            import :: dp
            character, intent(in) :: uplo
            integer, intent(in) :: n, lda
            real(dp), intent(inout) :: a(lda, *)
            integer, intent(out) :: info
        end subroutine dpotrf
    end interface

    a = 1
    b = 1
    c = 1
    x = 1
    y = 1
    z = (1.0_dp, 0.0_dp)
    zc = z
    call dgemm('X', 'N', 2, 2, 2, 1.0_dp, a, 4, b, 4, 0.0_dp, c, 4)
    call expect('DGEMM ', 1)
    call dgemm('N', 'T', 4, 2, 3, 1.0_dp, a, 3, b, 4, 0.0_dp, c, 4)
    call expect('DGEMM ', 8)
    call dgemv('N', 4, 2, 1.0_dp, a, 4, x, 0, 0.0_dp, y, 1)
    call expect('DGEMV ', 8)
    call dtrsm('L', 'U', 'N', 'N', 4, 2, 1.0_dp, a, 3, b, 4)
    call expect('DTRSM ', 9)
    call dsyr2k('U', 'N', 4, 2, 1.0_dp, a, 4, b, 3, 0.0_dp, c, 4)
    call expect('DSYR2K', 9)
    call dger(4, 4, 1.0_dp, x, 1, y, 1, a, 3)
    call expect('DGER  ', 9)
    call zherk('U', 'T', 2, 2, 1.0_dp, z, 4, 0.0_dp, zc, 4)
    call expect('ZHERK ', 2)
    call dgesv(-1, 1, a, 4, ipiv, b, 4, info)
    call require(info == -1, 'dgesv info')
    call expect('DGESV ', 1)
    call dpotrf('U', 4, a, 3, info)
    call require(info == -4, 'dpotrf info')
    call expect('DPOTRF', 4)
    call require(all(c == 1), 'rejected calls leave C unchanged')
    print '(a)', 'illegal arguments reach the caller''s XERBLA'

contains

    subroutine expect(name, info)
        character(*), intent(in) :: name
        integer, intent(in) :: info
        call require(last_name == name .and. last_info == info, 'XERBLA('//name//')')
        last_name = ''
        last_info = 0
    end subroutine expect

    subroutine require(ok, what)
        logical, intent(in) :: ok
        character(*), intent(in) :: what
        if (.not. ok) then
            print '(a)', 'FAILED: '//what
            error stop 1
        end if
    end subroutine require

end program test_fortnum_lapack77_xerbla
