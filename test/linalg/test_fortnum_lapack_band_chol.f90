program test_fortnum_lapack_band_chol
    ! Band Cholesky against the dense Cholesky solve of the same matrix, both
    ! triangles, kd from 0 to beyond n, the blocked path (kd >= 16, panels
    ! of 64 with a last partial one) up to kd = 300 by residual and backward
    ! error, and the info codes.
    use fortnum_kinds, only: dp
    use fortnum_lapack_band_chol
    use fortnum_lapack_chol, only: fortnum_dposv
    implicit none
    integer :: kd

    do kd = 0, 9, 3
        call against_dense(40, kd, 'L')
        call against_dense(40, kd, 'U')
    end do
    call against_dense(5, 7, 'L')
    call against_dense(5, 7, 'U')
    do kd = 15, 17
        call against_dense(130, kd, 'L')
        call against_dense(130, kd, 'U')
    end do
    call against_dense(200, 63, 'L')
    call against_dense(200, 64, 'U')
    call against_dense(201, 65, 'L')
    call against_dense(201, 65, 'U')
    call against_dense(1237, 300, 'L')
    call against_dense(1237, 300, 'U')
    call not_definite_blocked('L')
    call not_definite_blocked('U')
    call not_definite()
    call argument_errors()
    print '(a)', 'band Cholesky matches the dense solve'

contains

    subroutine require(ok, what)
        logical, intent(in) :: ok
        character(*), intent(in) :: what
        if (.not. ok) then
            print '(a)', 'FAILED: '//what
            error stop 1
        end if
    end subroutine require

    subroutine against_dense(n, kd, uplo)
        integer, intent(in) :: n, kd
        character, intent(in) :: uplo
        real(dp), allocatable :: a(:, :), ab(:, :), b(:, :), x(:, :), a0(:, :), r(:, :)
        real(dp) :: backward
        integer :: i, j, info
        allocate (a(n, n), ab(kd + 1, n), b(n, 2), x(n, 2))
        a = 0
        do j = 1, n
            do i = max(1, j - kd), min(n, j + kd)
                if (i /= j) a(i, j) = sin(0.7_dp*(i + j)) + 0.1_dp*cos(1.3_dp*i*j)
            end do
        end do
        a = 0.5_dp*(a + transpose(a))
        do j = 1, n
            a(j, j) = 3*kd + 1 + 0.3_dp*j
        end do
        ab = -999
        do j = 1, n
            do i = max(1, j - kd), min(n, j + kd)
                if (uplo == 'L' .and. i >= j) ab(1 + i - j, j) = a(i, j)
                if (uplo == 'U' .and. i <= j) ab(kd + 1 + i - j, j) = a(i, j)
            end do
        end do
        do j = 1, 2
            do i = 1, n
                b(i, j) = cos(0.37_dp*i*j)
            end do
        end do
        x = b
        a0 = a
        call fortnum_dpbsv(uplo, n, kd, 2, ab, kd + 1, x, n, info)
        call require(info == 0, 'dpbsv info')
        ! normwise backward error |b - A x| / (|A| |x| + |b|), infinity norms
        r = b - matmul(a0, x)
        backward = maxval(abs(r))/(maxval(sum(abs(a0), 2))*maxval(abs(x)) + maxval(abs(b)))
        call require(backward <= 10*epsilon(1.0_dp)*sqrt(real(kd + 1, dp)), &
            'band solve backward error')
        r = b(:, :1)
        call fortnum_dpbtrs(uplo, n, kd, 1, ab, kd + 1, r, n, info)
        call require(maxval(abs(r(:, 1) - x(:, 1))) <= &
            100*epsilon(1.0_dp)*sqrt(real(kd + 1, dp))*maxval(abs(x(:, 1))), &
            'one column equals the block solve')
        call fortnum_dposv(uplo, n, 2, a, n, b, n, info)
        call require(info == 0, 'dposv info')
        call require(maxval(abs(x - b)) <= 100*n*epsilon(1.0_dp)*maxval(abs(b)), &
            'band solve equals dense solve')
    end subroutine against_dense

    subroutine not_definite()
        real(dp) :: ab(2, 4), b(4, 1)
        integer :: info
        ab(1, :) = [4.0_dp, 4.0_dp, -1.0_dp, 4.0_dp]
        ab(2, :) = [1.0_dp, 1.0_dp, 1.0_dp, 0.0_dp]
        b = 1
        call fortnum_dpbsv('L', 4, 1, 1, ab, 2, b, 4, info)
        call require(info == 3, 'leading minor 3 not positive')
    end subroutine not_definite

    subroutine not_definite_blocked(uplo)
        ! A negative pivot at row 150 of a kd = 40 matrix: the blocked factor
        ! reports the global leading minor, as the unblocked one does.
        character, intent(in) :: uplo
        integer, parameter :: n = 300, kd = 40
        real(dp) :: ab(kd + 1, n)
        integer :: info
        ab = 0
        if (uplo == 'L') then
            ab(1, :) = 1
            ab(1, 150) = -1
        else
            ab(kd + 1, :) = 1
            ab(kd + 1, 150) = -1
        end if
        call fortnum_dpbtrf(uplo, n, kd, ab, kd + 1, info)
        call require(info == 150, 'blocked factor: leading minor 150 not positive')
    end subroutine not_definite_blocked

    subroutine argument_errors()
        real(dp) :: ab(2, 3), b(3, 1)
        integer :: info
        ab = 1
        b = 1
        call fortnum_dpbtrf('X', 3, 1, ab, 2, info)
        call require(info == -1, 'uplo')
        call fortnum_dpbtrf('L', 3, 2, ab, 2, info)
        call require(info == -5, 'dpbtrf ldab')
        call fortnum_dpbsv('L', 3, 1, 1, ab, 1, b, 3, info)
        call require(info == -6, 'dpbsv ldab')
        call fortnum_dpbsv('L', 3, 1, 1, ab, 2, b, 2, info)
        call require(info == -8, 'dpbsv ldb')
    end subroutine argument_errors

end program test_fortnum_lapack_band_chol
