module pseudospectra_test_operator
    ! A = 1/2 I + J with J the n x n shift (ones on the superdiagonal): one
    ! eigenvalue 1/2 and resolvent norms that grow like |z - 1/2|^{-n} inside
    ! the unit disc around it. A - z I is upper bidiagonal, so both solves are
    ! exact substitutions.
    use fortnum_kinds, only: dp
    use fortnum_pseudospectra, only: resolvent_t
    implicit none
    private
    public :: shifted_jordan_t, apply_a, N

    integer, parameter :: N = 32

    type, extends(resolvent_t) :: shifted_jordan_t
        complex(dp) :: z = (0.0_dp, 0.0_dp)
        logical :: fail = .false.
    contains
        procedure :: solve
        procedure :: solve_adjoint
    end type shifted_jordan_t

contains

    subroutine solve(self, x, y, info)
        class(shifted_jordan_t), intent(inout) :: self
        complex(dp), intent(in) :: x(:)
        complex(dp), intent(out) :: y(:)
        integer, intent(out) :: info
        complex(dp) :: d
        integer :: i

        d = 0.5_dp - self%z
        y(N) = x(N)/d
        do i = N - 1, 1, -1
            y(i) = (x(i) - y(i + 1))/d
        end do
        info = merge(1, 0, self%fail)
    end subroutine solve

    subroutine solve_adjoint(self, x, y, info)
        class(shifted_jordan_t), intent(inout) :: self
        complex(dp), intent(in) :: x(:)
        complex(dp), intent(out) :: y(:)
        integer, intent(out) :: info
        complex(dp) :: d
        integer :: i

        d = conjg(0.5_dp - self%z)
        y(1) = x(1)/d
        do i = 2, N
            y(i) = (x(i) - y(i - 1))/d
        end do
        info = merge(1, 0, self%fail)
    end subroutine solve_adjoint

    subroutine apply_a(x, y)
        complex(dp), intent(in) :: x(:)
        complex(dp), intent(out) :: y(:)

        y = 0.5_dp*x
        y(:N - 1) = y(:N - 1) + x(2:)
    end subroutine apply_a

end module pseudospectra_test_operator

program test_fortnum_pseudospectra
    ! Oracle: the smallest singular value of the dense matrix A - z I from
    ! fortnum_zgesvd (QR and one-sided Jacobi), an algorithm independent of
    ! the Golub-Kahan-Lanczos iteration under test, with ||R(z)||_2 =
    ! 1/sigma_min(A - z I).
    use, intrinsic :: iso_fortran_env, only: error_unit
    use fortnum_kinds, only: dp
    use fortnum_lapack_svd, only: fortnum_zgesvd
    use fortnum_pseudospectra, only: resolvent_info_t, resolvent_norm, &
        pseudospectral_level, RESOLVENT_OK, RESOLVENT_INVALID, RESOLVENT_SOLVE_FAILED
    use pseudospectra_test_operator, only: shifted_jordan_t, apply_a, N
    implicit none

    integer :: nfail

    nfail = 0
    call test_resolvent(cmplx(0.5_dp, 0.8_dp, dp))
    call test_resolvent(cmplx(1.2_dp, 0.1_dp, dp))
    call test_resolvent(cmplx(-0.6_dp, 0.0_dp, dp))
    call test_ritz_level()
    call test_status()

    if (nfail > 0) then
        write (error_unit, "(i0,a)") nfail, " test(s) failed"
        stop 1
    end if
    write (*, "(a)") "PASS"

contains

    subroutine fail(label)
        character(*), intent(in) :: label

        nfail = nfail + 1
        write (error_unit, "(a,a,a)") "FAIL [", label, "]"
    end subroutine fail

    function sigma_min(lambda) result(s)
        complex(dp), intent(in) :: lambda
        real(dp) :: s
        complex(dp) :: a(N, N), dummy(1, 1), work(4*N)
        real(dp) :: values(N), rwork(5*N)
        integer :: i, info

        a = 0
        do i = 1, N
            a(i, i) = 0.5_dp - lambda
            if (i < N) a(i, i + 1) = 1
        end do
        call fortnum_zgesvd('N', 'N', N, N, a, N, values, dummy, 1, dummy, 1, work, &
                            size(work), rwork, info)
        if (info /= 0) error stop "oracle SVD failed"
        s = values(N)
    end function sigma_min

    function start_vector() result(x)
        complex(dp) :: x(N)
        integer :: i

        x = [(cmplx(1 + 0.1_dp*i, 0.3_dp*sin(real(i, dp)), dp), i = 1, N)]
    end function start_vector

    subroutine test_resolvent(z)
        complex(dp), intent(in) :: z
        type(shifted_jordan_t) :: r
        type(resolvent_info_t) :: info
        real(dp) :: exact

        r%z = z
        exact = 1/sigma_min(z)
        call resolvent_norm(r, start_vector(), N, 1.0e-12_dp, info)
        if (info%status /= RESOLVENT_OK) call fail("resolvent: status")
        ! The lower bound must never exceed the norm, and after convergence it
        ! must reach it.
        if (info%lower > exact*(1 + 1.0e-10_dp)) call fail("resolvent: lower bound exceeds norm")
        if (info%lower < exact*(1 - 1.0e-8_dp)) call fail("resolvent: lower bound not converged")
        if (abs(info%estimate - exact) > 1.0e-8_dp*exact) call fail("resolvent: estimate")
    end subroutine test_resolvent

    ! For (lambda, x) with eta = ||A x - lambda x|| / ||x||, lambda lies in
    ! Lambda_eta(A): sigma_min(A - lambda I) <= eta.
    subroutine test_ritz_level()
        complex(dp) :: lambda, x(N)
        real(dp) :: eta, expected

        lambda = cmplx(0.51_dp, 0.02_dp, dp)
        x = 0
        x(1) = 1
        x(2) = cmplx(0.01_dp, 0.02_dp, dp)
        eta = pseudospectral_level(apply_a, lambda, x)
        ! A x - lambda x = (1/2 - lambda) x + J x, written out by hand.
        expected = sqrt(abs((0.5_dp - lambda) + x(2))**2 + abs((0.5_dp - lambda)*x(2))**2)/ &
                   sqrt(1 + abs(x(2))**2)
        if (abs(eta - expected) > 1.0e-14_dp) call fail("level: backward error")
        if (sigma_min(lambda) > eta*(1 + 1.0e-12_dp)) call fail("level: not in pseudospectrum")
    end subroutine test_ritz_level

    subroutine test_status()
        type(shifted_jordan_t) :: r
        type(resolvent_info_t) :: info
        complex(dp) :: zero(N)

        r%z = cmplx(0.5_dp, 0.8_dp, dp)
        call resolvent_norm(r, start_vector(), 0, 1.0e-12_dp, info)
        if (info%status /= RESOLVENT_INVALID) call fail("status: no steps")
        zero = 0
        call resolvent_norm(r, zero, N, 1.0e-12_dp, info)
        if (info%status /= RESOLVENT_INVALID) call fail("status: zero start")
        r%fail = .true.
        call resolvent_norm(r, start_vector(), N, 1.0e-12_dp, info)
        if (info%status /= RESOLVENT_SOLVE_FAILED) call fail("status: failing solve")
    end subroutine test_status

end program test_fortnum_pseudospectra
