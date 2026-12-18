module newton_krylov_test_system
    ! F(u) = A u + u^3 - b with A = (n+1)^2 tridiag(-1, 2, -1), the finite
    ! difference form of -u'' + u^3 = f on (0, 1) with u(0) = u(1) = 0.
    ! b = A r + r^3 for a chosen r, so r is the root. J = A + 3 diag(u^2) is
    ! written out by hand; the preconditioner is the inverse of its diagonal.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use fortnum_newton_krylov, only: nonlinear_system_t
    implicit none
    private
    public :: semilinear_t

    type, extends(nonlinear_system_t) :: semilinear_t
        real(dp), allocatable :: b(:), u(:)
        real(dp) :: h2 = 1
        logical :: fail_linearise = .false.
        logical :: nan_residual = .false.
    contains
        procedure :: init
        procedure :: residual
        procedure :: linearise
        procedure :: jacobian
        procedure :: precondition
    end type semilinear_t

contains

    subroutine init(this, root)
        class(semilinear_t), intent(inout) :: this
        real(dp), intent(in) :: root(:)

        this%h2 = real(size(root) + 1, dp)**2
        this%b = laplace(this, root) + root**3
        this%u = root
    end subroutine init

    function laplace(this, v) result(w)
        class(semilinear_t), intent(in) :: this
        real(dp), intent(in) :: v(:)
        real(dp) :: w(size(v))
        integer :: i, n

        n = size(v)
        do i = 1, n
            w(i) = 2*v(i)
            if (i > 1) w(i) = w(i) - v(i - 1)
            if (i < n) w(i) = w(i) - v(i + 1)
        end do
        w = this%h2*w
    end function laplace

    subroutine residual(this, u, r, status)
        class(semilinear_t), intent(inout) :: this
        real(dp), intent(in) :: u(:)
        real(dp), intent(out) :: r(:)
        integer, intent(out) :: status

        r = laplace(this, u) + u**3 - this%b
        if (this%nan_residual) r(1) = ieee_value(1.0_dp, ieee_quiet_nan)
        status = 0
    end subroutine residual

    subroutine linearise(this, u, status)
        class(semilinear_t), intent(inout) :: this
        real(dp), intent(in) :: u(:)
        integer, intent(out) :: status

        this%u = u
        status = merge(1, 0, this%fail_linearise)
    end subroutine linearise

    subroutine jacobian(this, v, w, status)
        class(semilinear_t), intent(inout) :: this
        real(dp), intent(in) :: v(:)
        real(dp), intent(out) :: w(:)
        integer, intent(out) :: status

        w = laplace(this, v) + 3*this%u**2*v
        status = 0
    end subroutine jacobian

    subroutine precondition(this, v, w, status)
        class(semilinear_t), intent(inout) :: this
        real(dp), intent(in) :: v(:)
        real(dp), intent(out) :: w(:)
        integer, intent(out) :: status

        w = v/(2*this%h2 + 3*this%u**2)
        status = 0
    end subroutine precondition

end module newton_krylov_test_system

program test_fortnum_newton_krylov
    ! Behavioral tests for fortnum_newton_krylov on a discretised semilinear
    ! boundary value problem with a prescribed root r (see the module above):
    ! convergence to r, quadratic convergence with a tight constant forcing
    ! term, and the status codes for invalid input, a failing callback and a
    ! non-finite residual.
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use fortnum_newton_krylov, only: newton_options_t, newton_info_t, &
        newton_krylov_solve, NEWTON_CONVERGED, NEWTON_INVALID_INPUT, &
        NEWTON_CALLBACK_ERROR, NEWTON_NUMERICAL_FAILURE
    use newton_krylov_test_system, only: semilinear_t
    implicit none

    integer, parameter :: N = 63
    real(dp), parameter :: PI = acos(-1.0_dp)
    real(dp) :: root(N), u(N)
    integer :: i, nfail

    nfail = 0
    root = [(3*sin(PI*i/real(N + 1, dp)) + sin(3*PI*i/real(N + 1, dp)), i = 1, N)]

    call test_default_forcing()
    call test_quadratic_convergence()
    call test_invalid_input()
    call test_callback_error()
    call test_nonfinite_residual()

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

    subroutine test_default_forcing()
        type(semilinear_t) :: system
        type(newton_options_t) :: options
        type(newton_info_t) :: info

        call system%init(root)
        u = 0
        call newton_krylov_solve(system, u, options, info)
        if (info%status /= NEWTON_CONVERGED) call fail("default: status")
        if (info%residual > options%rtol*info%initial) call fail("default: residual")
        if (maxval(abs(u - root)) > 1.0e-8_dp*maxval(abs(root))) call fail("default: root")
        if (info%newton < 2 .or. info%newton > 15) call fail("default: Newton steps")
        if (info%krylov < info%newton) call fail("default: Krylov count")
    end subroutine test_default_forcing

    ! With eta = 1e-12 every step is an almost exact Newton step, so once
    ! the iterate is close, ||F_{k+1}|| <= C ||F_k||^2 with a C that does not
    ! grow. The test checks that the reduction factor itself shrinks like
    ! ||F_k||: the last factor is far below the first.
    subroutine test_quadratic_convergence()
        type(semilinear_t) :: system
        type(newton_options_t) :: options
        type(newton_info_t) :: info
        real(dp) :: first, last
        integer :: k

        call system%init(root)
        u = 0.5_dp*root
        options%constant_forcing = .true.
        options%eta0 = 1.0e-12_dp
        options%rtol = 1.0e-13_dp
        options%max_krylov = N
        options%restart = N
        call newton_krylov_solve(system, u, options, info)
        if (info%status /= NEWTON_CONVERGED) then
            call fail("quadratic: status")
            return
        end if
        k = info%newton
        if (k < 3) then
            call fail("quadratic: too few steps to observe the rate")
            return
        end if
        first = info%history(1)/info%history(0)
        last = info%history(k)/info%history(k - 1)
        if (last > 1.0e-3_dp*first) call fail("quadratic: reduction factor does not shrink")
        if (info%history(k)/info%history(k - 1)**2 > &
            100*info%history(k - 1)/info%history(k - 2)**2) &
            call fail("quadratic: ||F_{k+1}|| / ||F_k||^2 grows")
        if (maxval(abs(u - root)) > 1.0e-10_dp*maxval(abs(root))) call fail("quadratic: root")
    end subroutine test_quadratic_convergence

    subroutine test_invalid_input()
        type(semilinear_t) :: system
        type(newton_options_t) :: options
        type(newton_info_t) :: info
        real(dp) :: empty(0)

        call system%init(root)
        call newton_krylov_solve(system, empty, options, info)
        if (info%status /= NEWTON_INVALID_INPUT) call fail("invalid: empty")
        options%rtol = -1
        u = 0
        call newton_krylov_solve(system, u, options, info)
        if (info%status /= NEWTON_INVALID_INPUT) call fail("invalid: negative rtol")
    end subroutine test_invalid_input

    subroutine test_callback_error()
        type(semilinear_t) :: system
        type(newton_options_t) :: options
        type(newton_info_t) :: info

        call system%init(root)
        system%fail_linearise = .true.
        u = 0
        call newton_krylov_solve(system, u, options, info)
        if (info%status /= NEWTON_CALLBACK_ERROR) call fail("callback: status")
        if (any(u /= 0)) call fail("callback: iterate changed")
    end subroutine test_callback_error

    subroutine test_nonfinite_residual()
        type(semilinear_t) :: system
        type(newton_options_t) :: options
        type(newton_info_t) :: info

        call system%init(root)
        system%nan_residual = .true.
        u = 0
        call newton_krylov_solve(system, u, options, info)
        if (info%status /= NEWTON_NUMERICAL_FAILURE) call fail("non-finite: status")
    end subroutine test_nonfinite_residual

end program test_fortnum_newton_krylov
