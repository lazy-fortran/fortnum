module fortnum_newton_krylov
    ! Inexact Newton-Krylov solver for F(u) = 0 when F is available only
    ! through callbacks: residual, linearisation at an iterate, Jacobian action
    ! and preconditioner action. Each Newton step solves J d = -F to
    ! ||F + J d|| <= eta ||F|| with right-preconditioned flexible GMRES(m)
    ! (real_fgmres_operator), chooses eta by Eisenstat-Walker choice 2 with
    ! the usual safeguards, and accepts u + lambda d by a backtracking line
    ! search on ||F|| (Armijo condition, safeguarded parabolic step).
    !   Ref: Eisenstat & Walker, SIAM J. Sci. Comput. 17, 16 (1996);
    !        Dennis & Schnabel (1983), sec. 6.3; Kelley, Solving Nonlinear
    !        Equations with Newton's Method, SIAM (2003), ch. 3.
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fortnum_krylov, only: real_fgmres, real_linear_operator_t, KRYLOV_OK, &
                              KRYLOV_MAX_ITERATIONS, KRYLOV_BREAKDOWN, &
                              KRYLOV_STAGNATION
    implicit none
    private
    public :: nonlinear_system_t, newton_options_t, newton_info_t
    public :: newton_krylov_solve

    integer, parameter, public :: NEWTON_CONVERGED = 0
    integer, parameter, public :: NEWTON_INVALID_INPUT = 1
    integer, parameter, public :: NEWTON_ITERATION_LIMIT = 2
    integer, parameter, public :: NEWTON_LINE_SEARCH_FAILED = 3
    integer, parameter, public :: NEWTON_CALLBACK_ERROR = 4
    !> Non-finite residual or Krylov breakdown.
    integer, parameter, public :: NEWTON_NUMERICAL_FAILURE = 5

    integer, parameter, public :: NEWTON_PHASES = 5
    integer, parameter, public :: NEWTON_PHASE_RESIDUAL = 1
    integer, parameter, public :: NEWTON_PHASE_LINEARISE = 2
    integer, parameter, public :: NEWTON_PHASE_JACOBIAN = 3
    integer, parameter, public :: NEWTON_PHASE_PRECONDITION = 4
    !> Krylov time excluding the Jacobian and preconditioner callbacks.
    integer, parameter, public :: NEWTON_PHASE_KRYLOV = 5

    !> The nonlinear system. Every callback returns status 0 on success.
    type, abstract :: nonlinear_system_t
    contains
        procedure(residual_interface), deferred :: residual
        procedure(linearise_interface), deferred :: linearise
        procedure(apply_interface), deferred :: jacobian
        procedure(apply_interface), deferred :: precondition
    end type nonlinear_system_t

    abstract interface
        subroutine residual_interface(this, u, r, status)
            import :: nonlinear_system_t, dp
            class(nonlinear_system_t), intent(inout) :: this
            real(dp), intent(in) :: u(:)
            real(dp), intent(out) :: r(:)
            integer, intent(out) :: status
        end subroutine residual_interface
        subroutine linearise_interface(this, u, status)
            import :: nonlinear_system_t, dp
            class(nonlinear_system_t), intent(inout) :: this
            real(dp), intent(in) :: u(:)
            integer, intent(out) :: status
        end subroutine linearise_interface
        subroutine apply_interface(this, v, w, status)
            import :: nonlinear_system_t, dp
            class(nonlinear_system_t), intent(inout) :: this
            real(dp), intent(in) :: v(:)
            real(dp), intent(out) :: w(:)
            integer, intent(out) :: status
        end subroutine apply_interface
    end interface

    type :: newton_options_t
        !> Stop when ||F|| <= max(atol, rtol ||F(u0)||).
        real(dp) :: rtol = 1.0e-10_dp
        real(dp) :: atol = 0.0_dp
        integer :: max_newton = 50
        !> GMRES restart length and Krylov iterations per Newton step.
        integer :: restart = 30
        integer :: max_krylov = 300
        !> Initial forcing term, its cap and the Eisenstat-Walker parameters.
        real(dp) :: eta0 = 0.5_dp
        real(dp) :: eta_max = 0.9_dp
        real(dp) :: ew_gamma = 0.9_dp
        real(dp) :: ew_alpha = 2.0_dp
        !> Use eta0 at every step instead of Eisenstat-Walker.
        logical :: constant_forcing = .false.
        real(dp) :: armijo = 1.0e-4_dp
        real(dp) :: lambda_min = 1.0e-4_dp
        integer :: max_backtracks = 20
    end type newton_options_t

    type :: newton_info_t
        integer :: status = NEWTON_INVALID_INPUT
        integer :: newton = 0, krylov = 0, residuals = 0
        integer :: jacobians = 0, preconditioners = 0, backtracks = 0
        real(dp) :: initial = huge(1.0_dp), residual = huge(1.0_dp)
        !> Wall time per phase NEWTON_PHASE_* and in total, in seconds.
        real(dp) :: time(NEWTON_PHASES) = 0
        real(dp) :: total = 0
        !> ||F|| after each Newton step (index 0: initial), the forcing term
        !> and the Krylov iterations of each step.
        real(dp), allocatable :: history(:), forcing(:)
        integer, allocatable :: krylov_history(:)
    end type newton_info_t

    !> Jacobian or preconditioner action handed to FGMRES. An object instead of
    !> an internal procedure, so no trampoline (and no executable stack) is needed.
    type, extends(real_linear_operator_t) :: newton_action_t
        class(nonlinear_system_t), pointer :: system => null()
        type(newton_info_t), pointer :: info => null()
        logical :: precondition = .false.
        logical :: failed = .false.
    contains
        procedure :: apply => newton_action_apply
    end type newton_action_t

contains

    function wall() result(t)
        real(dp) :: t
        integer(int64) :: count, rate

        call system_clock(count, rate)
        t = real(count, dp)/real(rate, dp)
    end function wall

    function pdot(a, b) result(s)
        real(dp), intent(in) :: a(:), b(:)
        real(dp) :: s
        integer :: i

        s = 0
        !$omp parallel do schedule(static) reduction(+:s)
        do i = 1, size(a)
            s = s + a(i)*b(i)
        end do
        !$omp end parallel do
    end function pdot

    function pnorm(a) result(s)
        real(dp), intent(in) :: a(:)
        real(dp) :: s

        s = sqrt(pdot(a, a))
    end function pnorm

    subroutine call_residual(system, u, r, info, status)
        class(nonlinear_system_t), intent(inout) :: system
        real(dp), intent(in) :: u(:)
        real(dp), intent(out) :: r(:)
        type(newton_info_t), intent(inout) :: info
        integer, intent(out) :: status
        real(dp) :: t0

        t0 = wall()
        call system%residual(u, r, status)
        info%time(NEWTON_PHASE_RESIDUAL) = info%time(NEWTON_PHASE_RESIDUAL) + wall() - t0
        info%residuals = info%residuals + 1
    end subroutine call_residual

    !> Solve J x = b to ||b - J x|| <= tol from x0 = 0. real_fgmres_operator
    !> scales its tolerance by max(||b||, 1), hence the rescaling. An
    !> iteration limit or a stagnating restart cycle still gives an inexact
    !> Newton step; a breakdown does not.
    subroutine krylov_solve(system, b, x, tol, options, info, iterations, status)
        class(nonlinear_system_t), intent(inout), target :: system
        real(dp), intent(in) :: b(:), tol
        real(dp), intent(out) :: x(:)
        type(newton_options_t), intent(in) :: options
        type(newton_info_t), intent(inout), target :: info
        integer, intent(out) :: iterations, status
        real(dp) :: bnorm, resid, t1
        integer :: restart, krylov_info
        logical :: callback_failed
        type(newton_action_t) :: jacobian_action, preconditioner_action

        t1 = wall()
        jacobian_action%system => system
        jacobian_action%info => info
        preconditioner_action = jacobian_action
        preconditioner_action%precondition = .true.
        x = 0
        bnorm = pnorm(b)
        restart = min(max(1, options%restart), max(1, options%max_krylov))
        call real_fgmres(jacobian_action, preconditioner_action, b, x, &
                         tol/max(bnorm, 1.0_dp), max(1, options%max_krylov), &
                         restart, krylov_info, iterations, resid)
        callback_failed = jacobian_action%failed .or. preconditioner_action%failed
        select case (krylov_info)
        case (KRYLOV_OK, KRYLOV_MAX_ITERATIONS, KRYLOV_STAGNATION)
            status = NEWTON_CONVERGED
        case (KRYLOV_BREAKDOWN)
            status = NEWTON_NUMERICAL_FAILURE
        case default
            status = NEWTON_INVALID_INPUT
        end select
        if (callback_failed) status = NEWTON_CALLBACK_ERROR
        info%time(NEWTON_PHASE_KRYLOV) = info%time(NEWTON_PHASE_KRYLOV) + wall() - t1
    end subroutine krylov_solve

    subroutine newton_action_apply(self, input, output)
        class(newton_action_t), intent(inout) :: self
        real(dp), intent(in) :: input(:)
        real(dp), intent(out) :: output(:)
        real(dp) :: t0
        integer :: callback_status

        t0 = wall()
        if (self%precondition) then
            call self%system%precondition(input, output, callback_status)
            self%info%time(NEWTON_PHASE_PRECONDITION) = &
                self%info%time(NEWTON_PHASE_PRECONDITION) + wall() - t0
            self%info%preconditioners = self%info%preconditioners + 1
        else
            call self%system%jacobian(input, output, callback_status)
            self%info%time(NEWTON_PHASE_JACOBIAN) = &
                self%info%time(NEWTON_PHASE_JACOBIAN) + wall() - t0
            self%info%jacobians = self%info%jacobians + 1
        end if
        if (callback_status /= 0) then
            self%failed = .true.
            output = 0
        end if
    end subroutine newton_action_apply

    !> Solve F(u) = 0 from the initial guess in `u`. On return `u` holds the
    !> last accepted iterate and info%status one of NEWTON_*.
    subroutine newton_krylov_solve(system, u, options, info)
        class(nonlinear_system_t), intent(inout) :: system
        real(dp), intent(inout) :: u(:)
        type(newton_options_t), intent(in) :: options
        type(newton_info_t), intent(out) :: info
        real(dp), allocatable :: f(:), d(:), trial(:), ftrial(:), rhs(:)
        real(dp) :: fnorm, target, eta, eta_previous, lambda, ftrial_norm, &
                    previous_norm, t_start, t0, safeguard, lambda_next, phase_sum
        integer :: n, status, its, k, backtracks

        t_start = wall()
        n = size(u)
        allocate (info%history(0:max(0, options%max_newton)), &
                  info%forcing(max(0, options%max_newton)), &
                  info%krylov_history(max(0, options%max_newton)))
        info%history = 0
        info%forcing = 0
        info%krylov_history = 0
        info%status = NEWTON_INVALID_INPUT
        if (n < 1 .or. options%rtol < 0 .or. options%atol < 0 .or. &
            options%max_newton < 0) return
        allocate (f(n), d(n), trial(n), ftrial(n), rhs(n))
        call call_residual(system, u, f, info, status)
        if (status /= 0) then
            info%status = NEWTON_CALLBACK_ERROR
            return
        end if
        fnorm = pnorm(f)
        if (.not. ieee_is_finite(fnorm)) then
            info%status = NEWTON_NUMERICAL_FAILURE
            return
        end if
        info%initial = fnorm
        info%residual = fnorm
        info%history(0) = fnorm
        target = max(options%atol, options%rtol*fnorm)
        eta = min(options%eta0, options%eta_max)
        eta_previous = eta
        previous_norm = fnorm
        info%status = NEWTON_ITERATION_LIMIT
        do k = 1, options%max_newton
            if (fnorm <= target) then
                info%status = NEWTON_CONVERGED
                exit
            end if
            t0 = wall()
            call system%linearise(u, status)
            info%time(NEWTON_PHASE_LINEARISE) = info%time(NEWTON_PHASE_LINEARISE) + wall() - t0
            if (status /= 0) then
                info%status = NEWTON_CALLBACK_ERROR
                exit
            end if
            if (k > 1 .and. .not. options%constant_forcing) then
                eta = options%ew_gamma*(fnorm/previous_norm)**options%ew_alpha
                safeguard = options%ew_gamma*eta_previous**options%ew_alpha
                if (safeguard > 0.1_dp) eta = max(eta, safeguard)
                eta = min(eta, options%eta_max)
            end if
            ! No oversolving beyond the nonlinear target.
            eta = max(eta, 0.5_dp*target/fnorm)
            eta = min(eta, options%eta_max)
            info%forcing(k) = eta
            rhs = -f
            call krylov_solve(system, rhs, d, eta*fnorm, options, info, its, status)
            info%krylov = info%krylov + its
            info%krylov_history(k) = its
            if (status /= NEWTON_CONVERGED) then
                info%status = status
                exit
            end if
            lambda = 1
            backtracks = 0
            do
                trial = u + lambda*d
                call call_residual(system, trial, ftrial, info, status)
                if (status /= 0) then
                    ftrial_norm = huge(1.0_dp)
                else
                    ftrial_norm = pnorm(ftrial)
                    if (.not. ieee_is_finite(ftrial_norm)) ftrial_norm = huge(1.0_dp)
                end if
                if (ftrial_norm <= (1 - options%armijo*lambda*(1 - eta))*fnorm) exit
                if (lambda <= options%lambda_min .or. backtracks >= options%max_backtracks) exit
                backtracks = backtracks + 1
                info%backtracks = info%backtracks + 1
                ! Minimiser of the parabola through ||F(u)||^2, its slope
                ! -2 ||F||^2 along d and ||F(u + lambda d)||^2.
                lambda_next = 0.5_dp*lambda
                if (ftrial_norm < huge(1.0_dp)) then
                    lambda_next = lambda**2*fnorm**2/(ftrial_norm**2 - &
                                                      fnorm**2 + 2*lambda*fnorm**2)
                end if
                lambda = min(0.5_dp*lambda, max(0.1_dp*lambda, lambda_next))
            end do
            if (ftrial_norm > (1 - options%armijo*lambda*(1 - eta))*fnorm) then
                info%status = NEWTON_LINE_SEARCH_FAILED
                exit
            end if
            u = trial
            f = ftrial
            previous_norm = fnorm
            fnorm = ftrial_norm
            eta_previous = eta
            info%newton = k
            info%history(k) = fnorm
            info%residual = fnorm
        end do
        if (info%status == NEWTON_ITERATION_LIMIT .and. fnorm <= target) &
            info%status = NEWTON_CONVERGED
        info%total = wall() - t_start
        phase_sum = info%time(NEWTON_PHASE_JACOBIAN) + info%time(NEWTON_PHASE_PRECONDITION)
        info%time(NEWTON_PHASE_KRYLOV) = max(0.0_dp, info%time(NEWTON_PHASE_KRYLOV) - phase_sum)
    end subroutine newton_krylov_solve

end module fortnum_newton_krylov
