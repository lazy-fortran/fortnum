module test_rkc_problems
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_ode_rkc, only: rkc_complex_rhs_t
    implicit none
    private
    public :: linear_t

    !> y' = lambda y + exp(i omega t)
    type, extends(rkc_complex_rhs_t) :: linear_t
        complex(dp) :: lambda = 0
        real(dp) :: omega = 0
        logical :: forced = .false.
    contains
        procedure :: eval => linear_eval
    end type linear_t

contains

    subroutine linear_eval(self, t, y, f)
        class(linear_t), intent(inout) :: self
        real(dp), intent(in) :: t
        complex(dp), intent(in) :: y(:)
        complex(dp), intent(out) :: f(:)
        f = self%lambda*y
        if (self%forced) f = f + exp(cmplx(0, self%omega*t, dp))
    end subroutine linear_eval

end module test_rkc_problems

program test_fortnum_ode_rkc
    ! RKC against independent results:
    ! - w1 and the stability bound beta = (1 + w0)/w1 against the closed forms
    !   T_s(cosh x) = cosh(s x) of the Chebyshev polynomials;
    ! - the measured real stability interval of one step: |R(z)| <= 1 on
    !   [-beta, 0] for s = 2 .. 64, ending within 0.1 % beyond beta for
    !   s >= 10, and beta/(s^2 - 1) against (2/3)(1 - 2 eps/15);
    ! - order two on a forced linear problem with an exact solution, and the
    !   stage times: c_s = 1.
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortnum_ode_rkc, only: rkc_scheme_t, rkc_scheme, rkc_step
    use test_rkc_problems, only: linear_t
    implicit none
    real(dp), parameter :: eps = 2.0_dp/13
    integer, parameter :: stages(6) = [2, 3, 5, 10, 20, 64]
    type(rkc_scheme_t) :: sc
    real(dp) :: x, w1, beta, err(3), q(2)
    integer :: k, s, info, lev
    logical :: ok = .true.

    print '(a)', '   s        beta   beta/(s^2-1)    w1 error   edge/beta'
    do k = 1, size(stages)
        s = stages(k)
        call rkc_scheme(s, eps, sc, info)
        call require(info == 0, 'rkc_scheme info')
        ! T_s'(w0)/T_s''(w0) with w0 = cosh x
        x = asinh(sqrt(eps/s**2*(2 + eps/s**2)))
        w1 = sinh(s*x)*sinh(x)**2/(s*cosh(s*x)*sinh(x) - cosh(x)*sinh(s*x))
        beta = (1 + sc%w0)/w1
        print '(i4, f12.4, f15.6, es12.2, f12.5)', s, sc%beta, sc%beta/(s**2 - 1), &
            abs(sc%w1 - w1)/w1, edge(sc)/beta
        call require(abs(sc%w1 - w1) <= 1e-12_dp*w1, 'w1 against the closed form')
        call require(abs(sc%beta - beta) <= 1e-12_dp*beta, 'beta against the closed form')
        call require(abs(sc%c(s) - 1) <= 1e-12_dp, 'c_s = 1')
        call require(edge(sc) >= beta*(1 - 1e-12_dp), 'stable on [-beta, 0]')
        if (s >= 10) call require(edge(sc) <= 1.001_dp*beta, &
            'the stability interval ends within 0.1 % beyond beta for s >= 10')
    end do
    call require(abs(sc%beta/(64**2 - 1) - 2*(1 - 2*eps/15)/3) <= 1e-3_dp, &
        'beta/(s^2 - 1) at s = 64 against (2/3)(1 - 2 eps/15)')

    do lev = 1, 3
        err(lev) = forced_error(5, 0.1_dp/2**lev)
    end do
    q = log(err(:2)/err(2:))/log(2.0_dp)
    print '(a, 3es10.2, a, 2f7.3)', 'forced linear problem, s = 5: errors', err, '  orders', q
    call require(all(abs(q - 2) <= 0.1_dp), 'order two')
    if (.not. ok) error stop 1
    print '(a)', 'RKC: coefficients, stability interval and order verified'

contains

    !> The largest x such that |R(-y)| <= 1 for all y in [0, x], on a grid of
    !> 2e4 points refined by bisection.
    real(dp) function edge(scheme) result(x)
        type(rkc_scheme_t), intent(in) :: scheme
        real(dp) :: lo, hi, mid, top
        integer :: i, n
        n = 20000
        top = 1.5_dp*scheme%beta
        lo = 0
        hi = top
        do i = 1, n
            if (abs(amplification(scheme, -top*i/n)) > 1 + 1e-12_dp) then
                hi = top*i/n
                exit
            end if
            lo = top*i/n
        end do
        do i = 1, 60
            mid = (lo + hi)/2
            if (abs(amplification(scheme, -mid)) > 1 + 1e-12_dp) then
                hi = mid
            else
                lo = mid
            end if
        end do
        x = lo
    end function edge

    !> y(h)/y(0) of one step on y' = (z/h) y.
    real(dp) function amplification(scheme, z) result(r)
        type(rkc_scheme_t), intent(in) :: scheme
        real(dp), intent(in) :: z
        type(linear_t) :: p
        complex(dp) :: y(1), work(1, 4)
        p%lambda = z
        y = 1
        call rkc_step(p, scheme, 0.0_dp, 1.0_dp, y, work)
        r = real(y(1), dp)
    end function amplification

    !> |y(1) - exact| for y' = lambda y + exp(i t), y(0) = 1, steps h.
    real(dp) function forced_error(s, h) result(e)
        integer, intent(in) :: s
        real(dp), intent(in) :: h
        type(rkc_scheme_t) :: scheme
        type(linear_t) :: p
        complex(dp) :: y(1), work(1, 4), exact, i1
        integer :: n, nstep, info2
        call rkc_scheme(s, eps, scheme, info2)
        p%lambda = (-2.0_dp, 1.0_dp)
        p%omega = 1
        p%forced = .true.
        i1 = (0, 1)
        y = 1
        nstep = nint(1/h)
        do n = 0, nstep - 1
            call rkc_step(p, scheme, n*h, h, y, work)
        end do
        exact = exp(p%lambda) + (exp(i1) - exp(p%lambda))/(i1 - p%lambda)
        e = abs(y(1) - exact)
    end function forced_error

    subroutine require(cond, what)
        logical, intent(in) :: cond
        character(*), intent(in) :: what
        if (.not. cond) then
            print '(a)', 'FAILED: '//what
            ok = .false.
        end if
    end subroutine require

end program test_fortnum_ode_rkc
