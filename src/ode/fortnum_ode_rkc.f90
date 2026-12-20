module fortnum_ode_rkc
    ! Second-order Runge-Kutta-Chebyshev (RKC) steps for mildly stiff systems
    ! y' = F(t, y) whose Jacobian has eigenvalues near the negative real axis
    ! (diffusion, collision operators). With s >= 2 stages, damping eps,
    ! w0 = 1 + eps/s^2, w1 = T_s'(w0)/T_s''(w0), b_j = T_j''(w0)/T_j'(w0)^2
    ! (b_0 = b_1 = b_2) and a_j = 1 - b_j T_j(w0):
    !
    !     Y_0 = y_n,   Y_1 = Y_0 + mus_1 h F_0,   mus_1 = b_1 w1,
    !     Y_j = (1 - mu_j - nu_j) Y_0 + mu_j Y_(j-1) + nu_j Y_(j-2)
    !           + mus_j h F(t + c_(j-1) h, Y_(j-1)) + gam_j h F_0,
    !     mu_j = 2 w0 b_j/b_(j-1),  nu_j = -b_j/b_(j-2),
    !     mus_j = 2 w1 b_j/b_(j-1), gam_j = -a_(j-1) mus_j,
    !     y_(n+1) = Y_s.
    !
    ! For y' = lambda y the step multiplies y by a_s + b_s T_s(w0 + w1 h lambda),
    ! which stays within [-1, 1] down to h lambda = -beta, beta = (1 + w0)/w1,
    ! about (2/3)(s^2 - 1)(1 - 2 eps/15). These are the formulas of the RKC
    ! code of B. P. Sommeijer, L. F. Shampine and J. G. Verwer (netlib
    ! ode/rkc.f, subroutine step; J. Comput. Appl. Math. 88 (1998) 315), whose
    ! damping is eps = 2/13.

    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private

    public :: rkc_scheme_t, rkc_scheme, rkc_complex_rhs_t, rkc_step

    !> Coefficients of one s-stage scheme; mu, nu, mus, gam and c of stage j.
    type :: rkc_scheme_t
        integer :: stages = 0
        real(dp) :: damping = 0, w0 = 0, w1 = 0, beta = 0
        real(dp), allocatable :: mu(:), nu(:), mus(:), gam(:), c(:)
    end type rkc_scheme_t

    !> Right-hand side f = F(t, y) of a complex system.
    type, abstract :: rkc_complex_rhs_t
    contains
        procedure(complex_rhs), deferred :: eval
    end type rkc_complex_rhs_t

    abstract interface
        subroutine complex_rhs(self, t, y, f)
            import :: rkc_complex_rhs_t, dp
            class(rkc_complex_rhs_t), intent(inout) :: self
            real(dp), intent(in) :: t
            complex(dp), intent(in) :: y(:)
            complex(dp), intent(out) :: f(:)
        end subroutine complex_rhs
    end interface

contains

    !> The scheme of s stages and damping eps; info = -1 for s < 2, -2 for
    !> eps < 0.
    pure subroutine rkc_scheme(s, eps, scheme, info)
        integer, intent(in) :: s
        real(dp), intent(in) :: eps
        type(rkc_scheme_t), intent(out) :: scheme
        integer, intent(out) :: info
        real(dp) :: t(0:s), dt(0:s), d2t(0:s), b(0:s)
        real(dp) :: w0, w1
        integer :: j
        info = 0
        if (s < 2) then
            info = -1
            return
        end if
        if (.not. eps >= 0) then
            info = -2
            return
        end if
        w0 = 1 + eps/s**2
        ! T_j, T_j' and T_j'' at w0 by the Chebyshev recurrence
        t(0) = 1; dt(0) = 0; d2t(0) = 0
        t(1) = w0; dt(1) = 1; d2t(1) = 0
        do j = 2, s
            t(j) = 2*w0*t(j - 1) - t(j - 2)
            dt(j) = 2*w0*dt(j - 1) - dt(j - 2) + 2*t(j - 1)
            d2t(j) = 2*w0*d2t(j - 1) - d2t(j - 2) + 4*dt(j - 1)
        end do
        w1 = dt(s)/d2t(s)
        do j = 2, s
            b(j) = d2t(j)/dt(j)**2
        end do
        b(0:1) = b(2)
        scheme%stages = s
        scheme%damping = eps
        scheme%w0 = w0
        scheme%w1 = w1
        scheme%beta = (1 + w0)/w1
        allocate (scheme%mu(s), scheme%nu(s), scheme%mus(s), scheme%gam(s), scheme%c(s))
        scheme%mu(1) = 0
        scheme%nu(1) = 0
        scheme%mus(1) = b(1)*w1
        scheme%gam(1) = 0
        scheme%c(1) = scheme%mus(1)
        do j = 2, s
            scheme%mu(j) = 2*w0*b(j)/b(j - 1)
            scheme%nu(j) = -b(j)/b(j - 2)
            scheme%mus(j) = 2*w1*b(j)/b(j - 1)
            scheme%gam(j) = -(1 - b(j - 1)*t(j - 1))*scheme%mus(j)
            scheme%c(j) = scheme%mu(j)*scheme%c(j - 1) + scheme%mus(j) + scheme%gam(j)
            if (j > 2) scheme%c(j) = scheme%c(j) + scheme%nu(j)*scheme%c(j - 2)
        end do
    end subroutine rkc_scheme

    !> One step of length h from y at t, in place; work(size(y), 4) is
    !> caller-provided.
    subroutine rkc_step(rhs, scheme, t, h, y, work)
        class(rkc_complex_rhs_t), intent(inout) :: rhs
        type(rkc_scheme_t), intent(in) :: scheme
        real(dp), intent(in) :: t, h
        complex(dp), intent(inout) :: y(:)
        complex(dp), intent(inout) :: work(:, :)
        integer :: j
        ! work: Y_0, F_0, Y_(j-1), Y_(j-2)
        work(:, 1) = y
        call rhs%eval(t, y, work(:, 2))
        work(:, 4) = y
        work(:, 3) = y + h*scheme%mus(1)*work(:, 2)
        do j = 2, scheme%stages
            call rhs%eval(t + scheme%c(j - 1)*h, work(:, 3), y)
            y = (1 - scheme%mu(j) - scheme%nu(j))*work(:, 1) + scheme%mu(j)*work(:, 3) &
                + scheme%nu(j)*work(:, 4) + h*scheme%mus(j)*y + h*scheme%gam(j)*work(:, 2)
            if (j < scheme%stages) then
                work(:, 4) = work(:, 3)
                work(:, 3) = y
            end if
        end do
    end subroutine rkc_step

end module fortnum_ode_rkc
