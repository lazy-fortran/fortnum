module fortnum_pseudospectra
    ! Matrix-free resolvent norms and pseudospectrum certificates for
    ! non-normal operators, where eigenvalues alone say little about
    ! stability. With R(z) = (A - z I)^{-1} and
    !   Lambda_eps(A) = { z : ||R(z)||_2 >= 1/eps }
    !                 = { z : z is an eigenvalue of A + E, ||E||_2 <= eps },
    ! two certificates follow from quantities a caller can compute:
    !
    !   resolvent_norm: Golub-Kahan-Lanczos bidiagonalisation of R(z),
    !     driven by the caller's shifted solve and its adjoint, estimates
    !     ||R(z)||_2. Its Ritz vector x gives the lower bound
    !     ||R(z) x|| / ||x|| <= ||R(z)||_2, so lower >= 1/eps proves
    !     z in Lambda_eps(A), up to the accuracy of the solves.
    !   pseudospectral_level: for any pair (lambda, x) the backward error
    !     eta = ||A x - lambda x|| / ||x|| makes lambda an exact eigenvalue
    !     of A - r x^H / ||x||^2, a perturbation of norm eta, so
    !     lambda in Lambda_eta(A).
    !
    ! An upper bound on ||R(z)||, and so a proof that z lies outside
    ! Lambda_eps, needs more than Krylov information and is not offered.
    !   Ref: Trefethen & Embree, Spectra and Pseudospectra (2005), ch. 2, 40;
    !        Golub & Kahan, SIAM J. Numer. Anal. 2, 205 (1965).
    use fortnum_kinds, only: dp
    use fortnum_lapack_svd, only: fortnum_dgesvd
    implicit none
    private
    public :: resolvent_t, resolvent_info_t, resolvent_norm, pseudospectral_level

    integer, parameter, public :: RESOLVENT_OK = 0
    integer, parameter, public :: RESOLVENT_NOT_CONVERGED = 1
    integer, parameter, public :: RESOLVENT_INVALID = -1
    integer, parameter, public :: RESOLVENT_SOLVE_FAILED = -2

    !> The resolvent at one point z: solve applies (A - z I)^{-1} and
    !> solve_adjoint (A - z I)^{-H}. Both return info 0 on success.
    type, abstract :: resolvent_t
    contains
        procedure(resolvent_solve), deferred :: solve
        procedure(resolvent_solve), deferred :: solve_adjoint
    end type resolvent_t

    abstract interface
        subroutine resolvent_solve(self, x, y, info)
            import :: resolvent_t, dp
            class(resolvent_t), intent(inout) :: self
            complex(dp), intent(in) :: x(:)
            complex(dp), intent(out) :: y(:)
            integer, intent(out) :: info
        end subroutine resolvent_solve
        subroutine complex_apply(x, y)
            import :: dp
            complex(dp), intent(in) :: x(:)
            complex(dp), intent(out) :: y(:)
        end subroutine complex_apply
    end interface

    type :: resolvent_info_t
        integer :: status = RESOLVENT_INVALID
        integer :: steps = 0, solves = 0
        !> ||R(z) x|| / ||x|| for the Ritz vector x: a lower bound on
        !> ||R(z)||_2 up to the accuracy of the solves.
        real(dp) :: lower = 0
        !> Largest singular value of the bidiagonal projection.
        real(dp) :: estimate = 0
    end type resolvent_info_t

contains

    !> Estimate ||(A - z I)^{-1}||_2 by at most `max_steps` steps of
    !> Golub-Kahan-Lanczos from `start`, with full reorthogonalisation,
    !> until the estimate changes by less than `tolerance` relative.
    subroutine resolvent_norm(r, start, max_steps, tolerance, info)
        class(resolvent_t), intent(inout) :: r
        complex(dp), intent(in) :: start(:)
        integer, intent(in) :: max_steps
        real(dp), intent(in) :: tolerance
        type(resolvent_info_t), intent(out) :: info
        complex(dp), allocatable :: u(:, :), v(:, :), w(:), x(:)
        real(dp), allocatable :: alpha(:), beta(:), y(:)
        real(dp) :: previous, norm
        integer :: n, j, status

        n = size(start)
        info%status = RESOLVENT_INVALID
        norm = vector_norm(start)
        if (n < 1 .or. max_steps < 1 .or. tolerance < 0 .or. norm == 0) return
        allocate (u(n, max_steps), v(n, max_steps + 1), w(n), alpha(max_steps), &
                  beta(max_steps))
        v(:, 1) = start/norm
        previous = 0
        info%status = RESOLVENT_NOT_CONVERGED
        do j = 1, max_steps
            call r%solve(v(:, j), w, status)
            info%solves = info%solves + 1
            if (status /= 0) then
                info%status = RESOLVENT_SOLVE_FAILED
                return
            end if
            if (j > 1) w = w - beta(j - 1)*u(:, j - 1)
            call orthogonalise(w, u(:, :j - 1))
            alpha(j) = vector_norm(w)
            ! An invariant subspace: the previous projection was exact.
            if (alpha(j) == 0) then
                if (j > 1) info%status = RESOLVENT_OK
                exit
            end if
            u(:, j) = w/alpha(j)
            call r%solve_adjoint(u(:, j), w, status)
            info%solves = info%solves + 1
            if (status /= 0) then
                info%status = RESOLVENT_SOLVE_FAILED
                return
            end if
            w = w - alpha(j)*v(:, j)
            call orthogonalise(w, v(:, :j))
            beta(j) = vector_norm(w)
            call largest_singular(alpha(:j), beta(:j - 1), info%estimate, y)
            info%steps = j
            if (abs(info%estimate - previous) <= tolerance*info%estimate) then
                info%status = RESOLVENT_OK
                exit
            end if
            previous = info%estimate
            ! An invariant subspace: the projection is exact.
            if (beta(j) <= epsilon(1.0_dp)*info%estimate) then
                info%status = RESOLVENT_OK
                exit
            end if
            v(:, j + 1) = w/beta(j)
        end do
        if (info%steps == 0) then
            ! alpha(1) = 0: start lies in the kernel of R, impossible for an
            ! invertible A - z I, so the solve is wrong.
            info%status = RESOLVENT_SOLVE_FAILED
            return
        end if
        call largest_singular(alpha(:info%steps), beta(:info%steps - 1), info%estimate, y)
        x = matmul(v(:, :info%steps), cmplx(y, 0.0_dp, dp))
        call r%solve(x, w, status)
        info%solves = info%solves + 1
        if (status /= 0) then
            info%status = RESOLVENT_SOLVE_FAILED
            return
        end if
        info%lower = vector_norm(w)/vector_norm(x)
    end subroutine resolvent_norm

    !> eta = ||A x - lambda x|| / ||x||: lambda lies in Lambda_eta(A).
    function pseudospectral_level(apply, lambda, x) result(eta)
        procedure(complex_apply) :: apply
        complex(dp), intent(in) :: lambda, x(:)
        real(dp) :: eta
        complex(dp) :: ax(size(x))

        call apply(x, ax)
        eta = vector_norm(ax - lambda*x)/vector_norm(x)
    end function pseudospectral_level

    !> Largest singular value and its right singular vector of the k x k
    !> upper bidiagonal matrix with diagonal alpha and superdiagonal beta.
    subroutine largest_singular(alpha, beta, sigma, y)
        real(dp), intent(in) :: alpha(:), beta(:)
        real(dp), intent(out) :: sigma
        real(dp), allocatable, intent(out) :: y(:)
        real(dp), allocatable :: b(:, :), s(:), vt(:, :), work(:)
        real(dp) :: dummy(1, 1)
        integer :: k, i, info

        k = size(alpha)
        allocate (b(k, k), s(k), vt(k, k), work(max(1, 5*k + k)))
        b = 0
        do i = 1, k
            b(i, i) = alpha(i)
            if (i < k) b(i, i + 1) = beta(i)
        end do
        call fortnum_dgesvd('N', 'A', k, k, b, k, s, dummy, 1, vt, k, work, size(work), info)
        if (info /= 0) error stop "fortnum_pseudospectra: bidiagonal SVD failed"
        sigma = s(1)
        y = vt(1, :)
    end subroutine largest_singular

    !> Two passes of classical Gram-Schmidt against the columns of q.
    subroutine orthogonalise(w, q)
        complex(dp), intent(inout) :: w(:)
        complex(dp), intent(in) :: q(:, :)
        integer :: pass

        if (size(q, 2) == 0) return
        do pass = 1, 2
            w = w - matmul(q, matmul(conjg(transpose(q)), w))
        end do
    end subroutine orthogonalise

    pure function vector_norm(x) result(s)
        complex(dp), intent(in) :: x(:)
        real(dp) :: s

        s = sqrt(sum(real(x, dp)**2 + aimag(x)**2))
    end function vector_norm

end module fortnum_pseudospectra
