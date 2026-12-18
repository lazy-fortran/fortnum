program integration
    use fortnum_kinds, only: dp
    use fortnum_status, only: fortnum_status_t
    use fortnum_quadrature, only: gauss_legendre
    use fortnum_integrate, only: integrate_qags, integrate_workspace_t, &
        integrate_epstab_t, integrate_result_t
    use fortplot, only: figure, plot, xlabel, ylabel, set_yscale, savefig
    implicit none

    integer, parameter :: nmax = 12
    real(dp) :: x(nmax), w(nmax), err(nmax), exact
    type(integrate_workspace_t) :: workspace
    type(integrate_epstab_t) :: epstab
    type(integrate_result_t) :: result
    type(fortnum_status_t) :: status
    integer :: n

    ! Gauss-Legendre on [-1, 1] for exp(x)
    exact = exp(1.0_dp) - exp(-1.0_dp)
    print '(a)', " n   |error|"
    do n = 1, nmax
        call gauss_legendre(n, x(:n), w(:n))
        err(n) = max(abs(sum(w(:n)*exp(x(:n))) - exact), 1.0e-17_dp)
        print '(i2, es10.2)', n, err(n)
    end do

    call figure()
    call plot([(real(n, dp), n = 1, nmax)], err, marker="o")
    call set_yscale("log")
    call xlabel("number of nodes n")
    call ylabel("absolute error")
    call savefig("gauss_legendre.png")

    ! Adaptive integration of an endpoint singularity
    call integrate_qags(log_over_sqrt, 0.0_dp, 1.0_dp, 0.0_dp, 1.0e-12_dp, &
        workspace, epstab, result, status)
    print '(a, f18.15, a, es9.2, a, i0)', "int_0^1 log(x)/sqrt(x) dx = ", &
        result%value, "  error estimate ", result%abserr, "  evaluations ", result%neval

contains

    function log_over_sqrt(x, ctx) result(fx)
        real(dp), intent(in) :: x
        class(*), intent(in), optional :: ctx
        real(dp) :: fx
        fx = log(x)/sqrt(x)
    end function log_over_sqrt

end program integration
