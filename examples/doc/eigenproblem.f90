program eigenproblem
    use fortnum_kinds, only: dp
    use fortnum_eigen, only: lanczos, eigen_options_t, eigen_stats_t, EIGEN_OK
    implicit none

    integer, parameter :: n = 400, nev = 4
    real(dp) :: start(n), values(nev), vectors(n, nev), residuals(nev), exact
    type(eigen_options_t) :: options
    type(eigen_stats_t) :: stats
    integer :: i, info

    ! Smallest eigenvalues of the 1D Laplacian tridiag(-1, 2, -1)
    start = [(sin(1.234_dp*i), i = 1, n)]
    options = eigen_options_t(max_basis=40, retain=16, max_restarts=500)
    call lanczos(laplacian, start, values, vectors, residuals, 1.0e-10_dp, &
        options, info, stats)
    if (info /= EIGEN_OK) error stop "lanczos did not converge"

    print '(a)', " k   lambda_k              exact 2-2cos(k pi/(n+1))  |difference|"
    do i = 1, nev
        exact = 2 - 2*cos(i*acos(-1.0_dp)/(n + 1))
        print '(i2, 2es24.15, es10.2)', i, values(i), exact, abs(values(i) - exact)
    end do

contains

    subroutine laplacian(x, y)
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: y(:)
        y = 2*x
        y(2:) = y(2:) - x(:n - 1)
        y(:n - 1) = y(:n - 1) - x(2:)
    end subroutine laplacian

end program eigenproblem
