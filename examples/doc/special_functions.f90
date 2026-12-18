program special_functions
    use fortnum_kinds, only: dp
    use fortnum_special, only: ellip_k, ellip_e
    use fortnum_special_coulomb, only: coulomb_fg0
    use fortplot, only: figure, plot, xlabel, legend, savefig
    implicit none

    integer, parameter :: n = 200
    real(dp), parameter :: eta = 0.25_dp
    real(dp) :: m(n), rho(n), f(n), g(n), fp(n), gp(n)
    logical :: ok
    integer :: i

    print '(a, f18.15)', "K(1/2) = ", ellip_k(0.5_dp)
    print '(a, f18.15)', "E(1/2) = ", ellip_e(0.5_dp)

    m = [(0.99_dp*(i - 1)/(n - 1), i = 1, n)]
    call figure()
    call plot(m, ellip_k(m), label="K(m)")
    call plot(m, ellip_e(m), label="E(m)")
    call xlabel("m")
    call legend()
    call savefig("elliptic.png")

    rho = [(0.04_dp*i, i = 1, n)]
    do i = 1, n
        call coulomb_fg0(eta, rho(i), f(i), g(i), fp(i), gp(i), ok)
        if (.not. ok) error stop "coulomb_fg0 failed"
    end do
    print '(a, es9.2)', "max |F'G - FG' - 1| = ", maxval(abs(fp*g - f*gp - 1))

    call figure()
    call plot(rho, f, label="F_0")
    call plot(rho, g, label="G_0")
    call xlabel("rho")
    call legend()
    call savefig("coulomb.png")
end program special_functions
