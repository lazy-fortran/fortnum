program derivatives
    use fortnum_kinds, only: dp
    use fortnum_special, only: dawson, dawson_jvp
    use fortplot, only: figure, plot, xlabel, ylabel, set_xscale, set_yscale, &
        legend, savefig
    implicit none

    integer, parameter :: nh = 13
    real(dp), parameter :: x = 0.5_dp
    real(dp) :: jvp(1), h(nh), err(nh)
    integer :: i

    ! dF/dx from the analytical product, F' = 1 - 2 x F
    call dawson_jvp([x], [1.0_dp], jvp)
    print '(a, es9.2)', "|jvp - (1 - 2xF)| = ", abs(jvp(1) - (1 - 2*x*dawson(x)))

    ! Central differences approach it only until rounding dominates
    h = [(10.0_dp**(-i), i = 1, nh)]
    err = max(abs((dawson(x + h) - dawson(x - h))/(2*h) - jvp(1)), 1.0e-17_dp)
    print '(a)', "     h    |central difference - jvp|"
    do i = 1, nh, 2
        print '(es9.1, es12.2)', h(i), err(i)
    end do

    call figure()
    call plot(h, err, marker="o", label="central difference")
    call set_xscale("log")
    call set_yscale("log")
    call xlabel("step h")
    call ylabel("error against dawson_jvp")
    call legend()
    call savefig("central_difference.png")
end program derivatives
