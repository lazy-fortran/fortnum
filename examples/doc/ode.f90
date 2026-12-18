program ode
    use fortnum_kinds, only: dp
    use fortnum_status, only: fortnum_status_t, status_ok
    use fortnum_ode, only: ode_solve
    use fortplot, only: figure, plot, xlabel, legend, savefig
    implicit none

    real(dp), parameter :: mu = 2.0_dp
    real(dp), allocatable :: t(:), y(:, :)
    type(fortnum_status_t) :: status

    ! Van der Pol oscillator y'' - mu (1 - y^2) y' + y = 0
    call ode_solve(van_der_pol, 0.0_dp, 20.0_dp, [2.0_dp, 0.0_dp], t, y, status, &
        rtol=1.0e-8_dp, atol=1.0e-10_dp)
    if (.not. status_ok(status)) error stop "ode_solve failed"
    print '(a, i0)', "accepted steps: ", size(t) - 1
    print '(a, 2f12.8)', "y(20), y'(20) = ", y(:, size(t))

    call figure()
    call plot(t, y(1, :), label="y")
    call plot(t, y(2, :), label="y'")
    call xlabel("t")
    call legend()
    call savefig("van_der_pol.png")

contains

    subroutine van_der_pol(t, y, dydt, ctx)
        real(dp), intent(in) :: t, y(:)
        real(dp), intent(out) :: dydt(:)
        class(*), intent(in), optional :: ctx
        dydt = [y(2), mu*(1 - y(1)**2)*y(2) - y(1)]
    end subroutine van_der_pol

end program ode
