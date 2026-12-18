program roots
    use fortnum_kinds, only: dp
    use fortnum_status, only: fortnum_status_t, status_ok
    use fortnum_roots, only: root_brent
    use fortnum_homotopy, only: poly_system_t, poly_system_init, &
        poly_system_add_term, poly_system_finalize, homotopy_options_t, &
        homotopy_plant, homotopy_monodromy, homotopy_move
    implicit none

    type(fortnum_status_t) :: status
    type(poly_system_t) :: sys
    type(homotopy_options_t) :: opts
    complex(dp) :: x0(2), c0(5), ct(5)
    complex(dp), allocatable :: sols(:, :), out(:, :)
    logical, allocatable :: ok(:)
    real(dp), allocatable :: acc(:)
    real(dp) :: x
    integer :: nsol, i

    ! Scalar root of cos(x) = x in the bracket [0, 1]
    call root_brent(cos_minus_x, 0.0_dp, 1.0_dp, x, status)
    if (.not. status_ok(status)) error stop "root_brent failed"
    print '(a, f18.15)', "cos(x) = x at x = ", x

    ! All solutions of x^2 + y^2 - 5 = 0, x y - 2 = 0
    call poly_system_init(sys, 2)
    call poly_system_add_term(sys, 1, [1, 1], 1)
    call poly_system_add_term(sys, 1, [2, 2], 2)
    call poly_system_add_term(sys, 1, [integer ::], 3)
    call poly_system_add_term(sys, 2, [1, 2], 4)
    call poly_system_add_term(sys, 2, [integer ::], 5)
    call poly_system_finalize(sys)

    call homotopy_plant(sys, x0, c0, seed=1)
    opts = homotopy_options_t(target=4, stagnant_loops=50)
    call homotopy_monodromy(sys, x0, c0, opts, sols, nsol, status)
    if (.not. status_ok(status)) error stop "homotopy_monodromy failed"
    ct = [1, 1, -5, 1, -2]
    allocate (out(2, nsol), ok(nsol), acc(nsol))
    call homotopy_move(sys, sols, nsol, c0, ct, opts, out, ok, acc)
    print '(a)', "        x         y   converged"
    do i = 1, nsol
        print '(2f10.6, l8)', real(out(:, i)), ok(i)
    end do

contains

    pure function cos_minus_x(x) result(y)
        real(dp), intent(in) :: x
        real(dp) :: y
        y = cos(x) - x
    end function cos_minus_x

end program roots
