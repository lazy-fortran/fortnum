program test_fortnum_tensor_bspline
    ! Behavioral oracles for tensor-product B-spline interpolation: the data at
    ! the nodes, exact tensor polynomials of degree p, the convergence orders
    ! p+1, p, p-1 of value, gradient and Hessian on a smooth function, Taylor
    ! remainders of the spline itself, C^(p-1) continuity across knots and
    ! periodicity; the same for the local quasi-interpolant on uniform grids,
    ! and its locality: a changed datum moves it nowhere beyond the stencil.
    ! Single-point calls cost at most four times a point of a batch on all
    ! threads, so that tracing loops can evaluate one point at a time.
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64, error_unit
    !$ use omp_lib, only: omp_get_max_threads
    use fortnum_status, only: fortnum_status_t, FORTNUM_OK
    use fortnum_tensor_bspline, only: tensor_bspline_t, tensor_bspline_init, &
        tensor_bspline_eval, tensor_bspline_eval_grad, tensor_bspline_eval_hess
    implicit none

    real(dp), parameter :: pi = acos(-1.0_dp)
    integer, parameter :: nfp = 5
    real(dp), parameter :: lphi = 2.0_dp*pi/nfp
    real(dp), parameter :: lo(3) = [1.0_dp, -0.5_dp, 0.0_dp]
    real(dp), parameter :: hi(3) = [2.0_dp, 0.5_dp, lphi]
    logical, parameter :: per(3) = [.false., .false., .true.]
    integer, parameter :: degrees(3) = [1, 3, 5]
    integer :: nfail, k
    ! stencil half-width of the quasi-interpolant (0: interpolation) and the
    ! factor of every node stretch, 0 for its uniform grids
    integer :: half = 0
    real(dp) :: stretch_factor = 1.0_dp

    nfail = 0
    do k = 1, size(degrees)
        call test_nodes_3d(degrees(k))
        call test_nodes_2d(degrees(k))
        call test_polynomial_3d(degrees(k))
        call test_polynomial_2d(degrees(k))
        call test_orders(degrees(k))
        call test_periodicity(degrees(k))
        call test_continuity(degrees(k))
        call test_gradient(degrees(k))
    end do
    call test_taylor(3)
    call test_taylor(5)
    half = 4
    stretch_factor = 0.0_dp
    do k = 1, size(degrees)
        call test_polynomial_3d(degrees(k))
        call test_polynomial_2d(degrees(k))
        call test_orders(degrees(k))
        call test_periodicity(degrees(k))
        call test_continuity(degrees(k))
        call test_gradient(degrees(k))
    end do
    half = 0
    stretch_factor = 1.0_dp
    call test_locality(3)
    call test_locality(5)
    call test_invalid_input()
    call test_single_point_cost()

    if (nfail > 0) then
        write (error_unit, "(i0,a)") nfail, " tensor B-spline checks failed"
        error stop 1
    end if
    write (*, "(a)") "tensor B-spline tests passed"

contains

    subroutine check(label, ok, value)
        character(*), intent(in) :: label
        logical, intent(in) :: ok
        real(dp), intent(in) :: value

        if (.not. ok) then
            write (error_unit, "(a,a,es12.4)") "FAIL ", label, value
            nfail = nfail + 1
        end if
    end subroutine check

    subroutine check_ok(label, status)
        character(*), intent(in) :: label
        type(fortnum_status_t), intent(in) :: status

        if (status%code /= FORTNUM_OK) then
            write (error_unit, "(a,a,a,a)") "FAIL ", label, ": ", trim(status%msg)
            nfail = nfail + 1
        end if
    end subroutine check_ok

    ! Uniform (stretch = 0) or smoothly stretched nodes on [a, b] or, when
    ! periodic, on [a, b) with period b - a.
    function grid(n, a, b, periodic, stretch) result(x)
        integer, intent(in) :: n
        real(dp), intent(in) :: a, b, stretch
        logical, intent(in) :: periodic
        real(dp) :: x(n)

        integer :: i
        real(dp) :: s

        do i = 1, n
            if (periodic) then
                s = real(i - 1, dp)/n
                x(i) = a + (b - a)*(s + stretch_factor*stretch*sin(2.0_dp*pi*s))
            else
                s = real(i - 1, dp)/(n - 1)
                x(i) = a + (b - a)*(s + stretch_factor*stretch*sin(pi*s))
            end if
        end do
    end function grid

    ! Weyl sequence points inside the box [lo, hi]^d.
    function sample_points(d, m) result(x)
        integer, intent(in) :: d, m
        real(dp) :: x(d, m)

        real(dp), parameter :: alpha(3) = [0.6180339887498949_dp, &
            0.7548776662466927_dp, 0.5698402909980532_dp]
        integer :: i, a

        do i = 1, m
            do a = 1, d
                x(a, i) = lo(a) + (hi(a) - lo(a))*modulo(0.31_dp*a + i*alpha(a), 1.0_dp)
            end do
        end do
    end function sample_points

    ! Factors g(0:2) = g, g', g'' of the smooth test function
    ! f = P(R) Q(Z) (1.5 + sin(nfp phi + 0.4)) with polynomials of degree p+1.
    function smooth_factor(a, p, x) result(g)
        integer, intent(in) :: a, p
        real(dp), intent(in) :: x
        real(dp) :: g(0:2)

        integer :: q

        q = p + 1
        select case (a)
        case (1)
            g = [x**q + 0.5_dp*x, q*x**(q - 1) + 0.5_dp, q*(q - 1)*x**(q - 2)]
        case (2)
            g = [1.3_dp + x**q - x**2, q*x**(q - 1) - 2.0_dp*x, &
                q*(q - 1)*x**(q - 2) - 2.0_dp]
        case default
            g = [1.5_dp + sin(nfp*x + 0.4_dp), nfp*cos(nfp*x + 0.4_dp), &
                -nfp**2*sin(nfp*x + 0.4_dp)]
        end select
    end function smooth_factor

    ! Factors of the degree-p tensor polynomial of component c along axis a.
    function poly_factor(c, a, p, x) result(g)
        integer, intent(in) :: c, a, p
        real(dp), intent(in) :: x
        real(dp) :: g(0:2)

        integer :: k
        real(dp) :: coef

        g = 0.0_dp
        do k = 0, p
            coef = (-1.0_dp)**(k + c)*(1.0_dp + 0.3_dp*a)/(k + c)
            g(0) = g(0) + coef*x**k
            if (k >= 1) g(1) = g(1) + coef*k*x**(k - 1)
            if (k >= 2) g(2) = g(2) + coef*k*(k - 1)*x**(k - 2)
        end do
    end function poly_factor

    ! Value, gradient and Hessian of a product of one-dimensional factors.
    subroutine product_derivatives(d, g, f, df, d2f)
        integer, intent(in) :: d
        real(dp), intent(in) :: g(0:2, d)
        real(dp), intent(out) :: f, df(d), d2f(d, d)

        integer :: a, b, c
        real(dp) :: t

        f = product(g(0, :))
        do a = 1, d
            do b = 1, d
                t = 1.0_dp
                do c = 1, d
                    if (a == b .and. c == a) then
                        t = t*g(2, c)
                    else if (c == a .or. c == b) then
                        t = t*g(1, c)
                    else
                        t = t*g(0, c)
                    end if
                end do
                d2f(a, b) = t
            end do
            t = 1.0_dp
            do c = 1, d
                t = t*merge(g(1, c), g(0, c), c == a)
            end do
            df(a) = t
        end do
    end subroutine product_derivatives

    subroutine smooth_exact(p, x, f, df, d2f)
        integer, intent(in) :: p
        real(dp), intent(in) :: x(3)
        real(dp), intent(out) :: f, df(3), d2f(3, 3)

        real(dp) :: g(0:2, 3)
        integer :: a

        do a = 1, 3
            g(:, a) = smooth_factor(a, p, x(a))
        end do
        call product_derivatives(3, g, f, df, d2f)
    end subroutine smooth_exact

    subroutine build_smooth(p, n, stretch, spl)
        integer, intent(in) :: p, n(3)
        real(dp), intent(in) :: stretch
        type(tensor_bspline_t), intent(out) :: spl

        real(dp), allocatable :: x1(:), x2(:), x3(:), y(:, :, :, :)
        real(dp) :: df(3), d2f(3, 3)
        type(fortnum_status_t) :: status
        integer :: i, j, k

        x1 = grid(n(1), lo(1), hi(1), .false., stretch)
        x2 = grid(n(2), lo(2), hi(2), .false., stretch)
        x3 = grid(n(3), lo(3), hi(3), .true., stretch)
        allocate (y(2, n(1), n(2), n(3)))
        do k = 1, n(3)
            do j = 1, n(2)
                do i = 1, n(1)
                    call smooth_exact(p, [x1(i), x2(j), x3(k)], y(1, i, j, k), df, d2f)
                    y(2, i, j, k) = -0.5_dp*y(1, i, j, k) + x1(i)*x2(j)
                end do
            end do
        end do
        call tensor_bspline_init(spl, x1, x2, x3, y, p, per, [0.0_dp, 0.0_dp, lphi], &
            status, local=half)
        call check_ok("build smooth", status)
    end subroutine build_smooth

    subroutine test_nodes_3d(p)
        integer, intent(in) :: p

        integer, parameter :: n(3) = [9, 8, 7]
        type(tensor_bspline_t) :: spl
        type(fortnum_status_t) :: status
        real(dp) :: x1(n(1)), x2(n(2)), x3(n(3)), y(3, n(1), n(2), n(3))
        real(dp) :: pts(3, product(n)), f(3, product(n))
        integer :: i, j, k, ip

        x1 = grid(n(1), lo(1), hi(1), .false., 0.12_dp)
        x2 = grid(n(2), lo(2), hi(2), .false., 0.0_dp)
        x3 = grid(n(3), lo(3), hi(3), .true., 0.05_dp)
        ip = 0
        do k = 1, n(3)
            do j = 1, n(2)
                do i = 1, n(1)
                    ip = ip + 1
                    y(1, i, j, k) = sin(1.7_dp*i + 2.3_dp*j*j + 0.7_dp*k)
                    y(2, i, j, k) = cos(0.3_dp*i*j - 1.1_dp*k*k)
                    y(3, i, j, k) = real(mod(i*j + 3*k, 5), dp)
                    pts(:, ip) = [x1(i), x2(j), x3(k)]
                end do
            end do
        end do
        call tensor_bspline_init(spl, x1, x2, x3, y, p, per, [0.0_dp, 0.0_dp, lphi], &
            status)
        call check_ok("nodes 3d init", status)
        call tensor_bspline_eval(spl, pts, f, status)
        call check_ok("nodes 3d eval", status)
        call check("nodes 3d reproduction", &
            maxval(abs(f - reshape(y, [3, product(n)]))) <= 1.0e-12_dp, &
            maxval(abs(f - reshape(y, [3, product(n)]))))
    end subroutine test_nodes_3d

    subroutine test_nodes_2d(p)
        integer, intent(in) :: p

        integer, parameter :: n(2) = [10, 7]
        type(tensor_bspline_t) :: spl
        type(fortnum_status_t) :: status
        real(dp) :: x1(n(1)), x2(n(2)), y(1, n(1), n(2))
        real(dp) :: pts(2, product(n)), f(1, product(n))
        integer :: i, j, ip

        x1 = grid(n(1), 0.0_dp, 1.0_dp, .true., 0.05_dp)
        x2 = grid(n(2), lo(2), hi(2), .false., 0.1_dp)
        ip = 0
        do j = 1, n(2)
            do i = 1, n(1)
                ip = ip + 1
                y(1, i, j) = sin(1.7_dp*i + 2.3_dp*j*j)
                pts(:, ip) = [x1(i), x2(j)]
            end do
        end do
        call tensor_bspline_init(spl, x1, x2, y, p, [.true., .false.], &
            [1.0_dp, 0.0_dp], status)
        call check_ok("nodes 2d init", status)
        call tensor_bspline_eval(spl, pts, f, status)
        call check_ok("nodes 2d eval", status)
        call check("nodes 2d reproduction", &
            maxval(abs(f - reshape(y, [1, product(n)]))) <= 1.0e-12_dp, &
            maxval(abs(f - reshape(y, [1, product(n)]))))
    end subroutine test_nodes_2d

    ! All-clamped stretched grid with p+2 nodes or more per axis: every tensor
    ! polynomial of degree p per variable is reproduced with its derivatives.
    subroutine test_polynomial_3d(p)
        integer, intent(in) :: p

        integer, parameter :: m = 300
        type(tensor_bspline_t) :: spl
        type(fortnum_status_t) :: status
        integer :: n(3), i, j, k, c, a
        real(dp), allocatable :: x1(:), x2(:), x3(:), y(:, :, :, :)
        real(dp) :: pts(3, m), f(2, m), df(3, 2, m), d2f(3, 3, 2, m)
        real(dp) :: g(0:2, 3), fe, dfe(3), d2fe(3, 3), err(0:2)

        n = [p + 2, p + 5, 2*p + 3]
        x1 = grid(n(1), lo(1), hi(1), .false., 0.12_dp)
        x2 = grid(n(2), lo(2), hi(2), .false., 0.1_dp)
        x3 = grid(n(3), lo(3), hi(3), .false., 0.08_dp)
        allocate (y(2, n(1), n(2), n(3)))
        do k = 1, n(3)
            do j = 1, n(2)
                do i = 1, n(1)
                    do c = 1, 2
                        g(:, 1) = poly_factor(c, 1, p, x1(i))
                        g(:, 2) = poly_factor(c, 2, p, x2(j))
                        g(:, 3) = poly_factor(c, 3, p, x3(k))
                        call product_derivatives(3, g, y(c, i, j, k), dfe, d2fe)
                    end do
                end do
            end do
        end do
        call tensor_bspline_init(spl, x1, x2, x3, y, p, [.false., .false., .false.], &
            [0.0_dp, 0.0_dp, 0.0_dp], status, local=half)
        call check_ok("polynomial 3d init", status)
        pts = sample_points(3, m)
        call tensor_bspline_eval_hess(spl, pts, f, df, d2f, status)
        call check_ok("polynomial 3d eval", status)
        err = 0.0_dp
        do i = 1, m
            do c = 1, 2
                do a = 1, 3
                    g(:, a) = poly_factor(c, a, p, pts(a, i))
                end do
                call product_derivatives(3, g, fe, dfe, d2fe)
                err(0) = max(err(0), abs(f(c, i) - fe))
                err(1) = max(err(1), maxval(abs(df(:, c, i) - dfe)))
                err(2) = max(err(2), maxval(abs(d2f(:, :, c, i) - d2fe)))
            end do
        end do
        call check("polynomial 3d value", err(0) <= 1.0e-12_dp, err(0))
        call check("polynomial 3d gradient", err(1) <= 1.0e-10_dp, err(1))
        call check("polynomial 3d Hessian", err(2) <= 1.0e-8_dp, err(2))
    end subroutine test_polynomial_3d

    subroutine test_polynomial_2d(p)
        integer, intent(in) :: p

        integer, parameter :: m = 300
        type(tensor_bspline_t) :: spl
        type(fortnum_status_t) :: status
        integer :: n(2), i, j, a
        real(dp), allocatable :: x1(:), x2(:), y(:, :, :)
        real(dp) :: pts(2, m), f(1, m), df(2, 1, m), d2f(2, 2, 1, m)
        real(dp) :: g(0:2, 2), fe, dfe(2), d2fe(2, 2), err(0:2)

        n = [p + 1, 2*p + 4]
        x1 = grid(n(1), lo(1), hi(1), .false., 0.12_dp)
        x2 = grid(n(2), lo(2), hi(2), .false., 0.1_dp)
        allocate (y(1, n(1), n(2)))
        do j = 1, n(2)
            do i = 1, n(1)
                g(:, 1) = poly_factor(1, 1, p, x1(i))
                g(:, 2) = poly_factor(1, 2, p, x2(j))
                call product_derivatives(2, g, y(1, i, j), dfe, d2fe)
            end do
        end do
        call tensor_bspline_init(spl, x1, x2, y, p, [.false., .false.], &
            [0.0_dp, 0.0_dp], status, local=half)
        call check_ok("polynomial 2d init", status)
        pts = sample_points(2, m)
        call tensor_bspline_eval_hess(spl, pts, f, df, d2f, status)
        call check_ok("polynomial 2d eval", status)
        err = 0.0_dp
        do i = 1, m
            do a = 1, 2
                g(:, a) = poly_factor(1, a, p, pts(a, i))
            end do
            call product_derivatives(2, g, fe, dfe, d2fe)
            err(0) = max(err(0), abs(f(1, i) - fe))
            err(1) = max(err(1), maxval(abs(df(:, 1, i) - dfe)))
            err(2) = max(err(2), maxval(abs(d2f(:, :, 1, i) - d2fe)))
        end do
        call check("polynomial 2d value", err(0) <= 1.0e-12_dp, err(0))
        call check("polynomial 2d gradient", err(1) <= 1.0e-10_dp, err(1))
        call check("polynomial 2d Hessian", err(2) <= 1.0e-8_dp, err(2))
    end subroutine test_polynomial_2d

    ! Maximum errors of value, gradient and Hessian of component 1 against the
    ! smooth function on uniform grids with spacing h, h/2, h/4. The points sit
    ! at the same relative positions theta in the cells that start at the
    ! nodes of the coarsest grid, so the error ratios approach 2^(p+1-k).
    subroutine test_orders(p)
        integer, intent(in) :: p

        integer, parameter :: base = 12, ntheta = 2, m = base**3*ntheta
        real(dp), parameter :: theta(3, ntheta) = reshape([0.37_dp, 0.61_dp, &
            0.29_dp, 0.83_dp, 0.17_dp, 0.55_dp], [3, ntheta])
        type(tensor_bspline_t) :: spl
        type(fortnum_status_t) :: status
        real(dp), allocatable :: pts(:, :), f(:, :), df(:, :, :), d2f(:, :, :, :)
        real(dp) :: fe, dfe(3), d2fe(3, 3), err(0:2, 3), order(0:2, 2), h(3)
        integer :: level, nc, i, j, k, t, ip, kd
        character(64) :: label

        allocate (pts(3, m), f(2, m), df(3, 2, m), d2f(3, 3, 2, m))
        err = 0.0_dp
        do level = 1, 3
            nc = base*2**(level - 1)
            h = (hi - lo)/nc
            call build_smooth(p, [nc + 1, nc + 1, nc], 0.0_dp, spl)
            ip = 0
            do k = 0, base - 1
                do j = 0, base - 1
                    do i = 0, base - 1
                        do t = 1, ntheta
                            ip = ip + 1
                            pts(:, ip) = lo + (hi - lo)*[i, j, k]/real(base, dp) &
                                + theta(:, t)*h
                        end do
                    end do
                end do
            end do
            call tensor_bspline_eval_hess(spl, pts, f, df, d2f, status)
            call check_ok("orders eval", status)
            do i = 1, m
                call smooth_exact(p, pts(:, i), fe, dfe, d2fe)
                err(0, level) = max(err(0, level), abs(f(1, i) - fe))
                err(1, level) = max(err(1, level), maxval(abs(df(:, 1, i) - dfe)))
                err(2, level) = max(err(2, level), maxval(abs(d2f(:, :, 1, i) - d2fe)))
            end do
        end do
        order = log(err(:, 1:2)/err(:, 2:3))/log(2.0_dp)
        write (*, "(a,i0,a,3(es10.2),a,6f6.2)") "p=", p, " errors at h/4:", &
            err(:, 3), " orders:", order(:, 1), order(:, 2)
        do kd = 0, min(2, p)
            if (p == 1 .and. kd == 2) cycle
            write (label, "(a,i0,a,i0)") "order p=", p, " derivative ", kd
            call check(trim(label), &
                abs(order(kd, 2) - real(p + 1 - kd, dp)) <= 0.2_dp, order(kd, 2))
        end do
    end subroutine test_orders

    ! tensor_bspline_eval_grad, which has a kernel of its own for two quintic
    ! components, against value and gradient of tensor_bspline_eval_hess, which the
    ! exact polynomials and the orders test. Nodes, both ends and other periods count.
    subroutine test_gradient(p)
        integer, intent(in) :: p

        integer, parameter :: m = 200
        type(tensor_bspline_t) :: spl
        type(fortnum_status_t) :: status
        real(dp) :: pts(3, m), f(2, m, 2), df(3, 2, m, 2), d2f(3, 3, 2, m), err(2)

        call build_smooth(p, [14, 12, 15], 0.08_dp, spl)
        pts = sample_points(3, m)
        pts(:, 1) = lo
        pts(:, 2) = hi
        pts(:, 3) = [hi(1), lo(2), 3*lphi]
        pts(3, 4:40) = pts(3, 4:40) - 2*lphi
        pts(:2, 41) = [spl%axis(1)%nodes(5), spl%axis(2)%nodes(6)]
        call tensor_bspline_eval_grad(spl, pts, f(:, :, 1), df(:, :, :, 1), status)
        call check_ok("gradient eval", status)
        call tensor_bspline_eval_hess(spl, pts, f(:, :, 2), df(:, :, :, 2), d2f, status)
        err = [maxval(abs(f(:, :, 1) - f(:, :, 2))), &
            maxval(abs(df(:, :, :, 1) - df(:, :, :, 2)))] &
            /[maxval(abs(f(:, :, 2))), maxval(abs(df(:, :, :, 2)))]
        call check("gradient alone, value", err(1) <= 1.0e-14_dp, err(1))
        call check("gradient alone, gradient", err(2) <= 1.0e-13_dp, err(2))
    end subroutine test_gradient

    ! Within one cell the spline is a polynomial, so the first- and second-order
    ! Taylor remainders of its value decay as eps^2 and eps^3.
    subroutine test_taylor(p)
        integer, intent(in) :: p

        integer, parameter :: ncell = 6
        type(tensor_bspline_t) :: spl
        type(fortnum_status_t) :: status
        real(dp) :: x0(3, 1), f0(2, 1), g0(3, 2, 1), h0(3, 3, 2, 1)
        real(dp) :: xe(3, 3), fe(2, 3), v(3), eps, r1(3), r2(3), hmin
        real(dp), allocatable :: x1(:), x2(:), x3(:)
        integer :: cell, e, c
        integer, parameter :: n(3) = [11, 9, 10]

        call build_smooth(p, n, 0.08_dp, spl)
        x1 = grid(n(1), lo(1), hi(1), .false., 0.08_dp)
        x2 = grid(n(2), lo(2), hi(2), .false., 0.08_dp)
        x3 = grid(n(3), lo(3), hi(3), .true., 0.08_dp)
        do cell = 1, ncell
            ! Centre of a node cell, which lies inside one knot span.
            x0(:, 1) = 0.5_dp*[x1(cell) + x1(cell + 1), x2(cell + 1) + x2(cell + 2), &
                x3(cell + 2) + x3(cell + 3)]
            hmin = 0.5_dp*minval([x1(cell + 1) - x1(cell), x2(cell + 2) - x2(cell + 1), &
                x3(cell + 3) - x3(cell + 2)])
            v = [cos(0.7_dp*cell), sin(0.7_dp*cell)*cos(1.3_dp*cell), &
                sin(0.7_dp*cell)*sin(1.3_dp*cell)]
            call tensor_bspline_eval_hess(spl, x0, f0, g0, h0, status)
            call check_ok("taylor eval", status)
            do e = 1, 3
                xe(:, e) = x0(:, 1) + hmin/2**(e + 3)*v
            end do
            call tensor_bspline_eval(spl, xe, fe, status)
            do c = 1, 2
                do e = 1, 3
                    eps = hmin/2**(e + 3)
                    r1(e) = abs(fe(c, e) - f0(c, 1) - eps*dot_product(g0(:, c, 1), v))
                    r2(e) = abs(fe(c, e) - f0(c, 1) - eps*dot_product(g0(:, c, 1), v) &
                        - 0.5_dp*eps**2*dot_product(v, matmul(h0(:, :, c, 1), v)))
                end do
                call check("taylor gradient remainder order", &
                    abs(log(r1(2)/r1(3))/log(2.0_dp) - 2.0_dp) <= 0.1_dp, &
                    log(r1(2)/r1(3))/log(2.0_dp))
                call check("taylor Hessian remainder order", &
                    abs(log(r2(2)/r2(3))/log(2.0_dp) - 3.0_dp) <= 0.1_dp, &
                    log(r2(2)/r2(3))/log(2.0_dp))
            end do
        end do
    end subroutine test_taylor

    ! Value, gradient and (for p >= 3) Hessian agree to roundoff on both sides
    ! of every interior knot and of the periodic seam.
    subroutine test_continuity(p)
        integer, intent(in) :: p

        integer, parameter :: n(3) = [12, 10, 9]
        type(tensor_bspline_t) :: spl
        type(fortnum_status_t) :: status
        real(dp), allocatable :: knots(:), x1(:), x2(:), x3(:)
        real(dp) :: pts(3, 2), f(2, 2), df(3, 2, 2), d2f(3, 3, 2, 2), base(3, 1)
        real(dp) :: jump(0:2), scale(0:2)
        integer :: a, i, m
        character(64) :: label

        call build_smooth(p, n, 0.1_dp, spl)
        x1 = grid(n(1), lo(1), hi(1), .false., 0.1_dp)
        x2 = grid(n(2), lo(2), hi(2), .false., 0.1_dp)
        x3 = grid(n(3), lo(3), hi(3), .true., 0.1_dp)
        base = sample_points(3, 1)
        ! the knots inside the clamped axes: all nodes for the quasi-interpolant
        m = merge(0, (p - 1)/2, half > 0)
        jump = 0.0_dp
        scale = 0.0_dp
        do a = 1, 3
            select case (a)
            case (1)
                knots = x1(2 + m:n(1) - 1 - m)
            case (2)
                knots = x2(2 + m:n(2) - 1 - m)
            case default
                knots = x3
            end select
            do i = 1, size(knots)
                pts(:, 1) = base(:, 1)
                pts(:, 2) = base(:, 1)
                pts(a, 1) = nearest(knots(i), -1.0_dp)
                pts(a, 2) = knots(i)
                call tensor_bspline_eval_hess(spl, pts, f, df, d2f, status)
                call check_ok("continuity eval", status)
                jump(0) = max(jump(0), maxval(abs(f(:, 1) - f(:, 2))))
                jump(1) = max(jump(1), maxval(abs(df(:, :, 1) - df(:, :, 2))))
                jump(2) = max(jump(2), maxval(abs(d2f(:, :, :, 1) - d2f(:, :, :, 2))))
                scale(0) = max(scale(0), maxval(abs(f)))
                scale(1) = max(scale(1), maxval(abs(df)))
                scale(2) = max(scale(2), maxval(abs(d2f)))
            end do
        end do
        do i = 0, min(2, p - 1)
            write (label, "(a,i0,a,i0)") "continuity p=", p, " derivative ", i
            call check(trim(label), jump(i) <= 1.0e-12_dp*scale(i), jump(i)/scale(i))
        end do
        ! A linear spline has a gradient jump; the check must see it.
        if (p == 1) call check("continuity p=1 gradient kink", &
            jump(1) > 1.0e-6_dp*scale(1), jump(1))
    end subroutine test_continuity

    ! Shifting phi by whole periods returns the same value and derivatives.
    subroutine test_periodicity(p)
        integer, intent(in) :: p

        integer, parameter :: m = 50
        type(tensor_bspline_t) :: spl
        type(fortnum_status_t) :: status
        real(dp) :: pts(3, m), shifted(3, m)
        real(dp) :: f(2, m), df(3, 2, m), d2f(3, 3, 2, m)
        real(dp) :: fs(2, m), dfs(3, 2, m), d2fs(3, 3, 2, m), err
        integer :: shift

        call build_smooth(p, [9, 8, 10], 0.05_dp, spl)
        pts = sample_points(3, m)
        call tensor_bspline_eval_hess(spl, pts, f, df, d2f, status)
        err = 0.0_dp
        do shift = -3, 3, 2
            shifted = pts
            shifted(3, :) = pts(3, :) + shift*lphi
            call tensor_bspline_eval_hess(spl, shifted, fs, dfs, d2fs, status)
            call check_ok("periodicity eval", status)
            err = max(err, maxval(abs(fs - f))/maxval(abs(f)), &
                maxval(abs(dfs - df))/maxval(abs(df)), &
                maxval(abs(d2fs - d2f))/maxval(abs(d2f)))
        end do
        call check("periodicity", err <= 1.0e-12_dp, err)
    end subroutine test_periodicity

    ! A changed datum at node (i0, j0, k0) moves the quasi-interpolant of
    ! half-width J only within J + (p+1)/2 nodes of it, while the interpolant
    ! changes everywhere, by a factor of about 0.27 (p = 3) or 0.43 (p = 5)
    ! per node: the coil filament inside a field grid.
    subroutine test_locality(p)
        integer, intent(in) :: p

        integer, parameter :: n(3) = [40, 12, 16], i0 = 8, j0 = 6, k0 = 5, jl = 4
        type(tensor_bspline_t) :: s0, s1
        type(fortnum_status_t) :: status
        real(dp), allocatable :: x1(:), x2(:), x3(:), y(:, :, :, :)
        real(dp) :: pts(3, n(1)), f0(1, n(1)), f1(1, n(1)), far(2)
        integer :: i, j, k, mode, reach
        character(64) :: label

        x1 = grid(n(1), lo(1), hi(1), .false., 0.0_dp)
        x2 = grid(n(2), lo(2), hi(2), .false., 0.0_dp)
        x3 = grid(n(3), lo(3), hi(3), .true., 0.0_dp)
        allocate (y(1, n(1), n(2), n(3)))
        do k = 1, n(3)
            do j = 1, n(2)
                do i = 1, n(1)
                    y(1, i, j, k) = cos(x1(i)) + x2(j)**2 + sin(nfp*x3(k))
                end do
            end do
        end do
        ! points halfway between the nodes along axis 1 through the changed node
        do i = 1, n(1) - 1
            pts(:, i) = [0.5_dp*(x1(i) + x1(i + 1)), x2(j0), x3(k0)]
        end do
        pts(:, n(1)) = [x1(n(1)), x2(j0), x3(k0)]
        reach = jl + (p + 1)/2
        do mode = 0, 1
            call tensor_bspline_init(s0, x1, x2, x3, y, p, per, [0.0_dp, 0.0_dp, lphi], &
                status, local=jl*mode)
            call check_ok("locality init", status)
            y(1, i0, j0, k0) = y(1, i0, j0, k0) + 1.0_dp
            call tensor_bspline_init(s1, x1, x2, x3, y, p, per, [0.0_dp, 0.0_dp, lphi], &
                status, local=jl*mode)
            y(1, i0, j0, k0) = y(1, i0, j0, k0) - 1.0_dp
            call tensor_bspline_eval(s0, pts, f0, status)
            call tensor_bspline_eval(s1, pts, f1, status)
            far(mode + 1) = maxval(abs(f1(1, i0 + reach:) - f0(1, i0 + reach:)))
        end do
        write (*, "(a,i0,a,i0,a,2es10.2)") "p=", p, " change beyond ", reach, &
            " nodes: interpolant, local ", far
        write (label, "(a,i0)") "locality: quasi-interpolant unchanged p=", p
        call check(trim(label), far(2) == 0.0_dp, far(2))
        write (label, "(a,i0)") "locality: interpolant changed p=", p
        call check(trim(label), far(1) > 1.0e-6_dp, far(1))
    end subroutine test_locality

    subroutine test_invalid_input()
        type(tensor_bspline_t) :: spl
        type(fortnum_status_t) :: status
        real(dp) :: y(1, 6, 6), x(6), f(1, 1), pts(3, 1)
        integer :: i

        x = [(real(i, dp), i=1, 6)]
        y = 1.0_dp
        call tensor_bspline_init(spl, x, x, y, 4, [.false., .false.], [0.0_dp, 0.0_dp], &
            status)
        call check("even degree rejected", status%code /= FORTNUM_OK, 4.0_dp)
        call tensor_bspline_init(spl, x, x, y, 7, [.false., .false.], [0.0_dp, 0.0_dp], &
            status)
        call check("too few nodes rejected", status%code /= FORTNUM_OK, 7.0_dp)
        call tensor_bspline_init(spl, x, x, y, 3, [.true., .false.], [5.0_dp, 0.0_dp], &
            status)
        call check("short period rejected", status%code /= FORTNUM_OK, 5.0_dp)
        x(4) = x(3)
        call tensor_bspline_init(spl, x, x, y, 3, [.false., .false.], [0.0_dp, 0.0_dp], &
            status)
        call check("repeated node rejected", status%code /= FORTNUM_OK, x(4))
        x(4) = 4.1_dp
        call tensor_bspline_init(spl, x, x, y, 3, [.false., .false.], [0.0_dp, 0.0_dp], &
            status, local=2)
        call check("local on uneven nodes rejected", status%code /= FORTNUM_OK, x(4))
        x(4) = 4.0_dp
        call tensor_bspline_init(spl, x, x, y, 5, [.false., .false.], [0.0_dp, 0.0_dp], &
            status, local=1)
        call check("local below (degree-1)/2 rejected", status%code /= FORTNUM_OK, 1.0_dp)
        call tensor_bspline_init(spl, x, x, y, 3, [.false., .false.], [0.0_dp, 0.0_dp], &
            status)
        call check_ok("valid 2d init", status)
        pts = 1.5_dp
        call tensor_bspline_eval(spl, pts, f, status)
        call check("dimension mismatch rejected", status%code /= FORTNUM_OK, 3.0_dp)
    end subroutine test_invalid_input

    ! Gradient of 20000 points one call each against one batched call: the
    ! single calls may cost at most four times the batch time per point
    ! times the thread count, best of three repetitions each.
    subroutine test_single_point_cost()
        integer, parameter :: m = 20000, n(3) = [20, 12, 16]
        type(tensor_bspline_t) :: s
        type(fortnum_status_t) :: status
        real(dp), allocatable :: x1(:), x2(:), x3(:), y(:, :, :, :), pts(:, :), f(:, :), &
            df(:, :, :)
        real(dp) :: f1(3, 1), d1(3, 3, 1), t_single, t_batch, sink
        integer(int64) :: c0, c1, rate
        integer :: i, j, k, rep, threads

        threads = 1
        !$ threads = omp_get_max_threads()
        x1 = grid(n(1), lo(1), hi(1), .false., 0.0_dp)
        x2 = grid(n(2), lo(2), hi(2), .false., 0.0_dp)
        x3 = grid(n(3), lo(3), hi(3), .true., 0.0_dp)
        allocate (y(3, n(1), n(2), n(3)), pts(3, m), f(3, m), df(3, 3, m))
        do k = 1, n(3)
            do j = 1, n(2)
                do i = 1, n(1)
                    y(:, i, j, k) = [sin(x1(i))*x2(j), cos(x3(k)), x1(i)*x3(k)]
                end do
            end do
        end do
        call tensor_bspline_init(s, x1, x2, x3, y, 3, per, [0.0_dp, 0.0_dp, lphi], status)
        call check_ok('single-point cost: init', status)
        if (status%code /= FORTNUM_OK) return
        do i = 1, m
            pts(:, i) = lo + (hi - lo)*[mod(i*0.618034_dp, 1.0_dp), &
                mod(i*0.414214_dp, 1.0_dp), mod(i*0.732051_dp, 1.0_dp)]
        end do
        t_single = huge(1.0_dp)
        t_batch = huge(1.0_dp)
        sink = 0
        do rep = 1, 3
            call system_clock(c0, rate)
            do i = 1, m
                call tensor_bspline_eval_grad(s, pts(:, i:i), f1, d1, status)
                sink = sink + d1(1, 1, 1)
            end do
            call system_clock(c1)
            t_single = min(t_single, real(c1 - c0, dp)/rate)
            call system_clock(c0)
            call tensor_bspline_eval_grad(s, pts, f, df, status)
            call system_clock(c1)
            t_batch = min(t_batch, real(c1 - c0, dp)/rate)
            sink = sink + df(1, 1, m)
        end do
        print '(a,i0,a,2es10.2,a,f8.2)', 'single-point cost (', threads, &
            ' threads): single, batch per point [s] ', t_single/m, t_batch/m, &
            ', ratio over threads ', t_single/(t_batch*threads)
        call check('single-point evaluation cost over batch per point and thread', &
            t_single <= 4*t_batch*threads .and. sink == sink, t_single/(t_batch*threads))
    end subroutine test_single_point_cost

end program test_fortnum_tensor_bspline
