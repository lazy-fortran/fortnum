program fortnum_bench_tensor_bspline
    ! Construction and evaluation time of a degree-5 tensor B-spline on an
    ! mgrid-sized grid: 128 x 128 x 36 nodes (R, Z clamped, phi periodic over
    ! one of five field periods) with three field components. Points are either
    ! scattered over the grid or follow a helical orbit, as in field-line or
    ! orbit tracing.
    use, intrinsic :: iso_fortran_env, only: int64
    use fortnum_kinds, only: dp
    use fortnum_status, only: fortnum_status_t, FORTNUM_OK
    use fortnum_tensor_bspline, only: tensor_bspline_t, tensor_bspline_init, &
        tensor_bspline_eval, tensor_bspline_eval_grad, tensor_bspline_eval_hess
    !$ use omp_lib, only: omp_get_max_threads
    implicit none

    integer, parameter :: n1 = 128, n2 = 128, n3 = 36, nc = 3, degree = 5
    integer, parameter :: npts = 1000000, repeats = 5
    real(dp), parameter :: pi = acos(-1.0_dp), period = 2.0_dp*pi/5.0_dp
    type(tensor_bspline_t) :: spl
    type(fortnum_status_t) :: status
    real(dp), allocatable :: x1(:), x2(:), x3(:), y(:, :, :, :), pts(:, :)
    real(dp), allocatable :: f(:, :), df(:, :, :), d2f(:, :, :, :)
    real(dp) :: t(repeats)
    integer :: i, j, k, r, threads

    threads = 1
    !$ threads = omp_get_max_threads()
    allocate (x1(n1), x2(n2), x3(n3), y(nc, n1, n2, n3), pts(3, npts))
    x1 = [(1.0_dp + real(i - 1, dp)/(n1 - 1), i=1, n1)]
    x2 = [(-0.5_dp + real(i - 1, dp)/(n2 - 1), i=1, n2)]
    x3 = [(period*real(i - 1, dp)/n3, i=1, n3)]
    do k = 1, n3
        do j = 1, n2
            do i = 1, n1
                y(1, i, j, k) = cos(5.0_dp*x3(k))*x2(j)/x1(i)
                y(2, i, j, k) = 1.0_dp/x1(i) + 0.1_dp*sin(5.0_dp*x3(k))*x2(j)**2
                y(3, i, j, k) = sin(5.0_dp*x3(k))*(x1(i) - 1.5_dp)
            end do
        end do
    end do
    do i = 1, npts
        pts(:, i) = [1.0_dp + modulo(i*0.6180339887498949_dp, 1.0_dp), &
            -0.5_dp + modulo(i*0.7548776662466927_dp, 1.0_dp), &
            2.0_dp*pi*modulo(i*0.5698402909980532_dp, 1.0_dp)]
    end do
    allocate (f(nc, npts), df(3, nc, npts), d2f(3, 3, nc, npts))

    do r = 1, repeats
        t(r) = wall()
        call tensor_bspline_init(spl, x1, x2, x3, y, degree, [.false., .false., .true.], &
            [0.0_dp, 0.0_dp, period], status)
        t(r) = wall() - t(r)
        if (status%code /= FORTNUM_OK) error stop "construction failed"
    end do
    write (*, "(a,i0,a,i0)") "threads ", threads, "  points ", npts
    write (*, "(a,f9.3,a)") "construction          ", 1.0e3_dp*median(t), " ms"
    call time_evaluation("scattered")
    do i = 1, npts
        pts(:, i) = [1.5_dp + 0.4_dp*cos(2.0e-4_dp*i), 0.4_dp*sin(2.0e-4_dp*i), &
            1.0e-4_dp*i]
    end do
    call time_evaluation("orbit")

contains

    subroutine time_evaluation(label)
        character(*), intent(in) :: label

        real(dp) :: checksum

        do r = 1, repeats
            t(r) = wall()
            call tensor_bspline_eval(spl, pts, f, status)
            t(r) = wall() - t(r)
        end do
        checksum = sum(f)
        write (*, "(a,a10,f9.1,a)") "value                  ", label, &
            1.0e9_dp*median(t)/npts, " ns/point"
        do r = 1, repeats
            t(r) = wall()
            call tensor_bspline_eval_grad(spl, pts, f, df, status)
            t(r) = wall() - t(r)
        end do
        checksum = checksum + sum(df)
        write (*, "(a,a10,f9.1,a)") "value+gradient         ", label, &
            1.0e9_dp*median(t)/npts, " ns/point"
        do r = 1, repeats
            t(r) = wall()
            call tensor_bspline_eval_hess(spl, pts, f, df, d2f, status)
            t(r) = wall() - t(r)
        end do
        checksum = checksum + sum(d2f)
        write (*, "(a,a10,f9.1,a)") "value+gradient+Hessian ", label, &
            1.0e9_dp*median(t)/npts, " ns/point"
        write (*, "(a,es23.15)") "checksum ", checksum
    end subroutine time_evaluation


    real(dp) function wall()
        integer(int64) :: count, rate

        call system_clock(count, rate)
        wall = real(count, dp)/real(rate, dp)
    end function wall

    real(dp) function median(a)
        real(dp), intent(in) :: a(:)

        real(dp) :: s(size(a)), tmp
        integer :: i, j

        s = a
        do i = 2, size(s)
            tmp = s(i)
            j = i - 1
            do while (j >= 1)
                if (s(j) <= tmp) exit
                s(j + 1) = s(j)
                j = j - 1
            end do
            s(j + 1) = tmp
        end do
        median = s((size(s) + 1)/2)
    end function median

end program fortnum_bench_tensor_bspline
