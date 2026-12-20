!> Wall clock per marker right-hand side evaluation: float64 CPU with OpenMP
!> against float32 Metal, data resident on the device. "sync each" waits for
!> every evaluation; "batched" records `batch` evaluations per wait.
!> Usage: bench_metal_marker_rhs [N ...]   (default 200000 2000000)
program bench_metal_marker_rhs
    use, intrinsic :: iso_c_binding, only: c_float, c_float_complex
    use omp_lib, only: omp_get_max_threads, omp_get_wtime
    use fortnum_kinds, only: dp
    use fortnum_metal, only: metal_context_t, metal_finalize, metal_init, &
        metal_synchronize
    use fortnum_metal_marker_rhs, only: marker_rhs_t, marker_rhs_cpu, &
        marker_rhs_create, marker_rhs_destroy, marker_rhs_launch, marker_rhs_set_x
    use fortnum_status, only: fortnum_status_t, FORTNUM_OK
    implicit none

    integer, parameter :: repeats = 200, batch = 100
    real(dp), parameter :: k = 0.75_dp, den = 1.25_dp
    type(metal_context_t) :: ctx
    type(fortnum_status_t) :: status
    character(32) :: arg
    integer :: i, n

    call metal_init(ctx, status)
    call check(status)
    print '(a, i0)', "OpenMP threads: ", omp_get_max_threads()
    print '(a)', "| N | CPU float64 OpenMP (ms) | Metal float32, sync each (ms) |" // &
        " Metal float32, batched (ms) |"
    print '(a)', "| ---: | ---: | ---: | ---: |"
    if (command_argument_count() == 0) then
        call measure(200000)
        call measure(2000000)
    else
        do i = 1, command_argument_count()
            call get_command_argument(i, arg)
            read (arg, *) n
            call measure(n)
        end do
    end if
    call metal_finalize(ctx)

contains

    subroutine measure(n)
        integer, intent(in) :: n
        real(dp), allocatable :: v(:), j0(:), om(:)
        complex(dp), allocatable :: x(:), dx(:)
        complex(dp) :: f
        type(marker_rhs_t) :: m
        real(dp) :: t0, t_cpu, t_sync, t_batch
        integer :: p, r

        allocate (v(n), j0(n), om(n), x(n), dx(n))
        do p = 1, n
            v(p) = 3.0_dp*sin(0.37_dp*p)
            j0(p) = 0.5_dp + 0.5_dp*cos(0.11_dp*p)
            om(p) = 0.8_dp*sin(0.023_dp*p + 1.0_dp)
            x(p) = cmplx(cos(1.3_dp*p) + 0.2_dp, sin(0.7_dp*p), dp)
        end do

        call marker_rhs_cpu(k, den, v, j0, om, x, dx, f)
        t0 = omp_get_wtime()
        do r = 1, repeats
            call marker_rhs_cpu(k, den, v, j0, om, x, dx, f)
        end do
        t_cpu = (omp_get_wtime() - t0)/repeats

        call marker_rhs_create(ctx, real(k, c_float), den, real(v, c_float), &
            real(j0, c_float), real(om, c_float), m, status)
        call check(status)
        call marker_rhs_set_x(m, cmplx(x, kind=c_float_complex), status)
        call check(status)
        call marker_rhs_launch(ctx, m, status)
        call check(status)
        call metal_synchronize(ctx, status)
        call check(status)

        t0 = omp_get_wtime()
        do r = 1, repeats
            call marker_rhs_launch(ctx, m, status)
            call check(status)
            call metal_synchronize(ctx, status)
            call check(status)
        end do
        t_sync = (omp_get_wtime() - t0)/repeats

        t0 = omp_get_wtime()
        do r = 1, batch
            call marker_rhs_launch(ctx, m, status)
            call check(status)
        end do
        call metal_synchronize(ctx, status)
        call check(status)
        t_batch = (omp_get_wtime() - t0)/batch

        call marker_rhs_destroy(m)
        print '("| ", i0, " | ", f6.3, " | ", f6.3, " | ", f6.3, " |")', &
            n, 1.0e3_dp*t_cpu, 1.0e3_dp*t_sync, 1.0e3_dp*t_batch
    end subroutine measure

    subroutine check(status)
        type(fortnum_status_t), intent(in) :: status

        if (status%code /= FORTNUM_OK) then
            print '(a)', trim(status%msg)
            error stop "Metal call failed"
        end if
    end subroutine check

end program bench_metal_marker_rhs
