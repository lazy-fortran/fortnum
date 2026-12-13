! Time the generated libneo leaf alone: evaluate_batch_splines_3d_der on a
! quintic spline of SIMPLE's default size (62 x 63 x 64 points, 7
! quantities), at random points (cells from DRAM) and along a slow track
! (cells mostly in cache).
program leafbench
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use batch_interpolate_3d, only: construct_batch_splines_3d, evaluate_batch_splines_3d_der
    use batch_interpolate_types, only: BatchSplineData3D
    implicit none
    integer, parameter :: n1 = 62, n2 = 63, n3 = 64, nq = 7, npts = 2000000
    type(BatchSplineData3D) :: spl
    real(dp), allocatable :: y(:, :, :, :), pts(:, :)
    real(dp) :: yb(nq), dyb(3, nq), xmin(3), xmax(3), sink, best, t
    integer :: i, j, k, q, rep, mode
    integer(int64) :: t0, t1, rate

    allocate (y(n1, n2, n3, nq), pts(3, npts))
    do q = 1, nq
        do k = 1, n3
            do j = 1, n2
                do i = 1, n1
                    y(i, j, k, q) = sin(0.1_dp*i*q) + cos(0.07_dp*j) + sin(0.05_dp*k + q)
                end do
            end do
        end do
    end do
    xmin = [0.01_dp, 0.0_dp, 0.0_dp]
    xmax = [1.0_dp, 6.283185307179586_dp, 2.0943951023931957_dp]
    call construct_batch_splines_3d(xmin, xmax, y, [5, 5, 5], [.false., .true., .true.], spl)
    do mode = 1, 2
        do i = 1, npts
            if (mode == 1) then
                call random_number(pts(:, i))
            else
                pts(:, i) = [0.5_dp, 0.5_dp, 0.5_dp] + 0.4_dp*sin([1.0e-5_dp, 2.0e-5_dp, 3.0e-5_dp]*i)
            end if
            pts(:, i) = xmin + pts(:, i)*(xmax - xmin)*0.999_dp
        end do
        best = huge(1.0_dp)
        sink = 0
        do rep = 1, 5
            call system_clock(t0, rate)
            do i = 1, npts
                call evaluate_batch_splines_3d_der(spl, pts(:, i), yb, dyb)
                sink = sink + yb(1) + dyb(1, 7)
            end do
            call system_clock(t1)
            best = min(best, real(t1 - t0, dp)/real(rate, dp)/npts)
        end do
        print '(a,a,es11.4,a,f8.2,a,es10.2)', merge('random', 'track ', mode == 1), &
            ' leaf time ', best, ' s/eval  effective ', 216.0_dp*nq*8/best/1e9_dp, ' GB/s  sink', sink
    end do
end program leafbench
