! Triad bandwidth a = b + s*c on one core for working sets from L1 to DRAM.
program triad
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    implicit none
    integer, parameter :: sizes(5) = [1024, 16384, 262144, 4194304, 67108864]
    real(dp), allocatable :: a(:), b(:), c(:)
    real(dp) :: best, bytes
    integer :: k, rep, n, it, nit
    integer(int64) :: t0, t1, rate

    do k = 1, size(sizes)
        n = sizes(k)
        allocate (a(n), b(n), c(n))
        b = 1
        c = 2
        a = 0
        nit = max(1, int(2.0e9_dp/(24.0_dp*n)))
        best = huge(1.0_dp)
        do rep = 1, 5
            call system_clock(t0, rate)
            do it = 1, nit
                a = b + 0.5_dp*c
                b(1) = a(n)
            end do
            call system_clock(t1)
            best = min(best, real(t1 - t0, dp)/real(rate, dp))
        end do
        bytes = 24.0_dp*n*nit
        print '(a,i10,a,f9.2,a)', 'triad n=', n, '  ', bytes/best/1e9_dp, ' GB/s'
        deallocate (a, b, c)
    end do
end program triad
