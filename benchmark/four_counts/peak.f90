! FMA throughput with 64 independent chains (eight 512-bit vectors), enough
! to cover the FMA latency on both pipes.
program peak
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    implicit none
    real(dp) :: acc(64), s, t, best, secs
    integer :: it, j, rep
    integer, parameter :: nit = 50000000
    integer(int64) :: t0, t1, rate
    acc = [(1.0_dp + 1.0e-9_dp*j, j = 1, 64)]
    s = 0.9999999999_dp
    t = 1.0e-12_dp
    best = huge(1.0_dp)
    do rep = 1, 3
        call system_clock(t0, rate)
        do it = 1, nit
            do j = 1, 64
                acc(j) = acc(j)*s + t
            end do
        end do
        call system_clock(t1)
        secs = real(t1 - t0, dp)/real(rate, dp)
        best = min(best, secs)
    end do
    print '(a,f9.2,a,es12.4)', 'fma peak ', 2.0_dp*64*nit/best/1e9_dp, ' GFLOP/s  check ', sum(acc)
end program peak
