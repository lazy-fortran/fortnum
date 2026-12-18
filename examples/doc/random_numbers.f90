program random_numbers
    use, intrinsic :: iso_fortran_env, only: int64
    use fortnum_kinds, only: dp
    use fortnum_status, only: fortnum_status_t
    use fortnum_rng, only: rng_t, rng_seed, rng_normal
    use fortplot, only: figure, hist, plot, xlabel, legend, savefig
    implicit none

    integer, parameter :: n = 100000, ngrid = 101
    real(dp) :: z(n), grid(ngrid)
    type(rng_t) :: generator
    type(fortnum_status_t) :: status
    integer :: i

    call rng_seed(generator, 42_int64, status)
    do i = 1, n
        call rng_normal(generator, z(i))
    end do
    print '(a, f9.5)', "sample mean     = ", sum(z)/n
    print '(a, f9.5)', "sample variance = ", sum((z - sum(z)/n)**2)/(n - 1)

    grid = [(-4 + 8.0_dp*(i - 1)/(ngrid - 1), i = 1, ngrid)]
    call figure()
    call hist(z, bins=60, density=.true., label="100000 draws")
    call plot(grid, exp(-grid**2/2)/sqrt(2*acos(-1.0_dp)), label="N(0,1) density", &
        color=[0.84_dp, 0.15_dp, 0.16_dp])
    call xlabel("z")
    call legend()
    call savefig("normal_histogram.png")
end program random_numbers
