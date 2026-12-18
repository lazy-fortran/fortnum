program verified
    use fortnum_kinds, only: dp
    use fortnum_interval, only: interval_t, interval, interval_pi, sqr, width, &
        hull, contains, operator(+), operator(/)
    implicit none

    type(interval_t) :: s, tail, pi2_6
    real(dp) :: f
    integer :: k

    ! Enclose sum_{k=1}^{1000} 1/k^2 and compare with plain floating point
    s = interval(0.0_dp)
    f = 0.0_dp
    do k = 1, 1000
        s = s + 1/sqr(interval(k))
        f = f + 1.0_dp/k**2
    end do
    print '(a, 2f20.16)', "enclosure    [lo, hi] = ", s%lo, s%hi
    print '(a, es9.2)', "width                 = ", width(s)
    print '(a, f20.16)', "floating point        = ", f

    ! The tail sum_{k>1000} 1/k^2 lies in [1/1001, 1/1000]
    tail = hull(1/interval(1001), 1/interval(1000))
    pi2_6 = sqr(interval_pi())/6
    print '(a, 2f20.16)', "pi^2/6       [lo, hi] = ", pi2_6%lo, pi2_6%hi
    print '(a, l1)', "pi^2/6 in sum + tail: ", contains(s + tail, pi2_6)
end program verified
