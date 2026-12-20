program test_fortnum_gauss_hermite
    ! gauss_hermite against the defining property of the rule for the weight
    ! exp(-x^2): exact moments int x^(2k) exp(-x^2) dx = Gamma(k + 1/2) for
    ! 2k <= 2n - 1, zero odd moments, ascending nodes symmetric about 0, and
    ! the known n = 2 rule x = -+1/sqrt(2), w = sqrt(pi)/2 (DLMF 18.3, 3.5(v)).
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use fortnum_quadrature, only: gauss_hermite
    implicit none
    integer, parameter :: orders(3) = [2, 16, 48]
    real(dp), allocatable :: x(:), w(:)
    real(dp) :: approx, exact, rel
    integer :: io, n, k, nfail
    nfail = 0
    do io = 1, size(orders)
        n = orders(io)
        allocate (x(n), w(n))
        call gauss_hermite(n, x, w)
        if (any(x(2:) <= x(:n - 1))) call fail('nodes not ascending', n, 0)
        if (maxval(abs(x + x(n:1:-1))) > 1e-13_dp*maxval(abs(x))) call fail('nodes not symmetric', n, 0)
        do k = 0, n - 1
            approx = sum(w*x**(2*k))
            exact = gamma(k + 0.5_dp)
            rel = abs(approx - exact)/exact
            if (rel > 1e-11_dp) call fail('even moment', n, 2*k)
            approx = sum(w*x**(2*k + 1))
            if (abs(approx) > 1e-11_dp*gamma(k + 1.0_dp)) call fail('odd moment', n, 2*k + 1)
        end do
        if (n == 2) then
            if (abs(x(2) - 1/sqrt(2.0_dp)) > 1e-15_dp .or. &
                abs(w(1) - sqrt(acos(-1.0_dp))/2) > 1e-15_dp) call fail('n = 2 rule', n, 0)
        end if
        deallocate (x, w)
    end do
    if (nfail > 0) error stop 'test_fortnum_gauss_hermite: FAIL'
    print '(a)', 'test_fortnum_gauss_hermite: PASS'
contains
    subroutine fail(what, n, k)
        character(*), intent(in) :: what
        integer, intent(in) :: n, k
        write (error_unit, '(a, a, i0, a, i0)') what, ' at n = ', n, ', k = ', k
        nfail = nfail + 1
    end subroutine fail
end program test_fortnum_gauss_hermite
