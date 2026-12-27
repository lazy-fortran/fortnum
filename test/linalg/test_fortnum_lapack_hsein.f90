program test_fortnum_lapack_hsein
    ! ZHSEIN, DPTTRF/DPTTRS, ZLASCL and ZLACPY. Oracles: residuals
    ! ||H v - w v|| and ||v^H H - w v^H|| of the computed eigenvectors with
    ! eigenvalues from ZHSEQR, the residual of the tridiagonal solve formed
    ! from d and e directly, and powers of ten whose scaled values are known.
    use, intrinsic :: iso_fortran_env, only: error_unit
    use fortnum_kinds, only: dp
    use fortnum_lapack_geev, only: fortnum_zhseqr
    use fortnum_lapack_gtsv, only: fortnum_dpttrf, fortnum_dpttrs
    use fortnum_lapack_hsein, only: fortnum_zhsein, fortnum_zlascl, fortnum_zlacpy
    implicit none

    integer :: nfail

    nfail = 0
    call eigenvectors(12, .false.)
    call eigenvectors(9, .true.)
    call hsein_arguments()
    call tridiagonal(20)
    call scaling()
    if (nfail > 0) then
        write (error_unit, "(i0,a)") nfail, " test(s) failed"
        stop 1
    end if
    write (*, "(a)") "PASS"

contains

    subroutine require(ok, what)
        logical, intent(in) :: ok
        character(*), intent(in) :: what

        if (.not. ok) then
            nfail = nfail + 1
            write (error_unit, "(a,a,a)") "FAIL [", what, "]"
        end if
    end subroutine require

    !> A Hessenberg matrix with distinct eigenvalues, or a triangular one with
    !> a repeated diagonal. There eigsrc = 'N' makes the whole matrix one
    !> block, and ZHSEIN must separate the eigenvalues it iterates with.
    subroutine eigenvectors(n, repeated)
        integer, intent(in) :: n
        logical, intent(in) :: repeated
        complex(dp) :: h(n, n), t(n, n), w(n), w0(n), vl(n, n), vr(n, n), z(1, 1), work(n*n + 4*n)
        real(dp) :: rwork(n), hnorm, ulp, res
        logical :: select(n)
        integer :: i, j, k, m, info, ifaill(n), ifailr(n)

        ulp = epsilon(1.0_dp)
        h = 0
        do j = 1, n
            do i = 1, min(j + 1, n)
                h(i, j) = cmplx(sin(1.3_dp*i + 0.7_dp*j), cos(0.9_dp*i - 0.4_dp*j), dp)
            end do
        end do
        if (repeated) then
            do j = 1, n
                h(j, j) = (1.0_dp, 0.5_dp)
                if (j < n) h(j + 1, j) = 0
            end do
        end if
        t = h
        call fortnum_zhseqr('E', 'N', n, 1, n, t, n, w0, z, 1, work, size(work), info)
        call require(info == 0, 'zhseqr eigenvalues')
        w = w0
        select = .true.
        call fortnum_zhsein('B', merge('N', 'Q', repeated), 'N', select, n, h, n, w, vl, n, vr, n, &
                            n, m, work, rwork, ifaill, ifailr, info)
        call require(info == 0 .and. m == n, 'zhsein info and count')
        hnorm = maxval(sum(abs(h), 2))
        do k = 1, n
            res = maxval(abs(matmul(h, vr(:, k)) - w(k)*vr(:, k)))/(hnorm*maxval(abs(vr(:, k))))
            call require(res <= 30*n*ulp, 'right eigenvector residual')
            res = maxval(abs(matmul(conjg(transpose(h)), vl(:, k)) - conjg(w(k))*vl(:, k)))/ &
                  (hnorm*maxval(abs(vl(:, k))))
            call require(res <= 30*n*ulp, 'left eigenvector residual')
            call require(abs(maxval(abs(real(vr(:, k), dp)) + abs(aimag(vr(:, k)))) - 1) <= ulp, &
                         'right vector normalised')
            call require(abs(w(k) - w0(k)) <= n*hnorm*ulp, 'eigenvalue moved by at most n eps3')
        end do
        if (repeated) then
            ! Equal eigenvalues are moved apart, so their vectors differ.
            call require(all([(any([(w(k) /= w(j), j = 1, k - 1)]), k = 2, n)]), &
                         'repeated eigenvalues separated')
        end if
    end subroutine eigenvectors

    subroutine hsein_arguments()
        complex(dp) :: h(2, 2), w(2), u(2, 2), v(2, 2), work(8)
        real(dp) :: rwork(2)
        logical :: select(2)
        integer :: m, info, ifl(2), ifr(2)

        h = 0
        w = 0
        select = .true.
        call fortnum_zhsein('X', 'Q', 'N', select, 2, h, 2, w, u, 2, v, 2, 2, m, work, rwork, &
                            ifl, ifr, info)
        call require(info == -1, 'zhsein rejects side')
        call fortnum_zhsein('R', 'Q', 'N', select, 2, h, 2, w, u, 2, v, 2, 1, m, work, rwork, &
                            ifl, ifr, info)
        call require(info == -13 .and. m == 2, 'zhsein rejects mm < m')
    end subroutine hsein_arguments

    subroutine tridiagonal(n)
        integer, intent(in) :: n
        real(dp) :: d(n), e(n - 1), df(n), ef(n - 1), b(n, 2), x(n, 2), r(n)
        integer :: i, j, info

        d = [(4 + sin(real(i, dp)), i = 1, n)]
        e = [(-1 + 0.3_dp*cos(real(i, dp)), i = 1, n - 1)]
        b(:, 1) = [(real(i, dp), i = 1, n)]
        b(:, 2) = [(cos(real(i, dp)), i = 1, n)]
        df = d
        ef = e
        call fortnum_dpttrf(n, df, ef, info)
        call require(info == 0, 'dpttrf info')
        x = b
        call fortnum_dpttrs(n, 2, df, ef, x, n, info)
        call require(info == 0, 'dpttrs info')
        do j = 1, 2
            r = d*x(:, j) - b(:, j)
            r(1:n - 1) = r(1:n - 1) + e*x(2:n, j)
            r(2:n) = r(2:n) + e*x(1:n - 1, j)
            call require(maxval(abs(r)) <= 16*n*epsilon(1.0_dp)*maxval(abs(b(:, j))), &
                         'dpttrs residual')
        end do
        df = d
        df(5) = -1
        ef = e
        call fortnum_dpttrf(n, df, ef, info)
        call require(info == 5, 'dpttrf reports the first non-positive pivot')
        call fortnum_dpttrs(n, -1, df, ef, x, n, info)
        call require(info == -2, 'dpttrs rejects nrhs')
    end subroutine tridiagonal

    subroutine scaling()
        complex(dp) :: a(3, 3), b(3, 3)
        integer :: info

        ! cto/cfrom = 1e600 overflows, so ZLASCL must scale in steps.
        a = (1.0e-300_dp, -2.0e-300_dp)
        call fortnum_zlascl('G', 0, 0, 1.0e-300_dp, 1.0e300_dp, 3, 3, a, 3, info)
        call require(info == 0, 'zlascl info')
        call require(all(abs(a - (1.0e300_dp, -2.0e300_dp)) <= 4*epsilon(1.0_dp)*2.3e300_dp), &
                     'zlascl scales across the exponent range')
        a = 1
        call fortnum_zlascl('U', 0, 0, 2.0_dp, 6.0_dp, 3, 3, a, 3, info)
        call require(a(1, 3) == 3 .and. a(3, 1) == 1, 'zlascl upper triangle only')
        call fortnum_zlascl('G', 0, 0, 0.0_dp, 1.0_dp, 3, 3, a, 3, info)
        call require(info == -4, 'zlascl rejects cfrom = 0')
        b = 0
        call fortnum_zlacpy('L', 3, 3, a, 3, b, 3)
        call require(b(3, 1) == a(3, 1) .and. b(1, 3) == 0, 'zlacpy lower triangle')
    end subroutine scaling

end program test_fortnum_lapack_hsein
