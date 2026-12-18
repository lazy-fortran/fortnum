module fortnum_lapack_hsein
    ! Eigenvectors of a complex upper Hessenberg matrix by inverse iteration,
    ! with reference LAPACK arguments and info codes (prefix fortnum_): ZHSEIN
    ! and its kernel ZLAEIN. For each selected eigenvalue w the iteration
    ! solves (H - w I) x = scale v with the triangular factor of an LU (right
    ! vectors) or UL (left vectors) factorisation with partial pivoting, zero
    ! pivots replaced by eps3 = ||H||_inf ulp, until ||x||_1 has grown enough.
    ! Eigenvalues closer than eps3 to an earlier selected one are moved apart
    ! by eps3 so that their vectors differ. The auxiliaries ZLACPY, ZLASCL and
    ! DLABAD follow LAPACK 3.12.
    !   Ref: Wilkinson, The Algebraic Eigenvalue Problem (1965), ch. 9;
    !        Anderson et al., LAPACK Users' Guide, 3rd ed. (1999), sec. 4.8.
    use fortnum_kinds, only: dp
    implicit none
    private

    public :: fortnum_zhsein, fortnum_zlacpy, fortnum_zlascl, fortnum_dlabad

    real(dp), parameter :: ulp = epsilon(1.0_dp)
    real(dp), parameter :: safmin = tiny(1.0_dp)
    complex(dp), parameter :: czero = (0.0_dp, 0.0_dp)

contains

    subroutine fortnum_zhsein(side, eigsrc, initv, select, n, h, ldh, w, vl, ldvl, vr, ldvr, &
            mm, m, work, rwork, ifaill, ifailr, info)
        character, intent(in) :: side, eigsrc, initv
        logical, intent(in) :: select(*)
        integer, intent(in) :: n, ldh, ldvl, ldvr, mm
        complex(dp), intent(in) :: h(ldh, *)
        complex(dp), intent(inout) :: w(*), vl(ldvl, *), vr(ldvr, *)
        integer, intent(out) :: m, ifaill(*), ifailr(*), info
        complex(dp), intent(out) :: work(*)
        real(dp), intent(out) :: rwork(*)
        logical :: leftv, rightv, fromqr, noinit
        real(dp) :: hnorm, eps3, smlnum
        complex(dp) :: wk
        integer :: k, kl, kln, kr, ks, i, iinfo

        rightv = index('RrBb', side) > 0
        leftv = index('LlBb', side) > 0
        fromqr = eigsrc == 'Q' .or. eigsrc == 'q'
        noinit = initv == 'N' .or. initv == 'n'
        m = 0
        if (n > 0) m = count(select(1:n))
        info = 0
        if (.not. (rightv .or. leftv)) then
            info = -1
        else if (.not. (fromqr .or. eigsrc == 'N' .or. eigsrc == 'n')) then
            info = -2
        else if (.not. (noinit .or. initv == 'U' .or. initv == 'u')) then
            info = -3
        else if (n < 0) then
            info = -5
        else if (ldh < max(1, n)) then
            info = -7
        else if (ldvl < 1 .or. (leftv .and. ldvl < n)) then
            info = -10
        else if (ldvr < 1 .or. (rightv .and. ldvr < n)) then
            info = -12
        else if (mm < m) then
            info = -13
        end if
        if (info /= 0 .or. n == 0) return

        smlnum = safmin*(n/ulp)
        kl = 1
        kln = 0
        kr = n
        if (fromqr) kr = 0
        ks = 1
        eps3 = smlnum
        do k = 1, n
            if (.not. select(k)) cycle
            if (fromqr) then
                ! The block of the split Hessenberg matrix that holds k: left
                ! vectors use H(kl:n, kl:n), right vectors H(1:kr, 1:kr).
                i = k
                do while (i > kl)
                    if (h(i, i - 1) == czero) exit
                    i = i - 1
                end do
                kl = i
                if (k > kr) then
                    i = k
                    do while (i < n)
                        if (h(i + 1, i) == czero) exit
                        i = i + 1
                    end do
                    kr = i
                end if
            end if
            if (kl /= kln) then
                kln = kl
                hnorm = hessenberg_inf_norm(h, ldh, kl, kr)
                if (hnorm /= hnorm) then
                    info = -6
                    return
                end if
                if (hnorm > 0) then
                    eps3 = hnorm*ulp
                else
                    eps3 = smlnum
                end if
            end if
            wk = w(k)
            i = k - 1
            do while (i >= kl)
                if (select(i) .and. cabs1(w(i) - wk) < eps3) then
                    wk = wk + eps3
                    i = k - 1
                else
                    i = i - 1
                end if
            end do
            w(k) = wk
            if (leftv) then
                call laein(.false., noinit, n - kl + 1, h(kl, kl), ldh, wk, vl(kl, ks), &
                           work, n, rwork, eps3, smlnum, iinfo)
                if (iinfo > 0) then
                    info = info + 1
                    ifaill(ks) = k
                else
                    ifaill(ks) = 0
                end if
                vl(1:kl - 1, ks) = czero
            end if
            if (rightv) then
                call laein(.true., noinit, kr, h, ldh, wk, vr(1, ks), work, n, rwork, &
                           eps3, smlnum, iinfo)
                if (iinfo > 0) then
                    info = info + 1
                    ifailr(ks) = k
                else
                    ifailr(ks) = 0
                end if
                vr(kr + 1:n, ks) = czero
            end if
            ks = ks + 1
        end do
    end subroutine fortnum_zhsein

    !> Inverse iteration for one eigenvalue w of the n x n Hessenberg matrix
    !> h (ZLAEIN): right vector of H when rightv, else left vector. info = 1
    !> when n iterations do not give enough growth.
    subroutine laein(rightv, noinit, n, h, ldh, w, v, b, ldb, rwork, eps3, smlnum, info)
        logical, intent(in) :: rightv, noinit
        integer, intent(in) :: n, ldh, ldb
        complex(dp), intent(in) :: h(ldh, *), w
        complex(dp), intent(inout) :: v(*)
        complex(dp), intent(out) :: b(ldb, *)
        real(dp), intent(out) :: rwork(*)
        real(dp), intent(in) :: eps3, smlnum
        integer, intent(out) :: info
        real(dp) :: rootn, growto, nrmsml, vnorm, scale, rtemp
        complex(dp) :: x, ei, ej, temp
        integer :: i, j, its

        info = 0
        rootn = sqrt(real(n, dp))
        growto = 0.1_dp/rootn
        nrmsml = max(1.0_dp, eps3*rootn)*smlnum
        do j = 1, n
            b(1:j - 1, j) = h(1:j - 1, j)
            b(j, j) = h(j, j) - w
        end do
        if (noinit) then
            v(1:n) = eps3
        else
            vnorm = sqrt(sum(real(v(1:n), dp)**2 + aimag(v(1:n))**2))
            v(1:n) = v(1:n)*((eps3*rootn)/max(vnorm, nrmsml))
        end if
        if (rightv) then
            ! LU with partial pivoting, zero pivots replaced by eps3.
            do i = 1, n - 1
                ei = h(i + 1, i)
                if (cabs1(b(i, i)) < cabs1(ei)) then
                    x = b(i, i)/ei
                    b(i, i) = ei
                    do j = i + 1, n
                        temp = b(i + 1, j)
                        b(i + 1, j) = b(i, j) - x*temp
                        b(i, j) = temp
                    end do
                else
                    if (b(i, i) == czero) b(i, i) = eps3
                    x = ei/b(i, i)
                    if (x /= czero) then
                        do j = i + 1, n
                            b(i + 1, j) = b(i + 1, j) - x*b(i, j)
                        end do
                    end if
                end if
            end do
            if (b(n, n) == czero) b(n, n) = eps3
        else
            ! UL with partial pivoting by columns.
            do j = n, 2, -1
                ej = h(j, j - 1)
                if (cabs1(b(j, j)) < cabs1(ej)) then
                    x = b(j, j)/ej
                    b(j, j) = ej
                    do i = 1, j - 1
                        temp = b(i, j - 1)
                        b(i, j - 1) = b(i, j) - x*temp
                        b(i, j) = temp
                    end do
                else
                    if (b(j, j) == czero) b(j, j) = eps3
                    x = ej/b(j, j)
                    if (x /= czero) then
                        do i = 1, j - 1
                            b(i, j - 1) = b(i, j - 1) - x*b(i, j)
                        end do
                    end if
                end if
            end do
            if (b(1, 1) == czero) b(1, 1) = eps3
        end if
        do its = 1, n
            call upper_solve(.not. rightv, n, b, ldb, v, scale, rwork)
            vnorm = sum(cabs1(v(1:n)))
            if (vnorm >= growto*scale) exit
            ! A new start vector orthogonal to the previous ones.
            rtemp = eps3/(rootn + 1)
            v(1) = eps3
            v(2:n) = rtemp
            v(n - its + 1) = v(n - its + 1) - eps3*rootn
            if (its == n) info = 1
        end do
        i = maxloc(cabs1(v(1:n)), 1)
        v(1:n) = v(1:n)*(1/cabs1(v(i)))
    end subroutine laein

    !> Solve U x = scale b, or U^H x = scale b when conjugate, for the upper
    !> triangular U in a, overwriting x on b, with 0 < scale <= 1 chosen so
    !> that no intermediate overflows (the careful path of ZLATRS).
    subroutine upper_solve(conjugate, n, a, lda, x, scale, cnorm)
        logical, intent(in) :: conjugate
        integer, intent(in) :: n, lda
        complex(dp), intent(in) :: a(lda, *)
        complex(dp), intent(inout) :: x(*)
        real(dp), intent(out) :: scale, cnorm(*)
        real(dp) :: bignum, smlnum, tjj, xj, rec, xmax
        complex(dp) :: tjjs, sumj
        integer :: j

        smlnum = safmin/ulp
        bignum = 1/smlnum
        scale = 1
        ! Column sums off the diagonal: column j of U for U x = b, row j of
        ! U^H, the same numbers, for U^H x = b.
        do j = 1, n
            cnorm(j) = sum(cabs1(a(1:j - 1, j)))
        end do
        xmax = maxval(cabs1(x(1:n)))
        if (.not. conjugate) then
            do j = n, 1, -1
                call divide_by_pivot(a(j, j), j)
                xj = cabs1(x(j))
                if (j > 1) then
                    ! Keep x(1:j-1) - x(j) a(1:j-1, j) below bignum.
                    xmax = maxval(cabs1(x(1:j - 1)))
                    if (xj > 1) then
                        rec = 1/xj
                        if (cnorm(j) > (bignum - xmax)*rec) call rescale(0.5_dp*rec)
                    else if (xj*cnorm(j) > bignum - xmax) then
                        call rescale(0.5_dp)
                    end if
                    x(1:j - 1) = x(1:j - 1) - x(j)*a(1:j - 1, j)
                end if
            end do
        else
            do j = 1, n
                xj = cabs1(x(j))
                xmax = 0
                if (j > 1) xmax = maxval(cabs1(x(1:j - 1)))
                ! Keep x(j) - sum below bignum before forming it.
                if (xmax > 1) then
                    if (cnorm(j) > (bignum - xj)/xmax) call rescale(0.5_dp/xmax)
                else if (cnorm(j)*xmax > bignum - xj) then
                    call rescale(0.5_dp)
                end if
                sumj = czero
                if (j > 1) sumj = sum(conjg(a(1:j - 1, j))*x(1:j - 1))
                x(j) = x(j) - sumj
                call divide_by_pivot(conjg(a(j, j)), j)
            end do
        end if
    contains
        subroutine divide_by_pivot(pivot, j)
            complex(dp), intent(in) :: pivot
            integer, intent(in) :: j

            tjjs = pivot
            tjj = cabs1(tjjs)
            xj = cabs1(x(j))
            if (tjj > smlnum) then
                if (tjj < 1 .and. xj > tjj*bignum) call rescale(1/xj)
            else if (tjj > 0) then
                if (xj > tjj*bignum) call rescale((tjj*bignum)/xj)
            else
                ! A zero pivot: return a null vector of U, scale 0.
                x(1:n) = czero
                x(j) = 1
                scale = 0
                return
            end if
            x(j) = x(j)/tjjs
        end subroutine divide_by_pivot

        subroutine rescale(factor)
            real(dp), intent(in) :: factor

            x(1:n) = x(1:n)*factor
            scale = scale*factor
        end subroutine rescale
    end subroutine upper_solve

    real(dp) function hessenberg_inf_norm(h, ldh, kl, kr) result(s)
        complex(dp), intent(in) :: h(ldh, *)
        integer, intent(in) :: ldh, kl, kr
        integer :: i

        s = 0
        do i = kl, kr
            s = max(s, sum(abs(h(i, max(kl, i - 1):kr))))
        end do
    end function hessenberg_inf_norm

    real(dp) elemental function cabs1(z)
        complex(dp), intent(in) :: z

        cabs1 = abs(real(z, dp)) + abs(aimag(z))
    end function cabs1

    !> Copy all of a, or its upper ('U') or lower ('L') triangle, into b.
    pure subroutine fortnum_zlacpy(uplo, m, n, a, lda, b, ldb)
        character, intent(in) :: uplo
        integer, intent(in) :: m, n, lda, ldb
        complex(dp), intent(in) :: a(lda, *)
        complex(dp), intent(inout) :: b(ldb, *)
        integer :: j

        do j = 1, n
            if (uplo == 'U' .or. uplo == 'u') then
                b(1:min(j, m), j) = a(1:min(j, m), j)
            else if (uplo == 'L' .or. uplo == 'l') then
                b(j:m, j) = a(j:m, j)
            else
                b(1:m, j) = a(1:m, j)
            end if
        end do
    end subroutine fortnum_zlacpy

    !> Multiply a by cto/cfrom in steps that cannot overflow or underflow
    !> (ZLASCL). type: 'G' full, 'L' lower, 'U' upper triangular, 'H' upper
    !> Hessenberg, 'B'/'Q' lower/upper half of a symmetric band, 'Z' band.
    subroutine fortnum_zlascl(type, kl, ku, cfrom, cto, m, n, a, lda, info)
        character, intent(in) :: type
        integer, intent(in) :: kl, ku, m, n, lda
        real(dp), intent(in) :: cfrom, cto
        complex(dp), intent(inout) :: a(lda, *)
        integer, intent(out) :: info
        real(dp) :: smlnum, bignum, cfromc, ctoc, cfrom1, cto1, mul
        integer :: itype, i, j, k1, k2, k3, k4
        logical :: done

        itype = index('GLUHBQZ', upper_case(type)) - 1
        info = 0
        if (itype < 0) then
            info = -1
        else if (cfrom == 0 .or. cfrom /= cfrom) then
            info = -4
        else if (cto /= cto) then
            info = -5
        else if (m < 0) then
            info = -6
        else if (n < 0 .or. (itype == 4 .and. n /= m) .or. (itype == 5 .and. n /= m)) then
            info = -7
        else if (itype <= 3 .and. lda < max(1, m)) then
            info = -9
        else if (itype >= 4) then
            if (kl < 0 .or. kl > max(m - 1, 0)) then
                info = -2
            else if (ku < 0 .or. ku > max(n - 1, 0) .or. &
                     ((itype == 4 .or. itype == 5) .and. kl /= ku)) then
                info = -3
            else if ((itype == 4 .and. lda < kl + 1) .or. (itype == 5 .and. lda < ku + 1) .or. &
                     (itype == 6 .and. lda < 2*kl + ku + 1)) then
                info = -9
            end if
        end if
        if (info /= 0 .or. n == 0 .or. m == 0) return

        smlnum = safmin
        bignum = 1/smlnum
        cfromc = cfrom
        ctoc = cto
        do
            cfrom1 = cfromc*smlnum
            if (cfrom1 == cfromc) then
                ! cfromc is infinite: one multiplication gives the signed
                ! zero or NaN that the quotient defines.
                mul = ctoc/cfromc
                done = .true.
            else
                cto1 = ctoc/bignum
                if (cto1 == ctoc) then
                    ! ctoc is zero or infinite.
                    mul = ctoc
                    done = .true.
                    cfromc = 1
                else if (abs(cfrom1) > abs(ctoc) .and. ctoc /= 0) then
                    mul = smlnum
                    done = .false.
                    cfromc = cfrom1
                else if (abs(cto1) > abs(cfromc)) then
                    mul = bignum
                    done = .false.
                    ctoc = cto1
                else
                    mul = ctoc/cfromc
                    done = .true.
                    if (mul == 1) return
                end if
            end if
            select case (itype)
            case (0)
                a(1:m, 1:n) = a(1:m, 1:n)*mul
            case (1)
                do j = 1, n
                    a(j:m, j) = a(j:m, j)*mul
                end do
            case (2)
                do j = 1, n
                    a(1:min(j, m), j) = a(1:min(j, m), j)*mul
                end do
            case (3)
                do j = 1, n
                    a(1:min(j + 1, m), j) = a(1:min(j + 1, m), j)*mul
                end do
            case (4)
                k3 = kl + 1
                k4 = n + 1
                do j = 1, n
                    a(1:min(k3, k4 - j), j) = a(1:min(k3, k4 - j), j)*mul
                end do
            case (5)
                k1 = ku + 2
                k3 = ku + 1
                do j = 1, n
                    a(max(k1 - j, 1):k3, j) = a(max(k1 - j, 1):k3, j)*mul
                end do
            case (6)
                k1 = kl + ku + 2
                k2 = kl + 1
                k3 = 2*kl + ku + 1
                k4 = kl + ku + 1 + m
                do j = 1, n
                    do i = max(k1 - j, k2), min(k3, k4 - j)
                        a(i, j) = a(i, j)*mul
                    end do
                end do
            end select
            if (done) exit
        end do
    end subroutine fortnum_zlascl

    !> Kept for callers of LAPACK's DLABAD, which since LAPACK 3.12 changes
    !> nothing unless the exponent range exceeds 2000 decades.
    pure subroutine fortnum_dlabad(small, large)
        real(dp), intent(inout) :: small, large

        if (log10(large) > 2000) then
            small = sqrt(small)
            large = sqrt(large)
        end if
    end subroutine fortnum_dlabad

    pure character function upper_case(c)
        character, intent(in) :: c

        upper_case = c
        if (c >= 'a' .and. c <= 'z') upper_case = achar(iachar(c) - 32)
    end function upper_case

end module fortnum_lapack_hsein
