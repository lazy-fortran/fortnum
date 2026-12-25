module fortnum_lapack_band_chol
    ! Cholesky factorization and solve of symmetric positive definite band
    ! matrices in LAPACK band storage: DPBTRF, DPBTRS, DPBSV with reference
    ! LAPACK arguments and info codes (prefix fortnum_). Blocked as LAPACK's
    ! DPBTRF: a band sub-block is a dense matrix with leading dimension
    ! ldab - 1, so panels of nb columns go through dpotrf, dtrsm, dsyrk and
    ! dgemm (threaded BLAS-3), and the triangle of the panel that leaves the
    ! band storage is copied into a workspace. kd < nb_min stays unblocked.
    use fortnum_kinds, only: dp
    use fortnum_blas, only: fortnum_dgemm
    use fortnum_blas3, only: fortnum_dtrsm, fortnum_dsyrk
    use fortnum_lapack_chol, only: fortnum_dpotrf
    implicit none
    private
    public :: fortnum_dpbtrf, fortnum_dpbtrs, fortnum_dpbsv
    ! Panel width and the smallest kd that is blocked (measured, see the PR).
    integer, parameter :: nb_max = 128, nb_min = 16

contains

    subroutine fortnum_dpbtrf(uplo, n, kd, ab, ldab, info)
        character, intent(in) :: uplo
        integer, intent(in) :: n, kd, ldab
        real(dp), intent(inout) :: ab(ldab, *)
        integer, intent(out) :: info
        real(dp), allocatable :: work(:, :)
        integer :: i, ib, i2, i3, ii, jj, nb, lda
        logical :: upper
        call check(uplo, n, kd, 0, ldab, max(1, n), 5, upper, info)
        if (info /= 0 .or. n == 0) return
        nb = min(nb_max, kd)
        if (kd < nb_min) then
            call unblocked_pbtrf(upper, n, kd, ab, ldab, info)
            return
        end if
        lda = ldab - 1
        allocate (work(nb, nb))
        work = 0
        do i = 1, n, nb
            ib = min(nb, n - i + 1)
            i2 = min(kd - ib, n - i - ib + 1)
            i3 = min(ib, n - i - kd + 1)
            if (upper) then
                call fortnum_dpotrf('U', ib, ab(kd + 1, i), lda, info)
                if (info /= 0) then
                    info = info + i - 1
                    return
                end if
                if (i + ib > n) cycle
                if (i2 > 0) then
                    call fortnum_dtrsm('L', 'U', 'T', 'N', ib, i2, 1.0_dp, ab(kd + 1, i), lda, &
                        ab(kd + 1 - ib, i + ib), lda)
                    call fortnum_dsyrk('U', 'T', i2, ib, -1.0_dp, ab(kd + 1 - ib, i + ib), lda, &
                        1.0_dp, ab(kd + 1, i + ib), lda)
                end if
                if (i3 > 0) then
                    ! U13: rows i..i+ib-1, columns i+kd.., lower triangle in the band
                    do jj = 1, i3
                        do ii = jj, ib
                            work(ii, jj) = ab(ii - jj + 1, jj + i + kd - 1)
                        end do
                    end do
                    call fortnum_dtrsm('L', 'U', 'T', 'N', ib, i3, 1.0_dp, ab(kd + 1, i), lda, &
                        work, nb)
                    if (i2 > 0) call fortnum_dgemm('T', 'N', i2, i3, ib, -1.0_dp, &
                        ab(kd + 1 - ib, i + ib), lda, work, nb, 1.0_dp, ab(1 + ib, i + kd), lda)
                    call fortnum_dsyrk('U', 'T', i3, ib, -1.0_dp, work, nb, 1.0_dp, &
                        ab(kd + 1, i + kd), lda)
                    do jj = 1, i3
                        do ii = jj, ib
                            ab(ii - jj + 1, jj + i + kd - 1) = work(ii, jj)
                        end do
                    end do
                end if
            else
                call fortnum_dpotrf('L', ib, ab(1, i), lda, info)
                if (info /= 0) then
                    info = info + i - 1
                    return
                end if
                if (i + ib > n) cycle
                if (i2 > 0) then
                    call fortnum_dtrsm('R', 'L', 'T', 'N', i2, ib, 1.0_dp, ab(1, i), lda, &
                        ab(1 + ib, i), lda)
                    call fortnum_dsyrk('L', 'N', i2, ib, -1.0_dp, ab(1 + ib, i), lda, 1.0_dp, &
                        ab(1, i + ib), lda)
                end if
                if (i3 > 0) then
                    ! L31: rows i+kd.., columns i..i+ib-1, upper triangle in the band
                    do jj = 1, ib
                        do ii = 1, min(jj, i3)
                            work(ii, jj) = ab(kd + 1 - jj + ii, jj + i - 1)
                        end do
                    end do
                    call fortnum_dtrsm('R', 'L', 'T', 'N', i3, ib, 1.0_dp, ab(1, i), lda, work, nb)
                    if (i2 > 0) call fortnum_dgemm('N', 'T', i3, i2, ib, -1.0_dp, work, nb, &
                        ab(1 + ib, i), lda, 1.0_dp, ab(1 + kd - ib, i + ib), lda)
                    call fortnum_dsyrk('L', 'N', i3, ib, -1.0_dp, work, nb, 1.0_dp, &
                        ab(1, i + kd), lda)
                    do jj = 1, ib
                        do ii = 1, min(jj, i3)
                            ab(kd + 1 - jj + ii, jj + i - 1) = work(ii, jj)
                        end do
                    end do
                end if
            end if
        end do
    end subroutine fortnum_dpbtrf

    subroutine unblocked_pbtrf(upper, n, kd, ab, ldab, info)
        logical, intent(in) :: upper
        integer, intent(in) :: n, kd, ldab
        real(dp), intent(inout) :: ab(ldab, *)
        integer, intent(out) :: info
        real(dp) :: ajj
        integer :: j, kn, c, r
        info = 0
        do j = 1, n
            kn = min(kd, n - j)
            if (upper) then
                ! U(j, j + c) = ab(kd + 1 - c, j + c)
                ajj = ab(kd + 1, j)
                if (.not. ajj > 0) then
                    info = j
                    return
                end if
                ajj = sqrt(ajj)
                ab(kd + 1, j) = ajj
                do c = 1, kn
                    ab(kd + 1 - c, j + c) = ab(kd + 1 - c, j + c)/ajj
                end do
                do r = 1, kn
                    do c = 1, r
                        ab(kd + 1 + c - r, j + r) = ab(kd + 1 + c - r, j + r) - &
                            ab(kd + 1 - c, j + c)*ab(kd + 1 - r, j + r)
                    end do
                end do
            else
                ! L(j + r, j) = ab(1 + r, j)
                ajj = ab(1, j)
                if (.not. ajj > 0) then
                    info = j
                    return
                end if
                ajj = sqrt(ajj)
                ab(1, j) = ajj
                ab(2:kn + 1, j) = ab(2:kn + 1, j)/ajj
                do c = 1, kn
                    ab(1:kn - c + 1, j + c) = ab(1:kn - c + 1, j + c) - &
                        ab(1 + c:kn + 1, j)*ab(1 + c, j)
                end do
            end if
        end do
    end subroutine unblocked_pbtrf

    subroutine fortnum_dpbtrs(uplo, n, kd, nrhs, ab, ldab, b, ldb, info)
        ! Blocked as the factor: per panel a triangular solve with nrhs
        ! columns and gemm updates with the in-band rectangle and the copied
        ! triangle.
        character, intent(in) :: uplo
        integer, intent(in) :: n, kd, nrhs, ldab, ldb
        real(dp), intent(in) :: ab(ldab, *)
        real(dp), intent(inout) :: b(ldb, *)
        integer, intent(out) :: info
        real(dp), allocatable :: work(:, :)
        integer :: i, ib, i2, i3, ii, jj, nb, lda, k
        logical :: upper
        call check(uplo, n, kd, nrhs, ldab, ldb, 6, upper, info)
        if (info /= 0 .or. n == 0 .or. nrhs == 0) return
        ! One column pays for packing the panels without reusing them.
        if (kd < nb_min .or. nrhs == 1) then
            do k = 1, nrhs
                call unblocked_pbtrs(upper, n, kd, ab, ldab, b(:, k))
            end do
            return
        end if
        nb = min(nb_max, kd)
        lda = ldab - 1
        allocate (work(nb, nb))
        ! forward: L y = b (U^T y = b)
        do i = 1, n, nb
            ib = min(nb, n - i + 1)
            i2 = max(0, min(kd - ib, n - i - ib + 1))
            i3 = max(0, min(ib, n - i - kd + 1))
            if (upper) then
                call fortnum_dtrsm('L', 'U', 'T', 'N', ib, nrhs, 1.0_dp, ab(kd + 1, i), lda, &
                    b(i, 1), ldb)
                if (i2 > 0) call fortnum_dgemm('T', 'N', i2, nrhs, ib, -1.0_dp, &
                    ab(kd + 1 - ib, i + ib), lda, b(i, 1), ldb, 1.0_dp, b(i + ib, 1), ldb)
            else
                call fortnum_dtrsm('L', 'L', 'N', 'N', ib, nrhs, 1.0_dp, ab(1, i), lda, &
                    b(i, 1), ldb)
                if (i2 > 0) call fortnum_dgemm('N', 'N', i2, nrhs, ib, -1.0_dp, &
                    ab(1 + ib, i), lda, b(i, 1), ldb, 1.0_dp, b(i + ib, 1), ldb)
            end if
            if (i3 > 0) then
                call panel_triangle(upper, i, ib, i3, kd, ab, ldab, work, nb)
                ! work(1:i3, 1:ib) = L31 (or U13^T)
                call fortnum_dgemm('N', 'N', i3, nrhs, ib, -1.0_dp, work, nb, b(i, 1), ldb, &
                    1.0_dp, b(i + kd, 1), ldb)
            end if
        end do
        ! backward: L^T x = y (U x = y)
        do i = ((n - 1)/nb)*nb + 1, 1, -nb
            ib = min(nb, n - i + 1)
            i2 = max(0, min(kd - ib, n - i - ib + 1))
            i3 = max(0, min(ib, n - i - kd + 1))
            if (i3 > 0) then
                call panel_triangle(upper, i, ib, i3, kd, ab, ldab, work, nb)
                call fortnum_dgemm('T', 'N', ib, nrhs, i3, -1.0_dp, work, nb, b(i + kd, 1), &
                    ldb, 1.0_dp, b(i, 1), ldb)
            end if
            if (upper) then
                if (i2 > 0) call fortnum_dgemm('N', 'N', ib, nrhs, i2, -1.0_dp, &
                    ab(kd + 1 - ib, i + ib), lda, b(i + ib, 1), ldb, 1.0_dp, b(i, 1), ldb)
                call fortnum_dtrsm('L', 'U', 'N', 'N', ib, nrhs, 1.0_dp, ab(kd + 1, i), lda, &
                    b(i, 1), ldb)
            else
                if (i2 > 0) call fortnum_dgemm('T', 'N', ib, nrhs, i2, -1.0_dp, &
                    ab(1 + ib, i), lda, b(i + ib, 1), ldb, 1.0_dp, b(i, 1), ldb)
                call fortnum_dtrsm('L', 'L', 'T', 'N', ib, nrhs, 1.0_dp, ab(1, i), lda, &
                    b(i, 1), ldb)
            end if
        end do
    end subroutine fortnum_dpbtrs

    subroutine panel_triangle(upper, i, ib, i3, kd, ab, ldab, work, ldw)
        ! work(1:i3, 1:ib) = the factor's rows i+kd..i+kd+i3-1, columns
        ! i..i+ib-1 (L31, or U13^T), zero outside the band.
        logical, intent(in) :: upper
        integer, intent(in) :: i, ib, i3, kd, ldab, ldw
        real(dp), intent(in) :: ab(ldab, *)
        real(dp), intent(out) :: work(ldw, *)
        integer :: ii, jj
        do jj = 1, ib
            do ii = 1, i3
                work(ii, jj) = 0
                if (ii > jj) cycle
                if (upper) then
                    work(ii, jj) = ab(jj - ii + 1, ii + i + kd - 1)
                else
                    work(ii, jj) = ab(kd + 1 - jj + ii, jj + i - 1)
                end if
            end do
        end do
    end subroutine panel_triangle

    subroutine unblocked_pbtrs(upper, n, kd, ab, ldab, b)
        logical, intent(in) :: upper
        integer, intent(in) :: n, kd, ldab
        real(dp), intent(in) :: ab(ldab, *)
        real(dp), intent(inout) :: b(:)
        integer :: j, kn, c
        if (upper) then
            ! U^T y = b, then U x = y
            do j = 1, n
                kn = min(kd, j - 1)
                do c = 1, kn
                    b(j) = b(j) - ab(kd + 1 - c, j)*b(j - c)
                end do
                b(j) = b(j)/ab(kd + 1, j)
            end do
            do j = n, 1, -1
                b(j) = b(j)/ab(kd + 1, j)
                kn = min(kd, j - 1)
                do c = 1, kn
                    b(j - c) = b(j - c) - ab(kd + 1 - c, j)*b(j)
                end do
            end do
        else
            ! L y = b, then L^T x = y
            do j = 1, n
                kn = min(kd, n - j)
                b(j) = b(j)/ab(1, j)
                b(j + 1:j + kn) = b(j + 1:j + kn) - ab(2:kn + 1, j)*b(j)
            end do
            do j = n, 1, -1
                kn = min(kd, n - j)
                b(j) = (b(j) - dot_product(ab(2:kn + 1, j), b(j + 1:j + kn)))/ab(1, j)
            end do
        end if
    end subroutine unblocked_pbtrs

    subroutine fortnum_dpbsv(uplo, n, kd, nrhs, ab, ldab, b, ldb, info)
        character, intent(in) :: uplo
        integer, intent(in) :: n, kd, nrhs, ldab, ldb
        real(dp), intent(inout) :: ab(ldab, *), b(ldb, *)
        integer, intent(out) :: info
        logical :: upper
        call check(uplo, n, kd, nrhs, ldab, ldb, 6, upper, info)
        if (info /= 0) return
        call fortnum_dpbtrf(uplo, n, kd, ab, ldab, info)
        if (info == 0) call fortnum_dpbtrs(uplo, n, kd, nrhs, ab, ldab, b, ldb, info)
    end subroutine fortnum_dpbsv

    ! Reference argument codes; ldab is argument ldab_position, ldb follows it
    ! two places later (DPBTRS, DPBSV).
    subroutine check(uplo, n, kd, nrhs, ldab, ldb, ldab_position, upper, info)
        character, intent(in) :: uplo
        integer, intent(in) :: n, kd, nrhs, ldab, ldb, ldab_position
        logical, intent(out) :: upper
        integer, intent(out) :: info
        upper = uplo == 'U' .or. uplo == 'u'
        info = 0
        if (.not. (upper .or. uplo == 'L' .or. uplo == 'l')) then
            info = -1
        else if (n < 0) then
            info = -2
        else if (kd < 0) then
            info = -3
        else if (nrhs < 0) then
            info = -4
        else if (ldab < kd + 1) then
            info = -ldab_position
        else if (ldb < max(1, n)) then
            info = -(ldab_position + 2)
        end if
    end subroutine check

end module fortnum_lapack_band_chol
