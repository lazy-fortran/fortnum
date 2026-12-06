program test_fortnum_lapack77_null_space
    ! Null space of a rank-deficient matrix through the LAPACK names DGEQP3
    ! and DORGQR: pivoted QR of A^T, the rank from the diagonal of R and the
    ! trailing columns of Q, checked by A N = 0 and N^T N = I.
    use fortnum_kinds, only: dp
    implicit none
    integer, parameter :: m = 6, n = 10, rank_true = 4
    real(dp) :: a(m, n), at(n, m), q(n, n), b(m, rank_true), c(rank_true, n)
    real(dp) :: tau(m), lw(1)
    real(dp), allocatable :: work(:), nul(:, :)
    integer :: jpvt(m), info, r, i
    interface
        subroutine dgeqp3(m, n, a, lda, jpvt, tau, work, lwork, info)
            import :: dp
            integer, intent(in) :: m, n, lda, lwork
            real(dp), intent(inout) :: a(lda, *), work(*)
            integer, intent(inout) :: jpvt(*)
            real(dp), intent(out) :: tau(*)
            integer, intent(out) :: info
        end subroutine dgeqp3
        subroutine dorgqr(m, n, k, a, lda, tau, work, lwork, info)
            import :: dp
            integer, intent(in) :: m, n, k, lda, lwork
            real(dp), intent(inout) :: a(lda, *), work(*)
            real(dp), intent(in) :: tau(*)
            integer, intent(out) :: info
        end subroutine dorgqr
    end interface
    call random_seed(put=[(17*i, i=1, 64)])
    call random_number(b); call random_number(c)
    a = matmul(b, c)
    at = transpose(a); jpvt = 0
    call dgeqp3(n, m, at, n, jpvt, tau, lw, -1, info)
    allocate (work(max(int(lw(1)), 4*n)))
    call dgeqp3(n, m, at, n, jpvt, tau, work, size(work), info)
    if (info /= 0) error stop 'dgeqp3'
    r = count([(abs(at(i, i)) > 1.0e-12_dp*abs(at(1, 1)), i=1, m)])
    if (r /= rank_true) error stop 'rank'
    q = 0; q(:, 1:m) = at
    call dorgqr(n, n, m, q, n, tau, work, size(work), info)
    if (info /= 0) error stop 'dorgqr'
    nul = q(:, r + 1:n)
    print '(a,i0,a,2es10.2)', 'rank ', r, ', |A N|, |N^T N - I| ', &
        maxval(abs(matmul(a, nul))), &
        maxval(abs(matmul(transpose(nul), nul) - identity(n - r)))
    if (maxval(abs(matmul(a, nul))) > 1.0e-13_dp*maxval(abs(a))) error stop 'A N'
    if (maxval(abs(matmul(transpose(nul), nul) - identity(n - r))) > 1.0e-13_dp) &
        error stop 'N^T N'
    print '(a)', 'LAPACK-name null space PASS'
contains
    function identity(k) result(e)
        integer, intent(in) :: k
        real(dp) :: e(k, k)
        integer :: j
        e = 0
        do j = 1, k
            e(j, j) = 1
        end do
    end function
end program
