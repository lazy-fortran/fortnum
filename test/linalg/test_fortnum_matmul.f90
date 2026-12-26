program test_fortnum_matmul
    ! matmul of fortnum_matmul against sums in quad precision, for whole arrays,
    ! transposes, sections with gaps, reversed sections and single rows or columns.
    use fortnum_kinds, only: dp, sp
    use fortnum_matmul, only: matmul
    implicit none
    integer, parameter :: qp = selected_real_kind(33, 4931)
    integer, parameter :: sizes(3, 9) = reshape([1, 1, 1, 2, 3, 4, 4, 4, 4, 5, 9, 7, 8, 6, 12, &
        17, 1, 5, 1, 6, 9, 31, 26, 40, 130, 70, 97], [3, 9])
    integer :: s

    do s = 1, size(sizes, 2)
        call products(sizes(1, s), sizes(2, s), sizes(3, s))
    end do
    call empty_sizes()
    call other_kinds()
    print '(a)', 'matmul matches the quad-precision sums'

contains

    subroutine products(m, n, k)
        integer, intent(in) :: m, n, k
        real(dp) :: a(m, k), b(k, n), at(k, m), bt(n, k), wide(2*m + 1, 3*k), x(k), long(2*k)
        real(dp), allocatable :: c(:, :)
        complex(dp) :: za(m, k), zb(k, n), zat(k, m)
        integer :: i, j
        call random_number(a)
        call random_number(b)
        call random_number(x)
        a = a - 0.5_dp
        at = transpose(a)
        bt = transpose(b)
        call compare(matmul(a, b), a, b, 'whole arrays')
        call compare(matmul(transpose(at), b), a, b, 'transposed left')
        call compare(matmul(a, transpose(bt)), a, b, 'transposed right')
        call compare(matmul(transpose(at), transpose(bt)), a, b, 'both transposed')
        ! columns with a gap between them, then rows with a gap too
        wide = 7
        wide(2:m + 1, 1:3*k:3) = a
        call compare(matmul(wide(2:m + 1, 1:3*k:3), b), a, b, 'columns apart')
        wide = 7
        wide(1:2*m:2, 1:k) = a
        call compare(matmul(wide(1:2*m:2, 1:k), b), a, b, 'rows apart')
        call compare(matmul(a, b(:, n:1:-1)), a, b(:, n:1:-1), 'reversed columns')
        call compare(matmul(a(m:1:-1, :), b), a(m:1:-1, :), b, 'reversed rows')
        call compare(matmul(a(:, k:1:-1), b), a(:, k:1:-1), b, 'reversed sum')
        ! the result replaces an operand
        c = b
        if (m == k) then
            c = matmul(a, c)
            call compare(c, a, b, 'result in an operand')
        end if
        long = 9
        long(1:2*k:2) = x
        call compare_vector(matmul(a, x), a, x, 'matrix times vector')
        call compare_vector(matmul(transpose(at), x), a, x, 'transpose times vector')
        call compare_vector(matmul(a, long(1:2*k:2)), a, x, 'matrix times strided vector')
        call compare_vector(matmul(x, at), a, x, 'vector times matrix')
        call compare_vector(matmul(x, transpose(a)), a, x, 'vector times transpose')
        call compare_vector(matmul(wide(1:2*m:2, 1:k), x), a, x, 'rows apart times vector')
        do j = 1, k
            do i = 1, m
                za(i, j) = cmplx(a(i, j), sin(real(i + 3*j, dp)), dp)
            end do
            do i = 1, n
                zb(j, i) = cmplx(cos(real(i*j, dp)), b(j, i), dp)
            end do
        end do
        zat = transpose(za)
        call compare_complex(matmul(za, zb), za, zb, 'complex')
        call compare_complex(matmul(transpose(zat), zb), za, zb, 'complex transposed')
        call compare_complex(matmul(conjg(za), zb), conjg(za), zb, 'complex conjugate')
        call compare_complex(matmul(za(m:1:-1, :), zb), za(m:1:-1, :), zb, 'complex reversed')
    end subroutine products

    subroutine compare(c, a, b, what)
        real(dp), intent(in) :: c(:, :), a(:, :), b(:, :)
        character(*), intent(in) :: what
        integer :: i, j
        call require(all(shape(c) == [size(a, 1), size(b, 2)]), what//', shape')
        do j = 1, size(c, 2)
            do i = 1, size(c, 1)
                call require(abs(c(i, j) - sum(real(a(i, :), qp)*b(:, j))) <= &
                    2*size(b, 1)*epsilon(1.0_dp)*sum(abs(real(a(i, :), qp)*b(:, j))), what)
            end do
        end do
    end subroutine compare

    subroutine compare_vector(y, a, x, what)
        real(dp), intent(in) :: y(:), a(:, :), x(:)
        character(*), intent(in) :: what
        call compare(reshape(y, [size(y), 1]), a, reshape(x, [size(x), 1]), what)
    end subroutine compare_vector

    subroutine compare_complex(c, a, b, what)
        complex(dp), intent(in) :: c(:, :), a(:, :), b(:, :)
        character(*), intent(in) :: what
        complex(qp) :: s
        integer :: i, j, l
        do j = 1, size(c, 2)
            do i = 1, size(c, 1)
                s = 0
                do l = 1, size(b, 1)
                    s = s + cmplx(a(i, l), kind=qp)*cmplx(b(l, j), kind=qp)
                end do
                call require(abs(c(i, j) - s) <= 8*size(b, 1)*epsilon(1.0_dp)* &
                    sum(abs(a(i, :))*abs(b(:, j))), what)
            end do
        end do
    end subroutine compare_complex

    subroutine empty_sizes()
        real(dp) :: a(3, 0), b(0, 2), x(0)
        call require(all(matmul(a, b) == 0) .and. size(matmul(a, b)) == 6, 'empty sum')
        call require(all(matmul(a, x) == 0) .and. size(matmul(a, x)) == 3, 'empty sum of vectors')
        call require(size(matmul(b, reshape([1.0_dp, 2.0_dp], [2, 1]))) == 0, 'no rows')
    end subroutine empty_sizes

    subroutine other_kinds()
        ! products that this module does not define stay with the compiler
        integer :: i(2, 2)
        real(sp) :: r(2, 2)
        i = reshape([1, 2, 3, 4], [2, 2])
        r = real(i, sp)
        call require(all(matmul(i, i) == reshape([7, 10, 15, 22], [2, 2])), 'integers')
        call require(all(nint(matmul(r, r)) == reshape([7, 10, 15, 22], [2, 2])), 'single precision')
    end subroutine other_kinds

    subroutine require(ok, what)
        logical, intent(in) :: ok
        character(*), intent(in) :: what
        if (.not. ok) then
            print '(a)', 'FAILED: '//what
            error stop 1
        end if
    end subroutine require

end program test_fortnum_matmul
