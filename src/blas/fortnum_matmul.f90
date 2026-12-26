module fortnum_matmul
    ! The intrinsic matmul on fortnum's BLAS:
    !
    !     use fortnum_matmul, only: matmul
    !     c = matmul(transpose(a), b)
    !
    ! Real and complex double precision products then run on the register tiles
    ! and threads of fortnum_dgemm and fortnum_zgemm, real matrix-vector products
    ! on fortnum_dgemv, and all other kinds stay with the compiler's matmul. The
    ! strides of an operand tell whether it is a transpose, which is not copied.
    use, intrinsic :: iso_c_binding, only: c_f_pointer, c_intptr_t, c_loc, c_ptr, &
        c_sizeof
    use fortnum_kinds, only: dp
    use fortnum_blas, only: fortnum_dgemm, fortnum_zgemm
    use fortnum_blas12, only: fortnum_dgemv
    implicit none
    private

    public :: matmul

    ! Up to this many multiply-adds, none included, the loops take less time than
    ! finding out how the operands are stored.
    real(dp), parameter :: TINY_WORK = 64.0_dp

    interface matmul
        ! the names of the arguments are those of the intrinsic function
        module procedure real_product, complex_product, real_matrix_vector, real_vector_matrix
    end interface matmul

contains

    recursive function real_product(matrix_a, matrix_b) result(c)
        real(dp), intent(in), target :: matrix_a(:, :), matrix_b(:, :)
        real(dp) :: c(size(matrix_a, 1), size(matrix_b, 2))
        real(dp), pointer, contiguous :: ap(:), bp(:)
        real(dp), allocatable :: copy(:, :)
        character :: ta, tb
        integer :: m, n, k, lda, ldb, i, j, l
        m = size(matrix_a, 1)
        n = size(matrix_b, 2)
        k = size(matrix_b, 1)
        call require_inner(size(matrix_a, 2), k)
        if (real(m, dp)*n*k <= TINY_WORK) then
            c = 0
            do j = 1, n
                do l = 1, k
                    do i = 1, m
                        c(i, j) = c(i, j) + matrix_a(i, l)*matrix_b(l, j)
                    end do
                end do
            end do
            return
        end if
        call real_layout(matrix_a, ta, lda, ap)
        call real_layout(matrix_b, tb, ldb, bp)
        if (lda == 0) then
            copy = matrix_a
            c = real_product(copy, matrix_b)
        else if (ldb == 0) then
            copy = matrix_b
            c = real_product(matrix_a, copy)
        else
            call fortnum_dgemm(ta, tb, m, n, k, 1.0_dp, ap, lda, bp, ldb, &
                0.0_dp, c, m)
        end if
    end function real_product

    recursive function complex_product(matrix_a, matrix_b) result(c)
        complex(dp), intent(in), target :: matrix_a(:, :), matrix_b(:, :)
        complex(dp) :: c(size(matrix_a, 1), size(matrix_b, 2))
        complex(dp), pointer, contiguous :: ap(:), bp(:)
        complex(dp), allocatable :: copy(:, :)
        character :: ta, tb
        integer :: m, n, k, lda, ldb, i, j, l
        m = size(matrix_a, 1)
        n = size(matrix_b, 2)
        k = size(matrix_b, 1)
        call require_inner(size(matrix_a, 2), k)
        if (real(m, dp)*n*k <= TINY_WORK) then
            c = 0
            do j = 1, n
                do l = 1, k
                    do i = 1, m
                        c(i, j) = c(i, j) + matrix_a(i, l)*matrix_b(l, j)
                    end do
                end do
            end do
            return
        end if
        call complex_layout(matrix_a, ta, lda, ap)
        call complex_layout(matrix_b, tb, ldb, bp)
        if (lda == 0) then
            copy = matrix_a
            c = complex_product(copy, matrix_b)
        else if (ldb == 0) then
            copy = matrix_b
            c = complex_product(matrix_a, copy)
        else
            call fortnum_zgemm(ta, tb, m, n, k, (1.0_dp, 0.0_dp), ap, lda, bp, ldb, &
                (0.0_dp, 0.0_dp), c, m)
        end if
    end function complex_product

    recursive function real_matrix_vector(matrix_a, matrix_b) result(y)
        real(dp), intent(in), target :: matrix_a(:, :)
        real(dp), intent(in), contiguous :: matrix_b(:)
        real(dp) :: y(size(matrix_a, 1))
        real(dp), pointer, contiguous :: ap(:)
        real(dp), allocatable :: copy(:, :)
        character :: ta
        integer :: m, k, lda, i, l
        m = size(matrix_a, 1)
        k = size(matrix_b)
        call require_inner(size(matrix_a, 2), k)
        if (real(m, dp)*k <= TINY_WORK) then
            y = 0
            do l = 1, k
                do i = 1, m
                    y(i) = y(i) + matrix_a(i, l)*matrix_b(l)
                end do
            end do
            return
        end if
        call real_layout(matrix_a, ta, lda, ap)
        if (lda == 0) then
            copy = matrix_a
            y = real_matrix_vector(copy, matrix_b)
        else if (ta == 'N') then
            call fortnum_dgemv('N', m, k, 1.0_dp, ap, lda, matrix_b, 1, 0.0_dp, y, 1)
        else
            call fortnum_dgemv('T', k, m, 1.0_dp, ap, lda, matrix_b, 1, 0.0_dp, y, 1)
        end if
    end function real_matrix_vector

    function real_vector_matrix(matrix_a, matrix_b) result(y)
        real(dp), intent(in), contiguous :: matrix_a(:)
        real(dp), intent(in), target :: matrix_b(:, :)
        real(dp) :: y(size(matrix_b, 2))
        y = real_matrix_vector(transpose(matrix_b), matrix_a)
    end function real_vector_matrix

    subroutine real_layout(a, op, ld, p)
        real(dp), intent(in), target :: a(:, :)
        character, intent(out) :: op
        integer, intent(out) :: ld
        real(dp), pointer, contiguous, intent(out) :: p(:)
        call layout(shape(a), c_loc(a(1, 1)), c_loc(a(min(2, size(a, 1)), 1)), &
            c_loc(a(1, min(2, size(a, 2)))), int(c_sizeof(a(1, 1)), c_intptr_t), op, ld)
        call c_f_pointer(c_loc(a(1, 1)), p, [1])
    end subroutine real_layout

    subroutine complex_layout(a, op, ld, p)
        complex(dp), intent(in), target :: a(:, :)
        character, intent(out) :: op
        integer, intent(out) :: ld
        complex(dp), pointer, contiguous, intent(out) :: p(:)
        call layout(shape(a), c_loc(a(1, 1)), c_loc(a(min(2, size(a, 1)), 1)), &
            c_loc(a(1, min(2, size(a, 2)))), int(c_sizeof(a(1, 1)), c_intptr_t), op, ld)
        call c_f_pointer(c_loc(a(1, 1)), p, [1])
    end subroutine complex_layout

    ! How BLAS reads a matrix from the places of its elements (1,1), (2,1) and
    ! (1,2): stored by columns (op = 'N') or by rows ('T') with leading dimension
    ! ld, or neither (ld = 0).
    pure subroutine layout(n, first, below, right, bytes, op, ld)
        integer, intent(in) :: n(2)
        type(c_ptr), intent(in) :: first, below, right
        integer(c_intptr_t), intent(in) :: bytes
        character, intent(out) :: op
        integer, intent(out) :: ld
        integer(c_intptr_t) :: row, column
        row = transfer(below, row) - transfer(first, row)
        column = transfer(right, column) - transfer(first, column)
        op = 'N'
        ld = 0
        if ((row == bytes .or. n(1) == 1) .and. (column >= n(1)*bytes .or. n(2) == 1)) then
            if (mod(column, bytes) == 0) ld = max(int(column/bytes), n(1))
        else if ((column == bytes .or. n(2) == 1) .and. (row >= n(2)*bytes .or. n(1) == 1)) then
            op = 'T'
            if (mod(row, bytes) == 0) ld = max(int(row/bytes), n(2))
        end if
    end subroutine layout

    pure subroutine require_inner(n, m)
        integer, intent(in) :: n, m
        if (n /= m) error stop 'fortnum_matmul: shapes do not match'
    end subroutine require_inner

end module fortnum_matmul
