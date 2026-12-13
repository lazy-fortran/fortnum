!> The accuracy block of a generated source's manifest (#82): ulp error of
!> the emitted arithmetic against an MPFR reference, beside the cost block, so
!> that a change of emission shows in both.
!>
!> The emitted expression is read back from the source and evaluated in
!> binary64 in the order it is written, without contraction. The block is
!> only reproducible, and check_generated.sh only a byte comparison, when
!> every operation is correctly rounded by IEEE 754: + - * / and sqrt. Kernels
!> calling libm functions such as exp or log therefore carry no accuracy
!> block, and an absent block means not measured.
module fortnum_codegen_accuracy
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortsym_string, only: str_t, str, chars
    use fortsym_expr, only: expr_t
    use fortsym_eval, only: binding_t, eval_expr
    use fortsym_kernel, only: kernel_spec_t
    use fortsym_accuracy, only: accuracy_spec_t, accuracy_report_t, measure_accuracy
    use fortnum_codegen_readback, only: read_back
    implicit none
    private

    public :: with_accuracy, dyadic_grid

    !> 80 decimal digits, far beyond binary64, so that the reference error
    !> does not enter the ulp counts.
    integer, parameter :: REFERENCE_DIGITS = 80
    character(len=1), parameter :: NL = achar(10)

    type(expr_t) :: emitted
    type(binding_t) :: binding

contains

    !> Measure output 1 of `spec` in the emitted `code` against `root` at the
    !> points `samples(variables, point)` and return `code` with the block
    !> after the other manifest blocks. `sampling` names the point sequence;
    !> the domain is the range of the samples per variable.
    function with_accuracy(code, spec, root, variables, samples, sampling) &
            result(new_code)
        character(*), intent(in) :: code
        type(kernel_spec_t), intent(in) :: spec
        type(expr_t), intent(in) :: root, variables(:)
        real(dp), intent(in) :: samples(:, :)
        character(*), intent(in) :: sampling
        character(:), allocatable :: new_code
        type(accuracy_spec_t) :: aspec
        type(accuracy_report_t) :: report
        character(:), allocatable :: message, text, domain
        logical :: ok
        integer :: j

        call read_back(code, spec, 1, root, emitted, ok, message)
        if (.not. ok) error stop "accuracy: "//message
        binding%n = size(variables)
        if (allocated(binding%names)) deallocate (binding%names, binding%values)
        allocate (binding%names(binding%n), binding%values(binding%n))
        do j = 1, size(variables)
            binding%names(j) = variables(j)%name()
        end do
        domain = "{"
        do j = 1, size(variables)
            if (j > 1) domain = domain//", "
            domain = domain//'"'//chars(variables(j)%name())//'": ['// &
                real_text(minval(samples(j, :)))//', '//real_text(maxval(samples(j, :)))//']'
        end do
        domain = domain//"}"
        aspec%reference_digits = REFERENCE_DIGITS
        aspec%domain = domain
        aspec%sequence = sampling
        call measure_accuracy(root, variables, samples, emitted_kernel, aspec, report, ok, message)
        if (.not. ok) error stop "accuracy: "//message
        if (report%skipped_count > 0) error stop "accuracy: a declared sample was refused"

        text = '! accuracy: {'//NL// &
            '!   "reference": "mpfr-'//integer_text(REFERENCE_DIGITS)//'-digits",'//NL// &
            '!   "evaluation": "emitted expression, binary64, no contraction",'//NL// &
            '!   "domain": '//domain//','//NL// &
            '!   "samples": '//integer_text(size(samples, 2))//','//NL// &
            '!   "sampling": "'//sampling//'",'//NL// &
            '!   "max_ulp": '//real_text(report%max_ulp)//','//NL// &
            '!   "rms_ulp": '//real_text(report%rms_ulp)//','//NL// &
            '!   "worst_input": {'
        do j = 1, size(variables)
            if (j > 1) text = text//', '
            text = text//'"'//chars(variables(j)%name())//'": '//real_text(report%max_input(j))
        end do
        text = text//'},'//NL
        if (report%condition_available) then
            text = text//'!   "condition_at_worst": '//real_text(report%condition_number)//','//NL
        end if
        text = text//'!   "precision": "real64"'//NL//'! }'//NL
        new_code = after_manifest(code, text)
    end function with_accuracy

    subroutine emitted_kernel(input, output, ok, why)
        real(dp), intent(in) :: input(:)
        real(dp), intent(out) :: output
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: why

        binding%values = input
        output = eval_expr(emitted, binding, ok)
        why = ""
        if (.not. ok) why = "emitted expression undefined at the sample"
    end subroutine emitted_kernel

    !> Points (1 + j/m) 2^-e for e = 0..emax and j = 0..m-1: exact binary64
    !> values covering [2^-emax, 2) log-uniformly, with no libm call.
    function dyadic_grid(emax, m) result(points)
        integer, intent(in) :: emax, m
        real(dp), allocatable :: points(:, :)
        integer :: e, j, k

        allocate (points(1, (emax + 1)*m))
        k = 0
        do e = 0, emax
            do j = 0, m - 1
                k = k + 1
                points(1, k) = scale(1.0_dp + real(j, dp)/real(m, dp), -e)
            end do
        end do
    end function dyadic_grid

    !> Insert `block` before the blank line that ends the header comment.
    function after_manifest(code, block) result(new_code)
        character(*), intent(in) :: code, block
        character(:), allocatable :: new_code
        integer :: pos, blank

        pos = index(code, "! Regenerate with:")
        blank = 0
        if (pos > 0) blank = index(code(pos:), NL//NL)
        if (blank == 0) error stop "accuracy: generated header has no end"
        blank = pos + blank
        new_code = code(:blank - 1)//block//code(blank:)
    end function after_manifest

    function real_text(value) result(text)
        real(dp), intent(in) :: value
        character(:), allocatable :: text
        character(len=32) :: buffer

        write (buffer, "(es11.4e3)") value
        text = trim(adjustl(buffer))
    end function real_text

    pure function integer_text(value) result(text)
        integer, intent(in) :: value
        character(:), allocatable :: text
        character(len=12) :: buffer

        write (buffer, "(i0)") value
        text = trim(buffer)
    end function integer_text

end module fortnum_codegen_accuracy
