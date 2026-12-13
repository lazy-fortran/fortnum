!> Correct rounding of generated constants (#83): an emitted double must be
!> the binary64 value nearest to the exact value it was rounded from. The
!> exact value comes from the generator's own data, not from the comment
!> beside the constant.
module fortnum_codegen_rounding
    use, intrinsic :: iso_c_binding, only: c_char, c_double, c_int, c_null_char
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use fortsym_arena, only: arena_t, NK_INT
    use fortsym_expr, only: expr_t
    use fortsym_dialect, only: dialect, DIA_NATIVE
    use fortsym_parse, only: parse_expr_in
    use fortsym_engine_symengine, only: symengine_evalf_text
    use fortsym_capi, only: fsym_mpfr_ulp_error
    implicit none
    private

    public :: certify_rounding, nearest_double

    !> 80 digits put the reference error some 60 orders of magnitude below
    !> the half-ulp threshold.
    integer, parameter :: REFERENCE_DIGITS = 80

contains

    !> Stop the generator unless `value` is the correctly rounded binary64
    !> value of the exact number `exact_text` (fortsym syntax, for example
    !> "1/5 + -1/30*sqrt(6)").
    subroutine certify_rounding(exact_text, value, label)
        character(*), intent(in) :: exact_text, label
        real(dp), intent(in) :: value
        type(arena_t), target :: arena
        type(expr_t) :: exact
        character(:), allocatable :: reference, message
        real(c_double) :: error
        logical :: ok

        call arena%init()
        exact = parse_expr_in(arena, exact_text, dialect(DIA_NATIVE), ok, message)
        if (.not. ok) error stop "rounding: "//label//": "//message
        if (exact%kind() == NK_INT) then
            if (exact%int_value() == 0) then
                if (value /= 0.0_dp) error stop "rounding: "//label//": zero emitted as nonzero"
                return
            end if
        end if
        reference = symengine_evalf_text(exact, REFERENCE_DIGITS, ok, message)
        if (.not. ok) error stop "rounding: "//label//": "//message
        if (fsym_mpfr_ulp_error(c_string(reference), real(value, c_double), error) == 0_c_int) &
            error stop "rounding: "//label//": no finite ulp error"
        if (.not. (error < 0.5_c_double)) then
            write (*, "(a, es12.5, a)") "rounding: "//label//" is ", error, &
                " ulp from "//exact_text
            error stop 1
        end if
    end subroutine certify_rounding

    !> The binary64 value nearest to `exact_text`: the 80-digit MPFR value,
    !> converted by the correctly rounding decimal reader. Callers still
    !> certify the result, which does not rely on that reader.
    function nearest_double(exact_text) result(value)
        character(*), intent(in) :: exact_text
        real(dp) :: value
        type(arena_t), target :: arena
        type(expr_t) :: exact
        character(:), allocatable :: reference, message
        logical :: ok
        integer :: status

        call arena%init()
        exact = parse_expr_in(arena, exact_text, dialect(DIA_NATIVE), ok, message)
        if (.not. ok) error stop "rounding: "//exact_text//": "//message
        reference = symengine_evalf_text(exact, REFERENCE_DIGITS, ok, message)
        if (.not. ok) error stop "rounding: "//exact_text//": "//message
        read (reference, *, iostat=status) value
        if (status /= 0) error stop "rounding: cannot read "//reference
    end function nearest_double

    pure function c_string(text) result(c)
        character(*), intent(in) :: text
        character(kind=c_char, len=len(text) + 1) :: c

        c = text//c_null_char
    end function c_string

end module fortnum_codegen_rounding
