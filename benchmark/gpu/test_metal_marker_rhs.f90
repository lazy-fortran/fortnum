!> Metal float32 marker right-hand side against the float64 CPU reference for
!> N = 200000 markers. Inputs are float32 numbers, so both sides start from
!> the same values and the difference is float32 rounding, bounded with
!> gamma_m = m u / (1 - m u), u = 2^-24:
!>
!> f: one rounding per product j0 x, 8 tree levels per threadgroup of 256,
!>    m_seq = ceil(N/256/256) sequential additions per thread in the second
!>    pass, 8 tree levels, and two roundings for the scale 1/(N den), so
!>    |f_gpu - f| <= gamma_(19+m_seq) S/(N den) per component, S = sum |j0 x|,
!>    plus the float64 reference error gamma_N(2^-53) S/(N den). The bound is
!>    worst case and tighter than sqrt(N) u, as the sum is mostly a tree.
!> dx: c = (k v - om) j0 carries three roundings and c f + a x two more; one
!>    more covers the float64 reference:
!>    |dx_gpu - dx| <= gamma_6 (|k v| |x| + (|k v| + |k v - om|) j0 (|f| + df))
!>                     + |k v - om| j0 df per component, df the bound on f.
!> Exits with 77 (CTest skip) where no Metal device or layer is present.
program test_metal_marker_rhs
    use, intrinsic :: iso_c_binding, only: c_float, c_float_complex, c_sizeof
    use fortnum_kinds, only: dp
    use fortnum_metal, only: metal_context_t, metal_copy_out, metal_finalize, &
        metal_init, metal_synchronize
    use fortnum_metal_marker_rhs, only: group, marker_rhs_t, marker_rhs_cpu, &
        marker_rhs_create, marker_rhs_destroy, marker_rhs_launch, marker_rhs_set_x
    use fortnum_status, only: fortnum_status_t, FORTNUM_NOT_IMPLEMENTED, FORTNUM_OK
    implicit none

    integer, parameter :: n = 200000
    real(dp), parameter :: u = 2.0_dp**(-24), k = 0.75_dp, den = 1.25_dp
    type(metal_context_t) :: ctx
    type(marker_rhs_t) :: m
    type(fortnum_status_t) :: status
    real(c_float), allocatable :: v_sp(:), j0_sp(:), om_sp(:)
    complex(c_float_complex), allocatable :: x_sp(:), dx_sp(:)
    complex(c_float_complex) :: f_sp(1)
    real(dp), allocatable :: kv(:), bound(:)
    complex(dp), allocatable :: x(:), dx(:)
    complex(dp) :: f
    real(dp) :: s_re, s_im, df_re, df_im, err_re, err_im, worst
    integer :: p, m_seq

    call metal_init(ctx, status)
    if (status%code == FORTNUM_NOT_IMPLEMENTED) then
        print '(a)', "SKIP: "//trim(status%msg)
        stop 77
    end if
    call check(status)

    allocate (v_sp(n), j0_sp(n), om_sp(n), x_sp(n), dx_sp(n))
    do p = 1, n
        v_sp(p) = real(3.0_dp*sin(0.37_dp*p), c_float)
        j0_sp(p) = real(0.5_dp + 0.5_dp*cos(0.11_dp*p), c_float)
        om_sp(p) = real(0.8_dp*sin(0.023_dp*p + 1.0_dp), c_float)
        x_sp(p) = cmplx(cos(1.3_dp*p) + 0.2_dp, sin(0.7_dp*p), c_float_complex)
    end do

    call marker_rhs_create(ctx, real(k, c_float), den, v_sp, j0_sp, om_sp, m, status)
    call check(status)
    call marker_rhs_set_x(m, x_sp, status)
    call check(status)
    call marker_rhs_launch(ctx, m, status)
    call check(status)
    call metal_synchronize(ctx, status)
    call check(status)
    call metal_copy_out(m%f, f_sp, c_sizeof(f_sp), status)
    call check(status)
    call metal_copy_out(m%dx, dx_sp, n*c_sizeof(dx_sp(1)), status)
    call check(status)

    x = cmplx(x_sp, kind=dp)
    allocate (dx(n))
    call marker_rhs_cpu(k, den, real(v_sp, dp), real(j0_sp, dp), real(om_sp, dp), &
        x, dx, f)

    m_seq = ceiling(real(n, dp)/real(group, dp)**2)
    s_re = sum(real(j0_sp, dp)*abs(x%re))
    s_im = sum(real(j0_sp, dp)*abs(x%im))
    df_re = (gamma_n(19 + m_seq) + gamma_dp(n))*s_re/(n*den)
    df_im = (gamma_n(19 + m_seq) + gamma_dp(n))*s_im/(n*den)
    err_re = abs(real(f_sp(1), dp) - f%re)
    err_im = abs(aimag(f_sp(1)) - f%im)
    print '(a, 2es10.2, a, 2es10.2)', "f   error (re, im)", err_re, err_im, &
        "  bound", df_re, df_im
    if (err_re > df_re .or. err_im > df_im) error stop "f outside its float32 bound"

    kv = k*real(v_sp, dp)
    worst = 0.0_dp
    ! dx = -i z: dx%re carries z%im (x%im, f%im), dx%im carries z%re.
    bound = gamma_n(6)*(abs(kv)*abs(x%im) + (abs(kv) + abs(kv - om_sp))*j0_sp &
        *(abs(f%im) + df_im)) + abs(kv - om_sp)*j0_sp*df_im
    worst = max(worst, maxval(abs(real(dx_sp, dp) - dx%re)/bound))
    bound = gamma_n(6)*(abs(kv)*abs(x%re) + (abs(kv) + abs(kv - om_sp))*j0_sp &
        *(abs(f%re) + df_re)) + abs(kv - om_sp)*j0_sp*df_re
    worst = max(worst, maxval(abs(aimag(dx_sp) - dx%im)/bound))
    print '(a, es10.2, a, es10.2)', "dx  max error/bound", worst, &
        "  max relative error", maxval(abs(cmplx(dx_sp, kind=dp) - dx))/maxval(abs(dx))
    if (worst > 1.0_dp) error stop "dx outside its float32 bound"

    call marker_rhs_destroy(m)
    call metal_finalize(ctx)
    print '(a)', "PASS: Metal marker RHS within float32 rounding bounds"

contains

    pure real(dp) function gamma_n(steps)
        integer, intent(in) :: steps

        gamma_n = steps*u/(1.0_dp - steps*u)
    end function gamma_n

    pure real(dp) function gamma_dp(steps)
        integer, intent(in) :: steps

        gamma_dp = steps*epsilon(1.0_dp)/(2.0_dp - steps*epsilon(1.0_dp))
    end function gamma_dp

    subroutine check(status)
        type(fortnum_status_t), intent(in) :: status

        if (status%code /= FORTNUM_OK) then
            print '(a)', trim(status%msg)
            error stop "Metal call failed"
        end if
    end subroutine check

end program test_metal_marker_rhs
