!> ln|Gamma(x)| for real x through the C library's reentrant lgamma_r
!> (fortnum_special_lgamma.c). The intrinsic LOG_GAMMA calls lgamma, which
!> writes the global signgam, a data race in OpenMP threads.
module fortnum_special_lgamma
    use, intrinsic :: iso_c_binding, only: c_double
    use fortnum_kinds, only: dp
    implicit none
    private
    public :: log_gamma_r

    interface
        pure real(c_double) function c_lgamma(x) bind(C, name='fortnum_lgamma')
            import :: c_double
            real(c_double), value :: x
        end function c_lgamma
    end interface

contains

    elemental real(dp) function log_gamma_r(x)
        real(dp), intent(in) :: x
        log_gamma_r = c_lgamma(real(x, c_double))
    end function log_gamma_r

end module fortnum_special_lgamma
