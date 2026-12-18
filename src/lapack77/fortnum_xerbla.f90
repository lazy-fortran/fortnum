! Default error handler of the standard-name BLAS and LAPACK, as in reference
! LAPACK. It is a separate object so that a program's own XERBLA, linked
! ahead of the library, replaces it.
subroutine xerbla(srname, info)
    character(*), intent(in) :: srname
    integer, intent(in) :: info
    character(len=16) :: number
    write (number, '(i0)') info
    error stop ' ** On entry to '//trim(srname)//' parameter number '//trim(number)// &
        ' had an illegal value'
end subroutine xerbla
