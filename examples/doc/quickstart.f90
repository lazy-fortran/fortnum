program quickstart
    use fortnum_kinds, only: dp
    use fortnum_special, only: dawson, dawson_jvp
    implicit none

    real(dp) :: tangent(1)

    call dawson_jvp([0.5_dp], [1.0_dp], tangent)
    print '(a, f18.15)', "F(0.5)  = ", dawson(0.5_dp)
    print '(a, f18.15)', "F'(0.5) = ", tangent(1)
end program quickstart
