!> Delta-f marker right-hand side of a linear electrostatic slab model, on
!> Metal (float32) and on the CPU (float64, OpenMP):
!>
!>     f     = sum_q j0_q x_q / (N den)
!>     dx_p  = -i k v_p x_p - i (k v_p - om_p) j0_p f
!>
!> for N markers with complex weights x, velocities v, gyroaverage factors j0
!> and drive frequencies om. The device sum is two-pass: threadgroups of
!> `group` threads form tree partial sums, then one threadgroup adds them.
module fortnum_metal_marker_rhs
    use, intrinsic :: iso_c_binding, only: c_float, c_float_complex, c_int32_t, &
        c_f_pointer, c_sizeof
    use, intrinsic :: iso_fortran_env, only: int64
    use fortnum_kinds, only: dp
    use fortnum_metal, only: metal_buffer_t, metal_context_t, metal_kernel_t, &
        metal_buffer_contents, metal_buffer_create, metal_buffer_free, &
        metal_copy_in, metal_kernel_compile, metal_kernel_free, metal_launch_1d
    use fortnum_status, only: fortnum_status_t, FORTNUM_OK
    implicit none
    private

    !> Threadgroup size; the kernels size their threadgroup arrays with it.
    integer, parameter, public :: group = 256

    character(*), parameter :: nl = new_line("a")
    character(*), parameter :: msl = &
        "#include <metal_stdlib>" // nl // &
        "using namespace metal;" // nl // &
        "struct params { uint n; uint n_partial; float k; float inv_nden; };" // nl // &
        "constant uint G = 256;" // nl // &
        "kernel void partial_sums(device const float2 *x [[buffer(0)]]," // nl // &
        "    device const float *j0 [[buffer(1)]]," // nl // &
        "    device const params &p [[buffer(2)]]," // nl // &
        "    device float2 *partial [[buffer(3)]]," // nl // &
        "    uint gid [[thread_position_in_grid]]," // nl // &
        "    uint lid [[thread_position_in_threadgroup]]," // nl // &
        "    uint tg [[threadgroup_position_in_grid]]) {" // nl // &
        "    threadgroup float2 s[G];" // nl // &
        "    s[lid] = gid < p.n ? j0[gid] * x[gid] : float2(0.0f);" // nl // &
        "    for (uint h = G / 2; h > 0; h /= 2) {" // nl // &
        "        threadgroup_barrier(mem_flags::mem_threadgroup);" // nl // &
        "        if (lid < h) s[lid] += s[lid + h];" // nl // &
        "    }" // nl // &
        "    if (lid == 0) partial[tg] = s[0];" // nl // &
        "}" // nl // &
        "kernel void field(device const float2 *partial [[buffer(0)]]," // nl // &
        "    device const params &p [[buffer(1)]]," // nl // &
        "    device float2 *f [[buffer(2)]]," // nl // &
        "    uint lid [[thread_position_in_threadgroup]]) {" // nl // &
        "    threadgroup float2 s[G];" // nl // &
        "    float2 acc = float2(0.0f);" // nl // &
        "    for (uint i = lid; i < p.n_partial; i += G) acc += partial[i];" // nl // &
        "    s[lid] = acc;" // nl // &
        "    for (uint h = G / 2; h > 0; h /= 2) {" // nl // &
        "        threadgroup_barrier(mem_flags::mem_threadgroup);" // nl // &
        "        if (lid < h) s[lid] += s[lid + h];" // nl // &
        "    }" // nl // &
        "    if (lid == 0) f[0] = s[0] * p.inv_nden;" // nl // &
        "}" // nl // &
        "kernel void rhs(device const float2 *x [[buffer(0)]]," // nl // &
        "    device const float *v [[buffer(1)]]," // nl // &
        "    device const float *j0 [[buffer(2)]]," // nl // &
        "    device const float *om [[buffer(3)]]," // nl // &
        "    device const params &p [[buffer(4)]]," // nl // &
        "    device const float2 *f [[buffer(5)]]," // nl // &
        "    device float2 *dx [[buffer(6)]]," // nl // &
        "    uint gid [[thread_position_in_grid]]) {" // nl // &
        "    if (gid >= p.n) return;" // nl // &
        "    float a = p.k * v[gid];" // nl // &
        "    float c = (a - om[gid]) * j0[gid];" // nl // &
        "    float2 z = a * x[gid] + c * f[0];" // nl // &
        "    dx[gid] = float2(z.y, -z.x);" // nl // &
        "}" // nl

    type, bind(c) :: params_t
        integer(c_int32_t) :: n, n_partial
        real(c_float) :: k, inv_nden
    end type params_t

    !> Kernels and resident buffers for N markers.
    type, public :: marker_rhs_t
        integer(int64) :: n = 0
        type(metal_kernel_t) :: partial_sums, field, rhs
        type(metal_buffer_t) :: x, v, j0, om, params, partial, f, dx
    end type marker_rhs_t

    public :: marker_rhs_create, marker_rhs_set_x, marker_rhs_launch
    public :: marker_rhs_destroy, marker_rhs_cpu

contains

    !> Compiles the kernels and uploads the marker data.
    subroutine marker_rhs_create(ctx, k, den, v, j0, om, m, status)
        type(metal_context_t), intent(in) :: ctx
        real(c_float), intent(in) :: k, v(:), j0(:), om(:)
        real(dp), intent(in) :: den
        type(marker_rhs_t), intent(out) :: m
        type(fortnum_status_t), intent(out) :: status
        integer(int64) :: n, n_partial, real_bytes, complex_bytes
        type(params_t), pointer :: p

        n = size(v, kind=int64)
        n_partial = (n + group - 1)/group
        real_bytes = n*c_sizeof(0.0_c_float)
        complex_bytes = n*c_sizeof((0.0_c_float, 0.0_c_float))
        m%n = n
        call metal_kernel_compile(ctx, msl, "partial_sums", m%partial_sums, status)
        if (status%code /= FORTNUM_OK) return
        call metal_kernel_compile(ctx, msl, "field", m%field, status)
        if (status%code /= FORTNUM_OK) return
        call metal_kernel_compile(ctx, msl, "rhs", m%rhs, status)
        if (status%code /= FORTNUM_OK) return
        call metal_buffer_create(ctx, complex_bytes, m%x, status)
        if (status%code /= FORTNUM_OK) return
        call metal_buffer_create(ctx, complex_bytes, m%dx, status)
        if (status%code /= FORTNUM_OK) return
        call metal_buffer_create(ctx, real_bytes, m%v, status)
        if (status%code /= FORTNUM_OK) return
        call metal_buffer_create(ctx, real_bytes, m%j0, status)
        if (status%code /= FORTNUM_OK) return
        call metal_buffer_create(ctx, real_bytes, m%om, status)
        if (status%code /= FORTNUM_OK) return
        call metal_buffer_create(ctx, n_partial*c_sizeof((0.0_c_float, 0.0_c_float)), &
            m%partial, status)
        if (status%code /= FORTNUM_OK) return
        call metal_buffer_create(ctx, c_sizeof((0.0_c_float, 0.0_c_float)), m%f, status)
        if (status%code /= FORTNUM_OK) return
        call metal_buffer_create(ctx, c_sizeof(params_t(0, 0, 0.0, 0.0)), m%params, &
            status)
        if (status%code /= FORTNUM_OK) return
        call metal_copy_in(m%v, v, real_bytes, status)
        if (status%code /= FORTNUM_OK) return
        call metal_copy_in(m%j0, j0, real_bytes, status)
        if (status%code /= FORTNUM_OK) return
        call metal_copy_in(m%om, om, real_bytes, status)
        if (status%code /= FORTNUM_OK) return
        call c_f_pointer(metal_buffer_contents(m%params), p)
        p = params_t(int(n, c_int32_t), int(n_partial, c_int32_t), k, &
            real(1.0_dp/(real(n, dp)*den), c_float))
    end subroutine marker_rhs_create

    !> Uploads the marker weights x.
    subroutine marker_rhs_set_x(m, x, status)
        type(marker_rhs_t), intent(in) :: m
        complex(c_float_complex), intent(in) :: x(:)
        type(fortnum_status_t), intent(out) :: status

        call metal_copy_in(m%x, x, size(x, kind=int64)*c_sizeof(x(1)), status)
    end subroutine marker_rhs_set_x

    !> Records f and dx(x) as three launches; results after metal_synchronize.
    subroutine marker_rhs_launch(ctx, m, status)
        type(metal_context_t), intent(in) :: ctx
        type(marker_rhs_t), intent(in) :: m
        type(fortnum_status_t), intent(out) :: status

        call metal_launch_1d(ctx, m%partial_sums, m%n, group, &
            [m%x, m%j0, m%params, m%partial], status)
        if (status%code /= FORTNUM_OK) return
        call metal_launch_1d(ctx, m%field, int(group, int64), group, &
            [m%partial, m%params, m%f], status)
        if (status%code /= FORTNUM_OK) return
        call metal_launch_1d(ctx, m%rhs, m%n, group, &
            [m%x, m%v, m%j0, m%om, m%params, m%f, m%dx], status)
    end subroutine marker_rhs_launch

    subroutine marker_rhs_destroy(m)
        type(marker_rhs_t), intent(inout) :: m

        call metal_kernel_free(m%partial_sums)
        call metal_kernel_free(m%field)
        call metal_kernel_free(m%rhs)
        call metal_buffer_free(m%x)
        call metal_buffer_free(m%v)
        call metal_buffer_free(m%j0)
        call metal_buffer_free(m%om)
        call metal_buffer_free(m%params)
        call metal_buffer_free(m%partial)
        call metal_buffer_free(m%f)
        call metal_buffer_free(m%dx)
    end subroutine marker_rhs_destroy

    !> Float64 host reference of f and dx.
    subroutine marker_rhs_cpu(k, den, v, j0, om, x, dx, f)
        real(dp), intent(in) :: k, den, v(:), j0(:), om(:)
        complex(dp), intent(in) :: x(:)
        complex(dp), intent(out) :: dx(:), f
        complex(dp), parameter :: i_unit = (0.0_dp, 1.0_dp)
        integer :: p

        f = (0.0_dp, 0.0_dp)
        !$omp parallel do reduction(+:f)
        do p = 1, size(x)
            f = f + j0(p)*x(p)
        end do
        !$omp end parallel do
        f = f/(size(x)*den)
        !$omp parallel do
        do p = 1, size(x)
            dx(p) = -i_unit*(k*v(p)*x(p) + (k*v(p) - om(p))*j0(p)*f)
        end do
        !$omp end parallel do
    end subroutine marker_rhs_cpu

end module fortnum_metal_marker_rhs
