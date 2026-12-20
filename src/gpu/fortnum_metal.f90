!> Apple Metal compute layer: a device context, shared-storage buffers,
!> kernels compiled at run time from Metal Shading Language (MSL) source, and
!> one-dimensional launches with buffer arguments.
!>
!> Apple GPUs have no float64 arithmetic in compute kernels: MSL has no
!> `double` type there. Device kernels compute in float32, which matches
!> `real(c_float)` and `complex(c_float_complex)` on the host. Callers that
!> compare with a float64 host computation budget the float32 rounding error
!> of their kernel. Kernels compile in Metal's safe math mode (IEEE rounding,
!> no reassociation, no approximate division), so such budgets hold.
!>
!> Launches are recorded in order and run by `metal_synchronize`, which waits
!> for them. A launch sees the buffer writes of every earlier launch. Buffer
!> storage is shared with the host: `metal_buffer_contents` maps it with
!> `c_f_pointer`, and the host reads results after `metal_synchronize`.
!>
!> Builds without the Metal layer (fpm, non-Apple hosts, CMake option
!> `FORTNUM_METAL=OFF`) return `FORTNUM_NOT_IMPLEMENTED` from `metal_init`.
module fortnum_metal
    use, intrinsic :: iso_c_binding, only: c_associated, c_char, c_f_pointer, &
        c_int, c_int8_t, c_null_ptr, c_ptr, c_size_t
    use, intrinsic :: iso_fortran_env, only: int64
    use fortnum_status, only: fortnum_status_t, status_set, FORTNUM_OK, &
        FORTNUM_DOMAIN_ERROR, FORTNUM_NOT_IMPLEMENTED
    implicit none
    private

    !> Device, command queue and the launches not yet synchronized.
    type, public :: metal_context_t
        private
        type(c_ptr) :: handle = c_null_ptr
    end type metal_context_t

    !> Device buffer in shared storage.
    type, public :: metal_buffer_t
        private
        type(c_ptr) :: handle = c_null_ptr
        type(c_ptr) :: contents = c_null_ptr
        integer(int64) :: nbytes = 0
    end type metal_buffer_t

    !> Compiled compute pipeline of one kernel function.
    type, public :: metal_kernel_t
        private
        type(c_ptr) :: handle = c_null_ptr
    end type metal_kernel_t

    public :: metal_init, metal_finalize, metal_synchronize
    public :: metal_buffer_create, metal_buffer_free, metal_buffer_contents
    public :: metal_copy_in, metal_copy_out
    public :: metal_kernel_compile, metal_kernel_free, metal_launch_1d

    interface
        integer(c_int) function c_init(ctx, msg, msglen) &
                bind(c, name="fortnum_metal_init")
            import :: c_ptr, c_char, c_int, c_size_t
            type(c_ptr), intent(out) :: ctx
            character(kind=c_char), intent(inout) :: msg(*)
            integer(c_size_t), value :: msglen
        end function c_init

        subroutine c_finalize(ctx) bind(c, name="fortnum_metal_finalize")
            import :: c_ptr
            type(c_ptr), value :: ctx
        end subroutine c_finalize

        integer(c_int) function c_synchronize(ctx, msg, msglen) &
                bind(c, name="fortnum_metal_synchronize")
            import :: c_ptr, c_char, c_int, c_size_t
            type(c_ptr), value :: ctx
            character(kind=c_char), intent(inout) :: msg(*)
            integer(c_size_t), value :: msglen
        end function c_synchronize

        integer(c_int) function c_buffer_create(ctx, nbytes, buffer, contents, msg, &
                msglen) bind(c, name="fortnum_metal_buffer_create")
            import :: c_ptr, c_char, c_int, c_size_t
            type(c_ptr), value :: ctx
            integer(c_size_t), value :: nbytes
            type(c_ptr), intent(out) :: buffer, contents
            character(kind=c_char), intent(inout) :: msg(*)
            integer(c_size_t), value :: msglen
        end function c_buffer_create

        subroutine c_buffer_free(buffer) bind(c, name="fortnum_metal_buffer_free")
            import :: c_ptr
            type(c_ptr), value :: buffer
        end subroutine c_buffer_free

        integer(c_int) function c_kernel_compile(ctx, source, source_len, name, &
                name_len, kernel, msg, msglen) bind(c, name="fortnum_metal_kernel_compile")
            import :: c_ptr, c_char, c_int, c_size_t
            type(c_ptr), value :: ctx
            character(kind=c_char), intent(in) :: source(*), name(*)
            integer(c_size_t), value :: source_len, name_len
            type(c_ptr), intent(out) :: kernel
            character(kind=c_char), intent(inout) :: msg(*)
            integer(c_size_t), value :: msglen
        end function c_kernel_compile

        subroutine c_kernel_free(kernel) bind(c, name="fortnum_metal_kernel_free")
            import :: c_ptr
            type(c_ptr), value :: kernel
        end subroutine c_kernel_free

        integer(c_int) function c_launch_1d(ctx, kernel, n_threads, group_size, &
                buffers, n_buffers, msg, msglen) bind(c, name="fortnum_metal_launch_1d")
            import :: c_ptr, c_char, c_int, c_size_t
            type(c_ptr), value :: ctx, kernel
            integer(c_size_t), value :: n_threads, group_size
            type(c_ptr), intent(in) :: buffers(*)
            integer(c_int), value :: n_buffers
            character(kind=c_char), intent(inout) :: msg(*)
            integer(c_size_t), value :: msglen
        end function c_launch_1d

        subroutine c_memcpy(dst, src, nbytes) bind(c, name="memcpy")
            import :: c_size_t
            type(*), intent(inout) :: dst(*)
            type(*), intent(in) :: src(*)
            integer(c_size_t), value :: nbytes
        end subroutine c_memcpy
    end interface

contains

    !> Opens the default Metal device and a command queue.
    subroutine metal_init(ctx, status)
        type(metal_context_t), intent(out) :: ctx
        type(fortnum_status_t), intent(out) :: status

        call to_status(c_init(ctx%handle, status%msg, msg_len(status)), status)
    end subroutine metal_init

    !> Waits for pending launches and releases the device context.
    subroutine metal_finalize(ctx)
        type(metal_context_t), intent(inout) :: ctx

        if (c_associated(ctx%handle)) call c_finalize(ctx%handle)
        ctx%handle = c_null_ptr
    end subroutine metal_finalize

    !> Runs all launches recorded since the last synchronization and waits.
    subroutine metal_synchronize(ctx, status)
        type(metal_context_t), intent(in) :: ctx
        type(fortnum_status_t), intent(out) :: status

        if (.not. context_ok(ctx, status)) return
        call to_status(c_synchronize(ctx%handle, status%msg, msg_len(status)), status)
    end subroutine metal_synchronize

    !> Allocates `nbytes` of device memory in shared storage.
    subroutine metal_buffer_create(ctx, nbytes, buffer, status)
        type(metal_context_t), intent(in) :: ctx
        integer(int64), intent(in) :: nbytes
        type(metal_buffer_t), intent(out) :: buffer
        type(fortnum_status_t), intent(out) :: status

        if (.not. context_ok(ctx, status)) return
        if (nbytes < 0) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, "negative buffer size")
            return
        end if
        call to_status(c_buffer_create(ctx%handle, int(nbytes, c_size_t), &
            buffer%handle, buffer%contents, status%msg, msg_len(status)), status)
        if (status%code == FORTNUM_OK) buffer%nbytes = nbytes
    end subroutine metal_buffer_create

    !> Releases a buffer. Launches already recorded keep it alive until they run.
    subroutine metal_buffer_free(buffer)
        type(metal_buffer_t), intent(inout) :: buffer

        if (c_associated(buffer%handle)) call c_buffer_free(buffer%handle)
        buffer = metal_buffer_t()
    end subroutine metal_buffer_free

    !> Host address of the buffer storage, for `c_f_pointer`.
    function metal_buffer_contents(buffer) result(contents)
        type(metal_buffer_t), intent(in) :: buffer
        type(c_ptr) :: contents

        contents = buffer%contents
    end function metal_buffer_contents

    !> Copies the first `nbytes` bytes of `src` to the start of the buffer.
    subroutine metal_copy_in(buffer, src, nbytes, status)
        type(metal_buffer_t), intent(in) :: buffer
        type(*), intent(in) :: src(*)
        integer(int64), intent(in) :: nbytes
        type(fortnum_status_t), intent(out) :: status
        integer(c_int8_t), pointer, contiguous :: bytes(:)

        if (.not. copy_size_ok(buffer, nbytes, status)) return
        if (nbytes == 0) return
        call c_f_pointer(buffer%contents, bytes, [nbytes])
        call c_memcpy(bytes, src, int(nbytes, c_size_t))
    end subroutine metal_copy_in

    !> Copies the first `nbytes` bytes of the buffer to `dst`.
    subroutine metal_copy_out(buffer, dst, nbytes, status)
        type(metal_buffer_t), intent(in) :: buffer
        type(*), intent(inout) :: dst(*)
        integer(int64), intent(in) :: nbytes
        type(fortnum_status_t), intent(out) :: status
        integer(c_int8_t), pointer, contiguous :: bytes(:)

        if (.not. copy_size_ok(buffer, nbytes, status)) return
        if (nbytes == 0) return
        call c_f_pointer(buffer%contents, bytes, [nbytes])
        call c_memcpy(dst, bytes, int(nbytes, c_size_t))
    end subroutine metal_copy_out

    !> Compiles the kernel function `name` from MSL `source`.
    subroutine metal_kernel_compile(ctx, source, name, kernel, status)
        type(metal_context_t), intent(in) :: ctx
        character(*), intent(in) :: source, name
        type(metal_kernel_t), intent(out) :: kernel
        type(fortnum_status_t), intent(out) :: status

        if (.not. context_ok(ctx, status)) return
        call to_status(c_kernel_compile(ctx%handle, source, len(source, c_size_t), &
            name, len(name, c_size_t), kernel%handle, status%msg, msg_len(status)), &
            status)
    end subroutine metal_kernel_compile

    !> Releases a compiled kernel.
    subroutine metal_kernel_free(kernel)
        type(metal_kernel_t), intent(inout) :: kernel

        if (c_associated(kernel%handle)) call c_kernel_free(kernel%handle)
        kernel%handle = c_null_ptr
    end subroutine metal_kernel_free

    !> Records a launch of ceiling(n_threads/group_size) threadgroups of
    !> `group_size` threads. `buffers(i)` binds to `[[buffer(i-1)]]`. The last
    !> threadgroup may extend past `n_threads`, so kernels guard their index.
    subroutine metal_launch_1d(ctx, kernel, n_threads, group_size, buffers, status)
        type(metal_context_t), intent(in) :: ctx
        type(metal_kernel_t), intent(in) :: kernel
        integer(int64), intent(in) :: n_threads
        integer, intent(in) :: group_size
        type(metal_buffer_t), intent(in) :: buffers(:)
        type(fortnum_status_t), intent(out) :: status
        type(c_ptr) :: handles(size(buffers))
        integer :: i

        if (.not. context_ok(ctx, status)) return
        if (.not. c_associated(kernel%handle)) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, "kernel not compiled")
            return
        end if
        if (n_threads < 1 .or. group_size < 1) then
            call status_set(status, FORTNUM_DOMAIN_ERROR, &
                "launch needs at least one thread and a positive group size")
            return
        end if
        do i = 1, size(buffers)
            handles(i) = buffers(i)%handle
        end do
        call to_status(c_launch_1d(ctx%handle, kernel%handle, &
            int(n_threads, c_size_t), int(group_size, c_size_t), handles, &
            int(size(buffers), c_int), status%msg, msg_len(status)), status)
    end subroutine metal_launch_1d

    logical function context_ok(ctx, status) result(ok)
        type(metal_context_t), intent(in) :: ctx
        type(fortnum_status_t), intent(out) :: status

        ok = c_associated(ctx%handle)
        if (.not. ok) call status_set(status, FORTNUM_NOT_IMPLEMENTED, &
            "Metal context not initialized")
    end function context_ok

    logical function copy_size_ok(buffer, nbytes, status) result(ok)
        type(metal_buffer_t), intent(in) :: buffer
        integer(int64), intent(in) :: nbytes
        type(fortnum_status_t), intent(out) :: status

        ok = nbytes >= 0 .and. nbytes <= buffer%nbytes
        if (.not. ok) call status_set(status, FORTNUM_DOMAIN_ERROR, &
            "copy size outside the buffer")
    end function copy_size_ok

    integer(c_size_t) function msg_len(status)
        type(fortnum_status_t), intent(in) :: status

        msg_len = len(status%msg, c_size_t)
    end function msg_len

    subroutine to_status(code, status)
        integer(c_int), intent(in) :: code
        type(fortnum_status_t), intent(inout) :: status

        select case (code)
        case (0)
            status%code = FORTNUM_OK
            status%msg = ""
        case (1)
            status%code = FORTNUM_NOT_IMPLEMENTED
        case default
            status%code = FORTNUM_DOMAIN_ERROR
        end select
    end subroutine to_status

end module fortnum_metal
