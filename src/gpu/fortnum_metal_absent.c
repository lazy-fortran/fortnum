/* fortnum_metal symbols for builds without the Metal layer (fpm, non-Apple
 * hosts, FORTNUM_METAL=OFF). fortnum_metal_init reports status 1, so no
 * context, buffer or kernel can exist and the other entries are unreachable. */
#include <stddef.h>
#include <string.h>

int fortnum_metal_init(void **ctx, char *msg, size_t msglen)
{
    static const char text[] = "fortnum built without the Metal layer";
    size_t n = sizeof(text) - 1 < msglen ? sizeof(text) - 1 : msglen;
    *ctx = NULL;
    memset(msg, ' ', msglen);
    memcpy(msg, text, n);
    return 1;
}

void fortnum_metal_finalize(void *ctx) { (void)ctx; }

int fortnum_metal_synchronize(void *ctx, char *msg, size_t msglen)
{
    (void)ctx; (void)msg; (void)msglen;
    return 1;
}

int fortnum_metal_buffer_create(void *ctx, size_t nbytes, void **buffer, void **contents,
                                char *msg, size_t msglen)
{
    (void)ctx; (void)nbytes; (void)msg; (void)msglen;
    *buffer = NULL;
    *contents = NULL;
    return 1;
}

void fortnum_metal_buffer_free(void *buffer) { (void)buffer; }

int fortnum_metal_kernel_compile(void *ctx, const char *source, size_t source_len,
                                 const char *name, size_t name_len, void **kernel,
                                 char *msg, size_t msglen)
{
    (void)ctx; (void)source; (void)source_len; (void)name; (void)name_len;
    (void)msg; (void)msglen;
    *kernel = NULL;
    return 1;
}

void fortnum_metal_kernel_free(void *kernel) { (void)kernel; }

int fortnum_metal_launch_1d(void *ctx, void *kernel, size_t n_threads, size_t group_size,
                            void **buffers, int n_buffers, char *msg, size_t msglen)
{
    (void)ctx; (void)kernel; (void)n_threads; (void)group_size; (void)buffers;
    (void)n_buffers; (void)msg; (void)msglen;
    return 1;
}
