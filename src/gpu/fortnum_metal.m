/* Apple Metal compute layer behind module fortnum_metal.
 *
 * Status codes: 0 success, 1 no Metal device, 2 error with a message.
 * Kernel launches are encoded into one serial compute encoder; dispatches in
 * it see the writes of earlier dispatches. fortnum_metal_synchronize commits
 * the encoded work and waits for it. Buffers use shared storage, so the host
 * reads and writes their contents directly after a synchronize. */
#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    void *device;
    void *queue;
    void *command_buffer;
    void *encoder;
} fortnum_metal_context;

static void set_message(char *msg, size_t msglen, const char *text)
{
    if (msglen == 0) return;
    size_t n = strlen(text);
    if (n > msglen) n = msglen;
    memset(msg, ' ', msglen);
    memcpy(msg, text, n);
}

int fortnum_metal_init(void **ctx, char *msg, size_t msglen)
{
    @autoreleasepool {
        *ctx = NULL;
        id<MTLDevice> device = MTLCreateSystemDefaultDevice();
        if (device == nil) {
            set_message(msg, msglen, "no Metal device");
            return 1;
        }
        id<MTLCommandQueue> queue = [device newCommandQueue];
        if (queue == nil) {
            set_message(msg, msglen, "Metal command queue creation failed");
            return 2;
        }
        fortnum_metal_context *c = calloc(1, sizeof(*c));
        c->device = (__bridge_retained void *)device;
        c->queue = (__bridge_retained void *)queue;
        *ctx = c;
        return 0;
    }
}

static int commit_and_wait(fortnum_metal_context *c, char *msg, size_t msglen)
{
    if (c->command_buffer == NULL) return 0;
    id<MTLComputeCommandEncoder> enc =
        (__bridge_transfer id<MTLComputeCommandEncoder>)c->encoder;
    id<MTLCommandBuffer> cmd = (__bridge_transfer id<MTLCommandBuffer>)c->command_buffer;
    c->encoder = NULL;
    c->command_buffer = NULL;
    [enc endEncoding];
    [cmd commit];
    [cmd waitUntilCompleted];
    if (cmd.status != MTLCommandBufferStatusCompleted) {
        NSString *text = cmd.error ? cmd.error.localizedDescription : @"command buffer failed";
        set_message(msg, msglen, text.UTF8String);
        return 2;
    }
    return 0;
}

int fortnum_metal_synchronize(void *ctx, char *msg, size_t msglen)
{
    @autoreleasepool {
        return commit_and_wait((fortnum_metal_context *)ctx, msg, msglen);
    }
}

void fortnum_metal_finalize(void *ctx)
{
    @autoreleasepool {
        fortnum_metal_context *c = ctx;
        if (c == NULL) return;
        char msg[1];
        commit_and_wait(c, msg, 0);
        CFRelease(c->queue);
        CFRelease(c->device);
        free(c);
    }
}

int fortnum_metal_buffer_create(void *ctx, size_t nbytes, void **buffer, void **contents,
                                char *msg, size_t msglen)
{
    @autoreleasepool {
        fortnum_metal_context *c = ctx;
        id<MTLDevice> device = (__bridge id<MTLDevice>)c->device;
        *buffer = NULL;
        *contents = NULL;
        id<MTLBuffer> b = [device newBufferWithLength:(nbytes > 0 ? nbytes : 1)
                                              options:MTLResourceStorageModeShared];
        if (b == nil) {
            set_message(msg, msglen, "Metal buffer allocation failed");
            return 2;
        }
        *contents = b.contents;
        *buffer = (__bridge_retained void *)b;
        return 0;
    }
}

void fortnum_metal_buffer_free(void *buffer)
{
    @autoreleasepool {
        if (buffer != NULL) CFRelease(buffer);
    }
}

int fortnum_metal_kernel_compile(void *ctx, const char *source, size_t source_len,
                                 const char *name, size_t name_len, void **kernel,
                                 char *msg, size_t msglen)
{
    @autoreleasepool {
        fortnum_metal_context *c = ctx;
        id<MTLDevice> device = (__bridge id<MTLDevice>)c->device;
        *kernel = NULL;
        NSString *src = [[NSString alloc] initWithBytes:source length:source_len
                                               encoding:NSUTF8StringEncoding];
        NSString *fname = [[NSString alloc] initWithBytes:name length:name_len
                                                 encoding:NSUTF8StringEncoding];
        MTLCompileOptions *options = [MTLCompileOptions new];
        /* IEEE semantics: no reassociation, no reciprocal approximations, no
         * flushing of finite results; error bounds of the callers rely on it. */
        if (@available(macOS 15.0, *)) {
            options.mathMode = MTLMathModeSafe;
        } else {
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wdeprecated-declarations"
            options.fastMathEnabled = NO;
#pragma clang diagnostic pop
        }
        NSError *error = nil;
        id<MTLLibrary> library = [device newLibraryWithSource:src options:options
                                                        error:&error];
        if (library == nil) {
            set_message(msg, msglen, error.localizedDescription.UTF8String);
            return 2;
        }
        id<MTLFunction> function = [library newFunctionWithName:fname];
        if (function == nil) {
            set_message(msg, msglen, "kernel function not found in the Metal library");
            return 2;
        }
        id<MTLComputePipelineState> pipeline =
            [device newComputePipelineStateWithFunction:function error:&error];
        if (pipeline == nil) {
            set_message(msg, msglen, error.localizedDescription.UTF8String);
            return 2;
        }
        *kernel = (__bridge_retained void *)pipeline;
        return 0;
    }
}

void fortnum_metal_kernel_free(void *kernel)
{
    @autoreleasepool {
        if (kernel != NULL) CFRelease(kernel);
    }
}

int fortnum_metal_launch_1d(void *ctx, void *kernel, size_t n_threads, size_t group_size,
                            void **buffers, int n_buffers, char *msg, size_t msglen)
{
    @autoreleasepool {
        fortnum_metal_context *c = ctx;
        id<MTLComputePipelineState> pipeline = (__bridge id<MTLComputePipelineState>)kernel;
        if (group_size == 0 || group_size > pipeline.maxTotalThreadsPerThreadgroup) {
            set_message(msg, msglen, "threadgroup size exceeds the kernel limit");
            return 2;
        }
        if (c->command_buffer == NULL) {
            id<MTLCommandQueue> queue = (__bridge id<MTLCommandQueue>)c->queue;
            id<MTLCommandBuffer> cmd = [queue commandBuffer];
            id<MTLComputeCommandEncoder> enc =
                [cmd computeCommandEncoderWithDispatchType:MTLDispatchTypeSerial];
            c->command_buffer = (__bridge_retained void *)cmd;
            c->encoder = (__bridge_retained void *)enc;
        }
        id<MTLComputeCommandEncoder> enc = (__bridge id<MTLComputeCommandEncoder>)c->encoder;
        [enc setComputePipelineState:pipeline];
        for (int i = 0; i < n_buffers; ++i) {
            [enc setBuffer:(__bridge id<MTLBuffer>)buffers[i] offset:0 atIndex:i];
        }
        size_t groups = (n_threads + group_size - 1) / group_size;
        [enc dispatchThreadgroups:MTLSizeMake(groups, 1, 1)
            threadsPerThreadgroup:MTLSizeMake(group_size, 1, 1)];
        return 0;
    }
}
