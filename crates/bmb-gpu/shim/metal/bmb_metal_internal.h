#ifndef BMB_METAL_INTERNAL_H
#define BMB_METAL_INTERNAL_H

#import <Foundation/Foundation.h>
#import <Metal/Metal.h>

#ifdef __cplusplus
extern "C" {
#endif

enum {
    NM_OK = 0,
    NM_UNSUPPORTED = 1000,
    NM_NO_DEVICE = 1001,
    NM_LIBRARY = 1002,
    NM_PIPELINE = 1003,
    NM_WRAP = 1004,
    NM_ALLOC = 1005,
    NM_COMMAND = 1006,
    NM_INVALID = 1007,
};

typedef struct {
    id<MTLDevice> device;
    id<MTLLibrary> library;
    id<MTLCommandQueue> queue;
    int status;
} nm_context;

nm_context* nm_get(void);
id<MTLComputePipelineState> nm_pipeline(nm_context* ctx, NSString* name, int* status);
id<MTLBuffer> nm_bind(nm_context* ctx, const void* p, size_t n, NSUInteger* offset);

#ifdef __cplusplus
}
#endif

#endif
