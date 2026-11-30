#import <Foundation/Foundation.h>
#import <Metal/Metal.h>

typedef struct { int nx,ny,half; float dt2,courant2; } Grid;
static id<MTLDevice> device;
static id<MTLCommandQueue> queue;
static id<MTLComputePipelineState> pipeline;
static id<MTLBuffer> states[2],weights;
static int active;
static Grid grid;

int start_wave(const char *shader, int nx,int ny,int half,double dt,double dx,
               const float *initial,const float *beta) {
    @autoreleasepool {
        device=MTLCreateSystemDefaultDevice();
        if (!device) return 1;
        queue=[device newCommandQueue];
        NSError *err=nil;
        NSString *src=[NSString stringWithContentsOfFile:[NSString stringWithUTF8String:shader]
                                  encoding:NSUTF8StringEncoding error:&err];
        if (!src) { NSLog(@"%@",err); return 2; }
        MTLCompileOptions *opts=[MTLCompileOptions new];
        opts.fastMathEnabled=NO;
        id<MTLLibrary> lib=[device newLibraryWithSource:src options:opts error:&err];
        if (!lib) { NSLog(@"%@",err); return 3; }
        pipeline=[device newComputePipelineStateWithFunction:[lib newFunctionWithName:@"advance4"] error:&err];
        if (!pipeline) { NSLog(@"%@",err); return 4; }
        grid=(Grid){nx,ny,half,dt*dt,dt*dt/(dx*dx)};
        size_t n=(size_t)nx*ny;
        states[0]=[device newBufferWithBytes:initial length:n*4*sizeof(float) options:MTLResourceStorageModeShared];
        states[1]=[device newBufferWithLength:n*4*sizeof(float) options:MTLResourceStorageModeShared];
        weights=[device newBufferWithBytes:beta length:n*sizeof(float) options:MTLResourceStorageModeShared];
        active=0;
        return states[0] && states[1] && weights ? 0 : 5;
    }
}

int advance_wave(int count) {
    if (count%4) return -1;
    @autoreleasepool {
        id<MTLCommandBuffer> command=[queue commandBuffer];
        id<MTLComputeCommandEncoder> enc=[command computeCommandEncoder];
        [enc setComputePipelineState:pipeline];
        [enc setBuffer:weights offset:0 atIndex:2];
        [enc setBytes:&grid length:sizeof(grid) atIndex:3];
        MTLSize groups=MTLSizeMake((grid.nx+15)/16,(grid.ny+15)/16,1);
        for(int i=0;i<count;i+=4) {
            [enc setBuffer:states[active] offset:0 atIndex:0];
            [enc setBuffer:states[1-active] offset:0 atIndex:1];
            [enc dispatchThreadgroups:groups threadsPerThreadgroup:MTLSizeMake(16,16,1)];
            [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];
            active=1-active;
        }
        [enc endEncoding]; [command commit]; [command waitUntilCompleted];
        if (command.status==MTLCommandBufferStatusError) { NSLog(@"%@",command.error); return 1; }
        return 0;
    }
}

float *wave_buffer(void) { return states[active].contents; }
