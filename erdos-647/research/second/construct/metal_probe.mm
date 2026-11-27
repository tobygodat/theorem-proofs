#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
int main() { @autoreleasepool {
 id<MTLDevice> d=MTLCreateSystemDefaultDevice(); if(!d) { puts("no Metal device"); return 2; }
 NSError *err=nil;
 NSString *src=@"#include <metal_stdlib>\nusing namespace metal;kernel void k(device ulong* b [[buffer(0)]],uint i [[thread_position_in_grid]]){b[i]=(b[i]<<33)+17;}";
 auto lib=[d newLibraryWithSource:src options:nil error:&err]; if(!lib) { NSLog(@"%@",err);return 3; }
 auto pipe=[d newComputePipelineStateWithFunction:[lib newFunctionWithName:@"k"] error:&err];
 auto buf=[d newBufferWithLength:8 options:MTLResourceStorageModeShared]; *((uint64_t*)buf.contents)=3;
 auto q=[d newCommandQueue]; auto cb=[q commandBuffer];auto e=[cb computeCommandEncoder];
 [e setComputePipelineState:pipe];[e setBuffer:buf offset:0 atIndex:0];[e dispatchThreads:MTLSizeMake(1,1,1) threadsPerThreadgroup:MTLSizeMake(1,1,1)];[e endEncoding];[cb commit];[cb waitUntilCompleted];
 printf("%s %llu threads=%lu reg=%llu\n",d.name.UTF8String,*((uint64_t*)buf.contents),(unsigned long)pipe.maxTotalThreadsPerThreadgroup,(unsigned long long)d.registryID);
 return *((uint64_t*)buf.contents)==25769803793ULL?0:4;
}}
