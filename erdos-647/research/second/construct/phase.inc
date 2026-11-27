struct Coefficient { uint32_t radix, factor; };
id<MTLBuffer> coefficients(id<MTLDevice> gpu,const vector<Prime>& sieve,const vector<uint32_t>& factors) {
    vector<Coefficient> data;
    for(size_t i=0;i<sieve.size();i++)
        data.push_back({uint32_t((uint64_t(1)<<32)%sieve[i].p),factors.empty()?1:factors[i]});
    return [gpu newBufferWithBytes:data.data() length:data.size()*sizeof(Coefficient) options:MTLResourceStorageModeShared];
}
void encodePhases(id<MTLComputePipelineState> pipe,id<MTLCommandBuffer> cb,id<MTLBuffer> starts,id<MTLBuffer> ps,
                  id<MTLBuffer> factors,id<MTLBuffer> destination,uint32_t nprime,uint32_t nrow) {
    uint32_t dims[]={nprime,nrow};
    auto enc=[cb computeCommandEncoder];[enc setComputePipelineState:pipe];
    [enc setBuffer:starts offset:0 atIndex:0];[enc setBuffer:ps offset:0 atIndex:1];[enc setBuffer:factors offset:0 atIndex:2];
    [enc setBuffer:destination offset:0 atIndex:3];[enc setBytes:dims length:sizeof(dims) atIndex:4];
    [enc dispatchThreads:MTLSizeMake(nprime,nrow,1) threadsPerThreadgroup:MTLSizeMake(128,1,1)];[enc endEncoding];
}
