#include <metal_stdlib>
using namespace metal;
struct Prime { uint p, reciprocal, offset, mmod; };
struct Params { uint nrow, nfirst, nprime, capacity; uint forbidden[4]; uint nsmall, allowed; };
inline uint rem32(uint a, constant Prime& p) {
    uint r=a-mulhi(a,p.reciprocal)*p.p;
    return r>=p.p?r-p.p:r;
}
kernel void early(device const ulong* masks [[buffer(0)]],constant Prime* primes [[buffer(1)]],
                  device const uint* phase [[buffer(2)]],device const uint* lengths [[buffer(3)]],
                  constant Params& cfg [[buffer(4)]],device atomic_uint* counts [[buffer(5)]],
                  device uint2* output [[buffer(6)]],uint2 id [[thread_position_in_grid]]) {
    uint w=id.x,row=id.y;
    if(row>=cfg.nrow || (w<<6)>=lengths[row]) return;
    ulong bits=~0ul;
    uint base=row*cfg.nprime;
    for(uint i=0;i<cfg.nfirst && bits;i++) {
        constant Prime& p=primes[i];
        bits &= masks[p.offset+rem32(phase[base+i]+w,p)];
    }
    if((w+1)*64>lengths[row]) bits&=(1ul<<(lengths[row]&63))-1;
    while(bits) {
        uint bit=ctz(bits);bits&=bits-1;
        uint at=atomic_fetch_add_explicit(counts,1,memory_order_relaxed);
        if(at<cfg.capacity) output[at]=uint2(row,w*64+bit);
    }
}
kernel void exclude_collisions(constant Prime* ps [[buffer(0)]],device const uint* phase [[buffer(1)]],
                            constant Params& cfg [[buffer(2)]],device atomic_uint* counts [[buffer(3)]],
                            device const uint2* input [[buffer(4)]],device uint2* output [[buffer(5)]],
                            device const uint* gates [[buffer(6)]],uint id [[thread_position_in_grid]]) {
    if(id>=min(cfg.capacity,atomic_load_explicit(counts,memory_order_relaxed))) return;
    uint2 x=input[id];uint pi=x.x*cfg.nsmall;uint gi=x.x*12;
    uint hit1[4]={},hit2[4]={},failed[4]={};uint nfailed=0;
    for(uint i=0;i<cfg.nsmall;i++) {
        constant Prime& p=ps[i];
        uint r=rem32(phase[pi+i]+p.mmod*rem32(x.y,p),p);
        for(uint k=r;k<128;k+=p.p) {
            uint b=1u<<(k&31),j=k>>5;
            uint force=gates[gi+j] | (gates[gi+4+j]&hit1[j]) | (gates[gi+8+j]&hit2[j]);
            if((force & ~failed[j]) & b) {
                failed[j]|=b;
                if(++nfailed>cfg.allowed)return;
            }
            hit2[j]|=hit1[j]&b;
            hit1[j]|=b;
        }
    }
    uint at=atomic_fetch_add_explicit(counts+2,1,memory_order_relaxed);
    if(at<cfg.capacity)output[at]=x;
}
kernel void late(constant Prime* primes [[buffer(0)]],device const uint* phase [[buffer(1)]],
                 constant Params& cfg [[buffer(2)]],device atomic_uint* counts [[buffer(3)]],
                 device const uint2* input [[buffer(4)]],device uint2* output [[buffer(5)]],
                 uint id [[thread_position_in_grid]]) {
    if(id>=min(cfg.capacity,atomic_load_explicit(counts+2,memory_order_relaxed))) return;
    uint2 x=input[id]; uint base=x.x*cfg.nprime;
    for(uint i=cfg.nfirst;i<cfg.nprime;i++) {
        constant Prime& p=primes[i];
        uint r=rem32(phase[base+i]+p.mmod*rem32(x.y,p),p);
        if(r<=120 && ((cfg.forbidden[r>>5]>>(r&31))&1)) return;
    }
    uint at=atomic_fetch_add_explicit(counts+1,1,memory_order_relaxed);
    if(at<cfg.capacity) output[at]=x;
}
