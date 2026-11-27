#include <metal_stdlib>
using namespace metal;
struct Factor { uint p,reciprocal,mask_base,radix; };
struct Limits { uint rows,early,total,capacity; uint mandatory[4]; };
struct Progression { uint4 first,step; uint count,zero_limit; uint padding[2]; };
inline uint reduce32(uint a,constant Factor &f) {
    uint r=a-mulhi(a,f.reciprocal)*f.p;
    return r>=f.p?r-f.p:r;
}
inline uint reduce128(uint4 v,constant Factor &f) {
    uint r=reduce32(v.w,f);
    r=reduce32(r*f.radix+reduce32(v.z,f),f);
    r=reduce32(r*f.radix+reduce32(v.y,f),f);
    return reduce32(r*f.radix+reduce32(v.x,f),f);
}
kernel void phases(device const Progression *rows [[buffer(0)]],constant Factor *factors [[buffer(1)]],
                   device uint2 *out [[buffer(2)]],constant Limits &c [[buffer(3)]],
                   uint2 id [[thread_position_in_grid]]) {
    if(id.y>=c.rows || id.x>=c.total)return;
    constant Factor &f=factors[id.x];
    out[id.y*c.total+id.x]=uint2(reduce128(rows[id.y].first,f),reduce128(rows[id.y].step,f));
}
kernel void early(device const ulong *masks [[buffer(0)]],constant Factor *fs [[buffer(1)]],
                  device const uint2 *phase [[buffer(2)]],device const Progression *rows [[buffer(3)]],
                  constant Limits &c [[buffer(4)]],device atomic_uint *counters [[buffer(5)]],
                  device uint2 *output [[buffer(6)]],uint2 id [[thread_position_in_grid]]) {
    uint word=id.x,row=id.y;
    if(row>=c.rows || (word<<6)>=rows[row].count)return;
    ulong bits=~0ul;
    for(uint i=0;i<c.early && bits;i++) {
        constant Factor &f=fs[i];
        uint2 ph=phase[row*c.total+i];
        if(ph.y==0)continue;
        uint at=reduce32(ph.x+ph.y*reduce32(word<<6,f),f);
        uint plane=(f.p<=rows[row].zero_limit)?f.p:0;
        bits &= masks[f.mask_base+(plane+ph.y)*f.p+at];
    }
    if((word+1)*64>rows[row].count)bits&=(1ul<<(rows[row].count&63))-1;
    while(bits) {
        uint b=ctz(bits);bits&=bits-1;
        uint j=atomic_fetch_add_explicit(counters,1,memory_order_relaxed);
        if(j<c.capacity)output[j]=uint2(row,word*64+b);
    }
}
kernel void late(constant Factor *fs [[buffer(0)]],device const uint2 *phase [[buffer(1)]],
                 constant Limits &c [[buffer(2)]],device atomic_uint *counts [[buffer(3)]],
                 device const uint2 *input [[buffer(4)]],device uint2 *out [[buffer(5)]],
                 uint id [[thread_position_in_grid]]) {
    if(id>=min(c.capacity,atomic_load_explicit(counts,memory_order_relaxed)))return;
    uint2 x=input[id];uint base=c.total*x.x;
    for(uint i=c.early;i<c.total;i++) {
        constant Factor &f=fs[i];uint2 ph=phase[base+i];
#ifdef PLANTED
        if(ph.y==0)continue;
#endif
        uint r=reduce32(ph.x+ph.y*reduce32(x.y,f),f);
        if(r<=120 && ((c.mandatory[r>>5]>>(r&31))&1u))return;
    }
    uint j=atomic_fetch_add_explicit(counts+1,1,memory_order_relaxed);
    if(j<c.capacity)out[j]=x;
}
