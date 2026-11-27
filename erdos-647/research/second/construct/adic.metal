#include <metal_stdlib>
using namespace metal;
struct Prime { uint p, reciprocal, offset, mmod; };
struct Params { uint nrow, nfirst, nprime, capacity; uint forbidden[4]; uint adicMod,adicRecip; };
inline uint rem32(uint a, constant Prime& p) {
    uint r=a-mulhi(a,p.reciprocal)*p.p;
    return r>=p.p?r-p.p:r;
}
kernel void early(device const ulong* masks [[buffer(0)]],constant Prime* primes [[buffer(1)]],
                  device const uint* phase [[buffer(2)]],device const uint* lengths [[buffer(3)]],
                  constant Params& cfg [[buffer(4)]],device atomic_uint* counts [[buffer(5)]],
                  device uint2* output [[buffer(6)]],device const ulong* adicMasks [[buffer(7)]],device const uint* adicPhases [[buffer(8)]],uint2 id [[thread_position_in_grid]]) {
    uint w=id.x,row=id.y;
    if(row>=cfg.nrow || (w<<6)>=lengths[row]) return;
    uint at=adicPhases[row]+(w<<6);
    uint pos=at-mulhi(at,cfg.adicRecip)*cfg.adicMod;
    if(pos>=cfg.adicMod)pos-=cfg.adicMod;
    ulong bits=adicMasks[pos];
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
kernel void late(constant Prime* primes [[buffer(0)]],device const uint* phase [[buffer(1)]],
                 constant Params& cfg [[buffer(2)]],device atomic_uint* counts [[buffer(3)]],
                 device const uint2* input [[buffer(4)]],device uint2* output [[buffer(5)]],
                 uint id [[thread_position_in_grid]]) {
    if(id>=min(cfg.capacity,atomic_load_explicit(counts,memory_order_relaxed))) return;
    uint2 x=input[id]; uint base=x.x*cfg.nprime;
    for(uint i=cfg.nfirst;i<cfg.nprime;i++) {
        constant Prime& p=primes[i];
        uint r=rem32(phase[base+i]+p.mmod*rem32(x.y,p),p);
        if(r<=120 && ((cfg.forbidden[r>>5]>>(r&31))&1)) return;
    }
    uint at=atomic_fetch_add_explicit(counts+1,1,memory_order_relaxed);
    if(at<cfg.capacity) output[at]=x;
}
