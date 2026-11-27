inline uint phase_mul(uint a,uint b,uint radix,constant Prime& p) {
    // A packed period is at most 210000. Its high product limb is at most ten.
    return rem32(rem32(a*b,p)+mulhi(a,b)*radix,p);
}
kernel void compute_phases(device const uint4* starts [[buffer(0)]],constant Prime* ps [[buffer(1)]],
                           device const uint2* coefficients [[buffer(2)]],device uint* phases [[buffer(3)]],
                           constant uint2& dims [[buffer(4)]],uint2 id [[thread_position_in_grid]]) {
    if(id.x>=dims.x || id.y>=dims.y)return;
    constant Prime& p=ps[id.x];
    uint4 s=starts[id.y];uint2 par=coefficients[id.x];
    uint r=rem32(s.w,p);
    r=rem32(phase_mul(r,par.x,par.x,p)+rem32(s.z,p),p);
    r=rem32(phase_mul(r,par.x,par.x,p)+rem32(s.y,p),p);
    r=rem32(phase_mul(r,par.x,par.x,p)+rem32(s.x,p),p);
    phases[id.y*dims.x+id.x]=phase_mul(r,par.y,par.x,p);
}
