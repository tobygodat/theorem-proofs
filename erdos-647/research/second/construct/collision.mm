#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <map>
#include <limits>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
#include <gmp.h>

using namespace std;
using U=uint64_t; using Big=__uint128_t;
array<uint32_t,14> K{1,2,3,4,5,6,8,9,10,12,18,20,24,16};
struct Prime { uint32_t p,recip,offset,m; };
struct Params { uint32_t nrow,nfirst,nprime,capacity; uint32_t forbidden[4]; uint32_t nsmall,allowed; };
struct Row { U r,start; uint32_t count; };
struct Pair { uint32_t row,index; };
map<unsigned,vector<unsigned>> keepResidues;
unsigned packTo=0,collisionBound=251,allowedCollisions=0;
constexpr uint32_t chunk=1<<24;
constexpr uint32_t rows_per_group=32;

string dec(Big x) {
    string s;
    do { s+=char('0'+x%10);x/=10; } while(x);
    reverse(s.begin(),s.end());return s;
}
int inverse(int x,int p) {
    int a=x,b=p;
    int64_t u=1,v=0;
    while(b) {
        int quo=a/b,rem=a%b;a=b;b=rem;
        int64_t w=u-int64_t(quo)*v;u=v;v=w;
    }
    if(a!=1) throw runtime_error("noninvertible wheel step");
    return int((u%p+p)%p);
}
id<MTLComputePipelineState> pipeFor(id<MTLDevice> gpu,id<MTLLibrary> lib,NSString* name) {
    NSError* err=nil;
    id<MTLComputePipelineState> pipe=[gpu newComputePipelineStateWithFunction:[lib newFunctionWithName:name] error:&err];
    if(!pipe) throw runtime_error(err.localizedDescription.UTF8String);
    return pipe;
}
#include "phase.inc"
class Engine {
    const U M; const unsigned emit,expected_branch;
    vector<Prime> ps,collisionPrimes; vector<U> factorsM; vector<uint32_t> invM,inv64; vector<U> masks;
    uint32_t nfirst=0; double early_density=1;
    id<MTLDevice> gpu; id<MTLCommandQueue> queue;
    id<MTLComputePipelineState> phasePipe,firstPipe,latePipe,collisionPipe;
    id<MTLBuffer> pfactors,cfactors,pbuf,mbuf,collisionPrimeBuf;
    mpz_t z;
public:
    U total=0,early_total=0,collision_total=0,late_total=0; array<U,15> hits{};
    Engine(U m,unsigned earlyP,unsigned lateP,unsigned minhits,unsigned extra):M(m),emit(minhits),expected_branch(extra) {
        if(earlyP<71 || lateP<earlyP || lateP>60000 || emit>14) throw runtime_error("invalid configuration");
        vector<bool> composite(lateP+1);
        vector<uint32_t> primes;
        for(uint32_t p=2;p<=lateP;++p) if(!composite[p]) {
            if(p<=lateP/p) for(uint32_t q=p*p;q<=lateP;q+=p) composite[q]=true;
            if(M%p==0) continue;
            if(p<=13) throw runtime_error("wheel must include all primes through 13");
            primes.push_back(p);
        }
        U remainder=M;
        for(U p=2;p<=remainder/p;p++) if(remainder%p==0) {
            factorsM.push_back(p);
            do{remainder/=p;}while(remainder%p==0);
        }
        if(remainder>1)factorsM.push_back(remainder);
        for(auto p:primes) if(p<=collisionBound)
            collisionPrimes.push_back({p,uint32_t((U(1)<<32)/p),0,uint32_t(M%p)});
        if(collisionPrimes.empty() || collisionBound>lateP || allowedCollisions>=128)throw runtime_error("invalid collision settings");
        for(size_t i=0;i<primes.size();) {
            size_t j=i+1;
            uint32_t period=primes[i];
            while(j<primes.size() && primes[j]<=min(packTo,earlyP) && period<=210000/primes[j]) period*=primes[j++];
            ps.push_back({period,uint32_t((U(1)<<32)/period),uint32_t(masks.size()),uint32_t(M%period)});
            invM.push_back(inverse(M%period,period));inv64.push_back(inverse(64%period,period));
            if(primes[i]<=earlyP) {
                ++nfirst;
                vector<uint8_t> good(period,1);
                for(size_t l=i;l<j;l++) {
                    uint32_t p=primes[l],iv=inverse(M%p,p);
                    vector<uint8_t> allow(p,1);
                    if(auto it=keepResidues.find(p);it!=keepResidues.end()) {
                        fill(allow.begin(),allow.end(),0);
                        for(auto r:it->second) allow[U(r)*iv%p]=1;
                    }
                    for(auto k:K) allow[U(k)*iv%p]=0;
                    for(uint32_t t=0;t<p;t++) if(!allow[t]) {
                        for(uint32_t tq=t;tq<period;tq+=p) good[tq]=0;
                    }
                }
                early_density*=double(count(good.begin(),good.end(),uint8_t(1)))/period;
                size_t base=masks.size();masks.resize(base+period);
                U word=0;
                for(unsigned b=0;b<64;b++) word|=U(good[b%period])<<b;
                uint32_t wi=0,next=64%period;
                for(uint32_t t=0;t<period;t++) {
                    masks[base+wi]=word;
                    word=(word>>1)|(U(good[next])<<63);
                    if(++next==period)next=0;
                    wi+=inv64.back();if(wi>=period)wi-=period;
                }
            }
            i=j;
        }
        gpu=MTLCreateSystemDefaultDevice();
        if(!gpu) throw runtime_error("Metal unavailable");
        NSError* err=nil;
        NSString* source=[NSString stringWithContentsOfFile:@"collision.metal" encoding:NSUTF8StringEncoding error:&err];
        NSString* phaseSource=[NSString stringWithContentsOfFile:@"phase.metal" encoding:NSUTF8StringEncoding error:&err];
        source=[source stringByAppendingString:phaseSource];
        auto lib=[gpu newLibraryWithSource:source options:nil error:&err];
        if(!lib) throw runtime_error(err.localizedDescription.UTF8String);
        vector<uint32_t> fmul;
        for(size_t i=0;i<ps.size();i++) fmul.push_back(i<nfirst?U(invM[i])*inv64[i]%ps[i].p:1);
        pfactors=coefficients(gpu,ps,fmul);
        phasePipe=pipeFor(gpu,lib,@"compute_phases");
        firstPipe=pipeFor(gpu,lib,@"early");latePipe=pipeFor(gpu,lib,@"late");
        cfactors=coefficients(gpu,collisionPrimes,{});
        collisionPipe=pipeFor(gpu,lib,@"exclude_collisions");
        collisionPrimeBuf=[gpu newBufferWithBytes:collisionPrimes.data() length:collisionPrimes.size()*sizeof(Prime) options:MTLResourceStorageModeShared];
        pbuf=[gpu newBufferWithBytes:ps.data() length:ps.size()*sizeof(Prime) options:MTLResourceStorageModeShared];
        mbuf=[gpu newBufferWithBytes:masks.data() length:masks.size()*sizeof(U) options:MTLResourceStorageModeShared];
        queue=[gpu newCommandQueue];mpz_init(z);
    }
    ~Engine(){mpz_clear(z);}
    void test(Big n) {
        unsigned flags=0,miss=0;
        for(unsigned i=0;i<K.size();++i) {
            auto k=K[i];
            Big q=n-k;
            unsigned tau=1;
            for(unsigned p:{2,3,5,7}) if(k%p==0) {
                unsigned e=0; while(q%p==0) {q/=p;++e;} tau*=e+1;
            }
            if(2*tau>k+2) { if(++miss>14-emit) return; continue; }
            U limbs[]{U(q),U(q>>64)};
            mpz_import(z,limbs[1]?2:1,-1,sizeof(U),0,0,limbs);
            if(mpz_probab_prime_p(z,1)) flags|=1u<<i;
            else if(++miss>14-emit) return;
        }
        ++hits[14-miss]; cout<<dec(n)<<" "<<flags<<"\n"<<flush;
    }
    void run(const vector<Row>& batch) { @autoreleasepool {
        if(batch.empty()) return;
        vector<array<uint32_t,4>> starts;
        vector<uint32_t> sz,gates;
        U points=0;
        for(auto row:batch) {
            Big base=Big(M)*row.start+row.r;
            if(row.r>=M || !row.count || row.count>chunk || base<=Big(60000)*24)
                throw runtime_error("invalid row");
            unsigned branch=(base%16==0?16:base%128==56?56:base%128==120?120:0);
            if(M%360360 || base%360360 || branch!=expected_branch) throw runtime_error("wrong 14-form branch");
            array<uint32_t,12> mask{};
            array<Big,3> cap;
            Big zbase=(base-128)/(Big(collisionBound)*collisionBound);
            for(unsigned a=0;a<3;a++) {cap[a]=zbase;zbase/=collisionBound;}
            for(unsigned k=1;k<128;k++) {
                if(binary_search(K.begin(),K.end(),k))continue;
                U d=gcd(M,row.r>k?row.r-k:k-row.r);
                U c=d,dt=1;
                for(auto p:factorsM) {
                    unsigned ex=0;
                    while(c%p==0){c/=p;++ex;}
                    dt*=ex+1;
                }
                for(unsigned j=1;j<=3;j++) {
                    if((dt<<j)>k+2 || ((dt<<(j+1))>k+2 && Big(d)*d<=cap[j-1]))
                        mask[(j-1)*4+(k>>5)]|=1u<<(k&31);
                }
            }
            gates.insert(gates.end(),mask.begin(),mask.end());
            points+=row.count;
            sz.push_back(row.count);
            starts.push_back({uint32_t(base),uint32_t(base>>32),uint32_t(base>>64),uint32_t(base>>96)});
        }
        Params cfg{uint32_t(batch.size()),nfirst,uint32_t(ps.size()),uint32_t(65536+points*early_density*2)};
        cfg.nsmall=collisionPrimes.size();cfg.allowed=allowedCollisions;
        for(auto k:K) cfg.forbidden[k>>5]|=1u<<(k&31);
        auto shared=MTLResourceStorageModeShared;
        auto cp=[gpu newBufferWithLength:batch.size()*collisionPrimes.size()*sizeof(uint32_t) options:shared];
        auto gm=[gpu newBufferWithBytes:gates.data() length:gates.size()*sizeof(uint32_t) options:shared];
        auto rb=[gpu newBufferWithBytes:starts.data() length:starts.size()*sizeof(starts[0]) options:shared];
        auto ph=[gpu newBufferWithLength:batch.size()*ps.size()*sizeof(uint32_t) options:shared];
        auto lens=[gpu newBufferWithBytes:sz.data() length:sz.size()*sizeof(uint32_t) options:shared];
        auto counters=[gpu newBufferWithLength:3*sizeof(uint32_t) options:shared];
        auto interm=[gpu newBufferWithLength:cfg.capacity*sizeof(Pair) options:shared];
        auto accepted=[gpu newBufferWithLength:cfg.capacity*sizeof(Pair) options:shared];
        auto result=[gpu newBufferWithLength:cfg.capacity*sizeof(Pair) options:shared];
        uint32_t* counts=(uint32_t*)counters.contents;counts[0]=counts[1]=counts[2]=0;
        auto cb=[queue commandBuffer];
        encodePhases(phasePipe,cb,rb,pbuf,pfactors,ph,ps.size(),batch.size());
        encodePhases(phasePipe,cb,rb,collisionPrimeBuf,cfactors,cp,collisionPrimes.size(),batch.size());
        auto a=[cb computeCommandEncoder];[a setComputePipelineState:firstPipe];
        [a setBuffer:mbuf offset:0 atIndex:0];[a setBuffer:pbuf offset:0 atIndex:1];
        [a setBuffer:ph offset:0 atIndex:2];[a setBuffer:lens offset:0 atIndex:3];
        [a setBytes:&cfg length:sizeof(cfg) atIndex:4];[a setBuffer:counters offset:0 atIndex:5];[a setBuffer:interm offset:0 atIndex:6];
        [a dispatchThreads:MTLSizeMake((*max_element(sz.begin(),sz.end())+63)/64,batch.size(),1) threadsPerThreadgroup:MTLSizeMake(128,1,1)];[a endEncoding];
        auto v=[cb computeCommandEncoder];[v setComputePipelineState:collisionPipe];
        [v setBuffer:collisionPrimeBuf offset:0 atIndex:0];[v setBuffer:cp offset:0 atIndex:1];[v setBytes:&cfg length:sizeof(cfg) atIndex:2];
        [v setBuffer:counters offset:0 atIndex:3];[v setBuffer:interm offset:0 atIndex:4];[v setBuffer:accepted offset:0 atIndex:5];
        [v setBuffer:gm offset:0 atIndex:6];[v dispatchThreads:MTLSizeMake(cfg.capacity,1,1) threadsPerThreadgroup:MTLSizeMake(128,1,1)];[v endEncoding];
        auto b=[cb computeCommandEncoder];[b setComputePipelineState:latePipe];[b setBuffer:pbuf offset:0 atIndex:0];
        [b setBuffer:ph offset:0 atIndex:1];[b setBytes:&cfg length:sizeof(cfg) atIndex:2];
        [b setBuffer:counters offset:0 atIndex:3];[b setBuffer:accepted offset:0 atIndex:4];[b setBuffer:result offset:0 atIndex:5];
        [b dispatchThreads:MTLSizeMake(cfg.capacity,1,1) threadsPerThreadgroup:MTLSizeMake(128,1,1)];[b endEncoding];[cb commit];[cb waitUntilCompleted];
        if(cb.status!=MTLCommandBufferStatusCompleted) throw runtime_error(cb.error.localizedDescription.UTF8String);
        if(counts[0]>cfg.capacity || counts[1]>cfg.capacity || counts[2]>cfg.capacity) throw runtime_error("output capacity exceeded");
        collision_total+=counts[2];early_total+=counts[0];late_total+=counts[1];total+=points;
        auto values=(Pair*)result.contents;
        for(unsigned i=0;i<counts[1];++i) {
            auto x=values[i];auto row=batch.at(x.row);
            if(x.index>=row.count) throw runtime_error("invalid survivor");
            test(Big(M)*(row.start+x.index)+row.r);
        }
    }}
};
int main(int argc,char**argv){ @autoreleasepool {
    if(argc!=5 && argc!=6) return 2;
    if(argc==6) {
        ifstream f(argv[5]); if(!f) throw runtime_error("cannot open residue profile");
        unsigned p,qty; while(f>>p>>qty) {
            if(p<=13 || p>stoul(argv[1]) || !qty || qty>p || keepResidues.count(p)) throw runtime_error("invalid profile header");
            auto& a=keepResidues[p];
            for(unsigned i=0,r;i<qty;i++) { if(!(f>>r) || r>=p || find(a.begin(),a.end(),r)!=a.end()) throw runtime_error("invalid profile residue");a.push_back(r); }
        }
        if(!f.eof()) throw runtime_error("invalid profile");
    }
    unsigned extra=stoul(argv[4]); if(extra!=16 && extra!=56 && extra!=120) return 2; K.back()=extra; sort(K.begin(),K.end());
    if(auto val=getenv("PACK_THROUGH")) packTo=stoul(val);
    if(auto val=getenv("COLLISION_BOUND"))collisionBound=stoul(val);
    if(auto val=getenv("ALLOW_COLLISIONS"))allowedCollisions=stoul(val);
    U mod,m,r,start,count;
    if(!(cin>>m>>r>>start>>count)) return 2;mod=m;
    Engine engine(mod,stoul(argv[1]),stoul(argv[2]),stoul(argv[3]),extra);
    vector<Row> work; U groupPoints=0;
    do {
        if(m!=mod) throw runtime_error("mixed moduli");

        for(U i=0;i<count;i+=chunk) {
            uint32_t len=min<U>(chunk,count-i);
            if(work.size()==1024 || groupPoints+len>(U(1)<<29)) {
                engine.run(work);work.clear();groupPoints=0;
            }
            work.push_back({r,start+i,len});groupPoints+=len;
        }
    }while(cin>>m>>r>>start>>count);
    if(!cin.eof()) throw runtime_error("malformed stream");
    engine.run(work);
    cerr<<"indices "<<engine.total<<" early "<<engine.early_total<<" deep "<<engine.late_total<<" collision_survivors "<<engine.collision_total<<" prime_hits";
    for(int j=0;j<=14;j++) if(engine.hits[j]) cerr<<" "<<j<<":"<<engine.hits[j];cerr<<"\n";
}}
