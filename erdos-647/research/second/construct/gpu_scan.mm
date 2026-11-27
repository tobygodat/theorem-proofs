#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
#include <gmp.h>

using namespace std;
using U=uint64_t; using Big=__uint128_t;
constexpr array<uint32_t,14> K{1,2,3,4,5,6,8,9,10,12,16,18,20,24};
struct Prime { uint32_t p,recip,offset,m; };
struct Params { uint32_t nrow,nfirst,nprime,capacity; };
struct Row { U r,start; uint32_t count; };
struct Pair { uint32_t row,index; };
constexpr uint32_t chunk=1<<24;
constexpr uint32_t rows_per_group=32;

string dec(Big x) {
    string s;
    do { s+=char('0'+x%10);x/=10; } while(x);
    reverse(s.begin(),s.end());return s;
}
int inverse(int x,int p) {
    int v=1,e=p-2;
    while(e) {if(e&1) v=int64_t(v)*x%p;x=int64_t(x)*x%p;e>>=1;}
    return v;
}
id<MTLComputePipelineState> pipeFor(id<MTLDevice> gpu,id<MTLLibrary> lib,NSString* name) {
    NSError* err=nil;
    id<MTLComputePipelineState> pipe=[gpu newComputePipelineStateWithFunction:[lib newFunctionWithName:name] error:&err];
    if(!pipe) throw runtime_error(err.localizedDescription.UTF8String);
    return pipe;
}
class Engine {
    const U M; const unsigned emit;
    vector<Prime> ps; vector<uint32_t> invM,inv64; vector<U> masks;
    uint32_t nfirst=0; double early_density=1;
    id<MTLDevice> gpu; id<MTLCommandQueue> queue;
    id<MTLComputePipelineState> firstPipe,latePipe;
    id<MTLBuffer> pbuf,mbuf;
    mpz_t z;
public:
    U total=0,early_total=0,late_total=0; array<U,15> hits{};
    Engine(U m,unsigned earlyP,unsigned lateP,unsigned minhits):M(m),emit(minhits) {
        if(earlyP<71 || lateP<earlyP || lateP>60000 || emit>14) throw runtime_error("invalid configuration");
        vector<bool> composite(lateP+1);
        for(uint32_t p=2;p<=lateP;++p) if(!composite[p]) {
            if(p<=lateP/p) for(uint32_t q=p*p;q<=lateP;q+=p) composite[q]=true;
            if(M%p==0) continue;
            if(p<=37) throw runtime_error("wheel must include all primes through 37");
            uint32_t inv=inverse(M%p,p);
            ps.push_back({p,uint32_t((U(1)<<32)/p),uint32_t(masks.size()),uint32_t(M%p)});
            invM.push_back(inv);inv64.push_back(inverse(64%p,p));
            if(p<=earlyP) {
                ++nfirst;
                early_density*=1.-14./p;
                vector<U> good(p,1);
                for(auto k:K) good[U(k)*inv%p]=0;
                for(unsigned w=0,t=0;w<p;++w) {
                    U word=0;
                    for(int b=0;b<64;b++) { word|=good[t]<<b;if(++t==p)t=0; }
                    masks.push_back(word);
                }
            }
        }
        gpu=MTLCreateSystemDefaultDevice();
        if(!gpu) throw runtime_error("Metal unavailable");
        NSError* err=nil;
        NSString* source=[NSString stringWithContentsOfFile:@"sieve.metal" encoding:NSUTF8StringEncoding error:&err];
        auto lib=[gpu newLibraryWithSource:source options:nil error:&err];
        if(!lib) throw runtime_error(err.localizedDescription.UTF8String);
        firstPipe=pipeFor(gpu,lib,@"early");latePipe=pipeFor(gpu,lib,@"late");
        pbuf=[gpu newBufferWithBytes:ps.data() length:ps.size()*sizeof(Prime) options:MTLResourceStorageModeShared];
        mbuf=[gpu newBufferWithBytes:masks.data() length:masks.size()*sizeof(U) options:MTLResourceStorageModeShared];
        queue=[gpu newCommandQueue];mpz_init(z);
    }
    ~Engine(){mpz_clear(z);}
    void test(Big n) {
        unsigned flags=0,miss=0;
        for(unsigned i=0;i<K.size();++i) {
            Big q=(n-K[i])/K[i];
            U limbs[]{U(q),U(q>>64)};
            mpz_import(z,limbs[1]?2:1,-1,sizeof(U),0,0,limbs);
            if(mpz_probab_prime_p(z,1)) flags|=1u<<i;
            else if(++miss>14-emit) return;
        }
        ++hits[14-miss]; cout<<dec(n)<<" "<<flags<<"\n"<<flush;
    }
    void run(const vector<Row>& batch) { @autoreleasepool {
        if(batch.empty()) return;
        vector<uint32_t> phases,sz;
        U points=0;
        for(auto row:batch) {
            Big base=Big(M)*row.start+row.r;
            if(row.r>=M || !row.count || row.count>chunk || base<=Big(60000)*24)
                throw runtime_error("invalid row");
            for(auto k:K) if(M%k || (base-k)%k) throw runtime_error("nonintegral cofactor");
            points+=row.count;
            sz.push_back(row.count);
            for(size_t i=0;i<ps.size();i++) {
                uint32_t p=ps[i].p,nmod=base%p;
                phases.push_back(i<nfirst ? U(nmod)*invM[i]%p*inv64[i]%p : nmod);
            }
        }
        Params cfg{uint32_t(batch.size()),nfirst,uint32_t(ps.size()),uint32_t(65536+points*early_density*2)};
        auto shared=MTLResourceStorageModeShared;
        auto ph=[gpu newBufferWithBytes:phases.data() length:phases.size()*sizeof(uint32_t) options:shared];
        auto lens=[gpu newBufferWithBytes:sz.data() length:sz.size()*sizeof(uint32_t) options:shared];
        auto counters=[gpu newBufferWithLength:2*sizeof(uint32_t) options:shared];
        auto interm=[gpu newBufferWithLength:cfg.capacity*sizeof(Pair) options:shared];
        auto result=[gpu newBufferWithLength:cfg.capacity*sizeof(Pair) options:shared];
        uint32_t* counts=(uint32_t*)counters.contents;counts[0]=counts[1]=0;
        auto cb=[queue commandBuffer];
        auto a=[cb computeCommandEncoder];[a setComputePipelineState:firstPipe];
        [a setBuffer:mbuf offset:0 atIndex:0];[a setBuffer:pbuf offset:0 atIndex:1];
        [a setBuffer:ph offset:0 atIndex:2];[a setBuffer:lens offset:0 atIndex:3];
        [a setBytes:&cfg length:sizeof(cfg) atIndex:4];[a setBuffer:counters offset:0 atIndex:5];[a setBuffer:interm offset:0 atIndex:6];
        [a dispatchThreads:MTLSizeMake((*max_element(sz.begin(),sz.end())+63)/64,batch.size(),1) threadsPerThreadgroup:MTLSizeMake(128,1,1)];[a endEncoding];
        auto b=[cb computeCommandEncoder];[b setComputePipelineState:latePipe];[b setBuffer:pbuf offset:0 atIndex:0];
        [b setBuffer:ph offset:0 atIndex:1];[b setBytes:&cfg length:sizeof(cfg) atIndex:2];
        [b setBuffer:counters offset:0 atIndex:3];[b setBuffer:interm offset:0 atIndex:4];[b setBuffer:result offset:0 atIndex:5];
        [b dispatchThreads:MTLSizeMake(cfg.capacity,1,1) threadsPerThreadgroup:MTLSizeMake(128,1,1)];[b endEncoding];[cb commit];[cb waitUntilCompleted];
        if(cb.status!=MTLCommandBufferStatusCompleted) throw runtime_error(cb.error.localizedDescription.UTF8String);
        if(counts[0]>cfg.capacity || counts[1]>cfg.capacity) throw runtime_error("output capacity exceeded");
        early_total+=counts[0];late_total+=counts[1];total+=points;
        auto values=(Pair*)result.contents;
        for(unsigned i=0;i<counts[1];++i) {
            auto x=values[i];auto row=batch.at(x.row);
            if(x.index>=row.count) throw runtime_error("invalid survivor");
            test(Big(M)*(row.start+x.index)+row.r);
        }
    }}
};
int main(int argc,char**argv){ @autoreleasepool {
    if(argc!=4) return 2;
    U mod,m,r,start,count;
    if(!(cin>>m>>r>>start>>count)) return 2;mod=m;
    Engine engine(mod,stoul(argv[1]),stoul(argv[2]),stoul(argv[3]));
    vector<Row> work;
    do {
        if(m!=mod) throw runtime_error("mixed moduli");
        for(auto k:K) if((Big(m)+r-k)%k || m%k) throw runtime_error("cofactor not integral");
        for(U i=0;i<count;i+=chunk) {
            work.push_back({r,start+i,uint32_t(min<U>(chunk,count-i))});
            if(work.size()==rows_per_group) {engine.run(work);work.clear();}
        }
    }while(cin>>m>>r>>start>>count);
    if(!cin.eof()) throw runtime_error("malformed stream");
    engine.run(work);
    cerr<<"indices "<<engine.total<<" early "<<engine.early_total<<" deep "<<engine.late_total<<" prime_hits";
    for(int j=0;j<=14;j++) if(engine.hits[j]) cerr<<" "<<j<<":"<<engine.hits[j];cerr<<"\n";
}}
