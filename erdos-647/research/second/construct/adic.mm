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
#include <stdexcept>
#include <string>
#include <vector>
#include <gmp.h>

using namespace std;
using U=uint64_t; using Big=__uint128_t;
array<uint32_t,14> K{1,2,3,4,5,6,8,9,10,12,18,20,24,16};
struct Prime { uint32_t p,recip,offset,m; };
struct Params { uint32_t nrow,nfirst,nprime,capacity; uint32_t forbidden[4]; uint32_t adicMod,adicRecip; };
struct Row { U r,start; uint32_t count; };
struct Pair { uint32_t row,index; };
map<unsigned,vector<unsigned>> keepResidues;
unsigned packTo=0;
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
    U adicBase=0,adicSmall=0; unsigned adicMod=0,adicInv=0;
    const U M; const unsigned emit,expected_branch;
    vector<Prime> ps; vector<uint32_t> invM,inv64; vector<U> masks;
    uint32_t nfirst=0; double early_density=1;
    id<MTLDevice> gpu; id<MTLCommandQueue> queue;
    id<MTLComputePipelineState> phasePipe,firstPipe,latePipe;
    id<MTLBuffer> adicMaskBuffer,pfactors,cfactors,pbuf,mbuf;
    mpz_t z;
public:
    U total=0,early_total=0,late_total=0; array<U,15> hits{};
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
        const char* path=getenv("ADIC_FILE");if(!path)throw runtime_error("missing ADIC_FILE");
        ifstream adfile(path);unsigned nadic=0;
        if(!(adfile>>adicSmall>>adicBase>>adicMod>>nadic) || !adicSmall || !adicMod || adicMod>1000000 || !nadic || nadic>adicMod || M%adicSmall)throw runtime_error("invalid adic file");
        adicInv=inverse((M/adicSmall)%adicMod,adicMod);
        vector<uint8_t> ok(adicMod);
        for(unsigned i=0,z;i<nadic;i++) {
            if(!(adfile>>z)||z>=adicMod)throw runtime_error("invalid adic class");
            unsigned t=U(z)*adicInv%adicMod;
            if(ok[t])throw runtime_error("duplicate adic class");ok[t]=1;
        }
        early_density*=double(nadic)/adicMod;
        vector<U> adm(adicMod);U word=0;
        for(unsigned j=0;j<64;j++)word|=U(ok[j%adicMod])<<j;
        for(unsigned j=0,r=64%adicMod;j<adicMod;j++) {
            adm[j]=word;word=(word>>1)|(U(ok[r])<<63);if(++r==adicMod)r=0;
        }
        adicMaskBuffer=[gpu newBufferWithBytes:adm.data() length:adm.size()*sizeof(U) options:MTLResourceStorageModeShared];
        NSError* err=nil;
        NSString* source=[NSString stringWithContentsOfFile:@"adic.metal" encoding:NSUTF8StringEncoding error:&err];
        NSString* phaseSource=[NSString stringWithContentsOfFile:@"phase.metal" encoding:NSUTF8StringEncoding error:&err];
        source=[source stringByAppendingString:phaseSource];
        auto lib=[gpu newLibraryWithSource:source options:nil error:&err];
        if(!lib) throw runtime_error(err.localizedDescription.UTF8String);
        vector<uint32_t> fmul;
        for(size_t i=0;i<ps.size();i++) fmul.push_back(i<nfirst?U(invM[i])*inv64[i]%ps[i].p:1);
        pfactors=coefficients(gpu,ps,fmul);
        phasePipe=pipeFor(gpu,lib,@"compute_phases");
        firstPipe=pipeFor(gpu,lib,@"early");latePipe=pipeFor(gpu,lib,@"late");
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
        vector<uint32_t> sz,adicPh;
        U points=0;
        for(auto row:batch) {
            Big base=Big(M)*row.start+row.r;
            if(row.r>=M || !row.count || row.count>chunk || base<=Big(60000)*24)
                throw runtime_error("invalid row");
            unsigned branch=(base%16==0?16:base%128==56?56:base%128==120?120:0);
            if(M%360360 || base%360360 || branch!=expected_branch) throw runtime_error("wrong 14-form branch");
            if(base%adicSmall!=adicBase)throw runtime_error("wrong adic base");
            adicPh.push_back(U(((base-adicBase)/adicSmall)%adicMod)*adicInv%adicMod);
            points+=row.count;
            sz.push_back(row.count);
            starts.push_back({uint32_t(base),uint32_t(base>>32),uint32_t(base>>64),uint32_t(base>>96)});
        }
        Params cfg{uint32_t(batch.size()),nfirst,uint32_t(ps.size()),uint32_t(65536+points*early_density*2)};
        cfg.adicMod=adicMod;cfg.adicRecip=uint32_t((U(1)<<32)/adicMod);
        for(auto k:K) cfg.forbidden[k>>5]|=1u<<(k&31);
        auto shared=MTLResourceStorageModeShared;
        auto ap=[gpu newBufferWithBytes:adicPh.data() length:adicPh.size()*sizeof(uint32_t) options:shared];
        auto rb=[gpu newBufferWithBytes:starts.data() length:starts.size()*sizeof(starts[0]) options:shared];
        auto ph=[gpu newBufferWithLength:batch.size()*ps.size()*sizeof(uint32_t) options:shared];
        auto lens=[gpu newBufferWithBytes:sz.data() length:sz.size()*sizeof(uint32_t) options:shared];
        auto counters=[gpu newBufferWithLength:2*sizeof(uint32_t) options:shared];
        auto interm=[gpu newBufferWithLength:cfg.capacity*sizeof(Pair) options:shared];
        auto result=[gpu newBufferWithLength:cfg.capacity*sizeof(Pair) options:shared];
        uint32_t* counts=(uint32_t*)counters.contents;counts[0]=counts[1]=0;
        auto cb=[queue commandBuffer];
        encodePhases(phasePipe,cb,rb,pbuf,pfactors,ph,ps.size(),batch.size());
        auto a=[cb computeCommandEncoder];[a setComputePipelineState:firstPipe];
        [a setBuffer:mbuf offset:0 atIndex:0];[a setBuffer:pbuf offset:0 atIndex:1];
        [a setBuffer:ph offset:0 atIndex:2];[a setBuffer:lens offset:0 atIndex:3];
        [a setBytes:&cfg length:sizeof(cfg) atIndex:4];[a setBuffer:counters offset:0 atIndex:5];[a setBuffer:interm offset:0 atIndex:6];[a setBuffer:adicMaskBuffer offset:0 atIndex:7];[a setBuffer:ap offset:0 atIndex:8];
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
    cerr<<"indices "<<engine.total<<" early "<<engine.early_total<<" deep "<<engine.late_total<<" prime_hits";
    for(int j=0;j<=14;j++) if(engine.hits[j]) cerr<<" "<<j<<":"<<engine.hits[j];cerr<<"\n";
}}
