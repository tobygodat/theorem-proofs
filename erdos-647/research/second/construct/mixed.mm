#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <gmp.h>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using U=uint64_t;
using Big=__uint128_t;
constexpr uint32_t CHUNK=1u<<20;
struct Factor { uint32_t p,reciprocal,offset,radix; };
struct Limits { uint32_t rows,early,total,capacity,mandatory[4]; };
struct Progression { array<uint32_t,4> first,step; uint32_t count,zeroLimit,padding[2]; };
struct Row { Big n,step;uint32_t count,zeroLimit;
#ifdef PLANTED
    array<unsigned,3> allocated{};
#endif
};
struct Pair {uint32_t row,index;};
using Pipe=id<MTLComputePipelineState>;
using Buf=id<MTLBuffer>;
constexpr auto shared=MTLResourceStorageModeShared;
array<unsigned,14> shifts{1,2,3,4,5,6,8,9,10,12,18,20,24,16};
vector<unsigned> protectedShifts;
#ifdef PLANTED
vector<unsigned> selectedShifts;
#endif
Big parse(const string& s) {
    Big v=0;
    if(s.empty())throw runtime_error("empty integer");
    for(auto c:s){if(c<'0'||c>'9'||v>((~Big(0))-(c-'0'))/10)throw runtime_error("invalid integer");v=10*v+c-'0';}
    return v;
}
string dec(Big v) {
    string s;
    do{s+=char('0'+v%10);v/=10;}while(v);
    reverse(s.begin(),s.end());return s;
}
array<uint32_t,4> limbs(Big a){return {uint32_t(a),uint32_t(a>>32),uint32_t(a>>64),uint32_t(a>>96)};}
class Sieve {
    unsigned emit,branch,earlyCount=0;
    vector<Factor> factors;vector<unsigned> roots;
    id<MTLDevice> gpu;id<MTLCommandQueue> queue;
    Pipe phases,early,late;Buf fs,mask;mpz_t z;
    void check(Big n,const Row& row){
#if defined(PLANTED) && !defined(ROUGH_HEADS)
        for(size_t i=0;i<selectedShifts.size();i++){
            unsigned h=selectedShifts[i],p=row.allocated[i];Big c=n-h;unsigned td=1;
            for(unsigned q:{2u,3u,5u,7u,11u,13u,17u,19u,23u,29u,31u,37u,p}) {
                if(q==1)continue;
                unsigned e=0;while(c%q==0){++e;c/=q;}td*=e+1;
            }
            if(2*td>h+2)return;
            U a[]{U(c),U(c>>64)};mpz_import(z,a[1]?2:1,-1,sizeof(U),0,0,a);
            if(!mpz_probab_prime_p(z,1))return;
        }
#endif
        unsigned hit=0,flag=0,miss=0;
        for(unsigned i=0;i<shifts.size();i++){
            unsigned k=shifts[i],t=1;Big q=n-k;
            for(unsigned p:{2,3,5,7})if(k%p==0){
                unsigned e=0;while(q%p==0){q/=p;++e;}t*=e+1;
            }
            bool prime=false;
            if(2*t<=k+2) {
                U a[]{U(q),U(q>>64)};mpz_import(z,a[1]?2:1,-1,sizeof(U),0,0,a);
                prime=mpz_probab_prime_p(z,1)!=0;
            }
            if(prime){++hit;flag|=1u<<i;}else if(++miss>14-emit)return;
        }
        ++hits[hit];cout<<dec(n)<<" "<<flag<<"\n"<<flush;
    }
public:
    U indices=0,earlyTotal=0,lateTotal=0;array<U,15> hits{};
    Sieve(unsigned ep,unsigned lp,unsigned e,unsigned b):emit(e),branch(b){
        if(ep<37||ep>503||lp<ep||lp>60000||e>14)throw runtime_error("invalid sieve bounds");
        gpu=MTLCreateSystemDefaultDevice();if(!gpu)throw runtime_error("no Metal device");
        vector<bool> composite(lp+1);vector<U> masks;
        for(unsigned p=2;p<=lp;p++)if(!composite[p]){
            if(p<=lp/p)for(unsigned q=p*p;q<=lp;q+=p)composite[q]=true;
            if(p<=23)continue;
            factors.push_back({p,uint32_t((U(1)<<32)/p),uint32_t(masks.size()),uint32_t((U(1)<<32)%p)});
            if(p>ep)continue;
            ++earlyCount;
            vector<uint8_t> good(p,1);for(auto k:protectedShifts)good[k%p]=0;
            roots.push_back(count(good.begin(),good.end(),uint8_t(0)));
            size_t begin=masks.size();masks.resize(begin+2*p*p);
            for(unsigned plane=0;plane<2;plane++) {
                if(plane)good[0]=0;
                for(unsigned step=1;step<p;step++) {
                    U word=0;unsigned next=0;
                    for(unsigned j=0;j<64;j++){word|=U(good[next])<<j;next+=step;if(next>=p)next-=p;}
                    unsigned pos=0;
                    for(unsigned j=0;j<p;j++) {
                        masks[begin+(plane*p+step)*p+pos]=word;
                        word=(word>>1)|(U(good[next])<<63);
                        pos+=step;if(pos>=p)pos-=p;next+=step;if(next>=p)next-=p;
                    }
                }
            }
        }
        NSError* err=nil;
        auto src=[NSString stringWithContentsOfFile:@"mixed.metal" encoding:NSUTF8StringEncoding error:&err];
        #ifdef PLANTED
        src=[@"#define PLANTED 1\n" stringByAppendingString:src];
#endif
        auto lib=[gpu newLibraryWithSource:src options:nil error:&err];
        if(!lib)throw runtime_error(err.localizedDescription.UTF8String);
        auto pipeline=[&](NSString* name){auto p=[gpu newComputePipelineStateWithFunction:[lib newFunctionWithName:name] error:&err];if(!p)throw runtime_error(err.localizedDescription.UTF8String);return p;};
        phases=pipeline(@"phases");early=pipeline(@"early");late=pipeline(@"late");
        fs=[gpu newBufferWithBytes:factors.data() length:factors.size()*sizeof(Factor) options:shared];
        mask=[gpu newBufferWithBytes:masks.data() length:masks.size()*sizeof(U) options:shared];
        queue=[gpu newCommandQueue];mpz_init(z);
    }
    ~Sieve(){mpz_clear(z);}
    void run(const vector<Row>& batch){@autoreleasepool{
        if(batch.empty())return;
        vector<Progression> r;uint32_t largest=0;double estimate=0;
        for(const auto& v:batch){
            if(!v.count || v.count>CHUNK||v.zeroLimit>127 || v.n<10000000000ULL || v.step%2677114440ULL!=0)
                throw runtime_error("invalid smooth progression");
            if(v.n%360360||v.n%17||v.n%19||v.n%23||((v.n%16==0?16:v.n%128)!=branch))throw runtime_error("wrong smooth base");
            double density=1;
            for(unsigned j=0;j<earlyCount;j++){
                auto p=factors[j].p;
                if(v.step%p==0){
                    for(auto k:shifts)if(v.n%p==k%p)throw runtime_error("fixed prime hits a compulsory root");
                    continue;
                }
                density*=1.-double(roots[j]+(p<=v.zeroLimit))/p;
            }
            r.push_back({limbs(v.n),limbs(v.step),v.count,v.zeroLimit,{0,0}});
            largest=max(largest,v.count);estimate+=v.count*density;indices+=v.count;
        }
        Limits c{uint32_t(batch.size()),earlyCount,uint32_t(factors.size()),uint32_t(65536+estimate*2)};
        for(auto k:protectedShifts)c.mandatory[k>>5]|=1u<<(k&31);
        Buf rb=[gpu newBufferWithBytes:r.data() length:r.size()*sizeof(Progression) options:shared];
        Buf ph=[gpu newBufferWithLength:batch.size()*factors.size()*sizeof(Pair) options:shared];
        Buf counters=[gpu newBufferWithLength:2*sizeof(uint32_t) options:shared];
        Buf midway=[gpu newBufferWithLength:c.capacity*sizeof(Pair) options:shared];
        Buf output=[gpu newBufferWithLength:c.capacity*sizeof(Pair) options:shared];
        auto counts=(uint32_t*)counters.contents;counts[0]=counts[1]=0;
        auto cb=[queue commandBuffer];
        auto a=[cb computeCommandEncoder];[a setComputePipelineState:phases];
        [a setBuffer:rb offset:0 atIndex:0];[a setBuffer:fs offset:0 atIndex:1];[a setBuffer:ph offset:0 atIndex:2];[a setBytes:&c length:sizeof(c) atIndex:3];
        [a dispatchThreads:MTLSizeMake(factors.size(),batch.size(),1) threadsPerThreadgroup:MTLSizeMake(128,1,1)];[a endEncoding];
        a=[cb computeCommandEncoder];[a setComputePipelineState:early];[a setBuffer:mask offset:0 atIndex:0];[a setBuffer:fs offset:0 atIndex:1];
        [a setBuffer:ph offset:0 atIndex:2];[a setBuffer:rb offset:0 atIndex:3];[a setBytes:&c length:sizeof(c) atIndex:4];
        [a setBuffer:counters offset:0 atIndex:5];[a setBuffer:midway offset:0 atIndex:6];
        [a dispatchThreads:MTLSizeMake((largest+63)/64,batch.size(),1) threadsPerThreadgroup:MTLSizeMake(128,1,1)];[a endEncoding];
        a=[cb computeCommandEncoder];[a setComputePipelineState:late];[a setBuffer:fs offset:0 atIndex:0];[a setBuffer:ph offset:0 atIndex:1];[a setBytes:&c length:sizeof(c) atIndex:2];
        [a setBuffer:counters offset:0 atIndex:3];[a setBuffer:midway offset:0 atIndex:4];[a setBuffer:output offset:0 atIndex:5];
        [a dispatchThreads:MTLSizeMake(c.capacity,1,1) threadsPerThreadgroup:MTLSizeMake(128,1,1)];[a endEncoding];
        [cb commit];[cb waitUntilCompleted];if(cb.status!=MTLCommandBufferStatusCompleted)throw runtime_error(cb.error.localizedDescription.UTF8String);
        if(counts[0]>c.capacity||counts[1]>c.capacity)throw runtime_error("capacity exceeded");
        earlyTotal+=counts[0];lateTotal+=counts[1];auto pairs=(Pair*)output.contents;
        for(unsigned j=0;j<counts[1];j++){const auto& v=batch.at(pairs[j].row);if(pairs[j].index>=v.count)throw runtime_error("survivor outside row");check(v.n+v.step*pairs[j].index,v);}
    }}
};
int main(int argc,char**argv){@autoreleasepool{
    if(argc!=5)return 2;
    unsigned branch=stoul(argv[4]);if(branch!=16&&branch!=56&&branch!=120)return 2;
    shifts.back()=branch;sort(shifts.begin(),shifts.end());
    protectedShifts.assign(shifts.begin(),shifts.end());
#ifdef PLANTED
    const char* spec=getenv("PLANT_SHIFTS");if(!spec)return 2;
    istringstream params(spec);string part;
    while(getline(params,part,',')){
        unsigned h=stoul(part);
        if(h<1||h>120||find(protectedShifts.begin(),protectedShifts.end(),h)!=protectedShifts.end())throw runtime_error("invalid planted shift");
        selectedShifts.push_back(h);protectedShifts.push_back(h);
    }
    if(selectedShifts.empty()||selectedShifts.size()>3)throw runtime_error("invalid planted count");
#endif
    Sieve sieve(stoul(argv[1]),stoul(argv[2]),stoul(argv[3]),branch);
    string ss,sr;U t,c;unsigned cap;vector<Row> batch;U points=0;
    while(cin>>ss>>sr>>t>>c>>cap) {
        Big step=parse(ss),r=parse(sr);
#ifdef PLANTED
        array<unsigned,3> selected{};
        for(size_t j=0;j<selectedShifts.size();j++){
            unsigned p;if(!(cin>>p)||(p!=1&&(p<=37||step%p||r%p!=selectedShifts[j]%p)))throw runtime_error("invalid planted factor");
            if(p!=1)for(auto k:shifts)if(k%p==r%p)throw runtime_error("planted factor hits a compulsory shift");
            selected[j]=p;
        }
#endif
        if(!step||r>=step||!c||t>(~Big(0)-r)/step||c-1>(~Big(0)-r)/step-t)throw runtime_error("invalid row bounds");
        for(U i=0;i<c;i+=CHUNK){
            unsigned len=min<U>(CHUNK,c-i);
            if(batch.size()>=512||points+len>(1u<<28)){sieve.run(batch);batch.clear();points=0;}
            Row row{step*(t+i)+r,step,len,cap};
#ifdef PLANTED
            row.allocated=selected;
#endif
            batch.push_back(row);points+=len;
        }
    }
    if(!cin.eof())throw runtime_error("malformed rows");
    sieve.run(batch);
    cerr<<"indices "<<sieve.indices<<" early "<<sieve.earlyTotal<<" deep "<<sieve.lateTotal<<" prime_hits";
    for(unsigned j=0;j<=14;j++)if(sieve.hits[j])cerr<<" "<<j<<":"<<sieve.hits[j];cerr<<"\n";
}}
