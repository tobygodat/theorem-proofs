// Scan (10^22 + offset, 10^22 + offset + width]. See README.md.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>

using u64 = std::uint64_t;
using u128 = unsigned __int128;
constexpr u64 base = 360360;
constexpr u64 wheel = 17 * 19 * 23 * 29;
constexpr unsigned cutoff = 997;
constexpr std::array<unsigned, 13> shifts{1,2,3,4,5,6,8,9,10,12,18,20,24};

std::string decimal(u128 n) {
  if (!n) return "0";
  std::string s;
  while (n) { s.push_back(char('0'+n%10)); n /= 10; }
  std::reverse(s.begin(),s.end());
  return s;
}

std::vector<unsigned> primes_through(unsigned top) {
  std::vector<bool> composite(top+1);
  std::vector<unsigned> primes;
  for (unsigned p=2; p<=top; ++p) {
    if (composite[p]) continue;
    primes.push_back(p);
    for (unsigned i=p*p; i<=top; i+=p) composite[i]=true;
  }
  return primes;
}

unsigned divisor_count(unsigned n) {
  unsigned count=0;
  for (unsigned d=1; d<=n; ++d) count += n%d==0;
  return count;
}

// Account for full valuations. The unfactored part is coprime to all
// factors already counted, and has at least two divisors if it exceeds one.
unsigned failing_shift(u128 n, const std::vector<unsigned>& primes) {
  for (unsigned bound : {43u, 251u, 4093u}) {
    for (unsigned k=1; k<=96; ++k) {
      u128 remaining=n-k;
      unsigned tau=1;
      for (unsigned p: primes) {
        if (p>bound) break;
        if (remaining%p) continue;
        unsigned valuation=0;
        do { remaining /= p; ++valuation; } while (remaining%p==0);
        tau *= valuation+1;
        if (tau*(remaining>1 ? 2u : 1u)>k+2) return k;
      }
    }
  }
  return 0;
}

struct ProgressionFilter {
  unsigned p;
  unsigned inverse;
  std::array<unsigned, shifts.size()> roots;
};

int main(int argc, char** argv) {
  if (argc!=3) {
    std::cerr<<"usage: scan OFFSET WIDTH (unsigned 64-bit integers)\n";
    return 2;
  }
  const u128 origin=u128(100000000000ULL)*100000000000ULL;
  const u128 low=origin+std::stoull(argv[1]), high=low+std::stoull(argv[2]);
  const u64 first=static_cast<u64>(low/base)+1, last=static_cast<u64>(high/base);
  const auto primes=primes_through(4093);
  for (unsigned k: shifts) {
    unsigned g=std::gcd(k,static_cast<unsigned>(base));
    assert(4*divisor_count(g)>k+2);
    assert(u128(g*cutoff)*(g*cutoff)<low-k);
  }
  std::vector<ProgressionFilter> filters;
  for (unsigned p: primes) {
    if (p<=29 || p>cutoff) continue;
    unsigned inverse=1;
    while ((base*wheel%p)*inverse%p!=1) ++inverse;
    ProgressionFilter f{p,inverse,{}};
    for (unsigned i=0; i<shifts.size(); ++i) f.roots[i]=shifts[i]*inverse%p;
    filters.push_back(f);
  }
  u64 wheel_count=0, after_sieve=0, killed=0;
  unsigned max_shift=0;
  constexpr u64 block_size=65536;
  std::vector<std::uint8_t> alive(block_size);
  for (u64 r=0; r<wheel; ++r) {
    bool allowed=true;
    for (unsigned p: {17u,19u,23u,29u}) {
      for (unsigned k: shifts) if ((r*base)%p==k%p) allowed=false;
    }
    if (!allowed) continue;
    const u64 t0=first+(r+wheel-first%wheel)%wheel;
    if (t0>last) continue;
    u64 length=1+(last-t0)/wheel;
    wheel_count+=length;
    for (u64 from=0; from<length; from+=block_size) {
      u64 size=std::min(block_size,length-from), t=t0+from*wheel;
      std::fill_n(alive.begin(),size,1);
      for (const auto& f: filters) {
        unsigned p=f.p;
        unsigned initial=((t%p)*(base%p)%p)*f.inverse%p;
        for (unsigned root: f.roots) {
          unsigned i=(root+p-initial)%p;
          for (; i<size; i+=p) alive[i]=0;
        }
      }
      for (u64 i=0; i<size; ++i) {
        if (!alive[i]) continue;
        ++after_sieve;
        u128 n=u128(base)*(t+i*wheel);
        unsigned k=failing_shift(n,primes);
        if (!k) std::cout<<"UNRESOLVED "<<decimal(n)<<'\n';
        else { ++killed; max_shift=std::max(k,max_shift); }
      }
    }
  }
  std::cout<<"interval ("<<decimal(low)<<", "<<decimal(high)<<"]\n"
           <<"multiples of 360360 "<<(last>=first ? last-first+1 : 0)<<"\n"
           <<"after 17,19,23,29 "<<wheel_count<<"\n"
           <<"after all 13-shift filters "<<after_sieve<<"\n"
           <<"excluded by factorization "<<killed<<"\n"
           <<"largest shift in factorization stage "<<max_shift<<"\n"
           <<"unresolved "<<after_sieve-killed<<"\n";
  return after_sieve==killed ? 0 : 1;
}
