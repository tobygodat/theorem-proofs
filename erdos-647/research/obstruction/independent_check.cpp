#include <algorithm>
#include <cstdint>
#include <iostream>
#include <vector>

int main() {
    const int limit = 1 << 24;
    const int b = 82522440;
    std::vector<int> least(limit+5,0);
    for (int p=2; p*p<=limit+4; ++p) {
        if (least[p]) continue;
        for (int j=p*p; j<=limit+4; j+=p) if (!least[j]) least[j]=p;
    }
    std::vector<int> rough(limit+5,1);
    for (int n=2; n<=limit+4; ++n) {
        int p=least[n] ? least[n] : n, m=n, e=0;
        do { m/=p; ++e; } while (m%p==0);
        rough[n]=rough[m]*(p<17 ? 1 : e+1);
    }
    std::vector<int> smooth(limit+1,1);
    for (int p : {2,3,5,7,11,13}) {
        for (int64_t power=p, e=1; power<=b+limit; power*=p, ++e) {
            int64_t j=(power-b%power)%power;
            for (; j<=limit; j+=power) smooth[j]=int(smooth[j]*(e+1)/e);
        }
    }
    for (int k=1; k<=limit; ++k) {
        int forced=2*smooth[k]*rough[k]*rough[k+4];
        if (forced>k+2) { std::cerr << "failure " << k << ' ' << forced << '\n'; return 1; }
    }
    std::cout << "independent direct scan passed all " << limit << " shifts\n";
}
