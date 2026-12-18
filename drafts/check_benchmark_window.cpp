// g++ -O3 -std=c++17 check_benchmark_window.cpp -o census
// ./census 100000000; ./census 10000000000 0 fast; ./census 400 7 (shifted control)
#include <cmath>
#include <cstdint>
#include <array>
#include <cstdlib>
#include <iostream>
#include <set>
#include <tuple>
#include <string>
using I = std::int64_t;
I floor_sqrt(I n) {
    I s = static_cast<I>(std::sqrt(static_cast<long double>(n)));
    while ((s+1) <= n/(s+1)) ++s;
    while (s && s > n/s) --s;
    return s;
}
I inverse(I a, I b) {
    I x=1, y=0, r=a, s=b;
    while (s) { I q=r/s, next=r-q*s, u=x-q*y; r=s; s=next; x=y; y=u; }
    if (r!=1) return -1;
    return (x%b+b)%b;
}
using Wide = __int128_t;
I wide_sqrt(Wide n) {
    I s = static_cast<I>(std::sqrt(static_cast<long double>(n)));
    while (Wide(s+1)*(s+1) <= n) ++s;
    while (Wide(s)*s > n) --s;
    return s;
}
int main(int argc, char** argv) {
    I limit=argc>1?std::atoll(argv[1]):100000000;
    I shift=argc>2?std::atoll(argv[2]):0;
    if (limit<2 || limit>10000000000LL || std::abs(shift)>10000) return 2;
    std::set<std::tuple<I,I,I>> hits;
    // The original cubic forces x=1 mod 3 (inspection mod 9).
    // The optional fast census imposes this and a necessary mod-53 character.
    // Shifted controls and the unfiltered counts use the default mode.
    bool fast=argc>3 && std::string(argv[3])=="fast";
    if (fast && shift) return 2;
    std::array<bool,53> qr{};
    for (int i=1; i<53; ++i) qr[(i*i)%53]=true;
    I bases=0, positive=0, negative=0;
    for(I b=1; b<=floor_sqrt(limit); b+=2) {
        for(I a=2; a<=floor_sqrt(2*limit); a+=4) {
            I x=a*a-2*b*b, h=std::abs(x);
            if (h>limit) continue;
            if(fast) {
                if((x%3+3)%3!=1) continue;
                int m=(x%53+53)%53;
                // At 53 the unit character is valid off multiples of 53.
                if(m && qr[m]!=(x>0)) continue;
            }
            I d=inverse(a,b);
            if (d<0) continue;
            ++bases;
            I residue=(x*d-a)/b;
            residue=(residue%h+h)%h;
            for(I y=residue-h; y<=h; y+=h) {
                if ((y%4+4)%4!=2) continue;
                (x>0?positive:negative)++;
                Wide k=(Wide(y)*y-2)/x;
                Wide square=Wide(x)*x-3*Wide(y)*y+k+shift;
                if (square<0) continue;
                I z=wide_sqrt(square);
                if(Wide(z)*z==square) hits.emplace(x,std::abs(y),z);
            }
        }
    }
    std::cout << "limit " << limit << " shift " << shift << " primitive rows " << bases
        << " positive tests " << positive << " negative tests " << negative << " hits " << hits.size() << "\n";
    for(auto [x,y,z]:hits) std::cout<<x<<" "<<y<<" "<<z<<"\n";
}
