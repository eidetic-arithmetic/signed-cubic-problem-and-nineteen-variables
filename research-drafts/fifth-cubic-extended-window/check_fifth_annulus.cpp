// g++ -std=c++17 -O3 -fopenmp check_fifth_annulus.cpp -o annulus
// ./annulus EXCLUSIVE_LOW INCLUSIVE_HIGH THREADS
// Enumerate the norm rows for both signs of x. The optional fourth argument
// omits the character at 53 to give an independent check of its effect.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include <omp.h>
using Int = std::int64_t;
using Wide = __int128_t;
Int root(Wide n) {
    if(n<0) throw std::invalid_argument("negative square-root bound");
    Int v=std::sqrt(static_cast<long double>(n));
    while(Wide(v+1)*(v+1)<=n) ++v;
    while(Wide(v)*v>n) --v;
    return v;
}
Int ceil_root(Int n) {
    return n <= 0 ? 0 : root(n-1)+1;
}
Int inv(Int a,Int b) {
    Int old=a,r=b,p=1,q=0;
    while(r){Int k=old/r,t=old-k*r,w=p-k*q;old=r;r=t;p=q;q=w;}
    return old!=1 ? -1 : (p%b+b)%b;
}
int main(int argc,char** argv) {
    if(argc != 4 && argc != 5) return 2;
    const bool use_character = argc == 4;
    if(!use_character && std::string(argv[4]) != "--without-53") return 2;
    Int low=std::stoll(argv[1]),high=std::stoll(argv[2]);
    int threads=std::stoi(argv[3]);
    if(low<0||high<=low||high>100000000000LL||threads<1) return 2;
    // Each entry lists exactly the a residues admissible for b modulo 3*53
    // and the sign of x. Retain 3x-1 divisible by 53 for either sign.
    constexpr Int Q=3*4*53;
    std::array<std::array<std::vector<int>,2>,159> residues;
    std::array<bool,53> qr{};
    for(int n=1;n<53;++n) qr[n*n%53]=true;
    for(int b=0;b<159;++b) for(int a=2;a<Q;a+=4) {
        int x=a*a-2*b*b,s=((3*x-1)%53+53)%53;
        if((x%3+3)%3!=1)continue;
        for(int positive=0;positive<2;++positive) if(!use_character || !s || qr[s]==bool(positive))
            residues[b][positive].push_back(a);
    }
    Int pos=0,neg=0,rows=0,hits=0;
    const Int bmax=root(high),amax=root(2*high);
    #pragma omp parallel for num_threads(threads) schedule(dynamic,32) reduction(+:pos,neg,rows,hits)
    for(Int b=1;b<=bmax;b+=2) {
        Int twice=2*b*b;
        for(int positive=0;positive<2;++positive) {
            Int mn=positive?twice+low+1:twice-high;
            Int mx=positive?twice+high:twice-low-1;
            if(mx<0)continue;
            Int amin=std::max<Int>(2,ceil_root(mn)),end=std::min(amax,root(mx));
            if(amin>end)continue;
            for(Int offset=amin/Q*Q;offset<=end;offset+=Q) {
                for(int r:residues[b%159][positive]) {
                    Int a=offset+r;
                    if(a<amin||a>end)continue;
                    Int d=inv(a,b);
                    if(d<0)continue;
                    ++rows;
                    Int x=a*a-twice,h=std::abs(x);
                    if((x*d-a)%b || h<=low || h>high) throw std::logic_error("row invariant");
                    Int yp=(((x*d-a)/b)%h+h)%h;
                    for(Int y=yp-h;y<=h;y+=h) {
                        if((y%4+4)%4!=2) continue;
                        if(positive) ++pos; else ++neg;
                        Wide ym=Wide(y)*y-2;
                        if(ym%x)throw std::logic_error("divisibility");
                        Wide square=Wide(x)*x-3*Wide(y)*y+ym/x;
                        if(square<0)continue;
                        Int z=root(square);
                        if(Wide(z)*z==square) {
                            if((3*x-1)*Wide(y)*y+x*Wide(z)*z!=Wide(x)*x*x-2)
                                throw std::logic_error("false point");
                            ++hits;
                            #pragma omp critical
                            std::cout<<"HIT "<<x<<" "<<y<<" "<<z<<"\n";
                        }
                    }
                }
            }
        }
    }
    std::cout<<"abs(x) in ("<<low<<","<<high<<"] primitive rows "<<rows
             <<" positive tests "<<pos<<" negative tests "<<neg<<" hits "<<hits<<"\n";
}
