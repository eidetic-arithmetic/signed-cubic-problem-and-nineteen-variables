// g++ -O3 -march=native -std=c++17 tangent.cpp -lgmpxx -lgmp -o /tmp/tangent
// /tmp/tangent FIRST LAST   inclusive bounds on |8y+5z-18x-1|, from 1 to 1000000
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <gmpxx.h>
#include <iostream>
#include <vector>

using I = long;
using Z = mpz_class;
using Mask = std::uint64_t;
static_assert(sizeof(I) >= 8);
constexpr int block = 256;
constexpr I step = 7938;
static I rows, words, local, exact, companion, hits;

// The true v values are v0(d) + step*n. Use x,e=(y-1)/3,f=(z-1)/3
// to tabulate necessary simultaneous residues of d/3 and n.
I v0(I d) {
    I j0 = -11*(d+1);
    return 3087*d+400*d*d+2940*d*j0-21609*j0*j0+3087;
}
I red(I a, I p) { return (a%p+p)%p; }
struct Filter {
    const int p;
    std::vector<std::vector<Mask>> table;
    explicit Filter(int p) : p(p), table(p, std::vector<Mask>(p+block)) {
        std::vector<std::vector<bool>> good(p, std::vector<bool>(p));
        for (I x=0; x<p; ++x) for (I e=0; e<p; ++e) for (I f=0; f<p; ++f) {
            I y=1+3*e, z=1+3*f;
            if ((y*z*(y+z)-(6*x+1)*x*x-1)%p) continue;
            I t=4+8*e+5*f-6*x, r=8+15*e+9*f-11*x;
            I n=21*x*t+20*t*r+1078*(3*t+1)*r-882*r*r;
            good[red(t,p)][red(n,p)] = true;
        }
        for (int t=0; t<p; ++t) {
            auto &a = table[t];
            for (int i=0; i<64*p; ++i)
                if (good[t][i%p]) a[i/64] |= Mask(1)<<(i%64);
            for (int i=p; i<p+block; ++i) a[i]=a[i-p];
        }
    }
    const Mask *row(I t) const { return table[red(t,p)].data(); }
};

constexpr int primes[]={64,49,25,9,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103};
constexpr int count = sizeof(primes)/sizeof(*primes);
std::vector<Filter> filters;

// For the large-root branch s=v. For the other branch s=-w.
void recover(I d, I s, bool second) {
    if (second) ++companion;
    else ++exact;
    const Z D=d, S=s;
    const Z A=21609*S;
    const Z B=-D*(5880*S+6723780*D*D-9075780);
    const Z C=S*(S+2287*D*D-3087)-D*(-2101723*D*D*D+8294769*D+3093933402L);
    const Z disc=B*B-4*A*C;
    if (!mpz_perfect_square_p(disc.get_mpz_t())) return;
    Z h;
    mpz_sqrt(h.get_mpz_t(),disc.get_mpz_t());
    for (I sign : {1,-1}) {
        const Z num=-B+sign*h;
        if (num%(2*A)!=0) continue;
        const Z j=num/(2*A);
        Z un;
        if (second) un=-S-D*(2687*D-2940*j);
        else un=S-400*D*D-2940*D*j+21609*j*j-3087;
        if (un%(3087*D)!=0) continue;
        const Z u=un/(3087*D);
        if ((u-1)%18!=0 || (u+D+5*j)%18!=0) continue;
        const Z x=(u-1)/18, y=(u+D+5*j)/18, z=2*y-j;
        if (y*z*(y+z)!=(6*x+1)*x*x+1) continue;
        std::cout<<"point "<<x<<" "<<y<<" "<<z<<std::endl;
        ++hits;
    }
}

void search(I d, I limit) {
    const I t=d/3;
    assert(d==3*t && d!=0);
    const I c=v0(d);
    const I w0=3087+2687*d+32340*(d+1);
    for (I q=-17; q<=17; ++q)
        if (q && (q-w0)%2646==0) recover(d,-d*q,true);

    const I first=(-limit-c+red(limit+c,step))/step;
    const I last=(limit-c-red(limit-c,step))/step;
    if (last<first) return;
    ++rows;
    const Mask *tab[count];
    for (int i=0; i<count; ++i) tab[i]=filters[i].row(t);
    const Mask mask=tab[0][0];
    if (!mask || std::none_of(tab[2],tab[2]+25,[](Mask m){return m!=0;})) return;
    const I end=(last-red(last,64))/64+1;
    for (I base=(first-red(first,64))/64; base<end; base+=block) {
        alignas(64) Mask bits[block];
        const int len=std::min<I>(block,end-base);
        words+=len;
        const Mask *part[10];
        for (int i=1; i<10; ++i) part[i]=tab[i]+red(base,primes[i]);
        for (int k=0; k<len; ++k)
            bits[k]=mask&part[1][k]&part[2][k]&part[3][k]&part[4][k]&part[5][k]
                        &part[6][k]&part[7][k]&part[8][k]&part[9][k];
        for (int k=0; k<len; ++k) {
            Mask b=bits[k];
            if (!b) continue;
            I idx=base+k;
            ++local;
            for (int i=10; b && i<count; ++i) b&=tab[i][red(idx,primes[i])];
            for (; b; b&=b-1) {
                const I n=64*idx+__builtin_ctzll(b);
                if (n<first || n>last) continue;
                const I v=c+step*n;
                if (v) recover(d,v,false);
            }
        }
    }
}

int main(int argc, char **argv) {
    if (argc!=3) return 2;
    I a=std::stol(argv[1]), b=std::stol(argv[2]);
    if (a<1 || b<a || b>1000000) return 2;
    for (int p : primes) filters.emplace_back(p);
    I root=1;
    for (I D=a+red(-a,3); D<=b; D+=3) {
        while(root*root<D) ++root;
        const I lim=21*D*D*root/100000;
        search(D,lim);
        search(-D,lim);
    }
    std::cout<<"D "<<a<<" "<<b<<" rows "<<rows<<" words "<<words
             <<" local "<<local<<" exact "<<exact<<" companion "<<companion
             <<" hits "<<hits<<std::endl;
}
