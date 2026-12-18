// Exact dense offset box and narrow normal strips at the direction (2,1,1).
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>
using Z = __int128_t;
using I = long long;
struct Counts { I pairs=0, squares=0, linear=0, hits=0; };
static std::array<bool,64> sq64;
static std::array<bool,1155> sq1155;
void test(I u, I v, Counts& count) {
    ++count.pairs;
    Z A=5*u+8*v-1, B=(Z)u*u+6*(Z)u*v+2*(Z)v*v, C=(Z)u*v*(u+v)-1;
    auto root=[&](Z n,Z d){
        if (!d || n%d) return;
        Z t=n/d;
        // A zero of the expanded polynomial is exactly a zero of the surface.
        if ((A*t+B)*t+C!=0) throw std::runtime_error("root mismatch");
        for (Z x : {0, 1, 2})
            if ((A*x+B)*x+C!=(2*x+u)*(x+v)*(3*x+u+v)-6*x*x*x-x*x-1)
                throw std::runtime_error("expansion mismatch");
        ++count.hits;
        std::cout<<"hit, t="<<(I)t<<" u="<<u<<" v="<<v<<"\n";
    };
    if (!A) {++count.linear; root(-C,B); return;}
    Z D=B*B-4*A*C;
    if (D<0 || !sq64[(unsigned)(D%64)] || !sq1155[(unsigned)(D%1155)]) return;
    Z s=(Z)std::sqrt((long double)D);
    while(s*s>D) --s;
    while((s+1)*(s+1)<=D) ++s;
    if(s*s!=D) return;
    ++count.squares; root(-B+s,2*A);
    if(s) root(-B-s,2*A);
}
int main(){
    for(int i=0;i<1155;++i){sq64[(i*i)%64]=true; sq1155[(i*i)%1155]=true;}
    Counts box,strip;
    for(I u=-6000;u<=6000;++u) for(I v=-6000;v<=6000;++v) test(u,v,box);
    for(I d=-8;d<=8;++d) for(I k=-1000000;k<=1000000;++k){
        I u=-3*(d+1)+8*k, v=2*(d+1)-5*k;
        if(std::abs(u)>6000 || std::abs(v)>6000) test(u,v,strip);
    }
    for(auto c : {box,strip})
        std::cout<<"pairs "<<c.pairs<<" square discriminants "<<c.squares
                 <<" linear cases "<<c.linear<<" integral roots "<<c.hits<<"\n";
}
