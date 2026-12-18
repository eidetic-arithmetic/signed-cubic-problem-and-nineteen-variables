// g++ -std=c++17 -O3 -fopenmp hunt_third_modular.cpp -lgmpxx -lgmp -o hunt
// ./hunt 100000000 [threads]. Half-open intervals [T,T+d) for each signed anchor.
#include <algorithm>
#include <array>
#include <string>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>
#include <gmpxx.h>
#include <omp.h>

using i64 = int64_t;
using u64 = uint64_t;

using Poly = std::array<i64,4>;
using Cubic = std::array<i64,3>;
constexpr std::array<i64,6> anchors = {
    1000000000000LL, -1000000000000LL, 100000000000000LL, -100000000000000LL,
    9999999900000000LL, -10000000000000000LL};
i64 mod(i64 a,i64 p){i64 r=a%p;return r<0?r+p:r;}
i64 inv(i64 a,i64 p){
    i64 r=p,s=mod(a,p),u=0,v=1;
    while(s){i64 q=r/s; i64 z=r-q*s;r=s;s=z;z=u-q*v;u=v;v=z;}
    if(r!=1)throw std::runtime_error("nonunit inverse");
    return mod(u,p);
}
i64 eval(i64 t,i64 m){t=mod(t,m);return (((6*t+1)*t %m)*t+1)%m;}
bool allowed(i64 t){
    switch(mod(t,126)){case 5:case 7:case 25:case 43:case 61:case 77:case 95:case 113:return true;}
    return false;
}
// Work with X=6t, whose monic polynomial is X^3+X^2+36.
// All intermediate signed products here fit int64 for p <= 10^8.
template<class Wide>
Cubic mul(Cubic a,Cubic b,i64 p){
    Wide c0=Wide(a[0])*b[0], c1=Wide(a[1])*b[0]+Wide(a[0])*b[1];
    Wide c2=Wide(a[0])*b[2]+Wide(a[1])*b[1]+Wide(a[2])*b[0];
    Wide c3=Wide(a[1])*b[2]+Wide(a[2])*b[1], c4=Wide(a[2])*b[2];
    return {mod(i64((c0-36*c3+36*c4)%p),p),mod(i64((c1-36*c4)%p),p),mod(i64((c2-c3+c4)%p),p)};
}
template<class Wide>
Cubic power(Cubic a,i64 n,i64 p){
    Cubic b={1,0,0};
    while(n){if(n&1)b=mul<Wide>(a,b,p);n>>=1;if(n)a=mul<Wide>(a,a,p);}
    return b;
}
int degree(const Poly& a){for(int i=3;i>=0;--i)if(a[i])return i;return -1;}
template<class Wide>
Poly gcd_poly(Poly a,Poly b,i64 p){
    while(degree(b)>=0){
        int k=degree(b);i64 unit=inv(b[k],p);
        while(degree(a)>=k){
            int n=degree(a);i64 c=Wide(a[n])*unit%p;
            for(int i=0;i<=k;++i)a[i+n-k]=mod(a[i+n-k]-i64(Wide(c)*b[i]%p),p);
        }
        std::swap(a,b);
    }
    return a;
}
template<class Wide, class Root>
void split(Poly f,i64 p,std::vector<Root>& roots){
    int n=degree(f);
    if(n==0)return;
    if(n==1){roots.push_back(mod(i64(-Wide(f[0])*inv(f[1],p)%p),p));return;}
    for(i64 a=0;a<p;++a){
        Cubic h=power<Wide>({a,1,0},(p-1)/2,p);
        Poly g=gcd_poly<Wide>(f,{mod(h[0]-1,p),h[1],h[2],0},p);
        int j=degree(g);if(j<=0 || j>=n)continue;
        Poly q={},r=f;i64 unit=inv(g[j],p);
        for(int k=n-j;k>=0;--k){
            q[k]=Wide(r[k+j])*unit%p;
            for(int i=0;i<=j;++i)r[k+i]=mod(r[k+i]-i64(Wide(q[k])*g[i]%p),p);
        }
        if(degree(r)!=-1)throw std::runtime_error("polynomial division failed");
        split<Wide>(g,p,roots);split<Wide>(q,p,roots);return;
    }
    throw std::runtime_error("failed to split a split polynomial");
}
template<class Wide=i64, class Root=int>
std::vector<Root> prime_roots(Root p){
    std::vector<Root> r;
    if(p<70){
        for(int t=0;t<p;++t)if(!eval(t,p))r.push_back(t);
        return r;
    }
    Cubic h=power<Wide>({0,1,0},p,p);
    Poly g=gcd_poly<Wide>({36,0,1,1},{h[0],mod(h[1]-1,p),h[2],0},p);
    split<Wide>(g,p,r);
    i64 sixth=inv(6,p);
    for(Root& u:r){u=Wide(u)*sixth%p;if((Wide((6*u+1)%p)*u%p*u+1)%p)throw std::runtime_error("invalid prime root");}
    return r;
}
struct Factor{
    int p;
    std::vector<std::pair<int,std::vector<int>>> powers;
};
// One root at each fixed multiplier. The program recomputes all roots at startup.
constexpr std::array<int,3> multipliers = {10007,1000039,99999077};
constexpr std::array<int,3> marks = {2560,567898,21819351};
constexpr std::array<i64,3> balanced_anchors = {1000000000000LL,100000000000000LL,10000000000000000LL};
struct Counts{
    u64 roots=0, moduli=0, positive=0;
    std::array<u64,anchors.size()> tests={},hits={},balanced_tests={},balanced_hits={};
};
bool square_hit(mpz_class n,i64 d,mpz_class& b){
    if(n<0)n=-n;
    if(!mpz_divisible_ui_p(n.get_mpz_t(),d))throw std::runtime_error("divisibility failed");
    mpz_class disc=mpz_class(d)*d+4*(n/d);
    if(!mpz_perfect_square_p(disc.get_mpz_t()))return false;
    mpz_class h;mpz_sqrt(h.get_mpz_t(),disc.get_mpz_t());
    h-=d;
    if(mpz_odd_p(h.get_mpz_t()))return false;
    b=h/2;
    if(b<d)return false;
    if(d*b*(d+b)!=n)throw std::runtime_error("bad witness");
    return true;
}
void test_balanced(int d,int r,Counts& totals){
    // CRT roots for D=p*d, including every d <= limit coprime to p.
    for(size_t j=0;j<multipliers.size();++j){
        int p=multipliers[j];
        if(d%p==0)continue;
        i64 D=i64(p)*d;
        i64 k=mod((marks[j]-i64(r))*inv(d,p),p);
        i64 residue=r+i64(d)*k;
        for(int sign: {1,-1}){
            i64 anchor=sign*balanced_anchors[j];
            i64 t=anchor+sign*mod(sign*(residue-anchor),D);
            if(!allowed(t))continue;
            size_t index=2*j+(sign<0);
            ++totals.balanced_tests[index];
            mpz_class T=t,b;
            if(square_hit((6*T+1)*T*T+1,D,b)){
                ++totals.balanced_hits[index];
                #pragma omp critical
                std::cout<<"BALANCED HIT "<<t<<" "<<D<<" "<<b<<"\n";
            }
        }
    }
}
bool classes_only = false;
int order_sign(int d, int r) {
    // At even modulus, the order character only uses its odd part.
    int odd = d;
    while ((odd & 1) == 0) odd /= 2;
    if (odd == 1) return 1;
    i64 value = mod(mod(11LL*r - 5, odd)*r + 3, odd);
    mpz_class numerator = value;
    mpz_class denominator = odd;
    int sign = mpz_jacobi(numerator.get_mpz_t(), denominator.get_mpz_t());
    if (sign == 0) throw std::runtime_error("order character vanishes");
    return sign;
}
void test(int d,int r,Counts& totals){
    ++totals.roots;
    totals.positive += order_sign(d,r) == 1;
    if (classes_only) return;
    test_balanced(d,r,totals);
    for(size_t j=0;j<anchors.size();++j){
        i64 t=anchors[j]+mod(r-anchors[j],d);if(!allowed(t))continue;
        ++totals.tests[j];
        mpz_class T=t,b;
        if(square_hit((6*T+1)*T*T+1,d,b)){
            ++totals.hits[j];
            #pragma omp critical
            std::cout<<"HIT "<<t<<" "<<d<<" "<<b<<"\n";
        }
    }
}
std::vector<Factor> factors;
void visit(int d,int r,int stop,int limit,bool first_root,Counts& totals){
    if(first_root)++totals.moduli;
    test(d,r,totals);
    for(int k=0;k<stop && factors[k].p<=limit/d;++k){
        for(auto& [q,rs]:factors[k].powers){
            if(q>limit/d)break;
            i64 inverse=inv(d,q);
            for(size_t j=0;j<rs.size();++j){
                int z=r+i64(d)*(mod((rs[j]-i64(r))*inverse,q));
                visit(d*q,z,k,limit,first_root && j==0,totals);
            }
        }
    }
}
// Scan every prime in a closed interval that splits in both cubic fields.
// Memory depends only on the segment length and sqrt(upper), not on upper.
int split_prime_window(i64 lower, i64 upper, int threads) {
    if (lower < 2 || upper < lower || upper > 10000000000LL || threads < 1) return 2;
    std::vector<int> trial;
    for (int n=2; i64(n)*n<=upper; ++n) {
        bool prime=true;
        for (int p : trial) {
            if (i64(p)*p > n) break;
            if (n%p==0) { prime=false; break; }
        }
        if (prime) trial.push_back(n);
    }
    constexpr i64 width=262144;
    u64 primes_seen=0, split_primes=0, tests=0, hits=0;
    #pragma omp parallel for num_threads(threads) schedule(dynamic) reduction(+:primes_seen,split_primes,tests,hits)
    for (i64 start=lower; start<=upper; start+=width) {
        i64 end=std::min(upper,start+width-1);
        std::vector<unsigned char> composite(end-start+1);
        for (int p : trial) {
            if (i64(p)*p>end) break;
            i64 first=std::max(i64(p)*p,((start+p-1)/p)*p);
            for(i64 j=first; j<=end; j+=p) composite[j-start]=1;
        }
        for (i64 p=start; p<=end; ++p) {
            if (composite[p-start]) continue;
            ++primes_seen;
            if (p<=3 || p==61 || p%3!=1) continue;
            // K1 has quadratic resolvent of discriminant -244.
            // Quadratic reciprocity gives (-61/p)=(-1/p)*(p/61).
            static const auto residues=[]{
                std::array<bool,61> a{}; for(int j=1;j<61;++j) a[j*j%61]=true; return a;
            }();
            if (residues[p%61]!=(p%4==1)) continue;
            i64 n=(p-1)/3, b=122%p, t=1;
            while(n){if(n&1)t=__int128(t)*b%p; b=__int128(b)*b%p; n>>=1;}
            if(t!=1) continue;
            const auto roots=prime_roots<__int128,i64>(p);
            if(roots.size()!=3) continue;
            ++split_primes;
            for(i64 r:roots) for(i64 anchor:anchors) {
                i64 base=anchor+mod(r-anchor,p);
                if(!allowed(base)) continue;
                ++tests;
                mpz_class T=base, other;
                if(square_hit((6*T+1)*T*T+1,p,other)) {
                    ++hits;
                    #pragma omp critical
                    std::cout<<"SPLIT HIT "<<base<<" "<<p<<" "<<other<<"\n";
                }
            }
        }
    }
    std::cout<<"prime window ["<<lower<<","<<upper<<"] primes "<<primes_seen
             <<" split in both "<<split_primes<<" roots "<<3*split_primes
             <<" discriminant tests "<<tests<<" hits "<<hits<<"\n";
    return 0;
}

int main(int argc,char** argv){
    if (argc>=2 && std::string(argv[1])=="--split-prime-window") {
        if (argc!=5) return 2;
        return split_prime_window(std::stoll(argv[2]),std::stoll(argv[3]),std::stoi(argv[4]));
    }
    int limit=argc>1?std::atoi(argv[1]):1000000, threads=argc>2?std::atoi(argv[2]):4;
    if(limit<1 || limit>100000000 || threads<1)return 2;
    if (argc > 3) {
        if (std::string(argv[3]) != "--classes-only") return 2;
        classes_only = true;
    }
    omp_set_num_threads(threads);
    mpz_class x("16852584801875"),b;
    if(!square_hit(x*x*x+x*x+3*x-1,8328287793628LL,b)||b!=mpz_class("20167801990609"))
        throw std::runtime_error("Eisenberg control failed");
    std::vector<bool> composite(limit+1);
    std::vector<int> primes;
    for(int p=2;p<=limit;++p)if(!composite[p]){
        primes.push_back(p);
        if(p<=limit/p)for(int j=p*p;j<=limit;j+=p)composite[j]=true;
    }
    // Store all small prime powers. A large prime can occur only once, as the
    // largest factor, and its roots are consumed immediately in the parallel loop.
    size_t small=0;
    for(;small<primes.size() && primes[small]<=limit/primes[small];++small){
        int p=primes[small],q=p;auto rs=prime_roots(p);
        if(rs.empty())continue;
        Factor f{p,{{p,rs}}};
        while(q<=limit/p){
            int next=q*p;std::vector<int> lifted;
            for(i64 r:rs){
                int deriv=mod((18*r%p)*r+2*r,p);int v=eval(r,next)/q;
                if(deriv)lifted.push_back(r+i64(q)*mod(-v*inv(deriv,p),p));
                else if(!v)for(int i=0;i<p;++i)lifted.push_back(r+i64(q)*i);
            }
            if(lifted.empty())break;
            f.powers.emplace_back(next,lifted);rs.swap(lifted);q=next;
        }
        factors.push_back(std::move(f));
    }
    for(size_t j=0;j<multipliers.size();++j)
        if(prime_roots(multipliers[j])!=std::vector<int>{marks[j]})throw std::runtime_error("invalid multiplier root");
    // Derive the local base filter independently from every pair modulo 126.
    std::array<bool,126> represented{};
    for (int y=0; y<126; ++y)
        for (int z=0; z<126; ++z)
            represented[y*z*(y+z)%126]=true;
    for (int t=0; t<126; ++t)
        if (allowed(t)!=represented[eval(t,126)])
            throw std::runtime_error("invalid local filter");
    Counts all;visit(1,0,factors.size(),limit,true,all);
    #pragma omp parallel
    {
        Counts cnt;
        #pragma omp for schedule(dynamic,256)
        for(size_t k=small;k<primes.size();++k){
            int p=primes[k];auto roots=prime_roots(p);
            for(size_t j=0;j<roots.size();++j)visit(p,roots[j],factors.size(),limit,j==0,cnt);
        }
        #pragma omp critical
        {
            all.roots+=cnt.roots;all.moduli+=cnt.moduli;all.positive+=cnt.positive;
            for(size_t j=0;j<anchors.size();++j){all.tests[j]+=cnt.tests[j];all.hits[j]+=cnt.hits[j];all.balanced_tests[j]+=cnt.balanced_tests[j];all.balanced_hits[j]+=cnt.balanced_hits[j];}
        }
    }
    if(limit<=2500){
        Counts brute;
        u64 positive_independent = 0;
        for(int d=1;d<=limit;++d){bool seen=false;
            for(int r=0;r<d;++r)if(!eval(r,d)){
                test(d,r,brute);seen=true;
                // Recover the sign from individual prime fields by Euler's
                // criterion, independently of the Jacobi routine and the CRT.
                int n = d, sign = 1;
                while (n % 2 == 0) n /= 2;
                for (int p : primes) {
                    if (p > n) break;
                    while (n % p == 0) {
                        i64 base = mod((11LL*r-5)*r+3,p);
                        i64 power = 1;
                        for (int j=0; j<(p-1)/2; ++j) power = power*base%p;
                        if (power == p-1) sign = -sign;
                        else if (power != 1) throw std::runtime_error("invalid prime character");
                        n /= p;
                    }
                }
                positive_independent += sign == 1;
            }
            brute.moduli+=seen;
        }
        if(positive_independent != all.positive || brute.moduli!=all.moduli||brute.roots!=all.roots||brute.tests!=all.tests||brute.hits!=all.hits||brute.balanced_tests!=all.balanced_tests||brute.balanced_hits!=all.balanced_hits)
            throw std::runtime_error("brute-force cross-check failed");
    }
    std::cout<<"d <= "<<limit<<" root-bearing moduli "<<all.moduli<<" roots "<<all.roots<<"\n";
    std::cout<<"class signs: + "<<all.positive<<" - "<<all.roots-all.positive<<"\n";
    if (classes_only) return 0;
    for(size_t j=0;j<anchors.size();++j)
        std::cout<<anchors[j]<<" tests "<<all.tests[j]<<" hits "<<all.hits[j]<<"\n";
    for(size_t j=0;j<anchors.size();++j)
        std::cout<<"multiplier "<<multipliers[j/2]<<" sign "<<(j%2?-1:1)<<" tests "<<all.balanced_tests[j]<<" hits "<<all.balanced_hits[j]<<"\n";
}
