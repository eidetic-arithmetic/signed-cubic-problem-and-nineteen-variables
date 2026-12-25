// Exact local acceptance for x^3 - 2 y^3 = -binom(t,3).
// C++17, no external libraries. See README.md for the two output tables.
#include <algorithm>
#include <array>
#include <string>
#include <cstdint>
#include <iostream>
#include <iomanip>
#include <set>
#include <vector>
#include <stdexcept>
using namespace std;
using U=uint64_t;
using I=uint32_t;

bool inert(I p) { // p is already known to be prime, p>=5
    if (p%3!=1) return false;
    U x=2, r=1;
    for(I a=(p-1)/3; a; a>>=1,x=x*x%p) if(a&1) r=r*x%p;
    return r!=1;
}
I strip(I& a, I p) { // positive a only
    I e=0;
    while (a%p==0) { a/=p; ++e; }
    return e;
}
// n=|t-1|>=2. Work with the three factors to avoid cubic overflow.
unsigned small(I n) {
    I a=n-1,b=n,c=n+1;
    I v2=strip(a,2)+strip(b,2)+strip(c,2)-1;
    a=n-1; b=n; c=n+1;
    I v3=strip(a,3)+strip(b,3)+strip(c,3)-1;
    I u=(a%9)*(b%9)*(c%9)*5%9; // inverse of 2 mod 9
    bool ok3=v3%3==1 || (v3%3==0 && (u==1||u==2||u==7||u==8));
    return (v2%3!=2)+2*ok3;
}
I root(I x, unsigned k) {
    I a=1;
    auto le=[=](U b){U v=1; for(unsigned i=0;i<k;i++) if((v*=b)>x) return false; return true;};
    while(le(a+1)) ++a;
    return a;
}
// floor(X^(4/9)). Represent X^4 and a^9 as four base-10^9 digits.
// A fifth limb allows the endpoint X=10^9 and the first overshoot.
array<U,5> digits(I base,int exponent) {
    array<U,5> a={0,0,0,0,1};
    while(exponent--) {
        U carry=0;
        for(int i=4;i>=0;--i) {
            U t=a[i]*base+carry;
            a[i]=t%1000000000;
            carry=t/1000000000;
        }
        if(carry) throw overflow_error("cutoff out of range");
    }
    return a;
}
I four_ninths(I X) {
    auto limit=digits(X,4);
    I a=1;
    while(digits(a+1,9)<=limit) ++a;
    return a;
}
set<I> cuts(I X) {
    set<I> z={3,7,13,31,97,997,9973,X+2};
    z.insert(max(3u,four_ninths(X)));
    for(unsigned k=2;k<=8;k++) z.insert(max(3u,root(X,k)));
    for(auto it=z.upper_bound(X+2);it!=z.end();) it=z.erase(it);
    return z;
}
int main(int argc,char**argv) {
    // With a single custom bound also report smaller decimal checkpoints.
    U arg=argc==1?1000000:stoull(argv[1]);
    if(arg<3||arg>1000000000||argc>3||(argc==3&&arg>1000000))
        throw invalid_argument("usage: enumerate X [dump]  (3..10^9, dump up to 10^6)");
    I X=arg,N=X+2;
    vector<I> bounds;
    for(I b=100;b<X;b*=10) bounds.push_back(b);
    bounds.push_back(X);
    set<I> all;
    for(I b:bounds) {auto z=cuts(b); all.insert(z.begin(),z.end());}
    vector<I> z(all.begin(),all.end());
    constexpr unsigned pass=127, any=128;
    if(z.size()>=pass) throw runtime_error("too many cutoffs");
    // Low 7 bits = first cutoff index detecting an offending prime.
    // High bit records even inert divisors of exponent divisible by three.
    vector<uint8_t> mark(N+1,pass);
    vector<uint8_t> omega(N+1,0); // # offending primes, even 2^30 > N
    vector<I> primes;
    {
        vector<bool> composite(N/2+1,false); // odd indices only
        for(I p=3;p<=N;p+=2) if(!composite[p/2]) {
            if(U(p)*p<=N)
                for(I j=p*p;j<=N;j+=2*p) composite[j/2]=true;
            if(p>=5 && inert(p)) primes.push_back(p);
        }
    }
    vector<long double> density;
    long double prod=(9.L/14)*(9.L/13);
    size_t j=0;
    for(I c:z) {
        while(j<primes.size()&&primes[j]<=c) {
            long double p=primes[j++];
            prod*=1-3*(p+1)/(p*p+p+1);
        }
        density.push_back(prod);
    }
    // Descending p overwrites larger failures. Exponents >=3 need care.
    for(auto it=primes.rbegin();it!=primes.rend();++it) {
        I p=*it;
        unsigned tag=any+unsigned(lower_bound(z.begin(),z.end(),p)-z.begin());
        if(U(p)*p>N/p) {
            for(I m=p;m<=N;m+=p) { mark[m]=tag; ++omega[m]; }
        } else {
            I k=1;
            for(I m=p;m<=N;m+=p,++k) {
                I h=k;
                if(k%(p*p)!=0 || (1+strip(h,p))%3) { mark[m]=tag; ++omega[m]; }
                else mark[m]|=any;
            }
        }
    }
    // Histogram indexed by first failing cutoff and number of failing primes.
    // The last bin aggregates 3 or more. Index 4 stores a first moment.
    vector<array<U,5>> hist(pass+1);
    U ok2=3,ok3=3,both=3,strict=0;
    hist[pass][0]=3; // t=0,1,2, excluded from strict count
    auto add=[&](I n,I mult) {
        auto s=small(n);
        ok2+=mult*(s&1); ok3+=mult*(s>>1);
        if(s!=3 && argc<3) return;
        unsigned a=mark[n-1],b=mark[n],c=mark[n+1];
        bool clean=((a|b|c)&any)==0;
        unsigned i=min({a&pass,b&pass,c&pass});
        unsigned k=omega[n-1]+omega[n]+omega[n+1];
        if(argc==3) cout<<n<<' '<<s<<' '<<(i==pass?0:z[i])<<' '<<clean<<' '<<k<<'\n';
        if(s!=3) return;
        both+=mult; strict+=mult*clean;
        hist[i][min(k,3u)]+=mult;
        hist[i][4]+=mult*k;
    };
    if(argc<3) cout<<"X,z,pass2,pass3,both,accepted,full,strict_nonzero,tail1,tail2,tail3plus,tail_sum,haar\n";
    I start=2;
    for(I B:bounds) {
        // t=1-n occurs for n<=B+1, t=1+n for n<=B-1.
        for(I n=start;n<=B-1;n++) add(n,2);
        start=B;
        if(argc==3 && B!=X) continue;
        auto H=hist; U A=ok2,C=ok3,D=both,E=strict;
        add(B,1); add(B+1,1);
        if(argc<3) for(I cut:cuts(B)) {
            size_t idx=lower_bound(z.begin(),z.end(),cut)-z.begin();
            U f[5]={};
            for(size_t i=idx+1;i<=pass;i++) for(int r=0;r<5;r++) f[r]+=hist[i][r];
            cout<<B<<','<<cut<<','<<ok2<<','<<ok3<<','<<both<<','<<f[0]+f[1]+f[2]+f[3]
                <<','<<f[0]<<','<<strict<<','<<f[1]<<','<<f[2]<<','
                <<f[3]<<','<<f[4]<<','<<setprecision(15)<<density[idx]<<'\n';
        }
        hist=H; ok2=A; ok3=C; both=D; strict=E;
    }
}
