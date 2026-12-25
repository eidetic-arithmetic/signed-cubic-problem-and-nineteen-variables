// Separate cross-check of all headline counts. g++ or clang++ with __uint128_t.
// Smallest-prime-factor recurrence, plus direct 128-bit binomial targets.
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
using U=uint64_t;
using Wide=__uint128_t;
U power(U e,U p) { // 2^e mod p
    if(e==0) return 1;
    U r=power(e/2,p);
    return (r*r%p)*(e%2 ? 2 : 1)%p;
}
bool small(Wide a) { // positive binomial coefficient
    int i=0;
    while(a%2==0) {a/=2; ++i;}
    if(i%3==2) return false;
    // restore 2-adic unit contribution modulo 9 after stripping threes
    int j=0;
    while(a%3==0) {a/=3; ++j;}
    if(j%3) return j%3==1;
    U u=(U(a%9)*power(i,9))%9;
    return u==1 || u==2 || u==7 || u==8;
}
int main(int argc,char**argv) {
    U X=argc>1?stoull(argv[1]):1000000;
    if(X<3 || X>1000000000) return 1;
    U N=X+2;
    vector<uint16_t> spf(N+1);
    vector<uint8_t> fail(N+1);
    for(U i=2;i*i<=N;++i) if(!spf[i])
        for(U j=i*i;j<=N;j+=i) if(!spf[j]) spf[j]=i;
    cout<<"X,through31,full\n";
    U T=3,F=3,goal=min(X,U(100));
    unsigned last[2]={};
    for(U n=2;n<=N;++n) {
        if(!spf[n]) {
            if(n%3==1 && power((n-1)/3,n)!=1)
                fail[n]=n<=31 ? 3 : 2;
        } else {
            U p=spf[n],r=n,e=0;
            do {r/=p; ++e;} while(r%p==0);
            fail[n]=fail[r] | (e%3 ? fail[p] : 0);
        }
        if(n<3) continue;
        // D(-r)=-D(r+2). Prefix doubled, then deduct last two positive terms.
        unsigned mask=fail[n]|fail[n-1]|fail[n-2];
        if(!(mask&1) && !small(Wide(n)*(n-1)*(n-2)/6)) mask=3;
        unsigned pass=3^mask;
        T+=2*(pass&1); F+=2*(pass>>1);
        last[n%2]=pass;
        if(n==goal+2) {
            cout<<goal<<','<<T-(last[0]&1)-(last[1]&1)<<','
                <<F-(last[0]>>1)-(last[1]>>1)<<'\n';
            goal=min(X,goal*10);
        }
    }
}
