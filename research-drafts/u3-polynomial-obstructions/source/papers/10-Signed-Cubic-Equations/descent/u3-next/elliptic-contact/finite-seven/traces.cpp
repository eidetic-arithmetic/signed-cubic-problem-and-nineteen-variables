#include <algorithm>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <vector>
using namespace std;

constexpr int P=998244353;
int mod_pow(int a,int b) {
    int ans=1;
    while(b){if(b&1)ans=1LL*ans*a%P; a=1LL*a*a%P; b>>=1;}
    return ans;
}
static int add7(int a,int b) {return a+b>=7 ? a+b-7:a+b;}
static int plus7(int a,int b) {return a+(b+a%7>=7 ? b-7:b);}
void dft(vector<int>& A,bool inverse=false) {
    // DFT on the additive group of the finite field, one digit at a time.
    int w=mod_pow(3,(P-1)/7);
    assert(w!=1 && mod_pow(w,7)==1);
    if(inverse) w=mod_pow(w,6);
    int x[7][7];
    for(int i=0;i<7;i++)for(int j=0;j<7;j++)x[i][j]=mod_pow(w,i*j);
    int n=A.size();
    for(int step=1;step<n;step*=7){
        for(int pos=0;pos<n;pos+=7*step){
            for(int j=0;j<step;j++){
                int y[7];
                for(int i=0;i<7;i++){
                    long long s=0;
                    for(int k=0;k<7;k++)s+=1LL*x[i][k]*A[pos+j+step*k];
                    y[i]=s%P;
                }
                for(int k=0;k<7;k++)A[pos+j+step*k]=y[k];
            }
        }
    }
    if(inverse){int in=mod_pow(n,P-2); for(int&v:A)v=1LL*v*in%P;}
}

struct field {
    // Elements are encoded by base-seven digits modulo T^n + s(T).
    int n,q=1,s=0;
    vector<int>cube;
    vector<signed char>chi;
    int add(int a,int b) const{
        int v=0;
        for(int i=1;a|b;i*=7){v+=add7(a%7,b%7)*i;a/=7;b/=7;}
        return v;
    }
    int sc(int a,int c) const {
        int v=0;
        for(int i=1;a;i*=7,a/=7)v+=((a%7)*c%7)*i;
        return v;
    }
    int mul(int a,int b) const {
        int v=0;
        for(;b;b/=7){v=add(v,sc(a,b%7)); int h=a/(q/7);a=a*7%q;a=add(a,sc(s,6*h%7));}
        return v;
    }
    field(int d):n(d){
        int table[]={0,0,10,8,8,10,50,53,10}; s=table[n];
        for(int i=0;i<n;i++)q*=7;
        cube.resize(q);chi.resize(q);
        if(d==1){for(int i=0;i<7;i++){cube[i]=i*i*i%7;chi[i]=(i==0?0:(cube[i]==1?1:-1));} return;}
        // Powers of a primitive element give the cube and character tables.
        int gen=7;
        for(;;gen++){
            vector<int> orbit={1};
            int a=gen;
            while(a!=1){orbit.push_back(a);a=mul(a,gen);}
            if(int(orbit.size())==q-1){
                auto check = orbit;
                sort(check.begin(), check.end());
                for(int i=1;i<q;i++) assert(check[i-1]==i);
                for(int i=0;i<q-1;i++){
                    chi[orbit[i]]=(i%2? -1:1);
                    cube[orbit[i]]=orbit[3*i%(q-1)];
                }
                break;
            }
        }
    }
    void run(){
        vector<int>cnt(q),sym(q);
        for(int i=0;i<q;i++){
            ++cnt[add(sc(cube[i],6),sc(i,3))];
            sym[i]=chi[i]<0?P-1:chi[i];
        }
        // Convolve the counts of -X^3+3X with the quadratic character.
        dft(cnt); dft(sym); for(int i=0;i<q;i++)cnt[i]=1LL*cnt[i]*sym[i]%P;
        dft(cnt,true);
        for(int&t:cnt)if(t>P/2)t-=P;
        long long base=0;
        for(int i=0;i<q;i++){
            int tr=-chi[5]*chi[i]*cnt[plus7(sc(cube[i],5),1)];
            if(1LL*tr*tr>4*q)abort();
            sym[i]=tr;base+=tr;
        }
        printf("%d %lld",n,base);
        long long results[8]={};
        for(int i=0;i<q;i++){
            int a=cube[i],b=add(a,i),c=add(a,sc(i,3));
            int val[]={plus7(a,2),plus7(a,3),plus7(a,4),plus7(a,5),plus7(b,1),plus7(b,6),plus7(c,2),plus7(c,5)};
            for(int j=0;j<8;j++)results[j]+=sym[val[j]];
        }
        for(auto a:results)printf(" %lld",a-base);
        printf("\n");fflush(stdout);
    }
};
int main(){
    for(int i=1;i<=8;i++)field(i).run();
}
