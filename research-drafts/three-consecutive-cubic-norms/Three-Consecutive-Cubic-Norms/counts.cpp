// Segmented exact counts at t=108u+3. GCC or Clang, C++17.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
using U=uint64_t;
using W=__uint128_t;
U power(U a,U n,U p){
 U r=1;
 while(n){
  if(n&1) r=W(r)*a%p;
  a=W(a)*a%p;n>>=1;
 }
 return r;
}
struct State {
 U rem,first=0,fail=0,mult=1;
 void add(U p,int e){
  if(p%3==2)mult*=1+e/2;
  else if(power(2,(p-1)/3,p)==1)mult*=(e+1)*(e+2)/2;
  else {
   if(!first)first=p;
   if(e%3 && !fail)fail=p;
  }
 }
};
string dec(W n){return n<10?string(1,'0'+n):dec(n/10)+char('0'+n%10);}
int main(int argc,char**argv){
 cout<<"X,mode,s,z,N,F,P,C,D1,score,ideal_triples\n";
 for(int arg=1;arg<argc;arg++){
  U X=stoull(argv[arg]); assert(100<=X && X<=10000000000ULL);
  U B=1;while(B*B<=2*X)++B;
  vector<bool> composite(B+1);vector<U> primes;
  for(U p=2;p<=B;p++)if(!composite[p]){
   for(U k=p*p;k<=B;k+=p)composite[k]=true;
   if(p>3)primes.push_back(p);
  }
  U z[6]={},cnt[2][6][4]={};
  for(int s=2;s<=5;s++)for(;;){
   W y=1;for(int k=0;k<s;k++)y*=z[s]+1;
   if(y>X)break;
   ++z[s];
  }
  W weight[2]={};
  U first=(X-3)/108+1,end=(2*X-3)/108+1;
  const U block=1<<15;
  vector<array<State,3>> v(block);
  for(U l=first;l<end;l+=block){
   U len=min(block,end-l);
   for(int i=0;i<3;i++){
    U A=108/(3-i);
    for(U j=0;j<len;j++)v[j][i]={A*(l+j)+1};
    for(U p:primes){
     if(p*p>A*(l+len-1)+1)break;
     U j=(2*p-power(A,p-2,p)-l%p)%p;
     for(;j<len;j+=p){
      auto &a=v[j][i];int e=0;
      do{a.rem/=p;e++;}while(a.rem%p==0);
      a.add(p,e);
     }
    }
   }
   for(U j=0;j<len;j++){
    W m=1;
    for(auto &a:v[j]){if(a.rem>1)a.add(a.rem,1);m*=a.mult;}
    for(int mode=0;mode<2;mode++){
     U least=2*X+1;int h=0;
     for(auto &a:v[j]){
      U r=mode?a.fail:a.first;
      if(r)least=min(least,r);else ++h;
     }
     if(h==3)weight[mode]+=m;
     for(int s=2;s<=5;s++)if(least>z[s])cnt[mode][s][h]++;
    }
   }
  }
  for(int mode=0;mode<2;mode++)for(int s=5;s>=2;s--){
   auto c=cnt[mode][s];U F=c[1]+2*c[2]+3*c[3],P=c[2]+3*c[3];
   long long score=2LL*(long long)P-(long long)F;
   assert(score==3LL*(long long)c[3]-(long long)c[1]);
   cout<<X<<","<<(mode?"full":"strict")<<","<<s<<","<<z[s]<<","<<c[0]+F-P+c[3]<<","<<F<<","<<P<<","<<c[3]<<","<<c[1]<<","<<score<<","<<dec(weight[mode])<<endl;
  }
 }
}
