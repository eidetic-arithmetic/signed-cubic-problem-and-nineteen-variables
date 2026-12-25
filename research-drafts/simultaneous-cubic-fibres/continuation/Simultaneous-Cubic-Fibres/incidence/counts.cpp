// c++ -std=c++17 -O3 counts.cpp -o counts
#include <iostream>
#include <vector>
#include <array>
#include <cassert>
#include <cstdint>
#include <cmath>
using namespace std;
using U=uint64_t;
using W=__uint128_t;
U power(U a,U n,U m){
 U r=1;
 while(n){
  if(n&1) r=(m<=UINT32_MAX?r*a%m:U(W(r)*a%m));
  a=(m<=UINT32_MAX?a*a%m:U(W(a)*a%m)); n>>=1;
 }
 return r;
}
bool inert(U p){return p%3==1 && power(2,(p-1)/3,p)!=1;}
struct State {
 U rem;
 int bad, split; U least;
 void add(U p, U z){
  if(p%3!=1)return;
  if(inert(p)){bad+=1+(p<=z); if(!least)least=p;}
  else if(p>z) ++split;
 }
};
int main(int argc,char**argv){
 cout<<"X,F,P,C,K,S1,D,R"<<endl;
 for(int arg=1;arg<argc;arg++){
  U X=stoull(argv[arg]); assert(100<=X && X<=10000000000ULL);
  U z=1;while((z+1)*(z+1)*(z+1)*(z+1)*(z+1)<=X) ++z;
  U B=sqrt(2*X)+1;
  vector<bool> composite(B+1); vector<U> primes;
  for(U p=2;p<=B;p++) if(!composite[p]){
   for(U k=p*p;k<=B;k+=p)composite[k]=1;
   if(p>3)primes.push_back(p);
  }
  U first=(X-3)/108+1,end=(2*X-3)/108+1;
  long long F=0,P=0,D=0,R=0;
  long long C=0,S[3]={},K[3]={};
  const U block=1<<17;
  vector<array<State,3>> v(block);
  for(U l=first;l<end;l+=block){
   U len=min(block,end-l);
   for(int i=0;i<3;i++){
    U A=108/(3-i);
    for(U j=0;j<len;j++)v[j][i]={A*(l+j)+1,0,0,0};
    for(U p:primes){
     if(p*p>A*(l+len-1)+1)break;
     U j=(2*p-power(A,p-2,p)-l%p)%p;
     for(;j<len;j+=p){
      State &s=v[j][i];
      s.add(p,z);s.rem/=p;while(s.rem%p==0){s.rem/=p;if(inert(p)) ++s.bad;}
     }
    }
   }
   for(U j=0;j<len;j++){
    int bad=0;
    for(int i=0;i<3;i++){
     auto &s=v[j][i];if(s.rem>1)s.add(s.rem,z);

     bad+=s.bad;
    }
    int a=0;bool ok=true;
    for(auto &s:v[j]){
      a+=!s.bad;
      if(s.least&&s.least<=z)ok=false;
    }
    if(ok){F+=a;P+=a*(a-1)/2;D+=a==1;R+=a==2&&bad>1;}
    if(!bad){C++;for(auto &s:v[j])K[0]+=s.split;}
    if(bad==1)S[0]++;
   }
  }
  assert(F==3*C+2*S[0]+D+2*R && P==3*C+S[0]+R);
  cout<<X<<","<<F<<","<<P<<","<<C<<","<<K[0]<<","<<S[0]<<","<<D<<","<<R<<endl;
 }
}
