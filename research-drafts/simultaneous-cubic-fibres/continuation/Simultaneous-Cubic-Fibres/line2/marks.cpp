// c++ -std=c++17 -O3 marks.cpp -o marks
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
 cout<<"X,z,inputs,C,S1_0,S1_1,S1_2,K_0,K_1,K_2,Z2,H,Z_over_H,pass,Z10,Z16,Z_low_25,Z_mixed_25,Z_triple_25\n";
 for(int arg=1;arg<argc;arg++){
  U X=stoull(argv[arg]); assert(100<=X && X<=10000000000ULL);
  U z=1;while((z+1)*(z+1)*(z+1)*(z+1)*(z+1)<=X) ++z;
  U h10=1,h16=1,h75=1;
  auto powerLE=[&](U x,int e){W prod=1;while(e--)prod*=x;return prod<=X;};
  while(powerLE(h10+1,10))h10++;
  while(powerLE(h16+1,16))h16++;
  W cube=W(X)*X*X;
  U hi=X;
  while(hi>h75+1){U mid=(hi+h75)/2;W sq=W(mid)*mid;
    if(sq<=cube/sq)h75=mid;else hi=mid;}
  U B=sqrt(2*X)+1;
  vector<bool> composite(B+1); vector<U> primes;
  W num=X,den=108;
  for(U p=2;p<=B;p++) if(!composite[p]){
   for(U k=p*p;k<=B;k+=p)composite[k]=1;
   if(p>3)primes.push_back(p);
   if(p<=z&&inert(p)){num*=p-3;den*=p;}
  }
  U first=(X-3)/108+1,end=(2*X-3)/108+1;
  long long Z10=0,Z16=0,low=0,mixed=0,triple=0,C=0,S[3]={},K[3]={},Z=0;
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
    int bad=0,idx=0;
    for(int i=0;i<3;i++){
     auto &s=v[j][i];if(s.rem>1)s.add(s.rem,z);
     if(s.bad)idx=i;
     bad+=s.bad;
    }
    for(int i=0;i<3;i++){
     auto &s=v[j][i], &u=v[j][(i+1)%3], &w=v[j][(i+2)%3];
     int trace=(!s.bad?2*s.split:-(s.bad==1));
     U q=min(u.least?u.least:end+2*X,w.least?w.least:end+2*X);
     if(q>h10)Z10+=trace;
     if(q>h16)Z16+=trace;
     int a=4*(!u.least||u.least>h75), b=4*(!w.least||w.least>h75);
     int f=5*(!u.bad)-a,g=5*(!w.bad)-b;
     low+=trace*a*b;mixed+=trace*(a*g+f*b);triple+=trace*f*g;
    }
    if(!bad){C++;for(int i=0;i<3;i++)K[i]+=v[j][i].split;}
    if(bad==1)S[idx]++;
   }
  }
  cout<<X<<","<<z<<","<<end-first<<","<<C;
  for(auto s:S){cout<<","<<s;Z-=s;}
  for(auto k:K){cout<<","<<k;Z+=2*k;}
  assert(low+mixed+triple==25*Z);
  long double H=(long double)num/(long double)den;
  cout.precision(12);
  cout<<","<<Z<<","<<H<<","<<Z/H<<","<<(Z>=0||W(-Z)*1000*den<=27*num)<<","<<Z10<<","<<Z16<<","<<low<<","<<mixed<<","<<triple<<endl;
 }
}
