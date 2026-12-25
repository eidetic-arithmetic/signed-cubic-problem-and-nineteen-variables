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
 cout<<"X,h16,h14pct,region,positive,negative_abs,net,H,ratio,pass_if_total,z16,z2,split_hits_one,split_hits_two,inert_hits_one,inert_hits_two\n";
 for(int arg=1;arg<argc;arg++){
  U X=stoull(argv[arg]); assert(100<=X && X<=10000000000ULL);
  U z=1;while((z+1)*(z+1)*(z+1)*(z+1)*(z+1)<=X) ++z;
  U h16=1,h14=1;
  auto pow16=[](U x){W t=1;for(int i=0;i<16;++i)t*=x;return t;};
  while(pow16(h16+1)<=X)h16++;
  // Smallest X with q^50 <= X^7 for q = 2,...,25
  U limits[]={142,2559,19973,98321,361596,1087464,2822558,6546632,13894955,27448536,51101950,90518684,153684061,251565946,398893555,615064792,925192662,1361301405,1963683078,2782425430,3879121964,5328775209,7221904257,9666867730};
  for(U limit:limits) if(X>=limit)h14++;
  // Region R combines the upper endpoint with the middle range.
  long long pos[3]={},neg[3]={},hits[3][4]={};
  U B=sqrt(2*X)+1;
  vector<bool> composite(B+1); vector<U> primes;
  W num=X,den=108;
  for(U p=2;p<=B;p++) if(!composite[p]){
   for(U k=p*p;k<=B;k+=p)composite[k]=1;
   if(p>3)primes.push_back(p);
   if(p<=z&&inert(p)){num*=p-3;den*=p;}
  }
  U first=(X-3)/108+1,end=(2*X-3)/108+1;
  long long Z16=0,Z=0;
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
    for(auto &s:v[j]) if(s.rem>1)s.add(s.rem,z);
    for(int i=0;i<3;i++){
     auto &s=v[j][i], &u=v[j][(i+1)%3], &w=v[j][(i+2)%3];
     int tr=(!s.bad?2*s.split:-(s.bad==1));
     if(!tr)continue;
     U q=min(u.least?u.least:2*X+1,w.least?w.least:2*X+1);
     if(q<=h16)continue;
     Z16+=tr;
     if(q>2*X){Z+=tr;continue;}
     int g=(q<=h14?0:1);
     for(int r:{g,2}){
       if(tr>0)pos[r]+=tr;else neg[r]-=tr;
       hits[r][2*(tr<0)+(u.least&&w.least)]+=abs(tr);
     }
    }
   }
  }
  assert(pos[2]-neg[2]==Z16-Z);
  long double H=(long double)num/(long double)den;
  cout.precision(12);
  for(int r=0;r<3;r++){
   long long net=pos[r]-neg[r];
   cout<<X<<","<<h16<<","<<h14<<","<<("LRT"[r])<<","<<pos[r]<<","<<neg[r]<<","<<net<<","<<H<<","<<net/H<<",";
   if(r==2)cout<<(net<=0||W(net)*1000*den<=25*num);
   cout<<","<<Z16<<","<<Z;
   for(auto x:hits[r])cout<<","<<x;
   cout<<endl;
  }
 }
}
