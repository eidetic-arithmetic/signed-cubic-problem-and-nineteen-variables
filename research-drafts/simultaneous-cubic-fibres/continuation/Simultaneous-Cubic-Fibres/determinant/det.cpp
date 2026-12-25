// Compile with g++ -std=c++17 -O3 det.cpp -o det, then use run.py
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
U cut;

struct State{
 U rem,least=0;
 U inertlist[12], marks[6];
 int chi[6], m=0, k=0, repeated=0;
 void add(U p,U z,int e){
   if(p%3!=1)return;
   bool bad=inert(p);
   if(bad){if(!least)least=p;inertlist[k++]=p;}
   if(p>z){
    if(e==1){marks[m]=p; chi[m++]=(bad?-1:2);}
    else if(!bad)repeated++;
   }
 }
};
struct Counter{
 long long pos=0,neg=0;
 void add(int x){ if(x>=0)pos+=x;else neg-=x; }
 long long sum()const{return pos-neg;}
};
struct Residue{
 Counter orig,small,strip,tail;
 int truncated(U n,const U* r,int k){
    if(!n)return 0;
    if(!k)return 1;
    return truncated(n,r,k-1)-truncated(n/r[k-1],r,k-1);
 }
 void add(U w,const U *r,int k,int v,U D,U B){
   int a=truncated(D/w,r,k),b=(!k)-a;
   U cap=B/w;
   for(int j=0;j<k;j++)cap/=r[j];
   orig.add(v*(!k));small.add(v*a);
   if(cap)strip.add(v*b);
   else tail.add(v*b);
 }
};
int main(int argc,char**argv){
 cout<<"X,component,positive,negative_abs,net,H,ratio\n";
 for(int arg=1;arg<argc;arg+=4){
  U X=stoull(argv[arg]), hi=stoull(argv[arg+1]),D=stoull(argv[arg+2]),Dp=stoull(argv[arg+3]);
  assert(100<=X&&X<=10000000000ULL);
  U z=1;while((z+1)*(z+1)*(z+1)*(z+1)*(z+1)<=X) ++z;
  U h14=1;
  // Smallest X with q^50 <= X^7 for q = 2,...,25
  U limits[]={142,2559,19973,98321,361596,1087464,2822558,6546632,13894955,27448536,51101950,90518684,153684061,251565946,398893555,615064792,925192662,1361301405,1963683078,2782425430,3879121964,5328775209,7221904257,9666867730};
  for(U limit:limits) if(X>=limit)h14++;
  Residue L,R;
  Counter h2,hn,hh,hzero,erased;
  U B=sqrt(2*X)+1;cut=B-1;assert(cut*cut<=2*X&&(cut+1)*(cut+1)>2*X);
  vector<bool> composite(B+1); vector<U> primes;
  W num=X,den=108;
  for(U p=2;p<=B;p++) if(!composite[p]){
   for(U k=p*p;k<=B;k+=p)composite[k]=1;
   if(p>3)primes.push_back(p);
   if(p<=z&&inert(p)){num*=p-3;den*=p;}
  }
  U first=(X-3)/108+1,end=(2*X-3)/108+1;
  
  const U block=1<<14;
  vector<array<State,3>> v(block);
  for(U l=first;l<end;l+=block){
   U len=min(block,end-l);
   for(int i=0;i<3;i++){
    U A=108/(3-i);
    for(U j=0;j<len;j++){auto &u=v[j][i];u.rem=A*(l+j)+1;u.least=u.m=u.k=u.repeated=0;}
    for(U p:primes){
     if(p*p>A*(l+len-1)+1)break;
     U j=(2*p-power(A,p-2,p)-l%p)%p;
     for(;j<len;j+=p){
      State &s=v[j][i];
      int e=0;do{s.rem/=p;e++;}while(s.rem%p==0);s.add(p,z,e);
     }
    }
   }
   for(U j=0;j<len;j++){
    for(auto &s:v[j]) if(s.rem>1)s.add(s.rem,z,1);

    int b=0,e=0,g=0,actual=0; bool valid=true;
    for(auto &a:v[j]){
     if(a.least&&a.least<=cut)valid=false;
     if(a.least>cut){if(a.least<=hi)b++;else e++;}
     for(int j0=0;j0<a.m;j0++)if(a.marks[j0]>cut&&a.chi[j0]==2)g++;
    }
    for(int i=0;i<3;i++){
     State &a=v[j][i];
     for(int off=1;off<3;off++){
      State &u=v[j][(i+off)%3],&f=v[j][(i+3-off)%3];
      for(int m=0;m<u.k;m++){
       U q=u.inertlist[m];
       if(q<=h14||q>hi)continue;
       U r[24];int k=0;
       for(int o=0;o<f.k;o++)if(f.inertlist[o]<q)r[k++]=f.inertlist[o];
       if(q<=cut){for(int o=0;o<m;o++)r[k++]=u.inertlist[o];}
       else if(m)continue;
       if(!k&&!a.k)erased.add(2*a.repeated);
       for(int l0=0;l0<a.m;l0++){
        U p=a.marks[l0];int ch=a.chi[l0];
        bool clean=(a.k==(ch==-1));
        if(q<=cut){
          if(clean)L.add(q,r,k,ch,D,Dp);
        }else if(p>cut){
          if(!k&&clean){h2.add(ch);actual+=ch;}
        }else{
          int t=k;
          for(int o=0;o<a.k;o++)if(a.inertlist[o]!=p)r[t++]=a.inertlist[o];
          R.add(p,r,t,ch,D,Dp);
        }
       }
      }
     }
    }
    int grouped=(valid&&b)?(2*g-e-(b>1?b:0)):0;
    assert(grouped==actual);
    hn.add(actual);
    if(b==1&&valid)hh.add(actual);else hzero.add(actual);
   }
  }
  long double H=(long double)num/den;
  auto report=[&](const char *name,const Counter &c){
   cout.precision(12);cout<<X<<","<<name<<","<<c.pos<<","<<c.neg<<","<<c.sum()<<","<<H<<","<<c.sum()/H<<endl;
  };
  report("H2",h2);report("grouped",hn);report("b1",hh);report("b2plus",hzero);report("repeated",erased);
  report("L",L.orig);report("R",R.orig);report("CL",L.tail);report("CR",R.tail);
  report("shortL",L.small);report("shortR",R.small);report("stripL",L.strip);report("stripR",R.strip);
  for(auto *a:{&L,&R})assert(a->orig.sum()==a->small.sum()+a->strip.sum()+a->tail.sum());
 }
}
