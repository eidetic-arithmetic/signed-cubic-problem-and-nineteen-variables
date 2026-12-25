// g++ -std=c++17 -O3 -fopenmp polar.cpp -o /tmp/polar
// Enumerate signed q or M windows. No coordinate cutoff. Keep assertions enabled.
#include <bits/stdc++.h>
using namespace std;
using I=long long;
using W=__int128_t;
#ifdef NDEBUG
#error Assertions required
#endif
I mod(I a,I p){a%=p;return a<0?a+p:a;}
I pw(I a,I n,I p){
    I b=1;
    for(;n;n/=2,a=a*a%p) if(n%2)b=b*a%p;
    return b;
}
I root(I a,I p){ // odd prime, return -1 for a nonsquare
    a=mod(a,p);
    if(!a)return 0;
    if(pw(a,p/2,p)!=1)return -1;
    I q=p-1;
    int s=0;
    while(q%2==0)q/=2,++s;
    I r=pw(a,(q+1)/2,p),b=pw(a,q,p);
    if(b!=1){
        I z=2;
        while(pw(z,p/2,p)!=p-1)++z;
        I c=pw(z,q,p);
        while(b!=1){
            int j=0;
            for(I h=b;h!=1;h=h*h%p)++j;
            assert(j<s);
            I t=pw(c,1LL<<(s-j-1),p);
            r=r*t%p;c=t*t%p;b=b*c%p;s=j;
        }
    }
    assert(r*r%p==a);
    return r;
}
struct Pair{
    I r,w;
    W norm()const{return W(r)*r-3*W(w)*w;}
    Pair bar()const{return {r,-w};}
    Pair operator*(Pair y)const{
        W a=W(r)*y.r+3*W(w)*y.w,b=W(r)*y.w+W(w)*y.r;
        assert(a>=LLONG_MIN&&a<=LLONG_MAX&&b>=LLONG_MIN&&b<=LLONG_MAX);
        return {(I)a,(I)b};
    }
    Pair reduce()const{
        Pair x=*this;
        W d=norm();
        assert(d);
        if(x.r<0)x={-r,-w};
        if(d>0){
            while(6*W(x.w)*x.w>d)x=x*Pair{2,x.w>0?-1:1};
        }else{
            while(2*W(x.r)*x.r> -d){
                x=x*Pair{2,x.w>0?-1:1};
                if(x.r<0)x={-x.r,-x.w};
            }
        }
        return x;
    }
};
I nearest(W a,W n){
    if(n<0)a=-a,n=-n;
    return (I)((a+(a>=0?n/2:-n/2))/n);
}
Pair split(I p){
    // p may exceed 32 bits. Use a separate wide Tonelli routine via direct modular products.
    auto power=[p](I a,I n){
        I b=1;
        for(;n;n/=2,a=W(a)*a%p)if(n%2)b=W(b)*a%p;
        return b;
    };
    I q=p-1; int s=0;
    while(q%2==0)q/=2,++s;
    I r=power(3,(q+1)/2),b=power(3,q);
    if(b!=1){
        I z=2;
        while(power(z,p/2)!=p-1)++z;
        I c=power(z,q);
        while(b!=1){
            int j=0;
            for(I h=b;h!=1;h=W(h)*h%p)++j;
            assert(j<s);
            I t=power(c,1LL<<(s-j-1));
            r=W(r)*t%p;c=W(t)*t%p;b=W(b)*c%p;s=j;
        }
    }
    assert(W(r)*r%p==3);
    Pair x{p,0},y{r,1};
    while(y.norm()){
        W n=y.norm();
        Pair a{nearest(W(x.r)*y.r-3*W(x.w)*y.w,n),
               nearest(W(x.w)*y.r-W(x.r)*y.w,n)};
        Pair t=a*y;
        x={x.r-t.r,x.w-t.w};swap(x,y);
        assert(abs(y.norm())<abs(x.norm()));
    }
    assert(abs(x.norm())==p);
    return x.reduce();
}
struct Filter{int p; vector<char> sq;};
vector<Filter> tests;
int reject(I q,I r,I w){
    I k=(q-1)/3,m=1;
    vector<I> vals{0},out;
    for(const auto &filter:tests){
        int p=filter.p,a=mod(r,p),b=mod(w,p),A=a,B=b;
        int K=mod(k,24*p),Q=mod(q,p),n=0;
        bool ok[2048];
        do{
            assert(n<2048);
            ok[n++]=filter.sq[mod((3*a+3*K-2)*Q-106,p)]
                &&(p!=16||((a+K)%8==4&&b%4==0))
                &&(p!=81||(a+K)%3==2);
            int t=(2*a+3*b)%p;b=(a+2*b)%p;a=t;
        }while(a!=A||b!=B);
        I h=n/gcd(m,I(n));
        if(h*vals.size()>150000||m>LLONG_MAX/h)continue;
        out.clear();
        for(I x:vals)for(I j=0;j<h;j++)if(ok[(x+j*m)%n])out.push_back(x+j*m);
        if(out.empty())return p;
        vals.swap(out);m*=h;
    }
    return 0;
}
bool prime(int p){
    for(int i=2;i*i<=p;i++)if(p%i==0)return false;
    return true;
}
I poly(I t,bool pell){
    return pell?((t-1)/3)*((t-1)/3)-24:9*t*t-4*t+24;
}
int main(int argc,char**argv){
    assert(argc==3&&(string(argv[1])=="q"||string(argv[1])=="M"));
    bool pell=string(argv[1])=="q";
    I lim=stoll(argv[2]);assert(lim>=100&&lim<=500000000);
    I step=pell?72:8,start=pell?22:1;
    start-=step*((lim+start)/step);
    int N=(lim-start)/step+1;
    I top=pell?lim/3+3:3*lim+10;
    vector<char> composite(top+1),skip(N);
    vector<int> primes;
    for(int p=2;p<=top;p++)if(!composite[p]){
        primes.push_back(p);
        if(I(p)*p<=top)for(I j=I(p)*p;j<=top;j+=p)composite[j]=1;
    }
    // Sieve necessary local roots for the original linear level.
    for(int p:primes){
        if(p==2)continue;
        if(p>lim)break;
        if(step%p==0)continue;
        if(root(pell?-53:2,p)<0){
            for(I j=mod(-start,p)*pw(step,p-2,p)%p;j<N;j+=p)skip[j]=1;
        }
    }
    if(pell)for(int i=0;i<N;i++)if((start+i*step)%(53*53)==0)skip[i]=1;
    vector<int> index(N,-1);
    vector<I> rem;
    for(int i=0;i<N;i++)if(!skip[i]){
        index[i]=rem.size();
        rem.push_back(poly(start+step*i,pell));
    }
    vector<vector<pair<I,int>>> factors(rem.size());
    auto add=[&](int j,I p){
        int h=index[j];if(h<0||!rem[h])return;
        I &a=rem[h];
        assert(a%p==0);
        int e=0;
        do{a/=p;e++;}while(a%p==0);
        if(pell&&p%12!=1&&p%12!=11&&e%2)a=0;
        else factors[h].push_back({p,e});
    };
    // Polynomial sieve: k^2-24 or (9M-2)^2+212 = 9 N(M).
    for(int p:primes){
        if(p<5){
            if(!pell&&p==3)for(int i=0;i<N;i++)if((start+step*i)%3==0)add(i,p);
            continue;
        }
        I r=root(pell?24:-212,p);if(r<0)continue;
        I inv=pw(pell?24:72,p-2,p);
        I a=pell?(start-1)/3:9*start-2;
        for(int sign:{1,-1}){
            for(I j=mod(sign*r-a,p)*inv%p;j<N;j+=p)add(j,p);
            if(!r)break;
        }
    }
    for(int p=5;p<=499;p++)if(prime(p))tests.push_back({p,{}});
    tests.insert(tests.begin(),{{16,{}},{81,{}}});
    for(auto &t:tests){
        t.sq.resize(t.p);
        for(int i=0;i<t.p;i++)t.sq[18*i*i%t.p]=1;
    }
    I candidates=0,levels=0,checks=0,fails=0;
    #pragma omp parallel for schedule(dynamic,1024) reduction(+:candidates,levels,checks,fails)
    for(int i=0;i<N;i++){
        int h=index[i];if(h<0||!rem[h])continue;
        I t=start+step*i;
        if(rem[h]>1){
            if(pell&&rem[h]%12!=1&&rem[h]%12!=11)continue;
            factors[h].push_back({rem[h],1});
        }
        I check=1;
        for(auto [p,e]:factors[h])while(e--)check*=p;
        assert(check==poly(t,pell));levels++;
        if(pell){
            vector<Pair> xs{{1,0}};
            for(auto [p,e]:factors[h]){
                if(p%12!=1&&p%12!=11){
                    assert(e%2==0);
                    for(auto &x:xs)for(int j=0;j<e/2;j++)x=x*Pair{p,0};
                    continue;
                }
                Pair pi=split(p);
                vector<Pair> out;
                for(auto x:xs)for(int j=0;j<=e;j++){
                    Pair a=x;
                    for(int l=0;l<e;l++)a=(a*(l<j?pi:pi.bar())).reduce();
                    out.push_back(a);
                }
                xs.swap(out);
            }
            set<pair<I,I>> reps;
            for(auto x:xs)if(x.norm()==check)reps.emplace(abs(x.r),abs(x.w));
            for(auto [r,w]:reps){
                candidates++;
                for(int s:{1,-1}){
                    checks++;
                    if(!reject(t,s*r,w)){
                        fails++;
                        #pragma omp critical
                        cout<<"SURVIVOR "<<t<<" "<<s*r<<" "<<w<<endl;
                    }
                }
            }
        }else{
            vector<I> ds{1};
            for(auto [p,e]:factors[h]){
                size_t len=ds.size();
                while(e--)for(size_t j=0;j<len;j++)ds.push_back(ds[ds.size()-len]*p);
            }
            for(I a:ds)if(a<=check/a){
                candidates++;
                I b=check/a;
                for(I sign:{1,-1}){
                    I x=sign*(a+b)+6*t;
                    if(mod(x,64)!=8)continue;
                    x/=4;checks++;
                    W y2=W(x)*t+2;
                    if(y2<0)continue;
                    I y=sqrtl((long double)y2);
                    while(W(y)*y>y2)--y;
                    while(W(y+1)*(y+1)<=y2)++y;
                    if(W(y)*y==y2){
                        fails++;
                        #pragma omp critical
                        cout<<"HIT "<<x<<" "<<y<<" "<<(b-a)/4<<" M "<<t<<endl;
                    }
                }
            }
        }
    }
    cout<<argv[1]<<" bound "<<lim<<" progression "<<N<<" linear "<<rem.size()
        <<" levels "<<levels<<" candidates "<<candidates<<" checks "<<checks<<" unresolved "<<fails<<endl;
    return fails!=0;
}
