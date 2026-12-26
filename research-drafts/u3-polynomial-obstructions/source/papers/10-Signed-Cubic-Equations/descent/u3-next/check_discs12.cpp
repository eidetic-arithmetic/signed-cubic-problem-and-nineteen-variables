#include <cassert>
#include <cstdio>
#ifdef NDEBUG
#error "Enable assertions for the certificate"
#endif

// Finite-field reductions in discs12.md. Use one process per field.
// Base-seven digits represent coefficients in ascending degree.
int q;
int sumf[343][343],prod[343][343],neg[343],inv[343],rt[343], val[343];
// F_49 uses x^2 = 3. F_343 uses x^3 = x^2 + 1.
void init(int size) {
  q=size;
  int m=q==49?2:3;
  for (int a=0;a<q;a++)rt[a]=-1;
  for (int a=0;a<q;a++)for (int b=0;b<q;b++) {
    int d[5]={}, x[3]={a%7,a/7%7,a/49}, y[3]={b%7,b/7%7,b/49};
    int h=1;
    for (int i=0;i<m;i++) {
      sumf[a][b]+=h*((x[i]+y[i])%7);
      for (int j=0;j<m;j++)d[i+j]+=x[i]*y[j];
      h*=7;
    }
    if (m==2)d[0]+=3*d[2];
    else for (int i=4;i>=3;i--) {d[i-1]+=d[i];d[i-3]+=d[i];}
    h=1;
    for (int i=0;i<m;i++) {prod[a][b]+=h*(d[i]%7);h*=7;}
    if (!sumf[a][b])neg[a]=b;
    if (prod[a][b]==1)inv[a]=b;
    if (a==b)rt[prod[a][a]]=a;
  }
  for (int a=0;a<q;a++) val[a]=sumf[1][prod[prod[a][a]][sumf[1][neg[a]]]];
}

struct E{
  int x;
  E(int a=0):x(a) {}
  E operator+(E b)const{return sumf[x][b.x];}
  E operator*(E b)const{return prod[x][b.x];}
  E operator-(E b)const{return sumf[x][neg[b.x]];}
  E operator/(E b)const{assert(b.x);return *this*inv[b.x];}
  E operator-()const{return neg[x];}
  bool operator==(E b)const{return x==b.x;}
  E& operator+=(E b) {return *this=*this+b;}
  E& operator-=(E b) {return *this=*this-b;}
  E& operator*=(E b) {return *this=*this*b;}
};

// The cubic extension of F_49, with alpha^3 = alpha^2 + 1.
struct K{
  E a,b,c;
  K operator*(K y)const{
      E d0=a*y.a,d1=a*y.b+b*y.a,d2=a*y.c+b*y.b+c*y.a,d3=b*y.c+c*y.b,d4=c*y.c;
      return {d0+d3+d4,d1+d4,d2+d3+d4};
  }
};

template<int N>E eval(E (&a)[N],E t) {
  E w;
  for (int i=N-1;i>=0;i--)w=w*t+a[i];
  return w;
}

long long cnt=0,loc=0,hits=0;
template<int k,int l,int d>void test(E (&X)[k+1],E (&Y)[l+1]) {
  cnt++;
  // Use thirteen individual arguments to reject nonsquares quickly.
  for (int t=1;t<=13;t++) {
    int x=eval(X,t).x,y=eval(Y,t).x;
    if (y==0) {if (val[x])return;}
    else if (rt[(E(y)*y+E(4)*val[x]/y).x]<0)return;
  }
  loc++;
  // Divide Y^3+4F(X) by Y, then recover the only possible root with
  // the selected leading coefficient. Its negative is equivalent.
  E A[3*k+1]={}, W[2*d+1]={},L[d+1]={};
  A[0]=4;
  for (int i=0;i<=k;i++)for (int j=0;j<=k;j++) {
    E c=E(4)*X[i]*X[j];
    A[i+j]+=c;
    for (int t=0;t<=k;t++)A[i+j+t]-=c*X[t];
  }
  for (int i=0;i<=l;i++)for (int j=0;j<=l;j++)for (int t=0;t<=l;t++)A[i+j+t]+=Y[i]*Y[j]*Y[t];
  for (int i=3*k;i>=l;i--) {
    W[i-l]=A[i]/Y[l];
    for (int j=0;j<=l;j++)A[i-l+j]-=Y[j]*W[i-l];
  }
  for (int i=0;i<l;i++)assert(A[i].x==0);
  assert(rt[W[2*d].x]>0);
  L[d]=rt[W[2*d].x];
  for (int i=d-1;i>=0;i--) {
    E w=W[d+i];
    for (int j=i+1;j<d;j++)w-=L[j]*L[d+i-j];
    L[i]=w/(L[d]*2);
  }
  for (int i=0;i<d;i++) {
    E w=W[i];
    for (int j=0;j<=i;j++)w-=L[j]*L[i-j];
    if (w.x)return;
  }
  assert(q==343 && X[0].x==7 && !X[1].x && !X[2].x && X[3].x==272);
  assert(!L[0].x && L[1].x==8 && !L[2].x && !L[3].x && L[4].x==266);
  if (hits++<8) {
  printf("HIT X=");for (E x:X)printf("%d,",x.x);
  printf(" Y=");for (E x:Y)printf("%d,",x.x);
  printf(" L=");for (E x:L)printf("%d,",x.x);puts("");
  }
}

// For each v outside F_49 find D(v)=0 and R(v)=alpha.
void orbit2() {
  for (int j=q;j<q*q*q;j++) {
    K v{j%q,j/q%q,j/(q*q)},w=v*v,f=v*w;
    E det=v.b*w.c-v.c*w.b;
    E R[3],D[4];
    R[1]=w.c/det;R[2]=-v.c/det;R[0]=-R[1]*v.a-R[2]*w.a;
    D[1]=(-f.b*w.c+f.c*w.b)/det;D[2]=(-v.b*f.c+v.c*f.b)/det;
    D[0]=-f.a-D[1]*v.a-D[2]*w.a;D[3]=1;
    for (int a=0;a<q;a++) {
        E X[6]={R[0],R[1],R[2]};
        for (int i=0;i<4;i++) {X[i]+=D[i]*a;X[i+1]-=D[i]*D[2];X[i+2]+=D[i];}
        for (int u=1;u<q;u++)if (rt[(E(3)/u).x]>0&&(E(2)*u).x>u&&(E(4)*u).x>u) {
            E Y[4];for (int i=0;i<4;i++)Y[i]=D[i]*u;
            test<5,3,6>(X,Y);
        }
    }
  }
}

// In the quartic case take Y=T and X(0)=alpha by Frobenius.
void orbit3() {
  E Y[2]={0,1};
  for (int a=1;a<q;a++)if (rt[(E(3)*a*a*a).x]>0) {
    for (int b=0;b<q;b++)for (int c=0;c<q;c++) {
      E X[4]={7,c,b,a};
      test<3,1,4>(X,Y);
    }
  }
}

int main(int argc,char**) {
  bool two=argc==1;
  init(two?49:343);
  if (two)orbit2();else orbit3();
  if (two) {
    assert(cnt==46099200 && loc==3727 && hits==0);
  }else{
    assert(cnt==20117979 && loc==5058 && hits==1);
  }
  printf("count %lld loc %lld hits %lld\n",cnt,loc,hits);
}
