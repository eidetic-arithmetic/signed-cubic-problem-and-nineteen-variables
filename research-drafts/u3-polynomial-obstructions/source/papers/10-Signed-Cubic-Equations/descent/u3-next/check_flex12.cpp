// Finite-field certificate for flex12.md. Use a C++17 compiler with assertions.
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <algorithm>

#ifdef NDEBUG
#error "Enable assertions when replaying this check"
#endif
using namespace std;

// Elements of F_343 are encoded a + 7 b + 49 c for a + b alpha + c alpha^2.
// Use alpha^3 = alpha^2+1. The addition of 700000 in m7 is a multiple
// of seven larger than the absolute value of every negative argument.
int inv[]={0,1,4,5,2,3,6};
inline int m7(int a) {return (a+7*100000)%7;}
constexpr int p7(int n) {return n ? 7*p7(n-1) : 1;}
int digit[343][3],sumf[343][343],prod[343][343],mask0[7][7][7];

void prepare() {
  for (int i=0;i<343;i++)for (int j=0;j<3;j++)digit[i][j]=i/p7(j)%7;
  for (int i=0;i<343;i++)for (int j=0;j<343;j++) {
    int d[5]={};
    for (int a=0;a<3;a++) {
      sumf[i][j]+=m7(digit[i][a]+digit[j][a])*p7(a);
      for (int b=0;b<3;b++)d[a+b]+=digit[i][a]*digit[j][b];
    }
    for (int a=4;a>=3;a--) {d[a-1]+=d[a];d[a-3]+=d[a];}
    for (int a=0;a<3;a++)prod[i][j]+=m7(d[a])*p7(a);
  }
  // This mask records precisely the constants c passing a single evaluation
  // with Y = a d, X = v + d c.
  for (int a=0;a<7;a++)for (int d=0;d<7;d++)for (int v=0;v<7;v++) {
    int y=m7(a*d);
    for (int c=0;c<7;c++) {
      int x=m7(v+d*c);
      for (int z=0;z<7;z++)
        if (!m7(y*z*(y+z)-(6*x+1)*x*x-1)) mask0[a][d][v]|=1<<c;
    }
  }
}

long long cyclic=0, attempted=0, squares=0, hits=0;
template<int N> int eval(const int *a,int x) {
  int w=a[N];
  for (int i=N;i>0;i--)w=m7(x*w+a[i-1]);
  return w;
}

// One template for all four degree patterns. l is deg Y, k is deg X,
// and e is the degree of the quotient of X by the monic norm.
template<int n, int d> struct Test {
  static constexpr int l=3*n, k=n+2*d/3, e=k-l;
  int y[l+1],u[l],yt[7],ut[7],q[e+1];

  // Solve for X modulo the monic norm and recover the norm itself.
  bool roots(int id) {
    // R[j] represents T^j modulo beta = T^n - sum B[i] T^i.
    int B[n],R[l+1][n]={};
    for (int i=0;i<n;i++) {B[i]=id%343;id/=343;R[i][i]=1;}
    for (int j=n;j<=l;j++) {
      int top=R[j-1][n-1];
      for (int i=0;i<n;i++)R[j][i]=sumf[prod[top][B[i]]][i?R[j-1][i-1]:0];
    }
    // Columns T^0,...,T^(n-1) already supply the constant digits.
    // Eliminate on the other two digits of each field element. Right
    // sides are alpha and -T^l. A singular matrix cannot give a witness.
    int A[2*n][2*n+2];
    for (int i=0;i<2*n;i++) {
      for (int j=0;j<2*n;j++)A[i][j]=digit[R[j+n][i/2]][1+i%2];
      A[i][2*n]=i==0;
      A[i][2*n+1]=m7(-digit[R[l][i/2]][1+i%2]);
    }
    for (int i=0;i<2*n;i++) {
      int r=i;
      while (r<2*n&&!A[r][i])r++;
      if (r==2*n)return false;
      if (i!=r)for (int j=i;j<2*n+2;j++)swap(A[i][j],A[r][j]);
      int c=inv[A[i][i]];
      for (int j=i+1;j<2*n+2;j++)A[i][j]=m7(A[i][j]*c);
      for (int r=0;r<2*n;r++)if (r!=i) {
        int a=A[r][i];
        if (a)for (int j=i+1;j<2*n+2;j++)A[r][j]=m7(A[r][j]-a*A[i][j]);
      }
    }
    // Recover the two full polynomials from the remaining constant digits.
    for (int i=n;i<l;i++) {u[i]=A[i-n][2*n];y[i]=A[i-n][2*n+1];}
    y[l]=1;
    for (int i=0;i<n;i++) {
      int a=0,b=-digit[R[l][i]][0];
      for (int j=n;j<l;j++) {
        int p=digit[R[j][i]][0];
        a-=p*u[j];b-=p*y[j];
      }
      u[i]=m7(a);y[i]=m7(b);
    }
    for (int i=0;i<7;i++) {
      yt[i]=eval<l>(y,i);
      ut[i]=eval<l-1>(u,i);
      assert(yt[i]);
    }
    cyclic++;
    return true;
  }

  // All seven individual arguments passed. Now test the polynomial identity.
  bool exact(int u0) {
    int Y[l+1]={},X[k+1]={},A[3*k+1]={},V[3*k+1]={},L[d+1]={};
    for (int i=0;i<=l;i++) {
      Y[i]=m7(y[i]*u0);
      for (int j=0;j<=e;j++)X[i+j]+=y[i]*q[j];
      if (i<l)X[i]+=u[i];
    }
    for (int i=0;i<=k;i++)X[i]=m7(X[i]);
    assert(X[k]&&X[k-1]==0);
    // Start with A = 4 F(X) + Y^3 and divide by Y to get V.
    A[0]=4;
    for (int i=0;i<=k;i++)for (int j=0;j<=k;j++) {
      int a=4*X[i]*X[j];
      A[i+j]+=a;
      for (int t=0;t<=k;t++)A[i+j+t]+=6*a*X[t];
    }
    for (int i=0;i<=l;i++)for (int j=0;j<=l;j++)for (int t=0;t<=l;t++)A[i+j+t]+=Y[i]*Y[j]*Y[t];
    for (int i=3*k;i>=l;i--) {
      V[i-l]=m7(A[i]*inv[u0]);
      for (int j=0;j<=l;j++)A[i-l+j]-=V[i-l]*Y[j];
    }
    for (int i=0;i<l;i++)assert(m7(A[i])==0);
    assert(V[2*d]==1);
    // The only possible monic root is determined from high to low.
    L[d]=1;
    for (int i=d-1;i>=0;i--) {
      int v=V[d+i];
      for (int j=i+1;j<d;j++)v-=L[j]*L[d+i-j];
      L[i]=m7(v*4);
    }
    for (int i=0;i<d;i++) {
      int v=V[i];
      for (int j=0;j<=i;j++)v-=L[j]*L[i-j];
      if (m7(v))return false;
    }
    printf("HIT X=");
    for (int x:X)printf("%d",x);
    printf(" Y=");
    for (int a:Y)printf("%d",a);
    printf(" L=");
    for (int a:L)printf("%d",a);
    puts("");fflush(stdout);
    return true;
  }

  // Iterate the normalized leading coefficient and the free quotient terms.
  void step(int id) {
    if (!roots(id))return;
    for (int a=1;a<=1+(k==10)+2*(k==9);a++) {
      int lead=(k==10&&a==2)?3:a;
      int u0=m7(3*lead*lead*lead);
      q[e]=lead;q[e-1]=m7(-lead*y[l-1]);
      for (int j=0;j<p7(e-2);j++) {
        int w=j;
        for (int i=1;i<=e-2;i++) {q[i]=w%7;w/=7;}
        q[0]=0;
        attempted+=7;
        // The constant term lies in the intersection of the seven masks.
        int mask=127;
        for (int i=0;i<7&&mask;i++) {
          int v=m7(ut[i]+yt[i]*eval<e>(q,i));
          mask&=mask0[u0][yt[i]][v];
        }
        for (;mask;mask&=mask-1) {
          q[0]=__builtin_ctz(mask);
          squares++;
          if (exact(u0))hits++;
        }
      }
    }
  }
};

template<int n, int d=12> void run(int i,int split) {
  Test<n,d> s;
  for (int k=i;k<p7(3*n);k+=split)s.step(k);
}

int main(int argc,char**argv) {
  prepare();
  assert(argc==4);
  int n=atoi(argv[1]),i=atoi(argv[2]),split=atoi(argv[3]);
  assert(1<=n&&n<=4&&0<=i&&i<split);
  if (n==1)run<1>(i,split);
  if (n==2)run<2>(i,split);
  if (n==3)run<3>(i,split);
  if (n==4)run<1,15>(i,split);
  printf("%d %d %d %lld %lld %lld %lld\n",n,i,split,cyclic,attempted,squares,hits);
  assert(!hits);
}
