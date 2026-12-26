# A test using only the level at seven

## What every degree must supply

Let $F(X)=6X^3+X^2+1$ and work over $\mathbb F_7$. In a polynomial solution of $yz(y+z)=F(x)$ with leading direction $[0:0:1]$, write
$$
       0<\ell=\deg y < k=\deg x < d=\deg z,
       \qquad g=d-k,\quad \ell=k-2g.
$$
The [first nonconstant reduction](../flex7.md#a-reduction-lemma-for-arbitrary-degree) of a rational polynomial solution sampled integrally at seven has this form after permuting slots. By the [cubic-slot exclusion](finite-seven/cubic-slot.md#the-two-exclusions), $\ell\ge6$.

Define a linear operator on polynomials of degree at most $2k-2$ by
$$
     M_x(B)=\sum_{j\ge0}\left([T^{7j+6}]\ F(x(T))^4 B(T)\right) T^j .
$$
The output lies in the same space by degrees. **It must have two independent eigenvectors**, with the following bounds. Here $r$ is the largest power of seven for which $x$ is an $r$th power, and $s$ the largest such power for $y/z$ in the rational function field.

| Eigenvalue | Upper bound for degree of a nonzero eigenvector |
|---|---|
| $3$ | $2k-k/r-1$ |
| $-1$ | $2k-g/s-1$ |

In particular $s\mid g$ because $d-\ell=3g$. If only $x$ is specified, one can use $s=7^{v_7(g)}$ for the weakest necessary bound at any proposed gap $g$. Testing the second row is one matrix rank computation, with no enumeration of the slot polynomial. The first row has an automatic witness.

There are two further restrictions after taking out the common Frobenius power from the triple.

* **Every slot has nonzero derivative.** This applies also to $yz(y+z)=F(x)$ for any separable cubic with two distinct geometric critical points in characteristic $p\ge7$, in the displayed degree pattern.
* If $x'=0$ at seven, then $g<k/7$ and $\deg\gcd(y',z')\ge d+1-6k/7$. Writing $x=U^7$ gives a second-row test at the smaller level. For $A=F(U)$, there is a nonzero $B$ with
$$
             M_U(B)=-B,\qquad \deg B\le 2k/7-g-1.             \tag{1}
$$

## The two coefficient extractions

Write $\mathcal C(H)=\sum_j [T^{7j+6}]H\ T^j$ on Laurent series over $\mathbb F_7$. This is the Cartier operator on the coefficient of $dT$. The identities needed here are elementary. One has $\mathcal C(C^7H)=C\mathcal C(H)$ and $\mathcal C(H')=0$. For every nonzero rational function $f$,
$$
              \mathcal C(f^6f')=f'.
$$
Indeed $f'/f$ is fixed by $\mathcal C$. Factor $f$ over an algebraic closure, extend the coefficient extraction by taking seventh roots of coefficients, and use $1/(T-a)=(T-a)^6/(T-a)^7$ on each logarithmic derivative. Thus for a polynomial $G$ of degree at most twelve over $\mathbb F_7$,
$$
                 \mathcal C(G(f)f')=([X^6]G)f'.
$$
Every other term has a primitive. The two coefficients of interest are
$$
             [X^6] F(X)^4=3,\qquad [X^6]X^4(X+1)^4=-1.
$$

Write $x=x_0^r$ and $F(x)=D^3 F(x_0)$ with $D=F(x_0)^{(r-1)/3}$. Then $D^2 x_0'$ is the first eigenvector, since the power of $D$ inside the extraction is fourteen. Its degree is at most $2(k-k/r)+k/r-1$ and maximality of $r$ gives nonvanishing.

For the second row write $y=b u^s$, $z=b v^s$ with $u,v$ coprime polynomials. This is possible since all constants are $s$th powers. Let
$$
         P=uv(u+v),\qquad D=bP^{(s-1)/3},\qquad J=v u'-u v'.
$$
We have $F(x)=D^3 P$ and $J\ne0$ by maximality of $s$. With $f=u/v$,
$$
        P^4J=v^{14} f^4(f+1)^4 f',\qquad \mathcal C(P^4 J)=-J .
$$
Consequently $D^2 J$ is the second eigenvector. Its degree is at most
$$
           2\left(k-\frac{k-\deg b}{s}\right)
                 +\frac{\ell+d-2\deg b}{s}-1
                   =2k-g/s-1 .
$$
## A second linear test on each eigenvector

Removing the power $s$ gives a new solution at the **same level**. Set $Y=D u$ and $Z=D v$ in the notation of the second row. Then
$$
 YZ(Y+Z)=F(x),\quad \deg Y=k-2g/s,\quad \deg Z=k+g/s,
 \qquad ZY'-YZ'=D^2J=B.
$$
In particular a search for any solution can restrict to a separable slot ratio. When $7\nmid g/s$, the leading coefficient of the Wronskian is nonzero, so $\deg B=2k-g/s-1$ exactly.

For any candidate $B$ solve one further linear system on polynomials $H$ of degree at most $k+g/s$,
$$
                   \mathcal C(H B F(x)^6)=H B .                 \tag{2}
$$
It must contain the two independent elements $Y,Z$, including an element of degree $k-2g/s$. Indeed
$$
 \frac{YB}{F(x)}=\frac{(Y+Z)'}{Y+Z}-\frac{Z'}{Z},
 \qquad
 \frac{ZB}{F(x)}=\frac{Y'}{Y}-\frac{(Y+Z)'}{Y+Z}.
$$
Both are fixed by $\mathcal C$, which gives (2) after clearing the seventh power of $F(x)$. In particular if the kernel has dimension two, checking its ordered bases for the two polynomial identities above costs at most $(49-1)(49-7)$ trials independent of the degree.

The two eigenvector identities express the elliptic differentials on the cyclic cubic cover $W^3=F(x)$, expressed using just one matrix. They do not require that $F(x)$ be squarefree.

## No stationary slot

Call the triple primitive here if its three derivatives are not all zero. Take a slot $t$ and another slot $b$, and put $L=2b+t$. Then $t L^2=t^3+4F(x)$ and $\deg L=d$ in every order. Suppose $t'=0$. If $x'=0$ as well, then $L'=0$, contradicting primitivity. Otherwise the nonzero rational function
$$
                     R=\frac{x'}{t L}=\frac{L'}{2F'(x)}
$$
has order at infinity at least $\deg t+d-k+1$. At a finite pole both denominators vanish. The case $t=0$ would then contradict separability of $F$. Thus $L=0$ and $x=\alpha$ for a critical point of $F$. If $x-\alpha,L$ have orders $i,j$ there, the two expressions for $R$ give orders at least $i-1-j$ and $j-1-i$ since the critical points are simple. The pole is at most simple. Every such point lies over $t^3=-4F(\alpha)$. As $t'=0$, the two critical values together allow at most $6\deg t/p$ distinct points. This is fewer than the required order at infinity.

## When the level derivative vanishes

Let $p=7$ and suppose the primitive triple has $x'=0$. Now
$$
         R=\frac{y'}{y(y+2z)}=-\frac{z'}{z(2y+z)}
$$
is nonzero with order at infinity at least $d+1$. Its only finite poles are common zeros of $y,z$, since the binary cubic has no other critical point. At each, let $m$ be the smaller vanishing order of $y,z$. The pole order is at most $m+1$. For unequal orders use the numerator differentiating the smaller-order slot. For equal orders one of the two linear forms in the denominators has order exactly $m$.

Put $D=\deg\gcd(y,z)$ and let $n$ count the distinct common roots. They are roots of $A=F(U)$, so $n\le3k/7$. Thus
$$
        d+1\le D+n\le\ell+3k/7,\qquad
        \deg\gcd(y',z')\ge D-n\ge d+1-6k/7 .
$$
The first inequality gives $g<k/7$.

At a root of $A$ of order $e$ we have $3m\le7e$, so $m+1\le3e$ for integral $m$ and $e\ge1$. Therefore $B=A^3 R$ is polynomial with the degree in (1). Since $J=z y'-y z'=3F(x)R=3 A^4 B$ by differentiation, the second coefficient extraction above with $s=1$ gives
$$
          -3 A^4 B=\mathcal C(3 A^{32} B)=3 A^4 M_U(B).
$$
Here $J\ne0$ also shows $s=1$. This proves (1).

## The remaining step

For separable $x$ and $7\nmid g$ the unknown eigenvector has degree at most $2k-g-1$. Its coefficients must come from $J=z y'-y z'$, so a nonzero kernel alone does not produce a map. The next test is whether the dimension of (2) can exceed two after imposing the local orders of $J$ at every root of $F(x)$. For instance, at a simple root the vanishing slot has a simple zero and the other two are units, so $J$ must be a unit there. At a common zero of order at least $m$ in both slots, $J$ vanishes to order at least $2m$ by canceling the derivative of the common factor. What remains is to exclude all compatible eigenvectors, or to lift a survivor with a verified integral parameter. The all-degree linear test does not by itself decide existence.

[Exact checks](check_cartier.py) include the two coefficient identities, independent Frobenius powers, and a nonflex solution over the field of seven elements.
