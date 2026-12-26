# The cubic orbit of quartics and the first correction

## Theorem

On $U_3$ every nonconstant rational polynomial parametrization has **image degree at least fifteen and level degree at least twelve**. Here the level is the polynomial $x$. This needs no integral sample and no height theorem. The argument refines the [degree-nine proof](discs.md) using two extensions of the residue field and the first correction to a residual quartic.

By the [degree argument](../extrema.tex#L120-L149), work on the affine normalization with
$$
      d=\deg z=3v,\qquad k=\deg x=2v+u,\qquad \deg y=3u,\qquad 0<u<v.
$$
In view of the earlier proof it remains to exclude
$$
         (d,k)=(12,9),\ (12,10),\ (12,11),\ (15,11).
$$
These are all cases with $d\le12$ or $k\le11$. A covering by a different polynomial parameter can only increase $k$.

Use the [maximal discs $C_i$ of $|x|\le1$](discs.md#components-at-seven), their degrees $k_i,d_i$ and the strict dominance of $z$ whenever the joint norm exceeds one. Thus $\sum k_i=k$, $\sum d_i=d$. On integral discs the reduced tuple has degrees $(k_i,\ell_i,d_i)$ with $0\le\ell_i=3k_i-2d_i<k_i<d_i$. In particular $k_i\ge2$ and $d_i\ge3$.

## Discs with large last coordinate

On a nonintegral component the scaled reductions satisfy $F(X)=YZ^2$. Thus the [derivative argument](discs.md#the-derivative-and-its-first-lift) gives $d_i\le k_i-1$ unless $k_i=7$ and $X=A T^7+B$, in which case $d_i\le9$. If all discs are nonintegral there must be such an exception. The other components have total level degree at most four, hence total $z$-degree at most three. Therefore $d=12$, $d_i=9$ on the exception. This disc is Galois stable and has a rational center by averaging its nine $z$-roots. The [same lift modulo 49](discs.md#the-derivative-and-its-first-lift) forces the reduction of $x'/7$ on the normalized disc to vanish to order three at each of the three distinct roots of $Z$.

Here the degree of this derivative reduction needs attention. On this disc the reduced $X$ has degree seven. Its derivative after division by seven can have degree up to ten because higher coefficients of $x$ might only be divisible by seven. We show that the coefficients in degrees ten and eleven of the normalized $x$ are in fact divisible by 49.

Indeed equality in the remaining degree budget forces just one further component, with $(k_j,d_j)=(4,3)$. It is Galois stable with rational center. The exceptional disc radius lies in the rational value group by the cited lift argument. Thus on normalizing the exceptional disc, all four outside roots have absolute value at least seven, by the distance between the two rational centers. Factor the normalized $x$ into a unit, a monic integral polynomial of degree seven and four factors $1-T/\rho$ for these outside roots. The coefficient in degree $7+j$ is divisible by $7^j$ by multiplication. Consequently $x'/7$ has nonzero reduction of degree at most seven, contradicting the nine forced zeros with multiplicity.

## The possible integral orbits

An integral component in an orbit of size $m$ has a center in the degree-$m$ fixed field of its stabilizer. Indeed $d_i,k_i$ cannot both be divisible by seven, so use the average of one set of roots and reduce over the original residue field by adjoining a totally ramified radius scale.

* Size one would give a rational local sample, excluded by the [four finite tests](flex12.md#four-residual-degree-patterns).
* For size two the residue field is contained in $\mathbb F_{49}$. Here $F$ stays irreducible and neither $3$ nor $5$ is a cube, so $d_i,\ell_i$ are positive multiples of three. As $d_i\le7$ only $(k_i,\ell_i,d_i)=(5,3,6)$ is possible. The first [finite check below](#residual-calculations) excludes it.
* For sizes four and five the same argument applies since the residue degree divides $m$. Now $d_i\le3$. Larger orbits are impossible.
* For size three we have $k_i\le3$ since $k\le11$. The only patterns are $(2,0,3)$ and $(3,1,4)$. Both require the unramified cubic field, by the fixed-slot test in the first case and the linear factor of $F(X)$ in the second.

In particular there can be only one integral orbit, as two would require total level degree at least twelve. All remaining discs have $k_j\le5$, so $d_j\le k_j-1$. For the cubic orbit of triples $(2,0,3)$ the remaining total $z$-degree would be six when $d=15$, which is impossible. For triples $(3,1,4)$ it would be three when $d=15$, again impossible with $k-9\le2$. Thus $d=12$ throughout.

As in the [common disc argument](discs.md#integral-components-and-their-common-parent), take conjugate centers in the unramified cubic field and normalize their smallest common disc over $\mathbb Q_7$. Their residues are the roots of an irreducible cubic $S$ over $\mathbb F_7$. Scaling each coordinate separately by a power of seven to have norm one gives reductions $X_0,Y_0,Z_0$ satisfying
$$
                         Y_0 Z_0^2\ \propto\ X_0^3 .
$$
Proportionality constants here are nonzero elements of $\mathbb F_7$. The multiplicities in these reductions count roots in the corresponding residue discs by factoring into linear factors.

## Three cubic components

Suppose the integral components have $(k_i,\ell_i,d_i)=(2,0,3)$. The remaining three roots of $z$ lie in one Galois stable nonintegral disc. To see this, a remaining disc with $d_j>0$ has orbit size at most three. For size one or two choose a center by averaging its $z$-roots as before. In the original residue field, $F$ stays irreducible and $Z$ divides $F(X)$, so $3\mid d_j$. Size three is impossible since each $k_j\ge d_j+1\ge2$ and $k-6\le5$. This proves the assertion. The remaining disc has $k_j\ge4$.

The extra disc is either outside the common disc or lies in a single rational residue class there. Hence $Z_0\propto S^3 D^3$ with $D$ constant or linear over $\mathbb F_7$. We get $X_0=S^2D^2H$ and $Y_0\propto H^3$. At a center residue $\gamma$ of the integral orbit, $H(\gamma)$ cannot vanish. Otherwise the three corresponding residue discs would contain at least nine roots of $x$ and the extra disc at least four more. Thus $y$ has norm one on the common disc, since it has absolute value one at a center. The residual constant $c=Y_0(\gamma)$ is a cube times a scalar from $\mathbb F_7^\times$. Its norm to $\mathbb F_7$ is a cube. But $c^3$ is $3$ or $5$ and $c^{57}=c^3$, a contradiction.

## Three quartic components

We now have $(k_i,\ell_i,d_i)=(3,1,4)$ and all twelve roots of $z$ are accounted for. Therefore
$$
       Z_0\propto S^4,\qquad X_0=S^3 H,\qquad
       Y_0\propto S H^3,\qquad \deg H\le2 .
$$
Use the unique root of $y$ on each integral component as its center, writing $a$ for one and $\gamma$ for its reduction on the common disc. As $H(\gamma)\ne0$, the respective multiplicities of $\gamma$ in $X_0,Y_0,Z_0$ are $3,1,4$. Write $T$ for the normalized coordinate on the common disc. The smaller component has radius $7^{-r}$ with **integer** $r\ge1$ because its $y$-degree is one and $\|y\|=1$ there. In the Taylor expansion at $a$ the linear term of the normalized $y$ on the common disc is a unit. Thus $\|y\|=7^r$ on the common disc. The cubic term of the normalized $x$ and quartic term of the normalized $z$ give in the same way $\|x\|=7^{3r}$ and $\|z\|=7^{4r}$ there. Set
$$
              P=7^{3r}x,\qquad Q=7^r y,\qquad R=7^{4r}z
$$
on the common disc. In particular $P,Q,R$ are integral with reductions $X_0,Y_0,Z_0$.

Use $V=y$ as parameter on the smaller component. Explicitly $Q(a)=0$ and $Q'(a)$ is a unit, so there is an inverse formal series $T=a+J(Q)$ with integral coefficients. Substitute $Q=7^r V$. Then $x(V)$ and $L(V)=2z(V)+V$ have integral coefficients. For degrees $j\ge3$ in $x$ their valuations are at least $(j-3)r$, and for $j\ge4$ in $L$ at least $(j-4)r$. Integrality at smaller indices follows also by first using $(T-a)/7^r$, where all the coordinates are integral and $V$ has unit linear term. The reductions are polynomials since the indicated bounds tend to infinity.

The second [finite check](#residual-calculations) gives, up to Frobenius and negating $L$, the reductions
$$
            X=\alpha+A V^3,\qquad L_0=B V+C V^4 ,
$$
where $\alpha$ is a root of $F$, $A\notin\mathbb F_7$ and $BC\ne0$. These polynomials have an exact lift of the same form over the ring of integers in the unramified cubic field. Lift $\alpha$ by Hensel and require
$$
 B^2=1+4F'(\alpha) A,\qquad BC=F''(\alpha)A^2,\qquad C^2=24 A^3 .
$$
These equations are obtained by substitution into $V L^2=V^3+4F(x)$. Take $A=24/(F''(\alpha)^2-96F'(\alpha))$, whose denominator is a unit by the reduced equations, then lift $C$ by Hensel and use the middle equation for $B$. Denote the lifted pair by $x_*,L_*$.

**The first correction.** In fact $x(V),L(V)$ coincide with $x_*,L_*$ modulo $7^{r+1}$. If they agree modulo $7^j$ with $1\le j\le r$, divide their differences by $7^j$ and reduce. The two resulting polynomials $D_x,D_L$ have degree at most four and five respectively by the coefficient bounds. The linearized identity is
$$
             2V L_0 D_L=4F'(X)D_x.
$$
The factors $V L_0$ and $F'(X)$ are coprime. At zero use separability of $F$. At any nonzero root of $L_0$, differentiating the original identity would give $3V^2=0$ if $F'(X)$ vanished. Thus $V L_0$ divides $D_x$. Its degree five forces $D_x=0$, then $D_L=0$, proving the induction.

In the series $P(a+J(Q))$, the coefficient of $Q^4$ is consequently divisible by seven, since $P=7^{3r}x(V)$ and $Q=7^r V$. The coefficient of $Q^3$ reduces to $A$. Passing to reductions shows that the value of $X_0/Y_0^3$ at $\gamma$ is $A$ and its derivative vanishes there, because $Y_0$ is a local parameter. But
$$
                       X_0/Y_0^3\ \propto\ H^{-8}.
$$
Thus $H'(\gamma)=0$. Since $\gamma$ has degree three and $\deg H\le2$, $H$ is constant. This would give $A\in\mathbb F_7$, a contradiction.

## Residual calculations

The [exact verifier](check_discs12.cpp) handles the two finite fields. It first tests the square condition at thirteen arguments, then divides polynomials and checks every coefficient of the square.

* Over $\mathbb F_{49}$ use the basis $1,\sqrt3$. For degrees $(5,3,6)$ normalize $X$ to be monic with fourth coefficient zero, possible since $(5,48)=1$. Write $Y=uD$ with $D$ monic. The cubic $D$ is irreducible by the residue-degree argument. Fix $\alpha^3=\alpha^2+1$ in the cubic extension. Some root $v$ of $D$ has $X(v)=\alpha$ by conjugation. Enumerate all $v$ outside the base field, solving in the basis $1,v,v^2$ for $D$ and the residue $R$ of $X$ modulo $D$. Thus $X=R+D(T^2-D_2 T+a)$ with $D_2$ the coefficient of $T^2$ in $D$. Enumerate $a$ and take one $u$ per cube-root-of-unity orbit subject to $3/u$ being square. This is necessary by the leading coefficient of $Y^2+4F(X)/Y$. Of 46,099,200 cases, 3,727 reach exact polynomial testing and none survives.
* Over $\mathbb F_{343}$ use the basis $1,\alpha,\alpha^2$ with the same equation for $\alpha$. Encode $a+b\alpha+c\alpha^2$ by $a+7b+49c$ for digits from zero through six. For degrees $(3,1,4)$ take $Y=V$ by changing the parameter and $X(0)=\alpha$ by Frobenius. Enumerate $X=\alpha+cV+bV^2+aV^3$ with $3a^3$ a nonzero square. Of 20,117,979 cases, 5,058 reach polynomial testing. Exactly one survives up to sign of $L$, giving the codes $A=272$, $B=8$, $C=266$ above.

Replay after the [rational residue-field tests](flex12.md#exact-check).
```sh
g++ -O3 -std=c++17 -Wall -Wextra check_discs12.cpp -o /tmp/check_discs12
leancap-run /tmp/check_discs12
leancap-run /tmp/check_discs12 cubic
```
