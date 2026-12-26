# No polynomial level of degree seven

For $yz(y+z)=6x^3+x^2+1$, every nonconstant rational polynomial level $x=x(T)$ in a rational polynomial solution has degree at least eight. This is unconditional. In particular a polynomial image of degree nine with nonconstant $x$ would need degrees $(8,6,9)$ in $(x,y,z)$ after permuting the three slots.

The [degree argument](../extrema.tex#L120-L149) gives degrees $(u+2v,3u,3v)$ with $0<u<v$. The [sextic calculation](../lowpowers.tex#L48-L141) excludes $(5,3,6)$. For $u+2v=7$ necessarily $(u,v)=(1,3)$ and the parametrization is birational onto its image by coprimality of the degrees. We exclude this case below.

## From a cubic cut to a short identity

By the [invariant Picard calculation](../../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/threeflexes.tex#L14-L80) the image class is three times the hyperplane class. It is cut out on the projective surface by a cubic, using the hypersurface sequence. At infinity the cubic restricts to the divisor nine times the flex $[0:0:1]$ in $[x:y:z]$, just as $y^3$ does. Subtracting a multiple of the surface equation and rescaling gives an affine equation $y^3+Q(x,y,z)=0$ with $\deg Q\le2$. The monomials $z^2,xz,x^2,yz,xy$ have distinct degrees above nine in $T$, so none occurs. The coefficient of $z$ must be nonzero.

Translate $T$ to depress $y$. Write $x=A(X-\lambda/3)$ with $\lambda=1/(6A)$, $y=b_0 Y$ and $z+y/2=c_0 W$, all three new polynomials monic. The leading terms satisfy $b_0 c_0^2=6A^3$. We obtain
$$
\begin{aligned}
 Y&=T^3+qT+r, \qquad W=Y^3+B X+C Y^2+D Y+E,\\
 YW^2-LY^3&=X^3-a X+b,\qquad
 L=b_0^2/(4c_0^2)\ne0,\quad a=\lambda^2/3,\quad b=974\lambda^3/27 .
\end{aligned}
$$
Here $X$ has degree seven. In particular $27b^2=974^2a^3$ and $ab\ne0$.

## Two weights and a two by two system

Write $E_i$ for the coefficient of $T^{21-i}$ in the difference of the sides. For $i=1,\ldots,7$, set $E_i=0$ successively to find the coefficient of $T^{7-i}$ in $X$, with pivot $-3$. Then $E_9,E_{12},E_{14},E_{21}$ determine $E,L,a,b$ respectively with pivots $2,-1,1,-1$. Replace $E_{21}$ by $27b^2-974^2a^3$ after these substitutions.

For $q,B$ give weight two, for $r,C$ weight three and for $D$ weight six. The solved coefficients are homogeneous with their indices as weights, including $a$ of weight 14 and $b$ of weight 21. Thus $q,B$ cannot both vanish and $r,C$ cannot both vanish. Normalize a nonzero weight-two coefficient to one over the algebraic closure. Take
$$
 (q,B)=(1,U)\ \text{or}\ (0,1),\qquad
 (r,C)=(h,hV)\ \text{or}\ (0,h),\qquad
 D=w,\quad h\ne0 .
$$
Divide the odd-weight equations by $h$ and put $z=h^2$ in this calculation. The first equations we use are $E_8=E_{11}=0$, linear in $(w,z)$. Write their determinant as $M$ and the Cramer numerators as $W_0,Z$, so $Mw=W_0$ and $Mz=Z$.

The following identities are checked over $\mathbb Q$ in [check_degree7.py](check_degree7.py). Run it with `leancap-run python3 -B check_degree7.py` and python-flint. Only $E_8,E_{11},E_{15},E_{18}$ and the replaced $E_{21}$ are needed after the pivots.

* If both second charts are used then $M=0$, $Z=-2/243$. If just one second chart is used, $M,Z$ are coprime in a single variable. This leaves the open $M\ne0$ in those two charts.
* On $M\ne0$ substitute the two Cramer fractions and clear denominators. Write $H$ for $M Z$ times the cleared value of $L$. Strip from each of the last three equations all factors shared with $H$, repeatedly taking the gcd and dividing. This is valid since $H\ne0$. When there is just one variable the three polynomials have gcd one.
* In the chart with both variables, the three remaining polynomials $F,G,K$ have bidegrees $(5,4),(9,6),(26,17)$ in $(U,V)$. The monic gcd of $\operatorname{Res}_V(F,G)$ and $\operatorname{Res}_V(F,K)$ is $U^2(U-1)^{12}(U+1)^{36}$. All its factors divide $H$. This excludes the open.

Finally in this last chart
$$
 M=2U(3U+V+5)(V+2)^2/81.
$$
On its three lines $U=0$, $3U+V+5=0$, $V=-2$ the values of $Z$ are $2(2V+7)/243$, $2(U-1)(U+1)^5/81$ and $2(U-1)^2(U+1)^3/81$. Thus only $(0,-7/2),(1,-8),(1,-2),(-1,-2)$ remain. In the first three, $E_8$ solves for $w$ with constant nonzero pivot. The gcd in $z$ of the final three equations becomes constant after removing factors of $zL$. In the last case $E_{15}=-2L$. This excludes every chart.
