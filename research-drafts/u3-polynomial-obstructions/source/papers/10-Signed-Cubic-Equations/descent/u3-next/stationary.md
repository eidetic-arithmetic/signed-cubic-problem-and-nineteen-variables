# A stationary ratio across two discs

This gives an arbitrary-degree version of the [first correction for quartics](discs12.md#three-quartic-components). The input includes an exact lift of the reduced map in the same degrees. A local lift of each of its values separately does not suffice.

## The criterion

Work over a discrete valuation ring $\mathcal O$ with uniformizer $\pi$, fraction field $K$ and residue field $L$ of characteristic other than two or three. Let
$$
                    y z(y+z)=F(x)
$$
with $F\in\mathcal O[x]$ cubic, of unit leading coefficient and separable cubic reduction. The affine reduction is smooth. Take a polynomial solution over $K$ in a parameter $S$, a center $a\in\mathcal O$ and a positive integer $r$. Use the following hypotheses.

* In the smaller disc, $S=a+\pi^r T$, all three coordinate polynomials have integral coefficients. Their reductions $X,Y,Z$ have degrees $k,\ell,d$ with $0\le\ell<k<d$. Their three derivatives have no common zero over $\overline L$. In positive residue characteristic assume that at least one of $k,\ell,d$ is prime to that characteristic.
* There is a polynomial solution over $\mathcal O$ reducing to this exact parametrization and of the same three degrees $k,\ell,d$.
* On the larger unit disc the polynomials $P=\pi^{rk}x$, $Q=\pi^{r\ell}y$, $R=\pi^{rd}z$ in $S$ have integral coefficients.

Put $g=d-k$. In the residue field there is a common polynomial $W(h)$ with $W(0)=1$ such that
$$
\begin{aligned}
 \overline P(\overline a+h)&=X_k h^k W(h)^k\bmod h^{k+g+1},\\
 \overline Q(\overline a+h)&=Y_\ell h^\ell W(h)^\ell\bmod h^{\ell+g+1},\\
 \overline R(\overline a+h)&=Z_d h^d W(h)^d\bmod h^{d+g+1}.
\end{aligned}
$$
Here $X_k,Y_\ell,Z_d$ denote the corresponding leading coefficients. In particular
$$
             \frac{\overline P^{\,d}}{\overline R^{\,k}}
                      (\overline a+h)=X_k^d/Z_d^k\bmod h^{g+1}.
$$
All the first $g$ coefficients after the constant vanish. The coefficient statement works in positive characteristic even when $g$ is large.

## Proof by a regular differential

Write $f$ for the triple on the smaller disc and $f_*$ for the exact polynomial lift there. We show that
$$
               f(T)\equiv f_*(\phi(T))\pmod{\pi^{rg+1}}
$$
for a polynomial $\phi$ congruent to $T$ modulo $\pi$ with
$v([\!T^i\!]\phi)\ge r(i-1)$ for $i\ge1$. For a coordinate of degree $b$ on reduction, the larger-disc hypothesis gives
$$
               v([\!T^i\!]f_b)\ge r(i-b) .
$$
Here $f_b$ is that coordinate. The bound also holds for the same coordinate of $f_*(\phi)$ by multiplication.

Start with $\phi=T$. Given agreement modulo $\pi^j$ for $1\le j\le rg$, divide the difference by $\pi^j$ and reduce to obtain a tangent vector $D=(D_x,D_y,D_z)$ along the reduced parametrization. Put $m=\lfloor j/r\rfloor$. The coordinate degrees in $D$ are at most $k+m,\ell+m,d+m$. Pair $D$ with $(X',Y',Z')$ using the regular volume form on the affine surface. The result
$$
                 \frac{D_xY'-D_yX'}{Y(Y+2Z)}
$$
is a polynomial. Indeed this form is $dx\wedge dy$ divided by the partial derivative of the surface equation with respect to $z$. The cyclic expressions agree on overlaps by the differential of the equation, and smoothness supplies a unit partial derivative at every point. The numerator has degree at most $k+\ell+m-1$, below the denominator degree $\ell+d$ because $m\le g$. Hence the pairing vanishes. Over $L(T)$ the two tangent vectors are proportional since the volume form is nondegenerate. The derivative vector has coprime polynomial entries, so
$$
                     D=b(T)(X',Y',Z')
$$
with $b$ polynomial. By the leading-degree hypothesis at least one derivative has degree one less than its coordinate, giving $\deg b\le m+1$.

Lift $b$ coefficientwise to the same degree and add $\pi^j b$ to $\phi$. The degree bound preserves the coefficient inequalities, and Taylor expansion improves agreement to $\pi^{j+1}$. This proves the induction. Finally take
$$
 W(h)=\sum_{i=0}^g
       \overline{\pi^{-ri}[\!T^{i+1}\!]\phi}\ h^i .
$$
For the coefficient of $T^{k+i}$ in the first coordinate, $0\le i\le g$, divide by $\pi^{ri}$ and reduce. Every power of $\phi$ below $k$ contributes zero. The leading power contributes $X_k[h^i]W^k$ since taking even one constant term of $\phi$ costs extra valuation. This is exactly the coefficient of $h^{k+i}$ in $\overline P(\overline a+h)$. The other coordinates follow by the same calculation.

## Consequence for conjugate components

Suppose the reductions on the common disc have the form
$$
              \overline P=S_0^k H,\qquad \overline R=c S_0^d
$$
where $c\ne0$, $S_0$ is a separable irreducible polynomial of degree $m$ over the original residue field, and the child center reduces to a root of $S_0$ with $H$ nonzero there. One may extend the residue field to apply the criterion. If $d$ is prime to the characteristic then $H$ is constant through order $g$ at each conjugate root, by expanding its $d$th power. Consequently $S_0^g$ divides $H'$. If $\deg H\le mg$ then $H'=0$, which forces $H$ constant in characteristic zero or when $\deg H$ is below the residue characteristic. In the [quartic case](discs12.md#three-quartic-components) one has $m=3$, $g=1$, $\deg H\le2$ and a unit derivative in the coordinate $Y$. There the child ratio $X_3^4/Z_4^3$ has square $1/(6^3 A)$ since $Z_4^2=6A^3$ in the parameter $V=Y$. Thus it lies outside $\mathbb F_7$ and rules out constant $H$ on the common disc over $\mathbb F_7$.
