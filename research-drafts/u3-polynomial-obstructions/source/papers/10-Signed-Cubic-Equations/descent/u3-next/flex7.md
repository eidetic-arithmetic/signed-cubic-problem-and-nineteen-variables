# Retaining the boundary point under reduction

## Application to the number of integral points

The [next four patterns](flex12.md#the-count-and-the-level) give a stronger count using this reduction. The [disc argument](discs.md#a-degree-bound-without-an-integral-sample) removes the sample assumption through degree nine.

For the product cubic $U_3$ every rational polynomial image of degree at most nine has **no integral point arising from a rational parameter on its affine normalization**. In fact the obstruction is at seven. With [OpenAI effective truncated Vojta, Theorem A](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L253-L281) we obtain
$$
                    N_{U_3}(B)\ll B^{1/12}
$$
effectively, counting all integral points of ordinary height at most $B$. This follows from the [counting expansion](../allcounts.tex#L16-L39) with $\epsilon=1/12$, since the possible image degrees are divisible by three. It improves the [earlier exponent $1/9$](../lowpowers.tex#L1-L12). There is no assertion that any polynomial image has an integral sample or that every integral point lies on a polynomial image.

## A reduction lemma for arbitrary degree

Let $G$ be an integral polynomial over a finite extension $K$ of $\mathbb Q_p$. Suppose the vanishing locus of its top homogeneous part over the algebraic closure of the residue field admits no nonconstant maps from the projective line. Suppose a nonconstant polynomial tuple $P(T)$ over $K$ solves $G=0$ and has an integral sample at some $T_0\in K$.

There is a **nonconstant** polynomial solution over the original residue field, of no greater degree in each coordinate. Its direction at infinity is exactly the reduction of the original direction at infinity. The direction means the projective point given by the vector of coefficients in highest degree, after scaling this vector to be primitive.

Translate the sample to zero and write $P=\sum a_i T^i$ with vector coefficients. Ignore zero vectors, and set $v_i$ equal to the minimum valuation in $a_i$, with $v$ normalized to have value group $\mathbb Z$. Put
$$
                s_0=\max_{i>0}(-v_i/i).
$$
In an extension with an $e$th root of a uniformizer $\pi$, substitute $T=\pi^{s_0}S$, choosing $e$ to clear the denominator. The coefficients are integral, including the constant term. At least one positive degree survives. The extension is totally ramified, so the resulting tuple reduces over the original residue field. Its leading direction is the reduction of the primitive vector of largest index minimizing $v_i+i s_0$.

Now vary $s$ **below** $s_0$. At a break of the minimum of the lines $v_i+i s$ put $m=\min_i(v_i+i s)<0$. Again adjoin a root of $\pi$ if needed, and reduce $\pi^{-m}P(\pi^s S)$. Only the terms attaining the minimum survive. This vector polynomial satisfies the top homogeneous equation because each lower degree term vanishes after scaling $G$ by $\pi^{-m\deg G}$. Hence its projective direction is constant. Indeed the associated rational map extends across the missing points on the projective line by properness. Thus all minimizing coefficient vectors have the same projective reduction at the break. The largest minimizing index at $s_0$ wins just below $s_0$, and the original highest index wins for very negative $s$. Passing through the finitely many breaks proves the assertion.

## A finite test on the correct flex

On $U_3$ the highest homogeneous part cuts out a smooth plane cubic modulo seven. The hypothesis of the lemma holds in positive characteristic too, by Lüroth's theorem. A rational polynomial image has a single rational point at infinity. The [Picard and flex calculation](../../../../research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/Ramanujan-challenges/breakthrough-secant-real-s2/useful-tools-on-cubic/threeflexes.tex#L14-L80) forces that point to be a rational flex with $x=0$. Indeed the class of the image is a multiple of the plane class and the rational torsion on the boundary consists of the three rational flexes. Permute $y,z,-y-z$ so that the flex is $[0:0:1]$. Use the affine normalization, on which the maximum degree equals the image degree. The reduction lemma applies at any seven-adically integral sample from a $\mathbb Q_7$ parameter. Thus the reduced solution has
$$
          k=\deg x<d=\deg z,\qquad \deg y<d\le9.
$$

Work over $\mathbb F_7$ and let $F(x)=6x^3+x^2+1$. The polynomial $F$ has no root, hence is irreducible. A constant $x$ would force all entries constant. Each irreducible factor of $F(x(T))$ has degree divisible by three since its residue field contains a root of $F$. Consequently $d\in\{3,6,9\}$, and $\deg y=3k-2d$.

The [exact test](check_flex7.py) uses just 41,478 polynomial square tests. At each of the seven arguments the level $x$ belongs to $\{0,1,4,5\}$ by direct evaluation. Interpolate these seven values by $X_0$ of degree at most six. With $J=T^7-T$, every possible level of degree at most eight has the form $X_0+(aT+b)J$.

* At degree eight translate $T$ to make the degree-seven coefficient zero. Scaling $T$ puts the leading coefficient in $\{1,3\}$ since eighth powers are squares. Use reflection to choose one orientation of the values.
* At degree seven use scaling to make the leading coefficient one, then translations and reflection to choose a lexicographically least value tuple. Allow both signs of the leading coefficient after reflection.
* At lower degrees use all affine changes of argument to minimize the tuple.

Factor $F(x)$ and enumerate its monic divisors $D$ of degree $3k-2d$. The action multiplying both slots by a cube root of unity preserves the equation, so it suffices to try $y=D,3D$. An actual solution would make $y^2+4F(x)/y=(2z+y)^2$. No test gives a square.

| $k$ | levels tested | monic divisors | square tests |
|---:|---:|---:|---:|
| 3 | 2 | 0 | 0 |
| 4 | 12 | 12 | 24 |
| 5 | 46 | 53 | 106 |
| 6 | 396 | 396 | 792 |
| 7 | 3,704 | 3,600 | 7,200 |
| 8 | 16,640 | 16,678 | 33,356 |

Run `leancap-run python3 -B check_flex7.py` with python-flint. The direction requirement matters. Modulo seven the three polynomials $x=3T^3+1,\ y=3T^3+3T+3,\ 2z+y=T^3+6T+1$ satisfy the equation, but their highest coefficients do not give the required flex. The [characteristic zero exclusion](degree7.md) for $(7,3,9)$ works even without the integral sample assumption.
