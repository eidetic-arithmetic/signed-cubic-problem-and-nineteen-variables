# Cubic norms in the residual parameter

## The count and the level

Every rational polynomial image on $U_3$ with a seven-adically integral sample from a $\mathbb Q_7$ parameter on its affine normalization has image degree at least fifteen and level degree at least twelve. The level is the polynomial $x$. These statements are unconditional. With [OpenAI effective truncated Vojta, Theorem A](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L253-L281), the [counting expansion](../allcounts.tex#L16-L39) at $\epsilon=1/15$ gives
$$
                 N_{U_3}(B)\ll B^{1/15}
$$
effectively, including every integral point of ordinary height at most $B$. This is an upper bound. An integral point need not occur on a polynomial image.

## Four residual degree patterns

Apply the [reduction lemma](flex7.md#a-reduction-lemma-for-arbitrary-degree). Keep the flex $[0:0:1]$ and use capitals for the reduced polynomials over $\mathbb F_7$. Let $d=\deg Z$, $k=\deg X$, $\ell=\deg Y$. As in the [smaller test](flex7.md#a-finite-test-on-the-correct-flex),
$$
           \ell<k<d,\quad \ell+2d=3k,\quad 3\mid d,\ell .
$$
Here $\ell$ cannot be zero. A constant $Y=c$ is nonzero. The polynomial $c^3+4F(X)$ in $X$ is separable since a repeated root would require $c^3=-4$ or $c^3=-976/243$, equal modulo seven to $3,5$, respectively. Neither is a cube. Thus $c(2Z+c)^2=c^3+4F(X)$ would give a nonconstant map from the projective line to a genus-one curve. Also the level cannot be constant since $F$ has no root modulo seven.

The earlier test excludes $d\le9$. If $d\le12$ then $d=12$ and $\ell=3,6,9$. If $k\le11$ and $d>12$ then $\ell\ge3$ forces $d=15$, $k=11$, $\ell=3$. In either case the reduction lemma only decreases the original degrees. It is enough to exclude the four resulting triples in the table below.

## Enumerating an entire divisor together with its residue

Put $n=\ell/3$. Normalize $X$ by scaling and translating the argument. The coefficient in degree $k-1$ can be set to zero since $7\nmid k$. The leading coefficient $a$ can be taken in $\{1,2,3\}$ for $k=9$, $\{1,3\}$ for $k=10$, or $\{1\}$ for $k=11$, by the cosets of $k$th powers. Write $Y=\eta D$ for $D$ monic. Since $L=2Z+Y$ has degree $d$, the leading term in
$$
                    L^2=Y^2+4F(X)/Y
$$
has coefficient $3a^3/\eta$. This is a square. All nonzero squares modulo seven are cube roots of unity, so scaling both $Y,Z$ by that coefficient makes $\eta=3a^3$ and $L^2$ monic.

Let $K=\mathbb F_7(\alpha)$ with $\alpha^3=\alpha^2+1$. The three factors of $F(X)$ over $K$ are proportional to $X-\alpha^{7^j}$ for $j=0,1,2$ and pairwise coprime. Every possible $D$ is therefore the norm of a monic polynomial $\beta$ of degree $n$ over $K$. Indeed take the monic gcd of $D$ and $X-\alpha$, then recover the other two parts of $D$ by conjugation. This includes repeated factors.

For such $\beta$ the linear map
$$
      \mathbb F_7[T]_{<\ell}\longrightarrow K[T]/(\beta)
$$
is bijective. Its kernel consists of polynomials divisible by $\beta$ and both conjugates, hence by $D$. The dimensions agree. Enumerate all $343^n$ monic $\beta$, omitting singular matrices. Solve simultaneously with right hand sides $\alpha$ and $-T^\ell$, obtaining polynomials $U$ and $D-T^\ell$. The second gives $D$ because the monic polynomial so obtained is divisible by all three coprime conjugates. Conversely invertibility implies coprimality, since otherwise the monic least common multiple over $K$ would give a kernel vector over $\mathbb F_7$. Write
$$
                       X=U+D q .
$$
All possibilities now come from the quotient $q$ of degree $e=k-\ell$. Its two leading coefficients are $a$ and $-a D_{\ell-1}$ since $e\ge2$. Enumerate its remaining coefficients except the constant, and use all seven arguments in $\mathbb F_7$ to restrict that constant. At each argument the table in the verifier takes all constants for which $Y Z(Y+Z)=F(X)$ has at least one value of $Z$. Intersect the seven sets. Each candidate gives a polynomial $Y^2+4F(X)/Y$ of degree $2d$. Compute the only possible monic square root from the coefficients in degrees $2d,\ldots,d$, then test all lower coefficients. No square survives.

## Exact check

The [C++ verifier](check_flex12.cpp) uses polynomial arithmetic over $\mathbb F_7$ and a multiplication table for $K$. In the two linear solves the columns $1,T,\ldots,T^{n-1}$ supply the $1$ components in the basis $1,\alpha,\alpha^2$. Thus it suffices to eliminate a $2n$ by $2n$ matrix and then recover the $1$ components. All array indices and intermediate products fit ordinary signed 32-bit integers. For example even the convolution for $4F(X)$ before reducing has fewer than $12^2$ terms of magnitude at most $24\cdot6^3$ per cubic coefficient. The long division uses already reduced quotient coefficients. Totals use 64 bits.

| Case | $(k,\ell,d)$ | invertible matrices | levels with chosen divisor | square tests | hits |
|---:|---|---:|---:|---:|---:|
| 1 | $(9,3,12)$ | 336 | 16,941,456 | 12,513 | 0 |
| 2 | $(10,6,12)$ | 114,912 | 78,829,632 | 57,893 | 0 |
| 3 | $(11,9,12)$ | 39,417,504 | 275,922,528 | 204,461 | 0 |
| 4 | $(11,3,15)$ | 336 | 276,710,448 | 204,750 | 0 |

Run the following after the [degree-nine check](check_flex7.py). The arguments are the case number, a residue and a modulus on the base-343 index of $\beta$. Sum the last four columns of the output over the disjoint parts for case 3.

```sh
set -e
g++ -std=c++17 -Wall -Wextra -O3 check_flex12.cpp -o /tmp/check_flex12
for c in 1 2 4
do
    leancap-run /tmp/check_flex12 "$c" 0 1
done
for i in $(seq 0 9)
do
    leancap-run /tmp/check_flex12 3 "$i" 10
done
```
