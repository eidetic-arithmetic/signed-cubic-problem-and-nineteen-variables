# When a common approximate root is exact

[Search](PELL.md) · [One moving modulus](JOINT.md#theorem) · [Nine local tests](CONTACTS.md#an-empty-level-passes-all-nine-tests) · [Checks](check_shared.py)

## Two moduli with losses

Take integers $xM=y^2-2$ with $X=|x|\ge3$, and put
$$
 u=3x-1,\qquad q=3x+1-9M,\qquad
 H=x^2-3y^2+M=(uq-53)/9>0.
$$
Thus $0<q/u<1$. Indeed $M$ has the sign of $x$, $uq>53$ and $q-u=2-9M$. The [Pell search](ORBITS.md#a-necessary-and-sufficient-orbit-test) needs $H=z^2$.

**Theorem.** There are computable $c>0$ and $X_0$ with the following property for $X>X_0$. Let $z$ be one integer, $e=z^2-H$, and
$$
 D_u=\frac{|u|}{\gcd(u,e)},\qquad D_q=\frac{|q|}{\gcd(q,e)}.
$$
Then
$$
             |e|D_uD_q\le X^c\sqrt{uq}\quad\Longrightarrow\quad e=0.
$$
Both moduli are prime to 3, so the losses $D_u,D_q$ can be computed using $9z^2+53$ in place of $e$. They include multiplicity. No coprimality, balance or isolation assumption is required.

In particular, for some effective $\eta>0$ it suffices to have
$$
       \big||z|-\sqrt H\big|\le X^\eta,\qquad D_u,D_q\le X^\eta.
$$
Indeed $|e|\le X^\eta(2\sqrt H+X^\eta)$ and $4\eta<c$ suffices. Thus a window containing a growing number of integers is allowed even after losing a small power from **each** modulus. The [one-modulus counterfamily](JOINT.md#theorem) requires no such shared root on the second modulus.

**Proof.** Write $h$ for logarithmic rational height. The key estimate, proved below, is that for any integer $z$ and $j=(z^2-H)/u$,
$$
 \log X\le C(1+h(q/u)+h(j)).                                      \tag{1}
$$
If $e\ne0$, let $t=e/q$. Then $q/u=j/t$, and the denominators of $j,t$ in lowest terms are exactly $D_u,D_q$. For a nonzero rational number the larger of the absolute numerator and denominator is at most their product. Consequently
$$
 h(j)+h(t)\le \log\frac{e^2D_u^2D_q^2}{uq}.
$$
Substitution gives $\log X\le C(1+4c\log X)$, impossible for $4Cc<1$ and large $X$. This is where using the same integer twice matters.

## The line estimate

We use [OpenAI, Vojta's conjecture and strong Bombieri–Lang, Theorem A](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L252-L287) over $\mathbb Q$ in point degree one. The following version spells out the uniformity needed for moving coefficients. Compare [the parameter argument in Window](WINDOW.md#L33-L43) and [the resolved total space in Blind](BLIND.md#L29-L43).

Let $P$ be a squarefree monic rational polynomial of fixed degree $m$, $s$ one plus the projective log height of its coefficient vector, and $n$ an integer with $P(n)\ne0$. For fixed rational $\delta>0$,
$$
 (m-1-\delta)h(n)\le
       \log\operatorname{rad}|\operatorname{num} P(n)|+O_{m,\delta}(s).       \tag{2}
$$
All constants are effective. Here is the exception argument. Start with the coefficient space of monic separable polynomials. On each irreducible base under consideration shrink to a smooth dense open, compactify and resolve the base and the product with the projective line. Over the open the divisor of the roots together with infinity is already smooth with disjoint geometric sections étale locally. Resolve its closure with the vertical boundary without modifying this open product.

On the generic line the log canonical divisor has degree $m-1$. Subtract $(m-1)$ times infinity and a principal divisor on the generic line to leave only vertical terms. Their heights cost $O(s)$ after shrinking the base. Indeed each vertical prime is dominated by the pullback of a base hypersurface containing its image, and the other effective components have heights bounded below off their supports. A big height is the pullback of the sum of the line and base heights. Base heights on the chosen open are $O(s)$ by the rational coordinate maps from the original coefficient locus. At primes of good reduction staying in the open, an integral $n$ avoids infinity and a contact requires $P(n)=0$ modulo the prime. The other primes have total log weight $O(s)$ by clearing denominators and evaluating fixed equations for the excluded locus on a finite choice of charts. Theorem A gives (2) off a proper closed subset.

For a component of that exception dominating the base the generic fiber is finite. A nonzero defining polynomial in $n$ gives $h(n)=O(s)$ by the elementary root bound after clearing denominators. Remove the base locus where all its coefficients vanish. Repeat on the discarded base loci and the closures of nondominating images, always decreasing base dimension. At a point base the exceptional set is finite. This proves (2) uniformly including exceptional parameters in the separable locus.

## The two quadratics and their possible collision

Write $r=q/u$ and use a variable $U$. At $U=u$ the two identities are
$$
 A(U)=(1-r)U^2+(3-r)U+56=27y^2,\qquad
 B(U)=rU^2+9jU-53=9z^2.
$$
Both are quadratic. The discriminant $r^2+218r-215$ has no rational zero, and $81j^2+212r>0$. They cannot be proportional since the leading coefficients are positive and the constant terms have opposite signs. Thus the monic least common multiple $P$ has degree $m=3$ or $4$. If either evaluation vanishes the root bound already gives (1).

Put $s=1+h(r)+h(j)$. The monic factors given by the gcd and the two remaining quotients have coefficient heights $O(s)$ by fixed-degree polynomial division. Ignore constant factors. These blocks are pairwise coprime. Outside primes of total log weight $O(s)$, all coefficients are integral, leading scalars are units, 2 and 3 are excluded, and the pairwise resultants are units. Each prime there dividing $P(u)$ hits just one block. Its order is even since that block occurs once in at least one of the two square identities. This includes a shared linear factor, which would disappear on taking the squarefree part of the **product** modulo squares.

Hence
$$
 \log\operatorname{rad}|\operatorname{num}P(u)|
 \le \tfrac12 m h(u)+O(s).
$$
Apply (2) with $\delta=1/4$. The remaining coefficient $m/2-1-1/4$ is at least $1/4$, proving (1).

## What this bounds

For $z^2=H$ itself, (1) gives $X\le C'(\max(|u|,|q|)/\gcd(u,q))^C$ without any exceptional curves. For a false match the theorem gives a polynomial lower bound on the combined loss and real error. In particular a candidate with a nonzero small discrepancy cannot hide behind a large gcd of the moduli. Direct use of the least common multiple would only give $|e|D_uD_q\ge uq/\gcd(u,q)$.

The open step for a first witness is to produce or exclude the shared integer in this window across unbounded Pell companions. The [local sieve](CONTACTS.md#a-bound-before-the-square-test) gives separate local roots. Combining arbitrary choices by CRT gives no bound on the distance to $\sqrt H$.
