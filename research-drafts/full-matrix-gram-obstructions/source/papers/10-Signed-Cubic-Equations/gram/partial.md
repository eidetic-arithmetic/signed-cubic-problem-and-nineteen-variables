# Integral specialization after discarding one row

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

26 December 2026 · [Projection with division](forget.md#a-projection-theorem-including-division) · [The original chain](fixed.md#a-chain-of-quadratic-characters)

## One omitted character

Use the [character construction](fixed.md#a-chain-of-quadratic-characters) for any **even** $m\ge2$. Take the first $m-1$ primes $p_i=1\bmod8$, and set
$$
    d_1=p_1,\qquad d_i=p_{i-1}p_i\ (1<i<m),\qquad d_m=2p_{m-1}.
$$
Use $x=8a+3$ and $xy_i=z_i^2+d_i$. The full system $W$ has no integral point in these variables. Indeed outside the $p_i$, each odd prime dividing $x$ makes all $-d_i$ squares, hence makes $2$ a square by multiplication. The $p_i$ themselves are $1\bmod8$. Even with either sign this contradicts $x=3\bmod8$.

Let $J$ be any proper sublist. Prescribe a minus sign for one omitted row and plus signs everywhere else. The character calculation for a prime $x=3\bmod8$ is
$$
          -\epsilon_1,\ -\epsilon_1\epsilon_2,\ldots,\
          -\epsilon_{m-2}\epsilon_{m-1},\ \epsilon_{m-1},
       \qquad \epsilon_i=(x/p_i).
$$
Recursion realizes the prescription. At two take a local unit $x=3\bmod8$. At each $p_i$ take any unit with this character. At all other odd primes take any unit. On **the full system**, $z$ is unrestricted and $y_i=(z_i^2+d_i)/x$ is integral locally. Each of these local open sets is Zariski dense in $W$, by the parametrization on $x\ne0$.

## Combining finite and real requirements

Fix a finite set of primes including two and all the $p_i$. At each choose one full local point as above, to any fixed precision. Let $H$ be any nonzero homogeneous polynomial function on the leading cone of $W$, using $x$ in place of $a$. There are integral points of $W_J$ satisfying the approximations with arbitrarily large positive prime $x$, all coordinates $O(x)$, such that on a subsequence the coordinates divided by $x$ converge to a point of the full leading cone with $H\ne0$.

Take a common modulus $M$ supported on the finite set, with sufficient precision also after dividing $x-3$ by eight. Dirichlet gives arbitrarily large primes $x$ in the imposed unit class modulo $M$. For $i\in J$ select a root of $-d_i$ modulo $x$ as well as the prescribed class of $z_i$ modulo $M$. For other rows impose just the prescribed class modulo $M$. Representatives may be taken in $[0,Mx)$ and changed independently by multiples of $Mx$. Pass to a subsequence on which all initial $z_i/x$ converge. The available limiting vectors contain a translate of $M\mathbb Z^m$. On the full leading cone at $x=1$ one has $y_i=z_i^2$ and $H$ is a nonzero polynomial in $z$. Choose fixed multiples to make it nonzero on the limit. For $i\in J$ solve for $y_i$ exactly. Otherwise take a nearest integer in the prescribed class to $(z_i^2+d_i)/x$. This proves the assertion.

## All relations on boundedly many readings

**Theorem.** Fix $r,D$ and use any even $m>E(r,D)$ from the [projection theorem](forget.md#a-projection-theorem-including-division). For any $r$ integer-valued quadratic or lower degree rational readings of $(a,z,y)$, **all** polynomial identities over $\mathbb Q$ of degree at most $D$ holding on their image of $W(\mathbb Q)$ have a common integral solution in the space of the readings.

Indeed $W(\mathbb Q)$ is dense by parametrization, so the identities hold on $W$. Change from $a$ to $x$ and lift the readings to $W_J$ by the projection theorem. This is a proper sublist. At every prime with denominators in the lifts use the indicated full local point. The readings there are integral by continuity from integer arguments, and the lifts agree with them. Integrality persists under sufficiently close approximation in $W_J$. Apply the preceding construction. Elsewhere the lifts are automatically integral. Every identity holds on these same lifted values. ∎

Thus one fixed negative input defeats all cubic tests of bounded active dimension even if the only condition on the test is vanishing on **rational** solutions under the honest readings. Rational linear coordinates obtained by an integral unimodular change preserve integer-valuedness. Nothing here requires that the honest image exhaust the output zeros.
