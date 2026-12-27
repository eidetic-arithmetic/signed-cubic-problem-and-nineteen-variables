# Which sign information can a hidden failure retain?

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

26 December 2026 · [Three shifts](HANDOFF-2026-12-26.md) · [Weighted labels](Weighted-labels.md#hiding-a-bad-label-on-one-list) · [Large primes in the integers](cofactor-moments.md)

For a prime outside $6$, write $S,I,T$ for split, inert and transposition. The reference probabilities are $1/6,2/6,3/6$. Only $I$ fails. The quadratic character modulo three is $+1$ on $S,I$ and $-1$ on $T$. In the regular progression each normalized shift is $1\bmod3$.

If all factor sizes are known and the product of the signs at a site must be positive, the [fixed-list argument](Weighted-labels.md#proof-of-the-theorem-and-extension-to-shared-sites) changes as soon as there is a prime of logarithmic weight above half. Reading every other label costs less than half and tells whether that prime is a transposition. In particular, for three lists each having such a prime and at least one other positive-weight entry, a reference law of independent labels conditioned on positive sign at each site gives positive probability to the visible event that each of the three complements is clean with negative sign. On this event all three sites are clean. Preserving the joint reading of these complements already prevents a missing triple. This reasoning uses fixed lists and the observation budget below half **separately** on all three sites.

## Deleting all transpositions

Can one build a single bounded rule across varying size lists that ignores the transpositions? This would remove the need to know their individual weights. The following obstruction uses only the independent reference probabilities. It concerns this specific consistency condition across lists.

**Theorem.** Assign a real value $U$ to each finite unordered list of positively weighted labels of total weight at most one. The following four requirements are incompatible.

1. $-2\le U\le1$.
2. $U=1$ on every list without $I$.
3. Deleting any entry labelled $T$ does not change $U$.
4. For any fixed list, appending new entries of total weight strictly above $1/2$, with combined total at most one, gives mean zero upon sampling the new labels independently from the reference probabilities.

Requirement 4 is the mean condition used to hide a failing site. Indeed $1-U$ and $1+U/2$ would be two nonnegative weights of reference mean one after each such reading, the former excluding every clean list.

**Proof.** Use weights
$$
 a=1/7,\qquad b=3/7,\qquad 1/2<c<4/7.
$$
For a list $J$ of at most four entries of weight $a$, define
$$
 V(J)=3U(J)+U(J,S_b)+2U(J,I_b).
$$
Subscripts indicate weights. For $|J|\le3$ the two appended weights $a,b$ have sum above half and the combined weight is at most one. Averaging first at $b$ and then at $a$, using deletion, gives
$$
 3V(J)+V(J,S_a)+2V(J,I_a)=0.
$$
Consequently
$$
 16 V(I_a^4)=\sum_{k=0}^4\binom4k3^{4-k}V(S_a^k).
$$
Here powers denote repeated entries. This is the fourth iterate of the recurrence replacing one $I_a$ by either deletion or $S_a$, with coefficients $-3/2$ and $-1/2$.

Each $V(S_a^k)$ is at least $3+1-4=0$. The empty list gives a stronger bound. Append weight $c$ to $I_b$ to obtain
$$
 3U(I_b)=-U(I_b,S_c)-2U(I_b,I_c)\ge-3.
$$
Thus $V(\varnothing)=4+2U(I_b)\ge2$. This yields $16V(I_a^4)\ge162$, whereas $V\le6$ gives $16V(I_a^4)\le96$. ∎

The same proof works whenever $a+b>1/2$, $4a+b\le1$ and $b<1/2$. In particular the inequalities on the weights can all be strict.

A rule may still use the positions or sizes of transpositions, or depend on information outside a single site. The arithmetic estimates do not assert the invariance in requirement 3. Deleting a factor of one normalized shift changes the other two integers at fixed spacing.
