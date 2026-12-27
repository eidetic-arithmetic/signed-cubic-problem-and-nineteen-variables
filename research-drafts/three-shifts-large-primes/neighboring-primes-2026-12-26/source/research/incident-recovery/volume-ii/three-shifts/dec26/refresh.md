# Changing a large prime while prescribing both neighboring factorizations

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

[Three shifts](../HANDOFF-2026-12-26.md) · [Earlier replacement theorem](../../Three-Consecutive-Cubic-Norms.tex#L3217) · [Earlier adaptive estimate](../sign-menus.md#summing-the-discrepancies)

At one site leave **one prime** free. Read the entire rest of that integer, and the exact small parts of both other integers. The following estimates allow an arbitrary table on these data. They let us keep the two small parts unchanged while replacing an inert prime by a split one. Alternatively we can prescribe new parts on either or both neighbors. In particular the prime replaced in a second move can be on a site whose residual sign was chosen in the first.

The free prime can instead be a transposition. Then the table can read the inert prime, every other transposition and the complete factorization left after deleting just this one transposition.

## Counts after deleting one prime

Use $X<t\le 2X$, $t\equiv3\pmod{108}$, $g_i=3-i$, $n_i=(t-i)/g_i$, $Q_i=108/g_i$ for $i=0,1,2$. Write $I,S,T$ for inert, completely split and transposition primes outside 6 in $\mathbb Q(\sqrt[3]2)$, and $G=S\cup T$. Set $L=\log X$, $h=L^{-B}$ for fixed $B>0$. Choose $0<\eta<.05$, then $\kappa>0$ sufficiently small, then $\delta>0$ sufficiently small. Write $Y=X^\delta$, and let $m_j$ be the entire part of $n_j$ supported on primes through $Y$.

Fix $i$. Write $n_i=m u p$, where $m=m_i\le X^\kappa$ is supported on $G$ through $Y$, $u\ge X^\eta$ is $Y$-rough and prime to 6, and $p$ is a prime in an interval $J$ with lower endpoint $P\ge X^\eta$ and logarithmic length in $[h,2h]$. Require
$$
  g_i m u J+i\subset(X,2X],\qquad
  p\equiv b=(mu)^{-1}\pmod{Q_i}.
$$
Choose a type $\tau\in\{I,S,T\}$ compatible with $b$ (positive sign modulo three for $I,S$, negative for $T$). Choose $z=X^{1/4}$ or $X^{2/5}$. Require $u$ free of inert primes through $z$ and, for $\tau=I$, require $P>z$.

A prescription $v=(m_j)_{j\ne i}$ consists of two coprime $G$-parts through $Y$, of product $R\le X^\kappa$ prime to $m$. Write $N_\tau^z(m,u,v;J)$ for the count of such $p$ in class $b$ of type $\tau$ for which the two other sites have exactly the prescribed parts, and neither has an inert prime through $z$. Put
$$
 \pi_m(v)=\frac1R\prod_{\substack{l\in G,\ l\le Y\\ l\nmid mR}}
                      \left(1-\frac2{l-1}\right),\qquad
 W_J=\frac{hP}{L^{5/3}} .
$$
Without the product cutoff this is a probability law. At each $l\nmid m$ in the product range a given neighbor has exact exponent $e\ge1$ with probability $l^{-e}$. The unused probability goes to no occurrence. At $l\mid m$ there is no choice.

**Theorem 1.** There are $0<c<C$ such that for every $A>0$,
$$
 \sum_{m,u,v}
 \left[(c W_J\pi_m(v)-N_\tau^z)_+
       +(N_\tau^z-C W_J\pi_m(v))_+\right]
 \ll_A XL^{-A}.                                                   \tag{1}
$$
The sum has the restrictions just given. The constants $c,C$ can be chosen independent of $\eta,\kappa,\delta$ if $P\ge X^{.319}$. We may sum over any fixed polylogarithmic number of intervals. The error constant can depend on the fixed parameters. In particular the set of triples $(m,u,v)$ selected for either inequality can depend arbitrarily on the three entries together.

### Proof of the distribution estimate

Fix $m,b,J$, and $v$ temporarily. Each prescription $m_j\mid n_j$ is a unit class on $up$ modulo $m_j$. For $l\mid m_j$ exclude the one lift modulo $l^{v_l(m_j)+1}$ that would increase the exponent. For $l\in G$ through $Y$ outside $mR$, exclude two unit classes modulo $l$. No further test is needed at primes of $m$. Independently exclude the two neighbor classes at every inert prime through $z$. The two classes at each such prime are distinct and nonzero by the shift differences. Every tested modulus $s$ is prime to 6 and both $u,p$ are units there.

Use the inert upper and lower sieves at level $X^{1/2-8\kappa}$ and fundamental-lemma upper and lower weights of level $X^\kappa$ for $G$. At a given $s\le X^{1/2-6\kappa}$ including $R$, the choices of $v$, roots and indices, with their absolute weights, cost at most $\tau_0(s)^D$ for a fixed $D$, where $\tau_0$ denotes the divisor function. Indeed each prescription exponent is either the exponent of $s$ or one less when positive, with at most two assignments to sites. The other choices have fixed divisor-power cost as in the [alternating sieve](../../Simultaneous-Cubic-Fibres/surface/surface.tex#L78).

Allow an arbitrary coefficient $0\le a_v(u)\le 1$ imposing any subset of the visible records. On dyadic blocks $u\asymp U$ with $UP\asymp Z=X/m$, the prime sum is common to all tables. Separate the fixed unit classes modulo $Q_i$ first. For a progression modulo $s$, character orthogonality gives the principal term $1/\varphi(s)$ times the unrestricted weighted count in those fixed classes. A nonprincipal character induced from conductor $q\mid s$ has no further coprimality restriction. The two sums to bound are
$$
 A_v(\psi)=\sum_u a_v(u)\psi(u),\qquad
 B(\psi)=\sum_{p\in J,\ p\equiv b\ (Q_i),\ p\in\tau}\psi(p)
$$
with all indicated restrictions on $u$ retained. In particular no moving height boundary occurs in the prime sum. For any $q$ the total weight of moduli divisible by $q$, including orthogonality denominators, is
$$
 \ll \tau_0(q)^D L^{O_D(1)}/\varphi(q).
$$
This follows by writing $s=qk$ and applying the divisor moment bound.

For $1<q\le L^M$ the [fixed-field prime estimate](../../Arithmetic-Records.tex#L623) saves any power of $L$ on $B(\psi)$ since $q$ is prime to 6. On $L^M<q\asymp Q\le X^{4\kappa}$ use ordinary character orthogonality **at one conductor** on the changing table,
$$
 \sum_{\psi\bmod q}|A_v(\psi)|^2\ll U(U+q)\ll U^2 .
$$
After Cauchy over the primitive characters the estimate no longer depends on $v$. Sum the modulus weights, then use Cauchy over $q$ and the primitive large sieve on the common $B$. This gives
$$
 \ll L^{O_D(1)} U Q^{-1/2} ((P+Q^2)P)^{1/2}
 \ll L^{O_D(1)} Z Q^{-1/2}.
$$
Here $8\kappa<\eta$. Choose $M$ sufficiently large.

For $q\asymp Q>X^{4\kappa}$ freeze $v$ first. The primitive large sieve on both sums and Cauchy bound a block by
$$
 X^{o(1)}(Z/Q+Z/\sqrt U+Z/\sqrt P+\sqrt Z Q).
$$
Even summing over the $X^{\kappa+o(1)}$ possible $v$ gives a fixed power saving relative to $Z$, since $Z\ge X^{1-\kappa}$ and $Q\le X^{1/2-6\kappa}$. Summing over $m$ costs at most a logarithm in the bound relative to $X$. This proves arbitrary logarithmic accuracy for the sieving sums. The operation of [summing by conductor](../sign-menus.md#summing-the-discrepancies) now uses the whole exposed integer $u$ as the changing coefficient and the deleted prime as the sole common sequence.

### Proof of the main terms

At $l\mid R$ the extra test costs $1/l$ by changing the principal denominator from $\varphi(R)$ to $\varphi(lR)$. At $l\nmid mR$ the cost at an allowed prime through $Y$ is $2/(l-1)$. Thus $1/\varphi(R)$ times the survival product on $G$ is exactly $\pi_m(v)$. The fundamental lemma has arbitrarily small relative error by taking $\delta/\kappa$ sufficiently small, uniformly by bounded sieve dimension. The inert product is $\asymp L^{-2/3}$. The [lower multiplier at parameter $5/4$](../../Three-Consecutive-Cubic-Norms.tex#L3240) has a strict positive margin, so the loss $8\kappa$ is permissible. The upper multiplier is bounded. Combine the two lower estimates by $ab\ge l_a u_b+u_a l_b-u_a u_b$ for nonnegative indicators with respective lower and upper weights. The fixed-class prime count in $J$ is $\asymp hP/\log P$ by Chebotarev. This proves upper and lower bounds of the stated sizes against every table. Selecting the two sets of deficits proves (1). ∎

## A change of the two neighboring parts

Write $w=X^{1/4}$, $z=X^{2/5}$, $H=(X/108)\prod_{l\in I,\,l\le w}(1-3/l)\asymp X/L$. Use a partition of $(X^{.319},X^{1-2\eta}]$ as above, splitting if necessary at $z$. Take sources with the following properties.

* The parameter has one simple inert prime above $X^{.319}$ and none else, or all its inert factors exceed $z$ and at least one exists.
* Choose **any** such inert mark $p\mid n_i$, in the partition. Require $m_j\le X^{\kappa/2}$ at every site and the whole-interval height condition. Then $u=n_i/(m_i p)\ge X^\eta$ for large $X$.

A move replaces $p$ by a completely split $q$ in the same interval and class modulo $Q_i$, leaving $m_i u$ fixed. Both other sites must avoid inert primes through $z$. The new parameter $g_i m_i u q+i$ still belongs to the original progression. It may still fail, including at $i$ if a second inert prime was present there.

**Theorem 2.** Suppose a set $F$ of forbidden destinations has size $|F|$. Fix $0<\epsilon<1$. With at most
$$
                 O(\epsilon^{-1}|F|)+O_A(XL^{-A})                    \tag{2}
$$
exceptions among marked sources, the following three choices are all available. Each specified destination pair $v'$ with both parts $\le X^{\kappa/2}$ offers at least $c W_J\pi_m(v')/2$ different moves outside $F$ whenever it passes the indicated choice rule.

1. Keep the exact pair $v$ at the source.
2. Draw $v'$ afresh from $\pi_m$. The exceptional set of draws **within the size bound** has probability at most $\epsilon$.
3. Keep either one of the two parts at its source value, and draw the other from its conditional law under $\pi_m$. Again the exceptional set of draws within the size bound has conditional probability at most $\epsilon$.

The implied constant in front of $|F|$ is absolute for sufficiently small fixed parameters. Under the first choice $q\equiv p\pmod R$, so the move preserves the entire small factorization even on the two sites where it changes the integer. In each choice the lower bound for a usable pair is $\gg_{\delta,B} X^{.319-\kappa}L^{-B-4}$ by Mertens and the formula for $\pi_m$.

**Proof.** A row is $(i,J,m,u)$ and the class is determined. In each row put mass $W_J\pi_m(v)$ on every pair of parts, before imposing the size bound. By (1) applied with type $S$ and cutoff $z$, the total mass of in-bound pairs offering too few moves is $\ll |F|+O_A(XL^{-A})$. Indeed if the count after forbidding $F$ is below half the lower main bound, the difference is paid by its positive deficit plus its incidences with $F$. A destination determines the row once its position and a split prime above $X^{.319}$ are named. There are at most nine choices.

The three sampling rules preserve $\pi_m$ on the unrestricted pairs. For the last rule this is the law of total probability. Consequently the mass of in-bound source pairs for which a rule has bad probability above $\epsilon$ is at most $1/\epsilon$ times the bad mass. For the unchanged pair use threshold one with weak inequality. The upper half of (1), now for type $I$ at cutoff $w$, transfers this bound to the actual source count, proving (2). Finally $g_i m_i u$ is a unit modulo $R$ and both parameters have identical residues there, proving the congruence. ∎

## Histories with changes of sign

**Corollary 3.** Suppose the clean count is $o(H)$ along a sequence. For each fixed depth $d$, any specified initial residual signs and any $B>0$, choose $\eta$, then $\kappa$, then $\delta$ sufficiently small. There are $\gg H$ initial parameters with those signs and exactly one inert factor above $X^{.319}$, simple, admitting the following moves through depth $d$.

At every nonterminal node one may choose any inert mark. Every mark has all three options of Theorem 2 with $\epsilon=.01$ and the same lower bound per usable pair. The children counted in these bounds still fail and admit all the remaining moves. In the second and third options one may prescribe arbitrarily the signs of all the redrawn parts. In each case at least $.2$ of the relevant probability law gives usable pairs with the prescribed signs. One may keep all parts fixed throughout instead.

**Proof.** The signs are $\chi_{-3}(m_j)$ since $\chi_{-3}(n_j)=1$. In the independent local law $\pi_m$, every nonempty product of signs has mean $o(1)$ uniformly for $m\le X^{\kappa/2}$. Indeed for a subset of $a$ redrawn sites the local factor at a transposition $l\nmid m$ is $1-2a l/(l^2-1)$. In a conditional redraw of one site, omit also primes dividing the fixed neighbor and divide the local odd-exponent probability by $1-1/(l-1)$ at the rest. Even restricting to $L^2<l\le Y$ the reciprocal sum over transpositions diverges, and deleting divisors of $m$ and the fixed part costs $o(1)$ there. The expected log of each redrawn part is $O(\delta L)$ by Mertens, also for this conditional law. The size cut thus loses $O(\delta/\kappa)$ and the claim about sign choices follows.

Start with the [profile theorem](../sign-profile.md#one-exception-with-complete-small-factors-at-all-three-sites) restricted to $\prod m_i\le X^{\kappa/2}$. Its reference mass for each sign pattern is $1/8+o(1)-O(\delta/\kappa)$, so after removing clean inputs there are $\gg H$ initial sources, with absolute lower constant. For states passing through $w$, the upper sieve removes $O(h H)+o(H)$ parameters in the boundary strips of relative width $O(h)$. These strips suffice for the whole-interval height restriction simultaneously for every mark. The number of such states with a prime above $X^{1-2\eta}$ at any site is $O(\eta^{2/3}H)+o(H)$, with absolute constant. This is the [small cofactor estimate](../../Iterating-Prime-Replacement.md#1-the-state-that-survives), since the cofactor is then clean.

Forbid clean parameters, the boundary strips and the large-prime tail. Induct backwards using (2), also forbidding at the preceding step any state with a defective mark. A move automatically produces a parameter passing through $z$ and the size cut. There are at most nine marks to check per state. At fixed depth the total forbidden count is $O_d(\eta^{2/3}H)+o(H)$ with a constant independent of the small parameters. Choose $\eta$ first to retain a positive fraction of the initial count. All choices hold at once, so subsequent prescriptions may use the history. ∎

## Reading every factor except a transposition

For the initial parameters of Corollary 3 one can require a transposition $r>X^{2\eta}$ at the exceptional site. Indeed sieving the three sites through a sufficiently small fixed power $X^a$ for inert factors and one site for transpositions in $(X^{2\eta},X^a]$ removes the cases of **absence** at cost $O_a(\eta^{1/2}H)$ by the dimension $3/2$ upper sieve and Chebotarev–Mertens. Here $2\eta<a<1/4$ and the progression has elementary CRT remainder $O(3^{\omega(d')})$ at index $d'$. Take $\eta$ small before applying Corollary 3.

For every such transposition write $u=n_i/(m_i r)$. Now $u$ itself includes the inert obstruction and is at least $X^{.319}$. Partition the range of $r$ into intervals as in Theorem 1, for example using $(X^\eta,X^{.8}]$. Omit the boundary strips as before. For **any** set $\mathcal A$ of visible data $(i,J,m_i,u,v)$ the number of these marked initial parameters lying over it is at most
$$
        C_\eta\sum_{\mathcal A} W_J\pi_{m_i}(v)+O_A(XL^{-A}).       \tag{3}
$$
Use (1) for $T$ at cutoff $w$. Thus an adversary choosing even after seeing the complete trees cannot cover the initial sources by records of total displayed weight $o(H)$. The visible integer determines every factor of the exceptional site except the deleted transposition. The same statement with the inert prime deleted holds by the $I$ case of (1). Both exclusions of negligible weight may be made together.

**What is missing.** The upper bound (3) exposes an inert prime by leaving a transposition to average over. When we replace the inert prime instead, (1) averages over this new prime. The statements do not give a joint comparison across the two deletions retaining full cleanliness of both other sites. Even a history on which all three complete small parts are constant permits a new large inert prime on either neighbor after each repair.
