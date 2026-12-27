# The walk length paid by a raw dilation graph

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

[The third-sieve estimate](third-centers.md#averaging-the-root) · [The localized pairing](third-centers.md#returning-to-the-original-shifts) · [The different signed comparison family](pair-transfer.md#the-physical-pairing) · [Finite checks](check_third_length.py)

The third-sieve argument uses a walk of length $2R$ with $R=\exp(O(\sqrt{\log\log X}))$. A matching lower bound on this scale holds for a step in the proof. We give it relative to the **actual unsigned mass** of the bilinear form. It does not depend on the sizes of the endpoint norms or on upper bounds for the number of walks.

## A trace bound from below

Use finite weighted state spaces, with each state at an integer position. Write $u_n$ for the indicator of the source states at $n$ and let $A$ be a matrix from target functions to source functions, with adjoint for these measures. Let $f$ be constant at each source position, with values $f_n$ supported on positions $I$, and let $g$ be arbitrary. Define
$$
 \begin{aligned}
 P_+&=\langle |f|, |A|\,|g|\rangle,\\
 T_R&=\sum_{n\in I}\langle u_n,(AA^*)^R u_n\rangle,\\
 \mathcal B_R(H)&=\|g\|\,\|f\|^{1-1/R}
                   \big(H\|f\|_\infty^2 T_R\big)^{1/(2R)}
                     \qquad(R\ge1).
 \end{aligned}
$$
Here $|A|$ takes entrywise absolute values. For displacements at most $H$ the [local trace estimate](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Weighted-Dilation-Graphs-Smooth-Shifted-Primes-and-Totient-Fibers-September-24-2026/build/sections/02-transference.tex#L1260-L1335) bounds $|\langle f,Ag\rangle|$ by a constant times $\mathcal B_R(H)$. The factor $H$ in this expression comes from bounding the sum of the squared positional values on one block by its length times the supremum.

**Lemma.** Distinguish any subcollection of entries with absolute pairing mass $P_{\rm sel}$, defined as for $P_+$ but using only the selected entries. Suppose each target state is reached by selected entries from at most $d$ source positions in $I$. Suppose also that for each target state and fixed source position, all nonzero entries at these two data have the same phase. Then
$$
                   \mathcal B_R(H)\ \ge\
                    \frac{H^{1/(2R)}}{\sqrt d}\,P_{\rm sel}.         \tag{1}
$$

**Proof.** Let $J_n$ be the set of target states reached from position $n$ by selected entries. The phase hypothesis gives $|A|^*u_n=|A^*u_n|$. Hence
$$
 P_{\rm sel}\le\sum_{n\in I}|f_n|\,\|A^*u_n\|\,\|g\mathbf1_{J_n}\|
       \le \sqrt d\,\|g\|
                    \left(\sum_n |f_n|^2 \|A^*u_n\|^2\right)^{1/2}.
$$
Spectral Hölder bounds $\|A^*u_n\|^2$ by
$\|u_n\|^{2-2/R}\langle u_n,(AA^*)^R u_n\rangle^{1/R}$.
Sum with weights $|f_n|^2$ and apply Hölder again, using
$\sum_n |f_n|^2 \|u_n\|^2=\|f\|^2$. This proves (1). ∎

## How many positions can reach one target?

Suppose a step goes from source position $Dw$ to target position $Dv$, where $v=w+k$ and $k$ is a fixed nonzero integer. Here $D$ is a positive integer at most $H$, with arbitrary factors, and we allow arbitrary lists and weights. The phase hypothesis holds for any signed edge test depending on the positions and any nonnegative list weights, since the two positions determine $D$. With $k$ fixed one may enlarge the localization scale by $|k|$.

Call a positive integer $v$ typical if
$$
          \omega_{\le H}(v)\le K\log\log(10H),
$$
where $\omega_{\le H}$ counts distinct prime factors through $H$ and $K$ is a fixed large constant. Use **all** entries with typical $v$ for the selected collection in (1), and denote its absolute mass by $P_{\rm typ}$.

**Theorem.** Assume the phase hypothesis of the lemma. Write $L=\log X$. If $P_{\rm typ}>0$ and $\mathcal B_R(H)\le L^{-\epsilon}P_{\rm typ}$ for some fixed $\epsilon>0$, then for all large $X$
$$
                         R\ge \exp(c\sqrt{\log L})                  \tag{2}
$$
for a constant $c>0$ depending only on $\epsilon,K$.

**Proof.** Fix the target position $b$. If it has a selected entry then $b=Dv$ with $v$ typical. Thus the number of primes through $H$ dividing $b$ is at most
$$
          \frac{\log H}{\log2}+K\log\log(10H).
$$
For every selected entry ending here, $v'=b/D'$ with $D'\le H$ is determined on primes above $H$. At smaller primes choose at most $K\log\log(10H)$ of the primes just counted. At any chosen $p$ the exponent in $v'$ lies between $v_p(b)-\log H/\log2$ and $v_p(b)$. Thus there are at most $\exp(O_K((\log\log(10H))^2))$ possible $v'$. Each determines $D'$ and the source position $b-kD'$. This bounds the number $d$ in (1), independently of the mark space.

Consequently
$$
       2\epsilon\log L+\frac{\log H}{R}
                    \ \le\ \log d\ \ll_K\ (\log\log(10H))^2 .
$$
The first term forces $\log\log(10H)\gg\sqrt{\log L}$. The second then gives (2) since $x/(\log x)^2$ is eventually increasing. ∎

For [the particular lists with $s$ groups and one omission per group](third-centers.md#the-graph-and-the-omitted-products) one may use $P_+$ without any typical restriction. Indeed a fixed target list allows at most $M^s$ displacements. For the step bound $H_*$ there, $M\ll\log H_*$ and $s\ll\log\log(10H_*)$, giving the same estimate for $\log d$.

## The exceptional integers

Suppose $H\to\infty$, $H=X^{o(1)}$. Use $w=t-i$, $v=t-j$, $u=t-l$ as in the [third-sieve theorem](third-centers.md#two-clean-sites-with-a-larger-third-sieve). On $X<t\le2X$, $t\equiv3\bmod108$, uniformly for $1\le Z\le X$, the number with $w,v$ fully clean, $u$ clean through $Z$ and $v$ atypical is
$$
                       o(XV(X)^2 V(Z)).                             \tag{3}
$$
In particular at $Z=X$ the cost on the scale of the desired triple lower bound is $o(X/\log X)$.

Indeed let $m=\lfloor\min(\log\log(10H),\sqrt{L/\log(10H)})\rfloor$. Then $m\to\infty$ and $H^m=X^{o(1)}$. Ignore the two primes $2,3$. For any ordered tuple of $m$ distinct remaining primes through $H$ dividing $v$, all must be allowed. Let $d$ be their product. Its divisibility gives one progression of step $108d$. Sieve at inert primes through $X^{.01}$ for the two clean tests and through $\min(Z,X^{.01})$ for the other. These primes are coprime to $d$ and the roots are disjoint. The ordinary upper sieve at level $X^{1/3}$ bounds this count by
$$
                        \ll X V(X)^2 V(Z)/d,
$$
using Mertens to compare the truncated products. The summed progression error per tuple is negligible since $d=X^{o(1)}$. Sum over ordered tuples to bound the falling factorial moment by $O(XV(X)^2V(Z))(C_0\log\log(10H))^m$ for a fixed $C_0$. On an atypical integer the factorial is at least $((K-2)\log\log(10H))^m$ eventually. Choose $K>C_0+3$ to obtain (3).

## Scope

The [path CRT estimate](third-centers.md#averaging-the-root) needs $R\log L\log Y=o(L)$. With (2) this puts $\log Y/L$ below $\exp(-c\sqrt{\log L})$, up to changing the constant. The upper construction reaches that form with another constant. Simply shortening the walk cannot give a log-power saving for such a graph by the localized trace bound at a fixed-power sieve cutoff.

The result concerns the specific expression $\mathcal B_R(H)$ with $H$ bounding the dilations, and gains relative to $P_{\rm typ}$ (or to $P_+$ for the particular lists). It leaves open signed comparisons with phases varying within one source position, a localization using more endpoint information, and methods of averaging the root without the simultaneous path CRT count.
