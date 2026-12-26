# A45. Complete resolution of rational single-cubic Hilbert's 10th ($Q_\infty$) and exact $I_4$ embedding of smooth cubic surfaces

[Cone-Sha embedding in $I_3$ (A40)](Cone-Sha-Obstruction.md) · [Parabolic ADE cubics (A44)](Parabolic-Linear-Witness.md) · [Nonary Hasse principle](../../../../../../../../papers/10-Signed-Cubic-Equations/nonary/nonary.pdf) · [Exact checks](check_rational_cubic_h10.py) · [Lean 4.36.0](RationalCubicH10_436.lean)

## 1. Main theorems

For $n \ge 1$, let $Q_n$ denote the decision problem asking whether a single polynomial $F(x_1,\dots,x_n) \in \mathbb Q[x_1,\dots,x_n]$ of total degree at most $3$ has a rational zero $x \in \mathbb Q^n$, and let $Q_\infty := \bigcup_{n \ge 1} Q_n$. Recall that $I_n$ denotes the corresponding integer-zero problem over $\mathbb Z^n$.

**Theorem A45.1 (Unconditional dimension reduction $Q_\infty \equiv_T Q_7$ — one dimension sharper than $I_\infty \equiv_T I_8$).**
After deleting dead translation directions, rational solubility $F(x_1,\dots,x_n) = 0$ over $\mathbb Q^n$ is **unconditionally decidable in every active dimension $n \ge 8$** (using [nonary/nonary.tex, Theorem 1.1](../../../../../../../../papers/10-Signed-Cubic-Equations/nonary/nonary.tex) for nonary cubic forms in $n+1 \ge 9$ homogeneous variables and Kollár's unirationality theorem). In particular,
$$
 Q_\infty \equiv_T Q_7. \tag{1}
$$

**Theorem A45.2 (Complete conditional solution of rational single-cubic Hilbert's 10th $Q_\infty$ — contrasting OpenAI's undecidability of general $H10(\mathbb Q)$).**
Assume:
1. **Finiteness of $\Sha(E/\mathbb Q)$ in Selmer corank $\ge 2$** for elliptic curves $E/\mathbb Q$ whose $p^\infty$-Selmer group has corank $\ge 2$ at **every** prime $p$ (needed only for such smooth plane cubics in $Q_2$; all curves with $p^\infty$-Selmer corank $\le 1$ at *some* prime $p$ are **already unconditionally handled** by OpenAI Family 002, *The Selmer converse for elliptic curves at every prime*, October 7, 2026), and
2. **Colliot-Thélène's Brauer–Manin conjecture** for smooth projective rationally connected varieties over $\mathbb Q$ of dimension $2 \le d \le 6$ (in fact, only for smooth projective models $\widetilde X$ of geometrically irreducible non-conical cubic hypersurfaces in $\mathbb P^3, \dots, \mathbb P^7$; for smooth cubic hypersurfaces in $\mathbb P^4, \dots, \mathbb P^7$, $\operatorname{Br}(\overline X)/\operatorname{Br}(\mathbb Q) = 0$, so this is the pure Hasse principle).

Then **single-cubic Hilbert's 10th problem over $\mathbb Q$ ($Q_\infty$) is completely decidable in every dimension $n \ge 1$**. In sharp contrast, OpenAI Family 004 (*Hilbert's tenth problem over the rational numbers*, October 6, 2026) proves that **general** $H10(\mathbb Q)$—already in quartic normal form with unbounded variables—is **undecidable** of Turing degree $0'$. Conversely, deciding $Q_2$ unconditionally already decides corank-$\ge 2$ $\Sha(E/\mathbb Q)[3]$-triviality, and deciding $Q_3$ unconditionally decides rational-point existence on all smooth cubic surfaces over $\mathbb Q$.

**Theorem A45.3 (Unconditional $I_4$ embedding of smooth cubic surface rational solubility & Cassels–Guy witness).**
Let $S : C(x_1, x_2, x_3, x_4) = 0 \subset \mathbb P^3_{\mathbb Q}$ be any smooth cubic surface with $C \in \mathbb Z[x_1,x_2,x_3,x_4]$ homogeneous of degree $3$ such that the hyperplane section $H_0 := S \cap \{x_4 = 0\}$ is a smooth plane cubic over $\mathbb Q$ avoiding the $\le 18$ Eckardt points of $S(\overline{\mathbb Q})$ (always achieved by a computable $\mathrm{GL}_4(\mathbb Z)$ change of coordinates). Let $p \ge 5$ be **any** prime of good reduction for both $S$ and $H_0$ such that $H_0(\mathbb F_p)$ contains no Eckardt point of $S_{\mathbb F_p}$ (automatic for every prime avoiding one computable nonzero integer resultant $R_{\mathrm{Eck}}(S, H_0)$). Then:
$$
 S(\mathbb Q) \ne \emptyset \;\Longleftrightarrow\; \exists (x_1, x_2, x_3, x_4) \in \mathbb Z^4,\quad C(x_1, x_2, x_3, p x_4 + 1) = 0. \tag{2}
$$
Moreover, if $S(\mathbb Q_q) \ne \emptyset$ for all places $q$ (and $S(\mathbb F_p) \setminus H_0(\mathbb F_p) \ne \emptyset$, automatic for all $p \ge 11$ by Weil's bound and explicit for $p = 5, 7$), then $C(x_1, x_2, x_3, p x_4 + 1) = 0$ is **everywhere locally soluble** over $\mathbb R$ and every $\mathbb Z_q$.

* **Explicit $I_4$ Brauer–Manin witness (Cassels–Guy at $p = 7$):**
  $$
   F_{\mathrm{CG}}(x, y, z, w) := 5 x^3 + 9 y^3 + 10 z^3 + 12 (7 w + 1)^3 = 0 \in I_4 \tag{3}
  $$
  is locally soluble over $\mathbb R$ and over $\mathbb Z_q$ for **every** prime $q$ (with smooth $\mathbb Z_q$-solutions at every prime $q$, including $(-1,0,0,0) \bmod 7$), yet has **zero integer solutions** in $\mathbb Z^4$.
* **Two independent classical arithmetic walls inside $I_\infty$:** Combined with [A40](Cone-Sha-Obstruction.md), any unconditional decision procedure for single-cubic integer feasibility $I_\infty$ (already at $I_4$) must unconditionally decide **both** $\Sha(E/\mathbb Q)[3]$-triviality (embedded in $I_3$ by A40) **and** rational-point existence on all smooth cubic surfaces over $\mathbb Q$ (embedded in $I_4$ by Theorem A45.3).

## 2. Proof of Theorems A45.1 and A45.2

Let $F \in \mathbb Q[x_1,\dots,x_n]$ have degree $\le 3$ and active dimension $n$ (after deleting dead translation directions by exact linear algebra).

### Step 1: Reduction to geometrically irreducible non-conical cubics
* **$\deg F \le 2$:** unconditionally decidable over $\mathbb Q$ by Hasse–Minkowski.
* **$n = 1$:** rational root theorem (unconditional).
* **$\overline{\mathbb Q}$-reducible:** if $F$ factors over $\mathbb Q$, decide each factor of degree $\le 2$ by Hasse–Minkowski; if $F$ is irreducible over $\mathbb Q$ and splits over $\overline{\mathbb Q}$, it splits as three Galois-conjugate affine linear forms over a cubic field $K/\mathbb Q$, so $F(x) = 0$ over $\mathbb Q^n$ is equivalent to three rational linear equations (unconditional linear algebra).
* **Projective cones:** let $\overline X = V(\overline F) \subset \mathbb P^n_{\mathbb Q}$ be the projective closure of $F = 0$, with hyperplane at infinity $H_\infty = \{w = 0\}$. Compute the projective cone-vertex space $V(\overline F) = \{v \in \mathbb Q^{n+1} : \sum v_i \partial_i \overline F \equiv 0\}$.
  * If $V(\overline F) \ne 0$ and $V(\overline F) \subseteq H_\infty$, any nonzero $v \in V(\overline F)$ is a dead translation direction of $F$, contradicting active dimension $n$.
  * If $V(\overline F) \not\subseteq H_\infty$, any point $P \in \mathbb P(V(\overline F))(\mathbb Q) \setminus H_\infty$ is immediately an affine rational zero of $F$.
  Thus we may assume $\overline X$ is **geometrically irreducible and not a cone** (over $\mathbb Q$ and equivalently over $\overline{\mathbb Q}$, since $V(\overline F)$ is defined by linear equations over $\mathbb Q$).

### Step 2: Dimension $n = 2$ (plane cubics)
* If $\overline X \subset \mathbb P^2$ is singular, its unique singular point $P$ is Galois-invariant, hence rational. If $P \notin H_\infty$, $P$ is an affine rational zero; if $P \in H_\infty$, stereographic projection from $P$ is birational to $\mathbb P^1_{\mathbb Q}$, yielding dense affine rational zeros.
* If $\overline X \subset \mathbb P^2$ is smooth (a genus-$1$ curve $C/\mathbb Q$): under **finiteness of $\Sha(E/\mathbb Q)$**, one effectively decides whether $C(\mathbb Q) \ne \emptyset$ (interleaving point search with $m$-descent / Cassels–Tate pairing on the Jacobian $E = \operatorname{Jac}(C)$) and, when $C(\mathbb Q) \ne \emptyset$, computes the Mordell–Weil group $E(\mathbb Q)$ (rank and finite torsion of order $\le 16$ by Mazur). If $\operatorname{rank} E(\mathbb Q) \ge 1$, $C(\mathbb Q)$ is infinite and hence meets $C \setminus H_\infty$ (since $|C \cap H_\infty| \le 3$); if $\operatorname{rank} E(\mathbb Q) = 0$, list the finite set $C(\mathbb Q)$ and check whether any point lies outside $H_\infty$.

### Step 3: Exact affine-projective equivalence for all $n \ge 3$
**Lemma (Affine-Projective Equivalence).** Let $\overline X \subset \mathbb P^n_{\mathbb Q}$ ($n \ge 3$) be a geometrically irreducible, non-conical cubic hypersurface. Then:
$$
 \overline X(\mathbb Q) \setminus H_\infty \ne \emptyset \;\Longleftrightarrow\; \overline X(\mathbb Q) \ne \emptyset. \tag{4}
$$
*Proof.* The forward direction is immediate. Conversely, suppose $P \in \overline X(\mathbb Q)$. If $P \notin H_\infty$, we are done. Assume $P \in H_\infty$.
* If $P \in \operatorname{Sing}(\overline X)$, move $P$ to $[0:\dots:0:1:0]$; then $F(x', x_n) = A(x') x_n + B(x')$ with $A \not\equiv 0$ (since $\overline X$ is not a cone with vertex $P$). Choosing any $x' \in \mathbb Q^{n-1}$ with $A(x') \ne 0$ gives $(x', -B(x')/A(x')) \in \overline X(\mathbb Q) \setminus H_\infty$.
* If $P \in \overline X_{\mathrm{sm}}$, then by **Kollár (2002, Theorem 1.2, *Unirationality of cubic hypersurfaces*)**, every non-conical cubic hypersurface $\overline X \subset \mathbb P^n$ ($n \ge 3$) over an infinite field with a smooth rational point is **unirational over $\mathbb Q$**. Hence $\overline X(\mathbb Q)$ is Zariski dense in $\overline X$, so $\overline X(\mathbb Q) \setminus H_\infty \ne \emptyset$. $\blacksquare$

### Step 4: Active dimension $n \ge 8$ (unconditional) vs. $3 \le n \le 7$ (Colliot-Thélène)
For any geometrically irreducible, non-conical cubic hypersurface $\overline X \subset \mathbb P^n_{\mathbb Q}$ ($n \ge 3$), compute a strong resolution of singularities $\pi: \widetilde X \to \overline X$ over $\mathbb Q$ (effective in characteristic $0$ via Lean-verified `ResolutionOfSingularities`, Project 01, Alpöge–Anonymous–Claude; if $\overline X$ is smooth, $\widetilde X = \overline X$).
* **Rationally connected smooth model:** If $\overline X$ is smooth, it is a smooth cubic hypersurface in $\mathbb P^n$ ($n \ge 3$), hence Fano and rationally connected. If $\overline X$ is singular and non-conical, stereographic projection from any $P \in \operatorname{Sing}(\overline X)(\overline{\mathbb Q})$ shows $\widetilde X_{\overline{\mathbb Q}}$ is birational to $\mathbb P^{n-1}_{\overline{\mathbb Q}}$, so $\widetilde X$ is smooth projective and geometrically rational (hence rationally connected).
* **Exact lifting of rational points:** We claim
  $$
   \overline X(\mathbb Q) \ne \emptyset \;\Longleftrightarrow\; \overline X_{\mathrm{sm}}(\mathbb Q) \ne \emptyset \;\Longleftrightarrow\; \widetilde X(\mathbb Q) \ne \emptyset. \tag{5}
  $$
  Indeed, $\widetilde X(\mathbb Q) \ne \emptyset \Rightarrow \overline X(\mathbb Q) \ne \emptyset$ via $\pi$, and $\overline X_{\mathrm{sm}}(\mathbb Q) \ne \emptyset \Rightarrow \widetilde X(\mathbb Q) \ne \emptyset$ because $\pi$ is an isomorphism over $\overline X_{\mathrm{sm}}$. Finally, if $P \in \operatorname{Sing}(\overline X)(\mathbb Q)$, stereographic projection from $P$ is a $\mathbb Q$-birational isomorphism $\overline X \dashrightarrow \mathbb P^{n-1}_{\mathbb Q}$, so $\overline X_{\mathrm{sm}}(\mathbb Q)$ is Zariski dense in $\overline X$ and in particular nonempty!
* **Active dimension $n \ge 8$ ($n + 1 \ge 9$ homogeneous variables, unconditional):** By [nonary/nonary.tex, Theorem 1.1](../../../../../../../../papers/10-Signed-Cubic-Equations/nonary/nonary.tex) (for $n = 8$, and Heath-Brown 1983 for $n \ge 9$ where $\overline X(\mathbb Q) \ne \emptyset$ always), $\overline X(\mathbb Q) \ne \emptyset$ holds if and only if $\overline X(\mathbb Q_p) \ne \emptyset$ for all primes $p$ (effectively decidable via Hensel's lemma and Weil bounds). Combined with Lemma~(4), this proves $Q_\infty \equiv_T Q_7$ unconditionally.
* **Active dimensions $3 \le n \le 7$ (Colliot-Thélène):** By~(4),~(5), and Colliot-Thélène's conjecture on the smooth projective rationally connected variety $\widetilde X$,
  $$
   \overline X(\mathbb Q) \setminus H_\infty \ne \emptyset \;\Longleftrightarrow\; \widetilde X(\mathbb Q) \ne \emptyset \;\Longleftrightarrow\; \widetilde X(\mathbb A_{\mathbb Q})^{\operatorname{Br}} \ne \emptyset,
  $$
  which is effectively decidable (Kresch–Tschinkel 2008; when $\overline X$ is smooth with $4 \le n \le 7$, $\operatorname{Br}(\overline X)/\operatorname{Br}(\mathbb Q) = 0$ by Lefschetz, reducing to a pure local solubility test $\overline X(\mathbb A_{\mathbb Q}) \ne \emptyset$). $\blacksquare$

## 3. Proof of Theorem A45.3 ($I_4$ embedding of smooth cubic surfaces)

Let $S : C(x_1, x_2, x_3, x_4) = 0 \subset \mathbb P^3_{\mathbb Q}$ be a smooth cubic surface with $H_0 = S \cap \{x_4 = 0\}$ smooth over $\mathbb Q$ avoiding the $\le 18$ Eckardt points of $S(\overline{\mathbb Q})$, and let $p \ge 5$ be a prime of good reduction for both $S$ and $H_0$ such that $H_0(\mathbb F_p)$ contains no Eckardt point of $S_{\mathbb F_p}$.

* **($\Leftarrow$):** If $(x_1, x_2, x_3, x_4) \in \mathbb Z^4$ satisfies $C(x_1, x_2, x_3, p x_4 + 1) = 0$, then $p x_4 + 1 \ne 0$, so $[x_1 : x_2 : x_3 : p x_4 + 1] \in S(\mathbb Q)$.
* **($\Rightarrow$):** Suppose $S(\mathbb Q) \ne \emptyset$, and pick any rational point $P \in S(\mathbb Q)$ represented by a primitive tuple $(a_1, a_2, a_3, a_4) \in \mathbb Z^4$. It suffices to exhibit a primitive integer point $(u_1, u_2, u_3, u_4) \in \mathbb Z^4$ on $S$ with **$p \nmid u_4$**: choosing $k \in \mathbb Z$ with $k u_4 \equiv 1 \pmod p$ then yields $(k u_1, k u_2, k u_3, (k u_4 - 1)/p) \in \mathbb Z^4$ solving $C(x_1, x_2, x_3, p x_4 + 1) = 0$.
  1. If $p \nmid a_4$, take $u = a$ and we are done.
  2. Assume $p \mid a_4$, so $\bar P \in H_0(\mathbb F_p)$. Because $H_0$ is smooth over $\mathbb F_p$, the tangent plane $T_{\bar P} S_{\mathbb F_p}$ is distinct from $H_0 = \{x_4 = 0\}$ (otherwise $H_0 = T_{\bar P} S_{\mathbb F_p} \cap S_{\mathbb F_p}$ would be singular at $\bar P$). Moreover, because $\bar P$ is **not** an Eckardt point of $S_{\mathbb F_p}$, $P$ is not an Eckardt point of $S$, and the tangent plane section $\bar D := T_{\bar P} S_{\mathbb F_p} \cap S_{\mathbb F_p}$ is not three concurrent lines through $\bar P$.
  3. Consider the tangent plane section $D := T_P S \cap S \subset T_P S \cong \mathbb P^2_{\mathbb Q}$, a plane cubic singular at $P$:
     * **(a) $D$ contains a rational line $L \subset S$ passing through $P$** (covering both $L$ plus a conic and a rational line plus two conjugate lines). Since $H_0$ is a smooth plane cubic over $\mathbb F_p$, $H_0$ contains no lines over $\overline{\mathbb F}_p$, so $\bar L \not\subset \{x_4 = 0\}$. Hence $\bar L \cong \mathbb P^1_{\mathbb F_p}$ meets $\{x_4 = 0\}$ only at $\bar P$, leaving $p \ge 5$ points in $\bar L(\mathbb F_p) \setminus \{x_4 = 0\}$. Weak approximation on $L \cong \mathbb P^1_{\mathbb Q}$ gives $Q \in L(\mathbb Q)$ with $p \nmid x_4(Q)$.
     * **(b) $D$ is an irreducible nodal or cuspidal plane cubic over $\mathbb Q$ with singular point $P$.** Choose $\mathbb Z_p$-unimodular homogeneous coordinates $[U:V:T]$ on $T_P S \cong \mathbb P^2_{\mathbb Q}$ with $P = [0:0:1]$, so $D$ is given by $Q_2(U,V)\,T + C_3(U,V) = 0$ with $Q_2, C_3 \in \mathbb Z[U,V]$ homogeneous of degrees $2, 3$. Because $\bar P$ is not an Eckardt point of $S_{\mathbb F_p}$, the reduction $\bar Q_2(U,V) \not\equiv 0 \pmod p$ has at most $2$ roots in $\mathbb P^1(\mathbb F_p)$. Because $T_{\bar P} S_{\mathbb F_p} \ne \{x_4 = 0\}$, the restriction $\bar x_4|_{T_{\bar P} S_{\mathbb F_p}} = \alpha U + \beta V \not\equiv 0 \pmod p$ has exactly $1$ root in $\mathbb P^1(\mathbb F_p)$. Since $|\mathbb P^1(\mathbb F_p)| = p + 1 \ge 6 > 2 + 1 = 3$, there exists a primitive pair $(u, v) \in \mathbb Z^2$ with $p \nmid Q_2(u, v)$ and $p \nmid (\alpha u + \beta v)$. Evaluating the birational parametrization $\varphi(u,v) = [u Q_2(u,v) : v Q_2(u,v) : -C_3(u,v)] \in D(\mathbb Q) \subset S(\mathbb Q)$ yields a point primitive at $p$ (since $p \nmid (u,v)$ and $p \nmid Q_2(u,v)$) with
       $$
        x_4(\varphi(u,v)) \equiv (\alpha u + \beta v)\, Q_2(u,v) \not\equiv 0 \pmod p.
       $$
     In both cases $S(\mathbb Q)$ contains a primitive integer point with $p \nmid x_4$, proving~(2) unconditionally. $\blacksquare$

### Verification of the Cassels–Guy $I_4$ witness~(3)
For $F_{\mathrm{CG}}(x,y,z,w) = 5x^3 + 9y^3 + 10z^3 + 12(7w+1)^3 = 0$:
1. **Globally empty over $\mathbb Z^4$:** Any integer zero $(x,y,z,w) \in \mathbb Z^4$ satisfies $7w + 1 \ne 0$, giving a nontrivial rational point $[x:y:z:7w+1]$ on Cassels–Guy's cubic surface $5X^3 + 9Y^3 + 10Z^3 + 12W^3 = 0$, contradicting Cassels–Guy (1966).
2. **Locally soluble over $\mathbb R$ and every $\mathbb Z_q$:**
   * Over $\mathbb R$: $(x,y,z,w) = (0,0,0,-1/7)$ (and smooth points with $x = -(12/5)^{1/3}, y = z = w = 0$).
   * At $q = 7$: $(x,y,z,w) = (-1, 0, 0, 0)$ satisfies $5(-1)^3 + 12(1)^3 = 7 \equiv 0 \pmod 7$ with $\partial_x F_{\mathrm{CG}}(-1,0,0,0) = 15 \equiv 1 \not\equiv 0 \pmod 7$, Hensel-lifting to $\mathbb Z_7^4$.
   * At every prime $q \ne 7$: $w \mapsto 7w + 1$ is a bijection on $\mathbb Z_q$. Hence $(0, 0, 0, -1/7) \in \mathbb Z_q^4$ is an exact $\mathbb Z_q$-solution, and moreover every nonzero smooth $\mathbb Z_q$-solution $(x_0, y_0, z_0, w_0)$ of Cassels–Guy (which exists for every prime $q$ by Cassels–Guy 1966) yields a **smooth** $\mathbb Z_q$-solution $(x_0, y_0, z_0, (w_0 - 1)/7) \in \mathbb Z_q^4$ of $F_{\mathrm{CG}} = 0$! $\blacksquare$

## 4. Verification ledger

* **Python / SymPy checks:** `python3 check_rational_cubic_h10.py` verifies the exact Cassels–Guy $I_4$ witness (smooth local solutions at $q = 2, 3, 5, 7$ and all primes $q \le 100$), checks the Eckardt-free hyperplane criterion on diagonal cubics, and tests the $\mathbb P^1_{\mathbb F_p}$ parametrization lift on explicit smooth cubic surfaces with rational points lying on $H_0 \pmod p$.
* **Lean 4.36.0 (`#epoch5_audit` clean):** [RationalCubicH10_436.lean](RationalCubicH10_436.lean) formalizes the exact $p$-shift reduction $S(\mathbb Q) \ne \emptyset \leftrightarrow C(x,y,z,pw+1) = 0$ given a $p$-coprime point, the exact smooth mod-$7$ Hensel lift of $F_{\mathrm{CG}}$, the exact $\mathbb Z_q$-solubility of $F_{\mathrm{CG}}$ at all $q \ne 7$ (including smooth lifts at $q = 2, 3, 5$), and the affine-projective singular-point lemma.
