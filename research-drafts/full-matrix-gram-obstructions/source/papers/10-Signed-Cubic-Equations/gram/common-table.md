# Coupling the displacements across every group

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

27 December 2026 · [Fixed cubics](shadows.md#the-two-cubics) · [Groupwise linear test](coupled.md#the-general-classification) · [Exact checks](check_common_table.py)

## The common table theorem

Use finitely many groups. In group $\alpha$ take one $H$ at an unrestricted reference tuple $(v_\alpha,z_\alpha)$, one unrestricted symmetric integral reference table $Y_\alpha$, and any positive number of scores
$$
 G_{\alpha j}=G(v_\alpha+a_{\alpha j},\,Y_\alpha+C_{\alpha j},
                  \,z_\alpha+b_{\alpha j},\,r_{\alpha j})
$$
in the notation of [the fixed pair](shadows.md#the-two-cubics). Each score retains its own four unrestricted square variables $r_{\alpha j}$. The displacements
$$
                       d=((a_{\alpha j},b_{\alpha j},C_{\alpha j}))_{\alpha,j}
$$
range over the integral points of **one arbitrary rational linear subspace** $D$, with $C_{\alpha j}$ symmetric. Thus all tables within a group may be identical. Linear relations between the displacements may couple any groups, including groups with differently observed $H$ values.

Write $y=((g_{\alpha j})_j,h_\alpha)_\alpha$ for the output vector of length $m$. For an integral observation matrix $M$ put $V=\ker_{\mathbb Q} M$. As [before](coupled.md#the-general-classification) call $\alpha$ fixed if $h_\alpha(V)=0$. Let $I$ consist of all positions of fixed groups for which $a_{\alpha j}$ vanishes identically on $D$.

**Theorem.** Decide the following finite system over the reals, extending $V,D$ to real scalars.
$$
 \exists \xi\in V,\ d\in D,\ (\lambda_\alpha>0)_{\alpha\ \mathrm{fixed}}
 \quad
 g_{\alpha j}(\xi)>\lambda_\alpha b_{\alpha j}(d)
                      \qquad ((\alpha,j)\in I).                       \tag{1}
$$

* If feasible, the observed image is $M\mathbb Z^m$. In fact for every $y^0\in\mathbb Z^m$ and positive modulus $q$, the attained output vectors in
  $$
                    y^0+q(V\cap\mathbb Z^m)
  $$
  are Zariski dense in $y^0+V$.
* Otherwise membership is computably enumerable complete. The observations of the vectors $p_n$ with all $g_{\alpha j}=0$ and all $h_\alpha=2^n$ occur exactly for $n$ in the fixed complete set $K$.

Real quantifier elimination decides (1). Strict inequalities in rational vector spaces permit rational choices whenever real choices exist. When the displacement space splits across groups one can absorb each $\lambda_\alpha$ into its own displacement, recovering the [linear test](coupled.md#the-general-classification) even with a common table in each group.

The separate multipliers matter. Take two fixed groups with one score each, allow only height displacements $(t,-t)$ and read both last values and the sum of the scores. A score direction $(2,-2)$ with $t=1$ satisfies (1) for multipliers $(1,3)$. A common multiplier would force the sum of the score directions to be strictly positive, which is impossible. The observed image here is all of $\mathbb Z^3$.

**Hard direction.** If $n\in K$, take all displacements zero and use the same honest lift in every group. Otherwise, if an output $p_n+\xi$ with $\xi\in V$ were attained, each fixed group would have $u_\alpha=2^n$, $z_\alpha=s(v_\alpha)=v_\alpha^tv_\alpha$. At every position in $I$ we would have
$$
 g_{\alpha j}(\xi)=
 E(v_\alpha,Y_\alpha+C_{\alpha j})+
 2s(v_\alpha)b_{\alpha j}+b_{\alpha j}^2+\|r_{\alpha j}\|^2
 >2s(v_\alpha)b_{\alpha j}.
$$
The [residual $E$](coupled.md#why-a-rejected-target-forces-strict-positivity) is strictly positive for every table at this rejected input. Hence $\lambda_\alpha=2s(v_\alpha)>0$ proves (1). Enumeration is immediate.

## Simultaneous large divisors of affine values

A free group can have nonzero displacements forced by other groups. We will need a large negative divisor congruent to one modulo four for **each** moving last value, all at the same parameter.

**Lemma.** Given finitely many integral affine polynomials $A_i+B_i k$ with $B_i\ne0$ and a positive modulus $q$, there are positive integers $T\to\infty$ and parameters
$$
                       k=k_0+cT^{10}\equiv0\pmod q,\qquad c>0,
$$
with fixed integral $k_0,c$, such that
$$
          A_i+B_i k=u_i(1-4\delta_i),\qquad
          \delta_i/T^8\longrightarrow+\infty,\qquad u_i=o(T^2)
$$
for integral $u_i,\delta_i$. The exponent $8$ may be replaced by any real number strictly between $8$ and $10$.

**Proof.** Choose a sufficiently negative multiple $k_0$ of $q$ that $R_i=-(A_i+B_i k_0)/B_i$ is positive for every $i$. For each $i$ take two distinct primes $p_i,l_i\ge11$, using no prime twice, and put $n_i=p_i l_i$. Write $R=\prod n_i$. Choose a positive integer $c$ divisible by $q$ such that $c/R_i$ is the $n_i$th power of an integer divisible by four for every $i$. Indeed for every prime $p$ in the supports of $2,q$ and the $R_i$, impose
$$
                      v_p(c)\equiv v_p(R_i)\pmod{n_i}
$$
simultaneously by the Chinese remainder theorem and take the exponents sufficiently large. All other exponents can be zero.

Take $T=t^R$ for positive integers $t$ tending to infinity. Then
$$
         A_i+B_i k=(A_i+B_i k_0)(1-x_i^{n_i}),\qquad
         x_i=(c/R_i)^{1/n_i}\, t^{10R/n_i}\in4\mathbb Z.
$$
Use the divisor $(1-x_i)\Phi_{n_i}(x_i)$, with $\Phi_n$ the cyclotomic polynomial. It is negative and congruent to one modulo four, and its absolute value has order
$$
              T^{10(1+(p_i-1)(l_i-1))/(p_i l_i)} .
$$
The exponent is strictly between $8$ and $10$, and can be made arbitrarily close to $10$ by choosing the primes large. Writing this divisor as $1-4\delta_i$ proves the lemma. With no affine polynomials simply take $k=qT^{10}$.

## Building one simultaneous output

Suppose (1) holds. To prove density it suffices to avoid the zeros of any given polynomial $P$ nonzero on $y^0+V$. Choose rational directions as in (1), requiring in addition

1. $h_\alpha(\xi)\ne0$ for every free group,
2. $a_{\alpha j}(d)\ne0$ everywhere that coordinate map is nonzero on $D$,
3. $P(y^0+k\xi)$ is not identically zero in $k$.

These exclude only proper algebraic subsets from a nonempty open set. Scale $\xi,d$ together to be integral. Apply the lemma to the free values $h_\alpha(y^0)+k h_\alpha(\xi)$ with the specified $q$. We will attain
$$
               y^0+k\xi \quad\text{using actual displacements } T^4d .
$$
Avoid the finitely many roots of $P(y^0+k\xi)$. In the following estimates the letters $a,b,C$ denote entries of the chosen direction $d$ before multiplication by $T^4$. All estimates of a score start with its four extra squares set to zero.

### Fixed groups

Write $h=h_\alpha(y^0)$ and use
$$
        v=(h,e,0,\ldots,0),\qquad
        e=\left\lfloor\sqrt{c\lambda_\alpha/2}\,T^3\right\rfloor,\qquad
        z=s(v),\qquad
        Y=vv^t+\lfloor\epsilon T^5\rfloor\,\mathrm{Id}.
$$
Here $\epsilon$ is a small fixed positive number. This gives $H=h$ and $2s(v)=c\lambda_\alpha T^6+O(T^3)$. At an unchanged vector, the truthful residual readings $q_i^*(v,vv^t)$ have size $O(T^3)$ by the selector equations. Write $\ell_i$ for the linear part of $q_i^*$ in its table entries and put
$$
           B=\|\mathrm{Id}\|_F^2+\sum_i\ell_i(\mathrm{Id})^2 .
$$
The entry $T^4C$ is lower order than the diagonal correction. Thus at each position in $I$ the score is
$$
 E(v,Y+T^4C)+2s(v)T^4b+T^8b^2
   =(\epsilon^2 B+c\lambda_\alpha b)T^{10}+o(T^{10}).
$$
By (1) one can choose $\epsilon>0$ so that every such coefficient is strictly below the desired $c g_{\alpha j}(\xi)$.

At every other position of this group, $v'=v+T^4a=T^4a+O(T^3)$ with $a\ne0$. In the [expanded score](shadows.md#the-two-cubics) the mixed term satisfies
$$
 -2(v')^t(Y+T^4C)v'\le -2\epsilon\|a\|^2 T^{13}+O(T^{12})
$$
since $vv^t$ is positive semidefinite. All positive terms together are $O(T^{12})$, as the table and height are $O(T^6)$ and each residual reading is linear in the vector and table. This score lies below any required value of order $O(T^{10})$.

### Free groups

Use the $u,\delta$ of the simultaneous divisor lemma for this group. Put
$$
 v=(u,\lfloor\sqrt\delta\rfloor,0,\ldots,0),\qquad
 z=s(v)-\delta,\qquad Y=vv^t .
$$
This gives exactly the prescribed $H$. Since $u=o(T^2)$ and $T^4=o(\sqrt\delta)$, we have $s(v)\sim\delta$ and $z=o(\delta)$. At each displaced position
$$
 v'=v+T^4a,\quad z'=z+T^4b,\quad Y'=Y+T^4 C
$$
we still have $s(v')\sim\delta$, $z'=o(\delta)$ and $Y'-v'(v')^t=o(\delta)$. The truthful reference readings have size $O((1+|u|)(1+\sqrt\delta))=o(\delta)$ by the selectors. Passing from $(v,Y)$ to $(v',Y')$ changes each reading by only $O(T^4)$. Consequently the score is
$$
                    E(v',Y')+(z')^2-s(v')^2
                              =-\delta^2+o(\delta^2).
$$
This is again below the desired $O(T^{10})$ value. In every group, Lagrange's four-square theorem fills each remaining nonnegative integral difference independently. This proves attainment and density.

## One equality with additional output tests

Every single linear observation is in the feasible case. If any group is fixed, the one nonzero row is proportional to its $h_\alpha$ coordinate, so one may take all score directions positive and $d=0$. If none is fixed there are no inequalities.

Moreover, every rational function of these outputs which pulls back to a polynomial of degree at most three is affine. To see this, put all displacements zero and in each group use the [section over $\mathbb Q(i)$](shadows.md#even-after-polynomial-cancellation) separately for each score's four squares, keeping the same reference table. Thus the output function is polynomial. Write it as a polynomial in the score variables with coefficients in the last values. If its score degree is $b$, the part of degree $2b$ in the private squares is obtained by replacing each score in the leading part by $\|r_{\alpha j}\|^2$. Distinct score monomials give distinct monomials in the first square variable of each block on setting the others to zero. A nonzero coefficient of degree $a$ in the last values pulls back to degree exactly $3a$ because the cubic tops of the $H$ on disjoint groups are algebraically independent. Therefore $2b+3a\le3$ for every such top coefficient. This forces $b\le1$ with constant coefficients when $b=1$. Subtract any resulting linear score combination and apply the same argument to the last values alone.

It follows that a single rational equality of this degree, together with arbitrary polynomial output disequalities and congruences, has exactly the same solubility as on the full output lattice. Enumerate the allowed residues, solve the affine equation in each by integer linear algebra and test whether the product of the disequalities and required denominators vanishes identically on the resulting affine space. The density assertion proves sufficiency. Any halting procedure using such adaptive verdict queries is computable, even when it varies the number of groups and the entire space $D$ at each call.
