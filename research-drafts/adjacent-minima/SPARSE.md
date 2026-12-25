# One optimized lift per output can still force a false zero

[Adjacent minima, §§2–6](adjacent.pdf) · [Unit constructor](construct.py) · [Perturbed constructor](sparse.py) · [Signed equations](../README.md)

**Result.** There is an explicit choice of just **one** optimizing chain for each nonnegative output tuple, with the same terminal scale as the gap-one construction of §4.1, for which no unrestricted rational cubic can recognize the two products exactly. The conclusion holds for *every* choice within the narrow ranges below. It allows a finite menu of extra coordinates polynomial in the hidden state, of arbitrary fixed degree, with affine dependence on the outputs. This strengthens the coverage and auxiliary-map aspects of Theorems 7–8 for the specified visits.

The unperturbed midpoint implementation in `construct.py` is a different selector. The proof below uses deliberate shifts. An encoding free to choose its own exceptional optimizer is still an open possibility.

## The precise claim

Let $m\ge6$, take outputs $Y=(x,y,u,v,p,q,\ldots)$ in the order of the chain, and write $Z$ for all times and the $m$ triples $z_i$. Take the original objective $P_0$ and
$$
 R=t_{m+1}=\max(10^{96},\max_j Y_j^{12}).
$$
For each tuple choose a visit by the rule below. There is no cubic $F(Y,Z,W)$ of degree at most three satisfying both requirements.

* For each sufficiently large correct tuple ($p=xy,q=uv$) the selected visit has an integral extension $W$ from a fixed finite menu $W=A_j(Z)Y+b_j(Z)$ on which $F=0$. All entries of the matrices and vectors are rational polynomials. The index may depend arbitrarily on the tuple.
* Every integral zero of $F$, with **unrestricted** coordinates, projects to correct products.

The empty auxiliary vector is allowed. The first requirement can even be restricted to one sequence of outputs specified below. In particular no assumption of density at a *fixed* output is made. That fiber contains a single chosen state.

## How to choose a visit

Write $a=\sqrt2,b=\sqrt3,c=\sqrt6$, $\alpha=(a,b,c)$, $k=(3,2,-1)/c$, $\nu=(b,a,-1)$. Use the suffix constants $c_j$ from §4 of the paper. For each block choose four distinct numbers $\lambda_{ij}$, all in $(0,1/24)$, such that 1 and the full list are linearly independent over the rationals. Use square roots of distinct primes divided by sufficiently large integers. Write $D_{ij}=2^{-\lfloor\lambda_{ij}\lfloor\log_2 R\rfloor\rfloor}$.

Work backwards. Given $S=t_{i+1}$, put
$$
 h_i=t_i-3c_{m-i}S^2-S/2,\qquad e_i=z_i-t_i\alpha+kY_i.
$$
Choose integer $t_i,z_i$ so that the following four numbers lie between one half and twice the corresponding target.
$$
 (h_i,e_{i1},e_{i2},\nu\cdot e_i)
 \quad\text{with targets}\quad
 (SD_{i1}/8,\ D_{i2}/10^5,\ D_{i3}/10^5,\ 2^{-\lceil(2/3)\log_2 S\rceil}D_{i4}/8).
$$

**Existence and optimality.** Center the four-embedding rounding of §2 at these targets. The desired third component of $e$ is $be_1+ae_2-\nu\cdot e$. Rounding costs $O(S^{11/12})$ in time, $O(S^{-1/12})$ in the two ordinary errors and $O(S^{-3/4})$ in the normal. Each is little-oh of its target since $S\ge R$ and all exponents are below $1/24$. Thus the choices exist for all sufficiently large tuples. The ranges imply $0\le t_i-3c_{m-i}S^2\le S$, $\|e_i\|_\infty<10^{-3}$ and $|\nu\cdot e_i|\le S^{-2/3}$. Also $Y_i^{12}\le S$. The explicit comparison in §4.1 therefore makes the selected chain an actual optimizer. For small tuples use the original visit if the shifted rounding fails a range test. All comparisons can be made by real algebraic arithmetic.

## Why a single visit suffices

Let $M$ be a common positive denominator of the menu coefficients. Take $x=N!$, with $N$ tending to infinity, and choose the remaining independent inputs $y,u,v$ and all filler outputs as
$$
 M\lfloor x^{\beta_j}/M\rfloor,
$$
using distinct square roots of fresh primes divided by integers to lie in $(0,1/4)$. Form both true products. Equivalently, to take a sequence independent of the menu, replace $M$ in this formula by $\lfloor\sqrt N\rfloor!$. This eventually contains every fixed denominator and has logarithm $o(\log x)$. All outputs are then divisible by $M$ and $R=(xy)^{12}$ for large $N$.

Choose the $\lambda$ and $\beta$ using disjoint primes. Products of distinct subsets of their prime square roots are linearly independent over the rationals by the sign automorphisms of the multiquadratic field.

**Identity on the terminal graph.** Substitute the true products and $R=(xy)^{12}$ in any real polynomial in $Y,Z$. If it vanishes at infinitely many of these selected visits, the substituted polynomial is identically zero in the independent inputs, all nonterminal times and all triples.

Indeed, after substitution change the remaining time and triple coordinates to $h_i,e_{i1},e_{i2},\nu\cdot e_i$. This is a polynomial automorphism over the real numbers by backward recursion. Put $d_i=2^{m-i}$ and $r=12(1+\beta_y)$. Since $S\asymp R^{d_i}$, the logarithms of the four new coordinates divided by $\log x$ tend respectively to
$$
 r(d_i-\lambda_{i1}),\quad -r\lambda_{i2},\quad -r\lambda_{i3},\quad
 r(-2d_i/3-\lambda_{i4}).
$$
Together with 1 and the independent input exponents $\beta_j$, these weights are rationally independent. In a putative relation, the coefficient of each individual $\lambda_{ij}$ in the multiquadratic basis first kills the corresponding coordinate coefficient. The remaining input weights are independent. Hence distinct monomials have distinct limiting orders. In any nonzero polynomial the largest term eventually dominates, proving the identity.

**Removing the terminal relation.** Some one menu entry works infinitely often. Substitute that entry into $F$ and then the true products, temporarily keeping $R$ free. In the original coordinates the resulting polynomial has degree at most six in the independent inputs, regardless of its degree in $Z$. By the identity just proved it vanishes on $R=(xy)^{12}$. It is divisible by $R-(xy)^{12}$. Any nonzero multiple has degree at least twelve in $x$ alone. Thus the polynomial already vanishes with $R$ free. This step uses the order of operations. The degree estimate is made before changing the time coordinates.

**False zero.** Fix the hidden state $Z_*$ of one successful visit of this entry with all outputs divisible by $M$. Then $b_j(Z_*)$ is integral. Set fillers to zero and rescale the first six outputs by $(M,M,M,M,M^2,M^2)$. With $Z_*$ fixed the substituted equation is a cubic in six variables vanishing on the entire product graph. For completeness write it as
$$
 (p-xy)A+(q-uv)B
$$
with affine $A,B$, by reducing $xy$ to $p$ and $uv$ to $q$ (the reduced monomials have distinct images on the graph). Pick integers $(l,h)\ne(0,0)$ killing the constant of $lA+hB$. If an input coefficient survives, leave only that input free and set $(p,q)=j(l,h)$. Solve the homogeneous linear equation $lA+hB=0$ by choosing a nonzero integer $j$ clearing denominators of the resulting input. Otherwise set $p=q=0$, $xy=-l$, $uv=-h$. Both give incorrect integral products. Rescaling preserves incorrectness and gives an integral menu extension since $M$ clears all coefficients and $b_j(Z_*)$ is integral. This contradicts soundness.

## A necessary test for other sparse selectors

Keep the terminal rule and the factorial sequence, but let a putative sound encoder pick arbitrary states. In the changed coordinates above, some transformed coordinate must vanish or two distinct monomials must be comparable in absolute value at each sufficiently late successful state. More precisely there is a **finite** list of ratios and a fixed constant $K$ depending on the cubic and menu, such that one ratio lies in $[1/K,K]$ whenever all coordinates are nonzero. Discard entries never integral on this tail. An identically zero transformed polynomial for any remaining entry would give the same false lift. For a nonzero polynomial vanishing at a state, its largest term in magnitude is at most the sum of the others. Comparing with the second largest and absorbing fixed coefficients proves the assertion. This forces a multiplicative relation up to bounded factors, beyond mere sparsity.

The unresolved case is a selector enforcing such comparisons while keeping all unrestricted false zeros out. Nonlinear dependence on the outputs can also invalidate the last six-variable specialization. No undecidability claim for one signed cubic follows.
