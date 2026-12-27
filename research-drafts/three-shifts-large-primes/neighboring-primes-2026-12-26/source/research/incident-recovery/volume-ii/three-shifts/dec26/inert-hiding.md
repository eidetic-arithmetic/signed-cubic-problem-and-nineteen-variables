# Two exact complete marginals still allow a missing triple

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

[The sparse projection and its five labels](inert-projection.md) · [The fixed-list half-weight lemma](../Weighted-labels.md#hiding-a-bad-label-on-one-list) · [The role of the quadratic sign](../sign-deletion.md) · [Exact checks](check_inert_hiding.py)

In the experiment below **every pair of complete labeled lists is independent with the correct law**, and every reading on at most one heavy site has the correct law even given the sizes at all three sites. Yet the probability of three clean lists is zero. In particular the projected tests of the sparse certificate cannot be justified just by the corresponding divisor readings, even with the pair law added. The example concerns normalized prime sizes and labels. It does not assign prime names or counts of integers.

## A three-variable density

At each of three independent sites draw a finite list of positive weights of sum at least $1-\lambda$, where $0<\lambda<1$. The list laws may differ. Label the entries independently bad with probability $1/3$ and good otherwise, allowing independent refinements of either label. Let $C_i$ indicate all good at site $i$. Assume
$$
                    r_i=\mathbb P(C_i=1)\le2/9
                    \qquad(i=0,1,2).                               \tag{1}
$$
It is enough for this to hold averaged over the weights at a site.

**Theorem 1.** There is a second law of density in $[0,9/4]$ relative to this product law, with the following properties.

* $C_0 C_1 C_2=0$ almost surely.
* The joint law of **any two full lists**, including their weights and every label on them, is unchanged.
* Given all three weight lists, any reading of labels of total weight strictly below $(1-\lambda)/2$ on at least two sites has the reference law. All labels may be read at the remaining site. In particular any reading of total weight below $1-\lambda$ across the three lists is covered.

If the sizes at each site are grouped into classes such that (1) holds conditionally on each class, one may also preserve the second assertion given all three classes. For example when every list has length at least four, the three entire weight lists themselves can serve as classes, since $(2/3)^4<2/9$.

**Proof.** Given the weights on a site, divide them by their sum. Apply the [half-weight lemma](../Weighted-labels.md#hiding-a-bad-label-on-one-list) to obtain a real variable $U_i\in[-2,1]$ with $U_i=1$ on $C_i=1$. Its conditional mean after reading any set of labels of original total weight less than $(1-\lambda)/2$ is zero. In particular it is centered given the weights. The cited construction is measurable by deterministic ordering and tie breaking.

Define
$$
 e_i=\frac{r_i}{1-r_i},\qquad Y_i=\frac{C_i-r_i}{1-r_i},\qquad
 c_i=\frac{3}{8-4e_i},\qquad h=\sum_i c_i-1 .
$$
Use density
$$
            D=1+h\,U_0 U_1 U_2-\sum_{\{i,j,k\}=\{0,1,2\},\ j<k}
                                         c_iY_i U_j U_k .           \tag{2}
$$
Here the sum has three terms. Every nonconstant product contains a centered variable at each site, hence integrating out **any** one site gives one. Every such product also contains at least two $U$'s, so under the reading budget one of them remains centered even given all the weights. This proves both preservation claims including the normalization. It also handles adaptive readings by applying the assertion to each transcript. On three clean lists all the $Y_i,U_i$ are one and $D=0$.

For positivity, each site is either clean with $(U_i,Y_i)=(1,1)$, or has $Y_i=-e_i$ with $-2\le U_i\le1$. On a fixed pattern of clean sites the expression is separately affine in the remaining $U_i$. At each vertex of those intervals it is separately affine in the $c_i$, since $c_i e_i=2c_i-3/4$. By (1) we have $0\le e_i\le2/7$, equivalently $3/8\le c_i\le7/16$. At their endpoints and the three choices
$$
                (1,1),\quad (1,-e_i),\quad (-2,-e_i)
$$
per site the minimum of (2) is zero and the maximum is $9/4$. These are the [216 rational substitutions](check_inert_hiding.py). In particular setting two $U$'s to $-2$ with the other site clean, or all three to $-2$, gives zero. The separate affine dependence proves the bound throughout. For the version with classes apply the same construction independently conditional on the three classes. ∎

The earlier [mixture giving one chosen bad site](../Weighted-labels.md#proof-of-the-theorem-and-extension-to-shared-sites) preserved individual sites. The term involving three $U$'s and the three corrections involving a centered clean indicator remove its possible pair bias while keeping zero mass on all clean.

## Application to actual limiting one-site distributions

Use the notation of [the sparse arithmetic tests](inert-projection.md#the-observables), including $Y=X^\delta$, $L=\log X$, the one-site mask $\rho_Y$, and the cuts $a_j$. Form a list at a single normalized integer $n_i$ on that mask, from the normalized logarithms $\log p/L$ of its prime factors above $Y$, with multiplicities and the three splitting labels. Take the limiting one-site probability law as $X\to\infty$ at fixed $\delta$.

**Corollary 2.** Fix $\lambda=.001$. In the product of the three limiting one-site laws condition each list to have sum at least $1-\lambda$. This deletion costs
$$
                  \exp\big(-c_\lambda\delta^{-1}\log(1/\delta)\big) \tag{3}
$$
or less in probability, for sufficiently small $\delta$. There exists a joint law of these lists with all the conclusions of Theorem 1. In it the signed tests of [the certificate (3)](inert-projection.md#the-observables) have all their proved main terms (4), with errors smaller than every fixed power of $\delta$. These tests are evaluated on the lists by the alternating subtuple sums. The completely clean triple has probability **zero**. Consequently the positive replacements in (2) of that certificate must change at least one mixed mean by more than $.0003$ for all sufficiently small $\delta$.

Here are details connecting the list experiment to arithmetic.

### The labels at a single site

The limiting law has independent labels given all the weights, with probabilities $1/3,1/6,1/2$ for inert, split, transposition respectively. We justify this step since the initial integer is restricted to a unit progression and has a prescribed quadratic sign.

In an ordered factorial moment of the list mark a fixed number of distinct primes above $Y$ and prescribe their types. Take the product of those marked primes, and further extract **all unmarked inert primes** above $Y$, also with distinct entries. The leftover integer is clean. Squares of primes above $Y$ have negligible mass at fixed $\delta$ by counting multiples, even after multiplying by any fixed power of the number of entries, which is bounded in terms of $\delta$. For a combined product $d$ through $X^{1-\epsilon}$, the [fixed-class one-site estimate](../../Arithmetic-Records.tex#L649) counts the leftover integer in its required unit class as
$$
               (1+o(1))(D_X/d)
                 \frac{e^{\gamma/3}}{\Gamma(2/3)} V_1(X/d),
                  \qquad D_X=X/108 .
$$
This is uniform in the class. Thus no dependence on any sign of the marked primes enters the main term. At the boundary $d>X^{1-\epsilon}$ use the rough upper sieve on $d$ with the remaining clean cofactor fixed, as in [the proof of (7)](inert-projection.md#the-one-site-conditional-expectation). The cost relative to $D_X V_1(Y)$ is $O_\delta(\epsilon^{2/3})$. The number of choices and orderings of factors of a given $d$ used here is bounded in terms of $\delta$.

The reciprocal sums for the specified primes now give the product of their type probabilities times the untyped sums, by the fixed-field prime theorem. The extra unmarked inert tuple carries its own $1/q!$ and density factors, unchanged when the specified labels vary. This proves the assertion for every factorial moment, first for continuous size tests and then for interval tests by approximation. For a bounded-length list these moments determine the whole distribution by inclusion-exclusion to impose that no other entries occur. One can divide by the total mass throughout, which is bounded away from zero by the fundamental lemma for small $\delta$. This proves the existence and claimed marking property of the limiting probability law. In particular on ignoring labels one obtains absolutely continuous size densities at each positive length. The probability of a clean list is $(1+O(e^{-c/\delta}))r_\delta$ by the one-site calculation.

### Small omitted mass

On the masked integer, the omitted normalized mass belongs to allowed primes through $Y$. The contribution of powers beyond the first tends to zero in mean as $X\to\infty$ for fixed $\delta$. Indeed the unrestricted expected sum of their unnormalized log weights is bounded by counting multiples and using $\sum_p\log p/(p(p-1))<\infty$. Division by $L V_1(Y)$ then suffices.

Put $q=\lfloor\lambda/(4\delta)\rfloor$. If the sum of the **distinct** omitted weights is at least $\lambda/2$, the sum over ordered distinct $q$-tuples of the products of their weights is at least $(\lambda/4)^q$, since each successive choice loses at most $q\delta$ from the available sum. For its expectation impose their product on the integer. It is at most $X^{\lambda/4}$ and has no inert prime factors. Apply the one-root upper sieve on the remaining progression at level $X^{1/3}$, giving an upper bound
$$
         O(1)\left(\sum_{p\le Y}\frac{\log p}{pL}\right)^q
                         =O(1)\,(\delta+o_X(1))^q
$$
after normalizing. The implied constant is uniform in $\delta$, since the upper sieve is uniform on each progression of length $\gg X^{1-\lambda/4}$. The primes 2 and 3 need not be included since the normalized integer is a unit there. The total log weight is $1+O(1/L)$. This proves (3), and conditioning as stated does not change the label law given the weights. It also keeps the clean probability below $2/9$ for all sufficiently small $\delta$.

### The preserved observations

Apply Theorem 1 to these three conditioned list laws. The largest of $3a_2$ and $2a_3$ is strictly below $.999$. Thus on expanding the two short factors in each signed mixed test, every summand reads only a light set of entries at each of the two sites. The full remaining site can determine its total inert size and any coefficient $A_h$. This holds also for the three factors in $T_2$ since each is light term by term. Accordingly every signed test has exactly its expectation in the conditioned product law.

Removing the conditioning from that product costs less than every fixed power of $\delta$ even for these signed tests. The length of a list is at most $2/\delta$, each absolute subtuple sum is bounded by $2^{2/\delta}$ and the normalizations cost only fixed powers of $\delta^{-1}$, so (3) suffices. Under the unconditioned product each signed column has expectation $1+O_A(\delta^A)$ for every fixed $A$. Indeed impose the divisor in the single-site progression and use the fundamental lemma through $Y$ at level $X^{.1}$, permissible by $a_3<.5$. The reciprocal main term cancels the normalization, and the absolute reciprocal sum costs only fixed powers of $1/\delta$. The same expectation holds for $A_0$ by the one-site estimate. Independence proves the claimed values for the signed tests. The inequality (6) of [the positive certificate](inert-projection.md#the-positive-inequality) applies to this probability measure, giving the asserted gap. ∎

## Scope

In particular a positive replacement computable from these divisor readings alone cannot work for every such law. Adding the two-site law does not remove this obstruction. The example retains the one-site sign information encoded in each complete list. It does not preserve a reading that additionally gives the **sign of the entire unseen complement** on the light sites. That exposes a joint function of many labels which need not fit the budget. It also makes no identification of prime labels on unrelated rows. Both distinctions matter before transferring the example to an arithmetic question.
