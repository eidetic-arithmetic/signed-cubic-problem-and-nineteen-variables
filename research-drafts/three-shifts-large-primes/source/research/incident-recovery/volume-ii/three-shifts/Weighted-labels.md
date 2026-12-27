# A missing triple with all divisor readings below half weight

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

26 December 2026 · [Thread](../README.md) · [Proof of the arithmetic estimates](../Arithmetic-Records.tex#L715) · [Integer check](check_prefix.py)

## The question and the scope of the model

Write the logarithms of prime factors of each of three integers in units of its own logarithm. The list at each site has total weight one. Think of a label as saying that the prime is inert (bad), completely split or of type $(1,2)$. The base probabilities for these three labels in a non-Galois cubic are $1/3,1/6,1/2$.

For fixed distinct shifts in the progression of [Arithmetic Records §4](../Arithmetic-Records.tex#L577), the elementary count deals with combinations of divisors of total exponent less than one. Its marked-position estimate [(5)](../Arithmetic-Records.tex#L715) uses a prime times a weighted cofactor at one position and a modulus of exponent less than a half on the others. The prime variable there has the prescribed class and interval weights, both factors have length at least a fixed power, and the moduli are squarefree products of sieve primes. The [joint variant](../Arithmetic-Records.tex#L2125) imposes extra restrictions when the modulus exceeds the prime scale. The following experiment gives exact information at **every** fixed choice of the three size lists. In particular, the whole list at one site may be tested arbitrarily.

**Theorem.** Fix three finite lists of nonnegative weights, of sum one per list. Under the reference law let every entry have an independent bad label with probability $1/3$. There is a second law, of density at most $9/4$ relative to the reference law, with the following properties.

* There is a bad label with probability one.
* All labels on any collection of total weight strictly less than one have precisely the reference joint law.
* Even with all labels of any one list given, every collection taking weight strictly less than $1/2$ from **each** of the other two has the reference joint law, independent of the given list.

The same assertions hold with arbitrary independent refinements of each label, including the two good Frobenius classes in the ratio $1:3$. The weights themselves may have any joint law common to the two experiments. The construction can be made conditionally at each choice of weights. Thus an observer may choose entries adaptively as long as the final set on each transcript meets either budget. Each transcript is a cylinder on that set.

Here the lists specify the **sizes** and positions of abstract factors. No actual primes are drawn. Exact integer identities, prime names, and compatibility of all prime labels with prescribed integer residues are additional information. Sharing a whole site across triples is allowed in the extension below. The theorem does not give a sequence of integers defeating the three-shift lower bound. It shows that even knowing the size partitions, all the displayed projections, and the individual total-size identities does not force a positive probability of success.

## A weighted lemma

For a single label put $Z=1$ on good and $Z=-2$ on bad. The products of the $Z$'s on subsets of the entries, including the empty product, form an orthogonal basis for functions under the reference law. The cost of a monomial is the sum of the weights of its entries. A sum of monomials of cost at least $b>0$ has conditional mean zero after any observation of cost less than $b$.

**Lemma.** For weights $w_1\ge w_2\ge\cdots\ge0$ of sum $W$, there is a real function $F$ in the interval $[-1/2,1]$, equal to one on all good, whose expansion uses only costs at least
$$
 w_3+w_5+w_7+\cdots\ \ge\ (W-2w_1)/2.
$$
In particular when $W=2$ and $w_1\le1/2$ the cost is at least $1/2$.

**Proof.** We require each monomial to use at least $(j-2)/2$ of the first $j$ entries, for every $j$. In particular the first $2k+1$ contain at least $k$ chosen entries. The $k$-th chosen weight is at least $w_{2k+1}$. The displayed inequality follows by pairing $w_1,w_2$ and then each consecutive pair starting at odd rank. Padding by zero weights and finally evaluating the dummy entries at good preserves the bound. Pad to an odd number of entries, at least seven.

On the first seven entries use groups of sizes $(3,2,2)$. For a triple of degrees $(a,b,c)$ use the product of the three elementary symmetric sums in the $Z$'s of those degrees. Use two polynomials $H,G$ in this basis. For $H$ take all triples with
$$
 a\ge1,\qquad a+b\ge2,\qquad a+b+c\ge3.
$$
For $G$ require in addition $a+b+c\ge4$. In lexicographic order the coefficients, multiplied by $10^7$, are

~~~text
H   227647 147673 115748 156351 48338 196204 131918
    139014 149668 58959 71341 26701 -7646 20288
    21955 31974 104477 -17007 -38952 44556 -57259 -45521

G   21475 29112 25278 28892 35482 35295 1886 36747 27228
    -518 15302 10798 33284 18543 -130 21044 9694
~~~

The remaining entries travel in consecutive pairs. On each pair let $A=1$ if both are good and $A=-4/5$ otherwise. It has mean zero. Write $A_i$ for the pair functions. Set
$$
 F=H\prod_i A_i
   + G\sum_j(1-A_j)\prod_{i\ne j} A_i.
$$
In each monomial of the first term, every pair contributes at least one entry. In the second term at most one pair can be skipped and the additional degree from $G$ pays for it. The required prefix counts hold at $3,5,7$ and each odd index thereafter. The preceding odd constraint already suffices at every even index.

To check the range, if exactly $k$ pairs fail the value is
$$
 (-4/5)^k H + (9/5)k(-4/5)^{k-1}G .
$$
At $k=0$ use just $H$. On a group of size $n$ with $b$ bad entries, the degree-$d$ elementary sum equals
$\sum_{i=0}^d\binom bi\binom{n-b}{d-i}(-2)^i$.
The [integer check](check_prefix.py) evaluates all $4\cdot3\cdot3$ rows. It gives $H=1$ on all good, $|H|\le1$, $|G|<1/5$, and the asserted interval for $0\le k\le12$. For $k\ge13$, the absolute value is at most $(4/5)^k(1+9k/20)$, decreasing and already below $1/2$. This proves the lemma. ∎

The extra polynomial is useful here because taking just a product of pair functions has minimum $-4/5$ even for arbitrarily many pairs. The correction has one spare degree and needs to repair the range for every possible number of failed pairs. Only the first seven labels enter its coefficients.

## Hiding a bad label on one list

**Half-weight lemma.** For every single list of sum one there is a function $U$ in $[-2,1]$, equal to one on all good, whose expansion uses only costs at least $1/2$.

**Proof.** Sort the weights in descending order, breaking ties by index and padding by zeros as needed. Make two functions. The first is $Z_1$ times the preceding lemma's $F$ on the rest. It lies in $[-2,1]$ and its monomials cost at least
$$
 w_1+w_4+w_6+w_8+\cdots .
$$
The second begins with
$$
 B=\tfrac14(Z_1Z_2+Z_1Z_3+Z_2Z_3+Z_1Z_2Z_3).
$$
This is $-5/4$ with exactly one bad among the first three and one otherwise. Multiply it by the mean-zero pair functions $A$ on $(4,5),(6,7),\ldots$. The product still lies in $[-2,1]$, since a negative pair factor has magnitude $4/5$. Its monomials cost at least
$$
 w_2+w_3+w_5+w_7+\cdots .
$$
These two costs sum to one. Use the function with larger guaranteed cost. Both equal one on all good. Pad with dummy good labels exactly as in the preceding lemma. ∎

The densities
$$
 R=1-U,\qquad S=1+U/2
$$
give two probability laws, each with the exact reference law on all label collections of weight less than a half. The first excludes all good. Their mixture with probabilities $1/3,2/3$ is exactly the reference law on the whole list.

**Sharpness.** No density bound less than three works for $R$ for every list, since a list with only one entry must put all its mass on bad. No larger universal observation threshold works for the pair of laws. On a list of two weights $1/2,1/2$, preserving each separate label leaves at least $1/3$ probability of all good, by the union bound.

## Proof of the theorem and extension to shared sites

Choose a site uniformly, give it law $R$, give the other two law $S$, and sample independently conditional on this choice. One site certainly fails. Every whole site has the reference law. The labels seen on a site whose observed weight is less than a half do not reveal the choice at all. Therefore any reading with at most one site observed to weight at least a half has precisely the reference joint law. This includes both readings in the theorem. For the density bound, the expression
$$
 \frac13\sum_{i=1}^3 (1-U_i)\prod_{j\ne i}(1+U_j/2)
$$
is affine in each variable separately. At the corners of $[-2,1]^3$ it equals $9/4$ when exactly one variable is $-2$ and zero otherwise. This proves the theorem. ∎

**Shared sites.** Let a finite family of triples use a common set of vertices, one list per vertex. Suppose a random subset of vertices meets every triple and contains each vertex with probability $1/3$. Equivalently it meets each triple exactly once almost surely, since the expected intersection size is one. Use $R$ at the chosen vertices and $S$ elsewhere, independently given that subset. Now every triple fails simultaneously. Every reading that exposes at most one vertex to weight at least $1/2$, over the **entire family**, still has precisely the reference law. This works for any joint distribution of the size lists. Each triple in isolation still has density at most $9/4$. A three-colouring giving each triple three different colours suffices, by choosing one colour uniformly.

### All fixed affine dilations on the regular progression

Consider any finite family $t_e(n)=a_en+b_e$ of nonconstant integer affine forms, identically $3\bmod 108$. One can first parametrize a common compatible residue class in $n$. Identify two positions whenever their forms $t_e(n)-i$ are rational multiples. The vertices then have rational roots
$$
 r=(i-b_e)/a_e,\qquad i=0,1,2.
$$
They are nonzero. The colouring
$$
 c(r)=v_3(r)-v_2(r)\pmod3
$$
gives each triple three different colours. Indeed $v_3(i-b_e)-v_2(i-b_e)$ takes the values $1,-1,0$ in order, and the denominator contributes the same translation to each. This handles duplicating or multiplying an entire shared factorization, including multiplication by two.

For a fixed family, proportional positions have the same large prime divisors, with the same valuations, since their ratios are fixed. Nonproportional positions can share only primes dividing the fixed nonzero determinant of the two forms. The model can therefore impose exactly this pattern of identifications for the large-factor lists. It excludes simultaneous success everywhere while preserving the stated label observations. The colouring uses two valuations already present in the original normalization.

## Precision and the next question

The strict inequalities match positive exponent losses in the distribution estimates. If an observer has fixed slack, the same example tolerates small losses of mass in every list. For example, discard entries of total weight at most $\delta$ per site and rescale each retained list to unit mass before using the construction. Keep discarded entries independent. Every recorded cost $c$ increases to at most $c/(1-\delta)$ on the retained entries. Thus original costs $<1-\delta$ and $<(1-\delta)/2$ are still covered, and the retained entries alone force failure.

The construction specifies no single label for a prime appearing at **different, unrelated parameter values**. That remains an arithmetic constraint on any realization. It also says nothing about the correlations of two fully exposed large-factor lists, since each may cost at least a half. These are places to look for a positive arithmetic operation.
