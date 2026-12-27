# One cubic per item

**Jason Gray and Nick Etz · Eidetic Arithmetic**

*Inverse realization of simultaneous integral solvability · 27 December 2026*

An earlier bundle construction realizes arbitrary downward-closed families by assigning an item a bundle of equations, one per forbidden-set incidence. A single equation suffices if coefficients can cease to be units. Every constant below has the same rational cube class.

## Theorem

Let $K$ be any downward-closed family of subsets of $[n]$ containing the empty set, with $f$ maximal faces. One can effectively choose distinct positive integers $m_i$ such that, writing $D(X)=27X(X+1)+7$, the equations

$$
Y^3-2m_i^3=W_i D(X)\qquad(i\in S)
$$

have a simultaneous integral solution exactly for $S\in K$. The same classification holds with independent $Y_i$, or with $Y$ fixed to zero. The entire system has smooth integral local points at every prime and smooth real points. With shared $Y$, every intersection of at least two equations over the rationals is isomorphic to the open plane $D(X)\ne0$.

Exactly $f$ values of $X$ suffice and are necessary to witness all faces in this construction, even with independent $Y_i$. Construction takes polynomial time in the explicit facet list and labelled ground set. The coefficient at item $i$ needs $O((1+\deg_K i)\log(2f+n))$ bits, counting incident maximal faces in $\deg_K i$. This bound concerns the facet presentation, which can be exponentially larger than a list of minimal nonfaces.

## Proof

At every integer $x$ some prime $p\mid D(x)$ makes 2 a noncube. Indeed in the Eisenstein integers put $\alpha=(-3x-1)+(-6x-3)\omega$, where $\omega^2+\omega+1=0$. Its norm is $D(x)$ and trace is 1. Inert divisors would divide both coordinates and 3 does not divide the norm. Both $\alpha$ and 2 are primary in the convention congruent to $-1$ modulo 3. Cubic reciprocity gives

$$
(2/\alpha)_3=(\alpha/2)_3=\alpha\bmod 2\in\{\omega,\omega^2\}.
$$

Reduction identifies the cube roots of unity with the nonzero elements of the field of four elements. A nontrivial factor of the symbol supplies the required split prime. This is the obstruction in [Eisenstein Divisors](../../drafts/Eisenstein-Divisors-Source-and-Certificate.zip), Theorem 1.

Choose $x_F$ for maximal faces so the $D(x_F)$ are pairwise coprime. One elementary algorithm avoids all previous prime factors by CRT since $D(0)=7$ and $D(1)=61$. Choose distinct primes $q_i\equiv2\bmod3$, which never divide any value of $D$. Set

$$
m_i=q_i\prod_{F\ni i} D(x_F).
$$

For $i\in F$ take $X=x_F,Y=0,W_i=-2m_i^3/D(x_F)$. Conversely at any integer witness choose **one** obstructing prime above. For every active item $p\mid m_i$, since division by a unit $m_i$ would exhibit a cube root of 2. For a nonempty selection the prime therefore belongs to exactly one facet modulus. All active items belong to that face. Indeed all items individually soluble at that $x$ belong to it, proving the dictionary lower bound. When the empty face is the sole facet we require a witness for it as well.

Locally choose 0 or 1 for $X$ to make the denominator a unit. The diagonal Jacobian minor in the private $W_i$ is a unit. Over the rationals subtracting any two equations forces $D(X)$ to be invertible in the coordinate ring since the constants are distinct. All $W_i$ are then determined. The essential information is in the integral model at its bad primes.

## Size bound

Use the classical fundamental lemma of the combinatorial sieve (Friedlander and Iwaniec, *Opera de Cribro*) on $1\le x\le X$ removing roots modulo primes up to $z$. For squarefree $d$ the count is $X\rho(d)/d+O(\rho(d))$ with multiplicative root count, $\rho(2)=\rho(3)=0$ and $\rho(p)\le2$. Mertens' product gives the dimension-two sieve upper bound on every prime interval and a surviving product $\gg1/\log^2 z$. For sufficiently large fixed $s$, use level $z^s$ and $X=\lceil z^{2s}\rceil$. The remainder is $O(z^s\log(2z))$ by $\rho(d)\le\tau(d)$. Thus $\gg X/\log^2 z$ candidates survive.

Each survivor has $O_s(1)$ prime factors with multiplicity since $D(X)=O(X^2)$ and all factors exceed $z$. For each such prime at most $2(X/z+1)$ candidates conflict. Greedy selection gives $\gg_s z/\log^2 z$ pairwise coprime moduli. Take $z=(f+1)^2$. Scan integers in order, testing cutoff primes and gcds with previous choices. This suffices within polynomial range for large $f$. For the finitely many smaller sizes CRT ensures termination with the same cutoff. Trial division finds the first $n$ primes in the class 2 modulo 3 within polynomial size by the prime number theorem in progressions. This proves the claimed bounds without any prime-value conjecture for $D$.

The inverse theorem concerns designed constants. The unrestricted decision question for given constants is separate.
