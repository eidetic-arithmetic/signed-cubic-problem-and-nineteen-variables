# Many spacings at one anchor of a sparse three-site row

**Jason Gray and Nick Etz · Eidetic Arithmetic**

27 December 2026 · Research draft with OpenAI Codex assistance in proof and exposition

[Separation on two sites](divisor-separation.md) · [Ordinary correlation argument](affine-tails.md#the-ordinary-correlation-input) · [Finite checks](check_planted_spacings.py)

Write $L=\log X$, $\ell=\log L$, $w_i=t-i$, $i=0,1,2$. Let $I$ be the inert primes above three of $\mathbb Q(\sqrt[3]2)$ and $G$ the remaining primes above three. Fix $\delta,c_0>0$. Let $\mathcal S$ be **any** subset of size $\ge c_0 X/L$ of the rows $X<t\le2X$, $t\equiv3\bmod108$, with no $I$ prime through $X^\delta$ dividing any $w_i$.

The divisor trick in [Vojdanovski, *Ordinary Chowla correlations of all orders*, Lemma 3](https://hexagonmath.org/pdf/2612.02033v2#page=8) uses a random dilation whose identity can be hidden from the observer of the dilated integer. Here we pay for the whole sparse population. Put many more primes in the dilation than a typical integer carries. This leaves enough choices to change almost all the small prime names at one anchored site while retaining the row restrictions.

## A common random spacing for three anchors

**Theorem.** Fix $0<\alpha\le1$ and $0<\varepsilon<\alpha^2/3$. Put $D=\exp(L^\alpha)$. There is a distribution of integers $D\le d<2D$ supported on primes in $G\cup\{2\}$, with all prime factors $<X^{o(1)}$, having the following properties. Choose $t$ uniformly in $\mathcal S$ and $d$ independently. At site $i$ observe
$$
 x_i=d w_i,\qquad
 \mathcal F_i(x_i)=\{d'\in\operatorname{supp}(d): d'\mid x_i,\ i+x_i/d'\in\mathcal S\}.
$$

1. Conditional on $x_i$ alone the law of $d$ is uniform on $\mathcal F_i(x_i)$. With probability $1-o(1)$ the **same** pair $(t,d)$ satisfies
   $$
   |\mathcal F_i(x_i)|\ge \exp((\alpha^2/3-\varepsilon)\ell^2)
                    \qquad(i=0,1,2).                                  \tag{1}
   $$
2. At any one anchor, redraw $d'$ uniformly on this set, put $t'=i+x_i/d'$. The new pair $(t',d')$ has the original law. For some $s\in(\alpha-\varepsilon,\alpha)$ only primes
   $$
          p\in G,\qquad L^5<p\le\exp(L^s)                              \tag{2}
   $$
   can change between $w_i$ and $t'-i$, including multiplicities. With probability $1-o(1)$ each has $(\tfrac23s+o(1))\ell$ distinct primes in (2) and the two lists share at most a fixed number. The complete prime-power part above $\exp(L^s)$ of the anchored integer is unchanged.
3. In the coordinates of the initial row about $w_i$, a query at offset $j$ in the new row has offset $(d'/d)j$, since $d'(t'-i+j)=d(w_i+(d'/d)j)$. For arbitrary finite $E,J\subset\mathbb Q\setminus\{0\}$ specified before the redraw, the conditional probability of $(d'/d)J\cap E\ne\varnothing$ is at most $|E||J|/|\mathcal F_i(x_i)|$. In particular this is $o(1)$ on (1) whenever $|E||J|\le \exp((\alpha^2/3-2\varepsilon)\ell^2)$.

The first assertion conditions on one anchor at a time. Two anchors determine $d$ by subtraction. If $\mathcal S$ includes additional requirements on the two other sites, the resampling still respects them. For a fixed number of successive redraws at prescribed sites all the high probability conclusions persist by stationarity.

## Choosing the prime factors

Take a fixed partition $0=s_0<s_1<\cdots<s_m=s<\alpha$. Write
$$
 \gamma_j=\alpha-s_j,\qquad \lambda_j=\tfrac23(s_j-s_{j-1}),\qquad
 c=\sum_{j=1}^m\lambda_j\gamma_j.
$$
Choose $s>\alpha-\varepsilon$ and the mesh small enough that $c>\alpha^2/3-\varepsilon$. This is a lower Riemann sum for $\tfrac23\int_0^\alpha(\alpha-v)\,dv$, omitting the final interval. The $j$-th pool $\mathcal P_j$ is (2) restricted by
$\exp(L^{s_{j-1}})<p\le\exp(L^{s_j})$. Its reciprocal sum is
$$
 S_j=\sum_{p\in\mathcal P_j}\frac1p=(\lambda_j+o(1))\ell
$$
by the fixed-field prime theorem. Select
$$
 N_j=\left\lfloor L^{\gamma_j}/(2m)\right\rfloor
$$
distinct primes in each pool. Write $U$ for the product of all selected primes. Its harmonic sum over the allowed choices is
$$
 M=\sum_U 1/U=(1+o(1))\prod_j\frac{S_j^{N_j}}{N_j!}.                 \tag{3}
$$
Indeed sampling independently with per-draw weights $1/(pS_j)$ in one pool has collision probability at most $N_j^2 S_j^{-2}\sum_{p>L^5}p^{-2}=o(1)$. Also $\log U\le L^\alpha/2$.

Let $d=2^r U$ for the unique $r\ge0$ with $D\le 2^r U<2D$. The powers of two at $w_0,w_1,w_2$ are exactly $0,1,0$ in valuation by the progression. Thus at a given $x_i$ the exponent $r$ is known.

To make the conditional law **exactly uniform**, give $U$ probability
$$
                 \frac{2^{r(U)}}{M_*},\qquad M_*=\sum_U2^{r(U)}.       \tag{4}
$$
This agrees with harmonic sampling to within a factor of two since $D M\le M_*<2D M$. Conditional on $x_i$ each candidate row has the same prior $1/|\mathcal S|$ and each candidate dilation has the same weight $2^r/M_*$. This proves the uniformity, hence stationarity of the redraw. The offset estimate follows because each pair of nonzero offsets specifies at most one $d'$.

## The original rows and their prime counts

Let $k_j$ count the distinct primes of $\mathcal P_j$ dividing one $w_i$. Simultaneously for the three sites and all the pools,
$$
                  k_j=(\lambda_j+o(1))\ell                            \tag{5}
$$
in probability. To see this use the [block upper sieve](divisor-separation.md#a-weighted-count-in-a-pair-of-dyadic-intervals) with the three inert roots through $X^{\delta_0}$ for sufficiently small fixed $0<\delta_0<\delta$. For $0<z<1$ independently exclude the root $w_i=0$ at each prime of the pool with probability $1-z$. For large $X$ the pool lies below $X^{\delta_0}$. Averaging the sieve gives
$$
 \sum_{t\in\mathcal S}z^{k_j}\ll (X/L)\exp((z-1)S_j).
$$
This bounds the lower tail at $(1-\eta)S_j$ by $o(X/L)$ for each $0<\eta<1$ on taking $z=1-\eta$. For the upper tail let $b=\lceil(1+\eta)S_j\rceil$. On $k_j\ge b$ the sum $\sum_{a=0}^b\binom{k_j}{a}\eta^a$ is at least $(1+\eta)^b$. Any $a$ chosen primes have product $e\le\exp(bL^s)=X^{o(1)}$. The same three inert exclusions on the progression $e\mid w_i$ give $O(X/(eL))$ rows. Thus the upper tail costs $O((X/L)e^{\eta S_j}(1+\eta)^{-b})=o(X/L)$. This proves (5).

The probability of any pool prime occurring twice at a low site is $O(L\sum_{p>L^5}p^{-2})=o(1)$ by counting multiples. Uniformly in the independently chosen $U$, the probability of a common prime with any of the three sites is $O(L\sum_{p\mid U}1/p)=o(1)$, since $\sum_j N_j\le L$. We henceforth work with the resulting squarefree pools at the three high anchors.

## A count of possible observed integers

For one anchor $x=x_i$ and the counts $k=(k_1,\ldots,k_m)$ of its original low row, the pool sizes in $x$ are $N_j+k_j$. Put
$$
 B(k)=\prod_j\binom{N_j+k_j}{k_j}.
$$
Then $|\mathcal F_i(x)|\le B(k)$ since $r$ is known. The main point is the simultaneous lower bound
$$
             |\mathcal F_i(x)|\ge L^{-4} B(k)                          \tag{6}
$$
with probability $1-o(1)$.

For fixed $r,k$ there are at most
$$
          \frac{4D X}{2^r}\prod_j\frac{S_j^{N_j+k_j}}{(N_j+k_j)!}
$$
possible high integers. Indeed each is at most $4DX$, divisible by $2^r$ and by some choice of $N_j+k_j$ primes of each pool. Count multiples and use the elementary symmetric sum bound. For one such $x$ with (6) failing, all its preimages together have probability at most
$$
       \frac{2^r L^{-4} B(k)}{M_* |\mathcal S|}.
$$
Multiply and sum over $O(L^\alpha)$ possible $r$ and all $k_j\ge0$. By (3), (4) and $|\mathcal S|\ge c_0 X/L$ the total failure probability on the squarefree event is
$$
 \ll L^{1+\alpha-4}
             \sum_k \prod_j \frac{S_j^{k_j}}{k_j!}
      = L^{1+\alpha-4}\exp\left(\sum_j S_j\right)
      = L^{1+\alpha-4+(2/3)s+o(1)}=o(1).
$$
Summing over three anchors is harmless. By (5),
$$
          \log B(k)=\sum_j(k_j\log N_j+O(\ell\log\ell))
                    =(c+o(1))\ell^2.
$$
Thus the upper and lower bounds agree to leading order in the logarithm for this construction. This proves (1).

## Replacing almost all the old names

Given the initial pair and anchor, an alternative amounts to leaving $k_j$ primes of each high pool in the new low integer. All choices in the fiber have equal weight. Against independent uniform $k_j$-subsets of the high pools, restricting to the true fiber costs at most $L^4$ in any probability by (6). The chance of retaining at least $K$ of the original $k_j$ names in pool $j$ is therefore at most
$$
 L^4\binom{k_j}{K}\left(\frac{k_j}{N_j+k_j}\right)^K
             \le L^{4-K\gamma_j+o(1)}.
$$
Take any integer $K>4/\min_j\gamma_j$ and sum over the fixed number of pools. No primes outside (2) can change because $r$ agrees in the two representations. This proves the remaining assertions.

These many spacings allow queries to avoid any fixed or moderately growing list of offsets. The law of a redraw still uses $\mathcal S$ on both shifted sites. The count alone does not remove that dependence or bound a centered three-site correlation.
