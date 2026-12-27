# A fixed cubic at one and a moving quadric at zero

**Jason Gray and Nick Etz — Eidetic Arithmetic research programme.**

27 December 2026 · [Earlier two cubics](shadows.md#the-two-cubics) · [Checks](check_scale.py)

## The two levels

**Theorem.** Given any computably enumerable set $A\subset\mathbf N$, there are a fixed homogeneous cubic $F$, a fixed homogeneous quadratic $Q_0$ and an integral one-parameter unipotent group $U_n$ such that with $Q_n=Q_0\circ U_n$ the scheme
$$
                       F=1,\qquad Q_n=0                             \tag{1}
$$
has an integral point if and only if $n\in A$. All the integral solution sets of (1) are finite. The same integral solutions result from relaxing $Q_n=0$ to $Q_n\ge0$.

The family has the following additional properties.

1. The real projective cubic $F=0$ has no singular real point. The quadratic form has one positive direction and a fixed radical. The affine intersection (1) is smooth over $\mathbf Q$ and geometrically integral. Every member has a point over $\mathbf Z[1/q]$ for **every** integer $q\ge2$, as well as a smooth solution modulo every prime.
2. For each $n$, the image of $(F,Q_n)$ contains the entire open lower integer half-plane. Every scalar integer linear observation of the pair has the full projected lattice as its image. In particular membership of the target passes every one-row test even for negative instances.
3. For each fixed $n$ the entire image in $\mathbf Z^2$ is a recursive set. Membership off the two targets $(\pm1,0)$ is uniformly decidable in $n$. If $A$ is complete there is no uniform decision on the axis even at the single target $(1,0)$.

In particular the uniform decision is c.e.-complete already on a single such orbit, with fixed dimension and fixed degrees. The last assertion about completeness uses a complete choice of $A$. This is a statement about pairs. No reduction of (1) to a single unconstrained signed cubic is implied.

## Homogeneous reports and the scale

Take a fixed [OpenAI single-fold representation](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Single-fold-Diophantine-representations-September-24-2026/build/main.tex#L41-L66) of $A$. Replace each natural witness by four signed squares and evaluate the polynomial by product gates and linear equations. Use an input $u$ and a constant slot $c$, with $u=n,c=1$ to be imposed separately. Use a selector $e$ and circuit inputs $u',c'$ with
$$
                         e=0,\qquad u'=u-ue,\qquad c'=c-ce .
$$
The polynomial circuit uses $u'$ for its input and multiples of $c'$ for all constants. Thus at $e=1$ with every circuit entry and witness zero, these equations and the circuit cost just the squared residual one, independently of $u,c$. Adjoin a fresh slot $d$ used only in the equation $d=0$. Write $v$ for the vector of slots, and $Y$ for an independent symmetric integral matrix of the same size. Replacing every product $v_i v_j$ by $Y_{ij}$ gives homogeneous **linear** reports $L_k(v,Y)$. With $Y=vv^t,u=n,c=1$ their simultaneous vanishing is equivalent to a witness. The number of witnesses in the signed slots is finite since the natural witnesses are unique, the four-square representations are finite and the circuit entries determined.

Put $s=v^tv$, introduce scalars $y,t$ and a free $r\in\mathbf Z^4$, and define
$$
 \begin{aligned}
 E_n&=(u-ny)^2+(c-y)^2,\\
 Q_n&=yt-s-E_n,\\
 F&=y\left(y^2+t^2+\|Y\|_F^2+\sum_k L_k(v,Y)^2+\|r\|^2\right)-2v^tYv .
 \end{aligned}                                                      \tag{2}
$$
The independent table is symmetric, so off-diagonal squares in its Frobenius norm have weight two. Only the quadratic depends on $n$. The change
$$
              U_n:\quad u\mapsto u-ny,\quad
                      t\mapsto t-2nu+n^2 y
$$
fixes every other coordinate. It preserves $yt-s$ and satisfies $U_nU_m=U_{n+m}$. This proves the asserted orbit formula. Using $U_{-n}$ to change variables instead fixes the quadric.

At $Q_n=h$ the exact identity is
$$
 yF=y^4+\|yY-vv^t\|_F^2
          +y^2\left(\sum_k L_k^2+\|r\|^2\right)
          +(E_n+h)(2s+E_n+h).                                      \tag{3}
$$
Indeed the square of the truthful table is $s^2$, and $y^2t^2-s^2=(E_n+h)(2s+E_n+h)$. This is the use of the scale. The cubic contains just one copy of $y$, but multiplying the tested value by $y$ recovers the whole square of the table error.

Suppose $h\ge0$ and $F=1$. If $y=0$, then $s=0$ by $Q_n\ge0$, and (2) gives $F=0$. Otherwise (3) forces $y\ge y^4$, so the integer $y$ is one. Every other term vanishes. Thus $h=0,E_n=0$, $t=s$, the table is truthful, $r=0$ and every report vanishes. Conversely a witness has exactly this lift. This proves the integral assertion, including the inequality version and finiteness.

## Geometry and the local tests

The derivative $F_y$ is the sum of $3y^2,t^2$, all table squares, all report squares and $\|r\|^2$. At a real singularity it would force $y=t=Y=r=0$. The diagonal table derivatives then force $v=0$. The quadratic is nonsingular in $y,t,v$ with one positive direction, by completing the squares using $yt$ and the negative definite form on $v$ at $y=0$. Its radical consists of the $Y,r$ variables. There $F=0$. At any geometric point of (1) in characteristic zero the gradient of $Q_n$ is therefore nonzero. The two gradients are independent by Euler's identity on the radial vector, giving $3$ and $0$.

On $y\ne0$ eliminate $t$. Over the Laurent polynomial base in $y,v,Y$, the remaining equation in $r$ is a sum of four squares equal to a base function. It is absolutely irreducible over the fraction field by rank four and primitive since monic in $r_1$. On $y=0$ the quadric imposes one nonzero equation on $v$, then $v\ne0$ and $-2v^tYv=1$ imposes another on $Y$. This stratum has codimension three in ambient space and cannot contain a component. This proves geometric integrality.

For a point with denominator supported on $q$, take $v=Y=0$, $y=q^{-k}$ and $t=(1+n^2)y$. Choose $r=q^{-k}R$ by four squares with
$$
                  \|R\|^2=q^{3k}-1-(1+n^2)^2\ge0 .
$$
This proves the assertion over $\mathbf Z[1/q]$ and hence over the reals and every $\mathbf Z_p$ by choosing $q$ prime to $p$. In reduction at any $p\ne3$ these points have $y$ a unit, so the derivative in $t$ of $Q_n$ and the radial identity give smoothness. At $3$ take $y=1,v=Y=0,t=1+n^2$ and $r=(1,1,0,0)$ modulo three. The two nonzero entries compensate $t^2=1$ and a nonzero $r$ derivative of $F$ gives independence. Hensel lifting also applies at every prime.

In fact the whole special fibre is smooth for $p\ne3$. At odd $p$ the radical of $Q_n$ still consists only of $Y,r$, since the $y,t$ pairing is nonzero and the coefficients on $u,c$ at $y=0$ are $-2$. At two the reduction of $F=1$ forces $y\ne0$. In both cases $dQ_n$ is nonzero and Euler's argument applies.

## The entire image and the failure of projections

Use the selector convention described above. At $y=1$, take $u=n,c=1,e=1$ and leave $d$ free. Use the zero circuit on the dummy inputs, $Y=vv^t$ and $t=s+h$. Thus $Q_n=h$ and
$$
                 F=2+d^2+2sh+h^2+\|r\|^2,\qquad s=n^2+2+d^2.
$$
For $h<0$ the coefficient of $d^2$ is strictly negative, so every integer occurs by taking $|d|$ large and using four squares. At $h=0$ use $d=0$ to attain every integer at least two. Simultaneous negation negates $F$ and preserves $Q_n$. The origin gives $(0,0)$. Thus **on the entire horizontal axis only $(1,0)$ and $(-1,0)$ can be absent**, and they occur together exactly when $n\in A$.

If $h>0$, then $y\ne0$ and any value $F=g$ satisfies
$$
             |y|^4+2hs+h^2\le yg.
$$
There are finitely many $y,v$ to try. Then $t$ is determined and (3) bounds $r$ and $yY-vv^t$. This gives a uniform finite algorithm. Consequently for any fixed $n$ a single constant bit finishes the decision on the entire image. Uniform membership in $(n,g,h)$ has exactly the Turing degree of $A$ and uses at most one membership query. This distinction is essential when comparing with [a fixed image of two cubics](shadows.md#a-fixed-image-in-the-integer-plane).

For any observation $\alpha F+\beta Q_n$, a target on its projected lattice has formal solutions $(g,h)$. If $\alpha\ne0$ these include a solution with $h<0$. If $\alpha=0$, every $h$ occurs by taking $y=1$ and adjusting $t$. This supplies all scalar verdicts, uniformly and without access to $A$.

## What is still missing

[Strong approximation and all subrings](approximation.md#the-arithmetic-contrast) proves that every adelic point survives descent and determines exactly which sets of omitted places give strong approximation. It also gives a version of (1) with one decision rule over all unital subrings of a fixed number field.

At level one of this same fixed cubic the maximum integral value of $Q_n$ is exactly $0$ for $n\in A$ and $-1$ otherwise. There is no compactness issue at the optimum. In the complete case no computable bound in $n$ for the heights of points in the nonempty zero fibres can exist, or finite search would decide $A$. The quadratic sign in the test is indispensable to the argument. Dropping it admits points for every input, and replacing both readings by a scalar linear observation admits every compatible target.
