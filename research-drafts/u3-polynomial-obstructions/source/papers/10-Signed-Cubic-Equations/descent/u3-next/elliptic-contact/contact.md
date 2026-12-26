# A degree bound from one slot on the product cubic

## Bounds in every degree

Write $U_3$ for $yz(y+z)=6x^3+x^2+1$. In a nonconstant polynomial solution over $\mathbb Q$, permute $y,z,-y-z$ so that $y$ has the smallest degree. Put
$$
  \ell=\deg y,\qquad k=\deg x=\ell+2g,\qquad d=\deg z=\ell+3g.
$$
Here $\ell,g>0$ and $3\mid\ell,d$ by the [degree and flex argument](../../extrema.tex#L120-L149). Then
$$
  \boxed{\ell\nmid g,\qquad g\le 8\ell-3.}                         \tag{1}
$$
In particular the level degree is at most $17\ell-6$ and the image degree is at most $25\ell-9$. These are unconditional upper bounds for **every fixed degree of the small slot**, with no local sample. The trace proves the first obstruction and a second derivative gives the second. Both allow covers in the polynomial parameter.

Here is a refinement. Let $b$ count the distinct geometric roots of $y$, and $c$ the distinct geometric roots of $y'$ outside $y=0$. Put $a=\sum_{y(v)=0}\operatorname{ord}_v(2z+y)$, summing over the distinct roots. Then
$$
                       g\le 5\ell+2b+c-2-a.                  \tag{2}
$$
For any characteristic-zero field the differential bound (2) holds for the displayed degree pattern with $g,\ell>0$, except possibly when $g=2\ell$. The simpler bound $g\le 8\ell-3$ holds even then. With two conjugate poles of the same orders the differential gives $g\le 8\ell$ at each pole.

Using [OpenAI's effective truncated Vojta theorem](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L253-L281) this implies an effective bound for **every integral point**, including those on the exceptional curves. For $H=\max(2,|x|,|y|,|z|)$,
$$
    \min(|y|,|z|,|y+z|)\gg H^{1/25},\qquad |x|\gg H^{17/25}. \tag{3}
$$
Consequently $H\ll\min(|y|,|z|,|y+z|)^{25}$ and $|x|\ll\min(|y|,|z|,|y+z|)^{17}$. Existence with all three slots above these lower bounds remains open.

## Trace at infinity

Use the smooth projective cubic surface for $U_3$. The image of the parameter line is geometrically integral over $\mathbb Q$ and its class is a multiple of a hyperplane section by [the line-orbit calculation](../../../../../research/tensor-galois/diophantine/Tangent-Tensors.tex#L126-L147). Thus it is cut out on the surface by a homogeneous polynomial, by the hypersurface sequence in projective three-space.

Over the generic value $y=t$ the affine fiber is the affine part of the elliptic curve
$$
         v^2=24u^3+4s u^2+1+4s^3,
     \qquad s=1/t,\quad u=x/t,\quad v=(2z+t)/t.
$$
Its only missing point is the origin $O$ at infinity. Restrict the affine cutting polynomial to that fiber. Its finite zero divisor consists of the points on the image over this value of $t$, each once by generic separability. The poles are supported at $O$. Hence these points sum to $O$. Counting the points from the parameter line repeats the sum by the covering degree.

At $s=0$ the displayed model has good reduction. All $\ell$ preimages of large $t$ give points tending to $O$, since $u$ has a pole. The local parameter $u/v=x/(2z+y)$ at $O$ is asymptotic to $A T^{-g}$ with $A\ne0$ in the polynomial parameter $T$. If $\ell\mid g$, then on every branch this has the **same** leading term $A y_\ell^{g/\ell}s^{g/\ell}$ with $y_\ell$ the leading coefficient of $y$. The linear term of formal addition is ordinary addition, so the leading coefficient of the sum cannot vanish. This proves $\ell\nmid g$. In particular $g=2\ell$ will never occur in the rational polynomial case.

## A polynomial made from two derivatives

The key to a bound uniform in the degree of the level is to use the moving elliptic curve of the small slot. Set
$$
  X=18x+1,\quad L=2z+y,\quad q=974+243y^3,
  \qquad F=X^3-3X+q=243 y L^2.
$$
Write $A=X'$, $B=X''$, $h=q'$, $j=q''$, $E=X^2-1$, $G=X^2-4$, $C=q-X^3+3X$. Use two corrected derivatives of $L$,
$$
 V=L'+\frac{y'}{2y}L,\qquad
 W=L''+\frac{y'}y L'+\left(\frac{y''}{2y}-\frac{(y')^2}{4y^2}\right)L.
$$
They are the derivatives of $\sqrt{243y}L$ divided by $\sqrt{243y}$. Form
$$
 \begin{split}
 N={}&L\left[C(Bh-Aj)+Ah^2-\frac32 EA^2h\right]\\
     &+\frac23GE(hW-jV)+\frac29 Xh(3EA-h)V.             \tag{4}
 \end{split}
$$
The apparent poles at $y=0$ disappear since $y^2\mid h$ and $y\mid j$. Thus $N$ is polynomial for polynomial data and Laurent polynomial for Laurent data.

To see the cancellation at infinity, put
$$
   P=-\frac5{18}X^4+\frac76X^2-\frac{qX}9-\frac23.
$$
A second expression for (4) is
$$
 243 y L N =
   (q^2-4)(Bh-Aj)+2qAh^2+
   \frac{h^3 P-(q^2-4)(\tfrac32 EA^2h+Ah^2)}{F}.        \tag{5}
$$
In particular no divisibility assumption at a zero of $L$ is required to use (5). To verify it, substitute
$$
 P=-GE/6-XF/9,\quad q^2-4=GE^2+CF,
 \quad h+3EA=2(243y)LV,
 \quad j+6XA^2+3EB=2(243y)(V^2+LW).
$$
The part over $F$ with coefficient $G$ is $-GEh(h+3EA)^2/(6F)$. Replace the resulting $V^2$ by the last identity and collect the remaining terms. This gives (4) after division by $243yL$.

For the origin of this operation write $Y^2=X^3-3X+q$. At fixed $X$,
$$
 \left((q^2-4)\partial_q^2+2q\partial_q+5/36\right)\frac{1}{Y}
                 =\partial_X(P/Y^3).
$$
This is the Picard–Fuchs identity for the differential $dX/Y$. Integrating from the origin of the elliptic curve to the moving point adds endpoint terms. Applying the displayed operator and multiplying by $h^3Y$ gives the right hand side of (5). The polynomial verification above avoids choosing any periods or analytic branches.

## Comparing orders

First take the polynomial parameter $T$ and suppose $g\ne 2\ell$. Write $m=3\ell$. At infinity $q$ has degree $m$ and $F\sim X^3$ because $k>\ell$. In (5) retain terms of size $q^3 X/T^3$. Their coefficient is
$$
      km(k-m)+2km^2-5m^3/18-3k^2m/2
                 =-\tfrac{m}{2}(k-\ell)(k-5\ell).
$$
It is nonzero. Therefore
$$
          \deg N=3m+k-3-\ell-d=8\ell-g-3.                \tag{6}
$$
This already proves the upper bound in (1).

At a root of $y$ of multiplicity $r$, let $e$ be the order of $L$. Then $V,W$ have orders at least $e-1,e-2$ respectively and $h,j$ have orders $3r-1,3r-2$. Formula (4) gives order at least $3r-3+e$ for $N$. At a root of $y'$ of multiplicity $r$ with $y\ne0$ the order is at least $r-1$. Their sum gives
$$
              \deg N\ge 3(\ell-b)+a+(b-1-c).
$$
This and (6) prove (2).

For two conjugate poles take a Laurent parameter $T$ with poles at zero and infinity. Suppose the orders of $y,x,z$ at both poles are $\ell,k,d$ as above. Repeat (4) and (5) with the derivation $T\,d/dT$ in place of the ordinary derivative. All identities still hold by the product rule. At infinity replace $(A,B,h,j)$ to leading order by $(kX,k^2X,mq,m^2q)$, and at zero negate the first and third entries. The coefficient calculation in (6) is unchanged up to sign and the shift by three disappears. Thus $N$ has highest exponent $8\ell-g$ and lowest exponent $g-8\ell$. This forces $g\le8\ell$. When $g=2\ell$ this inequality holds directly.

## Every integral point

For each of the three slots $t$, the zero set $t=0$ is a rational prime divisor on $U_3$ since the level cubic is irreducible, and its closure is a hyperplane section. Apply [the private valuation theorem](../../specialized.tex#L10-L25) with $\epsilon=1/2$ using the ordinary projective height. Away from an effective proper closed subset every slot has absolute value $\gg H^{1/2}$.

On this closed subset apply [the integral curve procedure](../../decidable.tex#L51-L63). Singular points and finite lists cost a computable bound. Each unbounded end is given by polynomials on an affine line or by Laurent polynomials with conjugate poles over a real quadratic field. In the latter case each nonconstant rational function among the original coordinates has the same pole order at the two conjugate poles. A constant rational nonzero slot would give a smooth genus-one curve as in the [fixed-slot test](../../extrema.tex#L130-L137), and a zero slot would require a rational root of the level cubic. A constant level is likewise impossible on a nonconstant rational curve, since $yz(y+z)$ equal to a nonzero constant gives a smooth cubic.

At either kind of end, if all slots have equal pole order $d$ then all are comparable to $H$. Otherwise the two largest orders coincide by the zero-sum relation. Taking $y$ to have the smaller order $\ell$ gives $3k=\ell+2d$ and $g=d-k>0$. By the differential bound $d\le25\ell$ and $k\le17\ell$. Comparing leading terms gives $\min |t|\gg H^{1/25}$ and $|x|\ll (\min |t|)^{17}$ effectively. Finally the two largest absolute slots are comparable, and their product with the smallest is comparable to $|x|^3$ for $|x|\ge1$. This gives both remaining inequalities in (3) and its consequence, including off the exceptional curves. The level zero is impossible by parity.

[Exact symbolic checks](check_contact.py) verify both identities, the normalization and the leading coefficient. Run `python3 -B check_contact.py` with SymPy.
