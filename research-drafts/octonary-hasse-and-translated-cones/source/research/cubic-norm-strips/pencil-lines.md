# A line on two quadrics using only field steps of degrees two, four and five

## Lemma

Let $W$ be five-dimensional over a field $k$ of
characteristic zero. Let $Q_0,Q_1$ be quadratic forms
on $W$ with squarefree homogeneous pencil determinant.
There are sixteen geometric two-spaces on which both
forms vanish, each a simple solution on the Grassmannian.
At least one of them is defined over a tower of extensions
with successive degrees in $\{2,4,5\}$.

Thus if a cubic hypersurface has a point over the
field of definition of this last line, it has a
point over $k$, by [degree-five descent](degree-five.md#theorem)
and [Alexeev–Schreieder, Theorem 1.2](https://arxiv.org/abs/2609.15930).
This statement requires no solvability assumption on
a line over $k$ itself.

## The line formula

Choose a nonsingular member as $Q_0$. The self-adjoint
operator $Q_0^{-1}Q_1$ has distinct eigenvalues $\lambda_i$.
Use the étale algebra of the five eigenvalues and put
$P(t)=\prod_i(t-\lambda_i)$. There are coordinates with
$$
           Q_0=\sum_i c_i x_i^2,\qquad
           Q_1=\sum_i c_i\lambda_i x_i^2,\qquad c_i\ne0
$$
in which Galois acts by permuting the entries along with
its action on the scalars. Indeed take the projections
of a general $k$-vector on the five eigenlines as basis
vectors. Orthogonality follows from self-adjointness.

For choices of square roots set
$$
        h_i^2=\frac1{c_iP'(\lambda_i)},\qquad
                x_i=h_i(s+t\lambda_i).                          \tag{1}
$$
The identity
$\sum R(\lambda_i)/P'(\lambda_i)=[t^4]R(t)$ for
$\deg R\le4$ follows by interpolation. It proves
simultaneous vanishing. A global sign change gives
the same subspace and the sixteen classes are distinct,
as is seen from the pair products of the signs in
the Plücker coordinates.

For completeness take independent vectors $x,y$ on any
such line. Interpolate $c_iP'(\lambda_i)x_i^2$, and
similarly the mixed and second square expressions,
by polynomials $A,B,C$ of degree at most four. By the
two orthogonality equations for each, the coefficients
of degrees four and three vanish. Thus they have degree
at most two. At the five roots $AC=B^2$, so this is an
identity. Over the algebraic closure write
$A=D a^2,B=Dab,C=D b^2$ with coprime $a,b$.
They must be independent by independence of $x,y$,
so $D$ is constant and $a,b$ are linear forms after
homogenizing. This recovers (1).

In coordinates divided by $h_i$, the line has basis
$1,t$ in $k[t]/P$ after geometric base change.
A first-order change is given by $1+\epsilon f$,
$t+\epsilon g$, where $f,g$ lie in the span of
$t^2,t^3,t^4$. Using the two forms and their polarizations
gives
$$
    [t^4] f=[t^4]tf=[t^4] (g+tf)=[t^4]tg
              =[t^4] (tg+t^2f)=[t^4]t^2 g=0
$$
with reduction modulo $P$. Hence $f=g=0$.
The formula is therefore a finite étale cover on the
simple determinant locus, also directly by adjoining
and ordering the roots and choosing square roots there.

## Degrees of the field steps

First obtain two distinct rational eigenvalues. If the
quintic is irreducible take a degree-five extension
for one root. In a reducible quintic without a root
there is a quadratic factor. With one root fixed the
residual quartic is irreducible, has a linear factor
or has a quadratic factor. These choices use only
the stated degrees.

Choose square roots for the two rational entries of
(1) by quadratic steps. For the other three, first
choose a square root of their **product of radicands**,
again by at most a quadratic step. The four possible
triples of square roots with that product are permuted
by Galois. Some orbit has size one, two or four,
since the orbit sizes sum to four. Pass to the field
of definition of this choice. Formula (1) gives
the line there. It matters that one can select the
orbit. This reasoning would not put an arbitrary
prescribed triple in a tower of the indicated degrees.

[The script](pencil_lines.py) constructs the sixteen
distinct simple solutions in five finite fields and
enumerates all the lines over the field of five elements
in one example. It also checks the least orbit size for
all thirty subgroups of the four-element permutation
action.
