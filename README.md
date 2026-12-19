# The Signed Cubic Problem: Nineteen Variables and the Cubic Wall

Jason Gray.

**Conditional research draft.** [Nineteen variables for the signed cubic problem](drafts/Nineteen-Variables-for-the-Signed-Cubic-Problem.pdf) studies a single cubic over the signed integers. The proposed reduction either decides the input or returns an equivalent input in at most nineteen variables. Feasibility for arbitrary cubics in nineteen variables remains open.

## Where nineteen comes from

The essential dimension counts variables of the top form after removing its translation radical. The preliminary reductions treat singular local zeros, divisor constraints, and ternary quadratic blocks. Subject to the stated arithmetic inputs, at most two passive variables remain. For essential dimension at most seventeen this gives the bound directly.

The branch with at least eighteen essential variables also uses [Integral fibres of cubic quadric pencils](drafts/Integral-Fibres-of-Cubic-Quadric-Pencils.pdf) and [Semidefinite slopes and linear factors of a cubic](drafts/Semidefinite-Slopes-and-Linear-Factors.pdf). Searching for short decompositions certifies their existence only. The paper explains the parallel searches needed for termination.

The ternary representation and approximation inputs, the coprime linear-block decision, and the applications of the pencil and circle-method results still require independent review. No eight-variable bound or completeness claim for every rank at least nine follows from this argument. There is no Lean verification.

## Checks

With Python 3 and SymPy, run the following from the repository root.

~~~sh
python3 checks/test_reductions.py
python3 drafts/check_cubic_lift.py
python3 drafts/check_quadric_pencils.py
python3 drafts/check_semidefinite_slopes.py
python3 drafts/check_semidefinite_pencils.py
python3 drafts/check_dimension_collapse.py
~~~

These check identities and finite examples. They cannot certify the global arithmetic inputs.
