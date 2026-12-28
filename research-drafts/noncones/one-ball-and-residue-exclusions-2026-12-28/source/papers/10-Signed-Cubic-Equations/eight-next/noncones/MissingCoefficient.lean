import Mathlib.Algebra.Order.Ring.Int
import Mathlib.Data.ZMod.Basic
import Mathlib.Tactic.Ring

/-!
# The missing coefficient of a restricted cubic norm

Jason Gray and Nick Etz, with OpenAI Codex assistance.

The identities use neither factorials nor characteristic assumptions.
-/

namespace MissingCoefficient

section Norm

variable {K : Type*} [Field K]

abbrev Form₂ (K : Type*) := K × K

def eval (a : Form₂ K) (x y : K) : K := a.1*x+a.2*y

def wedge (a b : Form₂ K) : K := a.1*b.2-a.2*b.1

def cofactors (a b c : Form₂ K) (u v w x y : K) : K :=
  u*eval b x y*eval c x y + v*eval a x y*eval c x y +
    w*eval a x y*eval b x y

theorem eval_kernel (a b : Form₂ K) : eval b (-a.2) a.1 = wedge a b := by
  unfold eval wedge
  ring

theorem wedge_self (a : Form₂ K) : wedge a a = 0 := by
  unfold wedge
  ring

theorem wedge_reverse (a b : Form₂ K) : wedge b a = -wedge a b := by
  unfold wedge
  ring

/-- The three products of two distinct factors are independent even as
functions on the plane, in every characteristic. -/
theorem binary_products_independent (a b c : Form₂ K)
    (hab : wedge a b ≠ 0) (hac : wedge a c ≠ 0) (hbc : wedge b c ≠ 0)
    (u v w : K) (h : ∀ x y, cofactors a b c u v w x y = 0) :
    u = 0 ∧ v = 0 ∧ w = 0 := by
  have hba : wedge b a ≠ 0 := by rw [wedge_reverse]; exact neg_ne_zero.mpr hab
  have hca : wedge c a ≠ 0 := by rw [wedge_reverse]; exact neg_ne_zero.mpr hac
  have hcb : wedge c b ≠ 0 := by rw [wedge_reverse]; exact neg_ne_zero.mpr hbc
  have hu := h (-a.2) a.1
  have hv := h (-b.2) b.1
  have hw := h (-c.2) c.1
  simp only [cofactors, eval_kernel, wedge_self, mul_zero, zero_mul, add_zero, zero_add] at hu hv hw
  exact ⟨(mul_eq_zero.mp ((mul_eq_zero.mp hu).resolve_right hac)).resolve_right hab,
         (mul_eq_zero.mp ((mul_eq_zero.mp hv).resolve_right hbc)).resolve_right hba,
         (mul_eq_zero.mp ((mul_eq_zero.mp hw).resolve_right hcb)).resolve_right hca⟩

abbrev Coeff₂ (K : Type*) := K × K × K

def productCoeff (a b : Form₂ K) : Coeff₂ K :=
  (a.1*b.1, a.1*b.2+a.2*b.1, a.2*b.2)

def detColumns (a b c : Coeff₂ K) : K :=
  a.1*(b.2.1*c.2.2-c.2.1*b.2.2) -
  b.1*(a.2.1*c.2.2-c.2.1*a.2.2) +
  c.1*(a.2.1*b.2.2-b.2.1*a.2.2)

theorem product_determinant (a b c : Form₂ K) :
    detColumns (productCoeff b c) (productCoeff a c) (productCoeff a b) =
      -(wedge a b*wedge a c*wedge b c) := by
  unfold detColumns productCoeff wedge
  dsimp
  ring

def combination (a b c : Coeff₂ K) (u v w : K) : Coeff₂ K :=
  (a.1*u+b.1*v+c.1*w,
   a.2.1*u+b.2.1*v+c.2.1*w,
   a.2.2*u+b.2.2*v+c.2.2*w)

/-- Cramer's rule in coefficient coordinates, with no characteristic
restriction. -/
theorem span_of_nonzero_determinant (a b c q : Coeff₂ K)
    (nonzero : detColumns a b c ≠ 0) :
    ∃ u v w, combination a b c u v w = q := by
  let delta := detColumns a b c
  have inv : delta * delta⁻¹ = 1 := mul_inv_cancel₀ nonzero
  have cramer : combination a b c (detColumns q b c*delta⁻¹)
      (detColumns a q c*delta⁻¹) (detColumns a b q*delta⁻¹) =
      (q.1*(delta*delta⁻¹), q.2.1*(delta*delta⁻¹), q.2.2*(delta*delta⁻¹)) := by
    apply Prod.ext
    · simp only [combination, delta, detColumns]
      ring
    · apply Prod.ext
      · simp only [combination, delta, detColumns]
        ring
      · simp only [combination, delta, detColumns]
        ring
  rw [inv] at cramer
  exact ⟨_, _, _, by simpa only [mul_one] using cramer⟩

/-- Every binary quadratic has such a representation. Together with
independence this gives the isomorphism in (3). -/
theorem binary_products_span (a b c : Form₂ K) (q : Coeff₂ K)
    (hab : wedge a b ≠ 0) (hac : wedge a c ≠ 0) (hbc : wedge b c ≠ 0) :
    ∃ u v w, combination (productCoeff b c) (productCoeff a c) (productCoeff a b) u v w = q :=
  span_of_nonzero_determinant _ _ _ q (by
    rw [product_determinant]
    exact neg_ne_zero.mpr (mul_ne_zero (mul_ne_zero hab hac) hbc))

/-- The degree-one coefficient of the translated product, with the other
coefficients displayed to make the polynomial identity explicit. -/
theorem translated_norm (A B C u v w s : K) :
    (A+s*u)*(B+s*v)*(C+s*w) =
      A*B*C + s*(u*B*C+A*v*C+A*B*w) +
      s^2*(A*v*w+u*B*w+u*v*C) + s^3*(u*v*w) := by
  ring

def polar (a b c : Form₂ K) (u v x y : K) : K :=
  cofactors a b c (eval a u v) (eval b u v) (eval c u v) x y

theorem two_forms_kernel (a b : Form₂ K) (hab : wedge a b ≠ 0)
    (x y : K) (ha : eval a x y = 0) (hb : eval b x y = 0) :
    x = 0 ∧ y = 0 := by
  have hx : wedge a b*x = b.2*eval a x y-a.2*eval b x y := by
    unfold eval wedge
    ring
  have hy : wedge a b*y = a.1*eval b x y-b.1*eval a x y := by
    unfold eval wedge
    ring
  simp only [ha, hb, mul_zero, sub_self] at hx hy
  exact ⟨(mul_eq_zero.mp hx).resolve_left hab, (mul_eq_zero.mp hy).resolve_left hab⟩

/-- Injectivity of the polars of the binary norm, including over fields
of characteristics two and three. -/
theorem binary_polar_injective (a b c : Form₂ K)
    (hab : wedge a b ≠ 0) (hac : wedge a c ≠ 0) (hbc : wedge b c ≠ 0)
    (u v u' v' : K)
    (same : ∀ x y, polar a b c u v x y = polar a b c u' v' x y) :
    u = u' ∧ v = v' := by
  have vanishes : ∀ x y, polar a b c (u-u') (v-v') x y = 0 := by
    intro x y
    calc
      _ = polar a b c u v x y - polar a b c u' v' x y := by
        unfold polar cofactors eval
        ring
      _ = 0 := sub_eq_zero.mpr (same x y)
  obtain ⟨ha, hb, _⟩ := binary_products_independent a b c hab hac hbc
    (eval a (u-u') (v-v')) (eval b (u-u') (v-v')) (eval c (u-u') (v-v')) vanishes
  obtain ⟨hu, hv⟩ := two_forms_kernel a b hab (u-u') (v-v') ha hb
  exact ⟨sub_eq_zero.mp hu, sub_eq_zero.mp hv⟩

/-- Given independent coordinate directions in the ambient norm, its
polars restricted to the plane remain injective. -/
theorem restricted_ternary_polar_injective {V : Type*}
    (coordinate : V → K × K × K) (injective : Function.Injective coordinate)
    (a b c : Form₂ K) (hab : wedge a b ≠ 0) (hac : wedge a c ≠ 0) (hbc : wedge b c ≠ 0)
    (v v' : V)
    (same : ∀ x y,
      cofactors a b c (coordinate v).1 (coordinate v).2.1 (coordinate v).2.2 x y =
      cofactors a b c (coordinate v').1 (coordinate v').2.1 (coordinate v').2.2 x y) :
    v = v' := by
  have vanishes : ∀ x y, cofactors a b c ((coordinate v).1-(coordinate v').1)
      ((coordinate v).2.1-(coordinate v').2.1)
      ((coordinate v).2.2-(coordinate v').2.2) x y = 0 := by
    intro x y
    calc
      _ = cofactors a b c (coordinate v).1 (coordinate v).2.1 (coordinate v).2.2 x y -
          cofactors a b c (coordinate v').1 (coordinate v').2.1 (coordinate v').2.2 x y := by
        unfold cofactors
        ring
      _ = 0 := sub_eq_zero.mpr (same x y)
  obtain ⟨ha, hb, hc⟩ := binary_products_independent a b c hab hac hbc _ _ _ vanishes
  exact injective (Prod.ext (sub_eq_zero.mp ha) (Prod.ext (sub_eq_zero.mp hb) (sub_eq_zero.mp hc)))

end Norm

/-- The maximum value order is the finite cap whenever the truncated order
formula holds and some point reaches the cap. -/
theorem maximum_value_order {V Γ : Type*} [LinearOrder Γ]
    (order value : V → Γ) (cap : Γ)
    (formula : ∀ x, value x = min (order x) cap)
    (reaches : ∃ x, cap ≤ order x) :
    (∀ x, value x ≤ cap) ∧ ∃ x, value x = cap := by
  refine ⟨fun x => ?_, ?_⟩
  · rw [formula]
    exact min_le_right _ _
  · obtain ⟨x, hx⟩ := reaches
    exact ⟨x, (formula x).trans (min_eq_right hx)⟩

/-- The forced normalization radius uses strict separation between the
cubic order and every possible lower order bound. -/
theorem forced_order_gap (m e a i : ℤ)
    (hi₀ : 0 ≤ i) (hi₂ : i ≤ 2) (ha : 0 ≤ a) (he : e < m-a) :
    3*e+a < (3-i)*m+i*e := by
  have hi : i = 0 ∨ i = 1 ∨ i = 2 := by omega
  rcases hi with rfl | rfl | rfl
  all_goals omega

/-- A primitive class has valuation zero. With additive valuation of the
scalar action, this fixes both the scalar valuation and the cap. Here
grade is the integral quantity 3β. -/
theorem primitive_scalar_and_cap (scalar direction grade : ℤ)
    (primitive : scalar + direction = 0) :
    scalar = -direction ∧ grade-3*scalar = 3*direction+grade := by
  omega

/-- Every lower coefficient still has order at least 3d after translating
by a vector of order d and scaling variables by an element of order d. -/
theorem normalized_coefficient_bound (m d i j : ℤ)
    (hi₀ : 0 ≤ i) (hi₂ : i ≤ 2) (hmd : d ≤ m) :
    3*d ≤ (3-i)*m+(i-j)*d+j*d := by
  have hi : i = 0 ∨ i = 1 ∨ i = 2 := by omega
  have expand : (3-i)*m+(i-j)*d+j*d = (3-i)*m+i*d := by ring
  rw [expand]
  rcases hi with rfl | rfl | rfl
  all_goals omega


end MissingCoefficient
