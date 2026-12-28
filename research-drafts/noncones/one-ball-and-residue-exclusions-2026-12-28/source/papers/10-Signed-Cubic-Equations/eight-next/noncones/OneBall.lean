import MissingCoefficient

/-!
# Uniqueness of the residual cubic completion

Jason Gray and Nick Etz, with OpenAI Codex assistance.
-/

namespace OneBall

open MissingCoefficient

section Split

variable {K : Type*} [Field K]

/-- A factorization over a common splitting field. The finite-field
anisotropic ternary classification supplies these factors. -/
structure SplitCubic (K : Type*) where
  a : Form₂ K
  b : Form₂ K
  c : Form₂ K
  u : K
  v : K
  w : K

def SplitCubic.binary (G : SplitCubic K) (x y : K) : K :=
  eval G.a x y * eval G.b x y * eval G.c x y

def SplitCubic.first (G : SplitCubic K) (x y : K) : K :=
  cofactors G.a G.b G.c G.u G.v G.w x y

def SplitCubic.second (G : SplitCubic K) (x y : K) : K :=
  eval G.a x y * G.v * G.w + G.u * eval G.b x y * G.w +
    G.u * G.v * eval G.c x y

def SplitCubic.third (G : SplitCubic K) : K := G.u * G.v * G.w

theorem SplitCubic.expand (G : SplitCubic K) (x y s : K) :
    (eval G.a x y + s * G.u) * (eval G.b x y + s * G.v) *
      (eval G.c x y + s * G.w) =
      G.binary x y + s * G.first x y + s ^ 2 * G.second x y + s ^ 3 * G.third := by
  unfold SplitCubic.binary SplitCubic.first SplitCubic.second SplitCubic.third cofactors
  ring

private def rootForm (r : K) : Form₂ K := (1, -r)

private def root (a : Form₂ K) : K := -(a.2 / a.1)

private def SplitCubic.normalized (G : SplitCubic K) : SplitCubic K :=
  ⟨rootForm (root G.a), rootForm (root G.b), rootForm (root G.c),
    G.u / G.a.1, G.v / G.b.1, G.w / G.c.1⟩

private def SplitCubic.leading (G : SplitCubic K) : K :=
  G.a.1 * G.b.1 * G.c.1

private theorem eval_rootForm (r x y : K) : eval (rootForm r) x y = x - r * y := by
  unfold eval rootForm
  dsimp
  ring

private theorem eval_normalize (a : Form₂ K) (ha : a.1 ≠ 0) (x y : K) :
    eval a x y = a.1 * eval (rootForm (root a)) x y := by
  rw [eval_rootForm]
  unfold eval root
  calc
    _ = a.1 * x + (a.1 * (a.2 / a.1)) * y := by rw [mul_div_cancel₀ _ ha]
    _ = _ := by ring

private theorem normalized_coefficients (G : SplitCubic K) (hx : G.leading ≠ 0) (x y : K) :
    G.binary x y = G.leading * G.normalized.binary x y ∧
    G.first x y = G.leading * G.normalized.first x y ∧
    G.second x y = G.leading * G.normalized.second x y ∧
    G.third = G.leading * G.normalized.third := by
  unfold SplitCubic.leading at hx
  have hab := (mul_ne_zero_iff.mp hx).1
  have ha := (mul_ne_zero_iff.mp hab).1
  have hb := (mul_ne_zero_iff.mp hab).2
  have hc := (mul_ne_zero_iff.mp hx).2
  have hu : G.u = G.a.1 * (G.u / G.a.1) := (mul_div_cancel₀ _ ha).symm
  have hv : G.v = G.b.1 * (G.v / G.b.1) := (mul_div_cancel₀ _ hb).symm
  have hw : G.w = G.c.1 * (G.w / G.c.1) := (mul_div_cancel₀ _ hc).symm
  simp only [SplitCubic.binary, SplitCubic.first, SplitCubic.second, SplitCubic.third,
    SplitCubic.leading, cofactors, SplitCubic.normalized]
  refine ⟨?_, ?_, ?_, ?_⟩
  · conv_lhs => rw [eval_normalize G.a ha, eval_normalize G.b hb, eval_normalize G.c hc]
    ring
  · conv_lhs => rw [eval_normalize G.a ha, eval_normalize G.b hb, eval_normalize G.c hc, hu, hv, hw]
    ring
  · conv_lhs => rw [eval_normalize G.a ha, eval_normalize G.b hb, eval_normalize G.c hc, hu, hv, hw]
    ring
  · conv_lhs => rw [hu, hv, hw]
    ring

private theorem distinct_roots {a b : Form₂ K} (ha : a.1 ≠ 0) (hb : b.1 ≠ 0)
    (independent : wedge a b ≠ 0) : root a ≠ root b := by
  intro same
  apply independent
  have same_div : a.2 / a.1 = b.2 / b.1 := neg_injective same
  have cross := (div_eq_div_iff ha hb).mp same_div
  exact sub_eq_zero.mpr (by simpa only [mul_comm b.2 a.1] using cross.symm)

private theorem distinct_rootForms {a b : K} (different : a ≠ b) :
    wedge (rootForm a) (rootForm b) ≠ 0 := by
  have determinant : wedge (rootForm a) (rootForm b) = a - b := by
    unfold wedge rootForm
    dsimp
    ring
  rw [determinant]
  exact sub_ne_zero.mpr different

/-- Comparing the binary restrictions recovers the unordered roots. -/
private theorem match_roots (a b c d e f : K)
    (hab : a ≠ b) (hac : a ≠ c) (hbc : b ≠ c)
    (same : ∀ t, (t - a) * (t - b) * (t - c) = (t - d) * (t - e) * (t - f)) :
    (d = a ∧ e = b ∧ f = c) ∨ (d = a ∧ e = c ∧ f = b) ∨
    (d = b ∧ e = a ∧ f = c) ∨ (d = b ∧ e = c ∧ f = a) ∨
    (d = c ∧ e = a ∧ f = b) ∨ (d = c ∧ e = b ∧ f = a) := by
  have at_a := (same a).symm
  have at_b := (same b).symm
  have at_c := (same c).symm
  simp only [sub_self, zero_mul, mul_zero, mul_eq_zero, sub_eq_zero] at at_a at_b at_c
  grind only

private def monicCubic (a b c u v w : K) : SplitCubic K :=
  ⟨rootForm a, rootForm b, rootForm c, u, v, w⟩

private theorem ordered_directions (a b c u v w u' v' w' : K)
    (hab : a ≠ b) (hac : a ≠ c) (hbc : b ≠ c)
    (same : ∀ x y, (monicCubic a b c u v w).first x y =
      (monicCubic a b c u' v' w').first x y) :
    u = u' ∧ v = v' ∧ w = w' := by
  have vanishes : ∀ x y, cofactors (rootForm a) (rootForm b) (rootForm c)
      (u - u') (v - v') (w - w') x y = 0 := by
    intro x y
    calc
      _ = (monicCubic a b c u v w).first x y -
          (monicCubic a b c u' v' w').first x y := by
        unfold monicCubic SplitCubic.first cofactors
        dsimp
        ring
      _ = 0 := sub_eq_zero.mpr (same x y)
  obtain ⟨hu, hv, hw⟩ := binary_products_independent (rootForm a) (rootForm b) (rootForm c)
    (distinct_rootForms hab) (distinct_rootForms hac) (distinct_rootForms hbc) _ _ _ vanishes
  exact ⟨sub_eq_zero.mp hu, sub_eq_zero.mp hv, sub_eq_zero.mp hw⟩

private theorem monic_completion_unique (a b c d e f u v w u' v' w' : K)
    (hab : a ≠ b) (hac : a ≠ c) (hbc : b ≠ c)
    (same_binary : ∀ x y, (monicCubic a b c u v w).binary x y =
      (monicCubic d e f u' v' w').binary x y)
    (same_first : ∀ x y, (monicCubic a b c u v w).first x y =
      (monicCubic d e f u' v' w').first x y) :
    (∀ x y, (monicCubic a b c u v w).second x y =
      (monicCubic d e f u' v' w').second x y) ∧
    (monicCubic a b c u v w).third = (monicCubic d e f u' v' w').third := by
  have same_roots : ∀ t, (t - a) * (t - b) * (t - c) = (t - d) * (t - e) * (t - f) := by
    intro t
    simpa only [monicCubic, SplitCubic.binary, eval_rootForm, mul_one]
      using same_binary t 1
  have aligned : ∀ U V W,
      (∀ x y, (monicCubic d e f u' v' w').first x y =
        (monicCubic a b c U V W).first x y) →
      (∀ x y, (monicCubic d e f u' v' w').second x y =
        (monicCubic a b c U V W).second x y) →
      (monicCubic d e f u' v' w').third = (monicCubic a b c U V W).third →
      (∀ x y, (monicCubic a b c u v w).second x y =
        (monicCubic d e f u' v' w').second x y) ∧
      (monicCubic a b c u v w).third = (monicCubic d e f u' v' w').third := by
    intro U V W hfirst hsecond hthird
    obtain ⟨rfl, rfl, rfl⟩ := ordered_directions a b c u v w U V W hab hac hbc
      (fun x y => (same_first x y).trans (hfirst x y))
    exact ⟨fun x y => (hsecond x y).symm, hthird.symm⟩
  rcases match_roots a b c d e f hab hac hbc same_roots with
    ⟨rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl⟩ |
    ⟨rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl⟩
  · apply aligned u' v' w' <;> intros <;> rfl
  · apply aligned u' w' v'
    all_goals simp only [monicCubic, SplitCubic.first, SplitCubic.second, SplitCubic.third, cofactors]
    all_goals intros; ring
  · apply aligned v' u' w'
    all_goals simp only [monicCubic, SplitCubic.first, SplitCubic.second, SplitCubic.third, cofactors]
    all_goals intros; ring
  · apply aligned w' u' v'
    all_goals simp only [monicCubic, SplitCubic.first, SplitCubic.second, SplitCubic.third, cofactors]
    all_goals intros; ring
  · apply aligned v' w' u'
    all_goals simp only [monicCubic, SplitCubic.first, SplitCubic.second, SplitCubic.third, cofactors]
    all_goals intros; ring
  · apply aligned w' v' u'
    all_goals simp only [monicCubic, SplitCubic.first, SplitCubic.second, SplitCubic.third, cofactors]
    all_goals intros; ring

/-- The last two coefficients of a split ternary cubic are determined by
its fixed binary restriction and the derivative in the third direction.
An anisotropic binary restriction is nonzero at `(1, 0)`. The calculation
takes place over the splitting field and applies in every characteristic. -/
theorem split_completion_unique (G H : SplitCubic K)
    (nonzero : G.binary 1 0 ≠ 0)
    (hab : wedge G.a G.b ≠ 0) (hac : wedge G.a G.c ≠ 0) (hbc : wedge G.b G.c ≠ 0)
    (same_binary : ∀ x y, G.binary x y = H.binary x y)
    (same_first : ∀ x y, G.first x y = H.first x y) :
    (∀ x y, G.second x y = H.second x y) ∧ G.third = H.third := by
  have leading_eq (F : SplitCubic K) : F.binary 1 0 = F.leading := by
    simp [SplitCubic.binary, SplitCubic.leading, eval]
  have leading_nonzero : G.leading ≠ 0 := by rwa [leading_eq] at nonzero
  have same_leading : G.leading = H.leading := by
    simpa only [leading_eq] using same_binary 1 0
  have leading_nonzero' : H.leading ≠ 0 := same_leading ▸ leading_nonzero
  have hprod : G.a.1 * G.b.1 * G.c.1 ≠ 0 := leading_nonzero
  have ha := (mul_ne_zero_iff.mp (mul_ne_zero_iff.mp hprod).1).1
  have hb := (mul_ne_zero_iff.mp (mul_ne_zero_iff.mp hprod).1).2
  have hc := (mul_ne_zero_iff.mp hprod).2
  have monic_binary : ∀ x y, G.normalized.binary x y = H.normalized.binary x y := by
    intro x y
    apply mul_left_cancel₀ leading_nonzero
    rw [← (normalized_coefficients G leading_nonzero x y).1,
      same_leading, ← (normalized_coefficients H leading_nonzero' x y).1]
    exact same_binary x y
  have monic_first : ∀ x y, G.normalized.first x y = H.normalized.first x y := by
    intro x y
    apply mul_left_cancel₀ leading_nonzero
    rw [← (normalized_coefficients G leading_nonzero x y).2.1,
      same_leading, ← (normalized_coefficients H leading_nonzero' x y).2.1]
    exact same_first x y
  obtain ⟨second_eq, third_eq⟩ := monic_completion_unique (root G.a) (root G.b) (root G.c)
    (root H.a) (root H.b) (root H.c) (G.u / G.a.1) (G.v / G.b.1) (G.w / G.c.1)
    (H.u / H.a.1) (H.v / H.b.1) (H.w / H.c.1)
    (distinct_roots ha hb hab) (distinct_roots ha hc hac) (distinct_roots hb hc hbc)
    monic_binary monic_first
  have second_eq' : ∀ x y, G.normalized.second x y = H.normalized.second x y := second_eq
  have third_eq' : G.normalized.third = H.normalized.third := third_eq
  constructor
  · intro x y
    rw [(normalized_coefficients G leading_nonzero x y).2.2.1, same_leading, second_eq',
      ← (normalized_coefficients H leading_nonzero' x y).2.2.1]
  · rw [(normalized_coefficients G leading_nonzero 0 0).2.2.2, same_leading, third_eq',
      ← (normalized_coefficients H leading_nonzero' 0 0).2.2.2]

end Split

/-- If the two homogeneous cubics differ by the affine perturbation
`t² L(x) + c t³`, these are the difference coefficients after substitution
`(x, t) = (x + s • z, a * s)`. -/
theorem affine_shear {R V : Type*} [CommRing R] [Add V] [SMul R V]
    (L : V → R) (additive : ∀ x z, L (x + z) = L x + L z)
    (homogeneous : ∀ s z, L (s • z) = s * L z) (c a s : R) (x z : V) :
    (a * s) ^ 2 * L (x + s • z) + c * (a * s) ^ 3 =
      s ^ 2 * (a ^ 2 * L x) + s ^ 3 * (a ^ 2 * L z + a ^ 3 * c) := by
  rw [additive, homogeneous]
  ring

end OneBall
