import R106.F5Kit

/-!
# F6 glue: class (b) at `δ = 1/13` (follow-up, 2026-12-02)

The F5 glue (`F5Glue`, `F5Sym`) at the threshold `14/13` instead of `819/704`.

* `Nec13`: the integer necessary conditions of F5 §2 at `δ = 1/13` (`γ = 1/12`):
  (N1) `σ₁ ≤ 12·σ₂`; (N2−) `2·A ≤ 13·g·T·σ₁·V_i` for each `i`; (N2+) `15·g·T·σ₁·V_i ≤ 26·A` for
  some `i`.
* `IneqN`: the strict closed-form A″ inequality at `14/13`, with denominators cleared (an exact
  integer statement). `F5IneqS_of_ineqN : IneqN → F5IneqS (14/13)`.
* `Bad13 := Nec13 ∧ ¬ IneqN`. `bad13_of_not_F5IneqS : ¬ F5IneqS (14/13) → Bad13`.
* `Bad13` is invariant under permutations of the three members.
* `RForms13`, `rforms13`: per-member real forms of `Nec13` (as `RForms`, `rforms`).
-/

namespace R106.F6Glue
open R106.ClosedF2 R106.Unique R106.F5Glue R106.F5Sym

/-- Real-number core at `14/13`. -/
lemma nec13_real (D L σ1 σ2 : ℝ) (hD : 0 < D) (hL : 0 < L) (h2 : 0 < σ2) (h21 : σ2 ≤ σ1)
    (h : ¬ (D / L + σ1 * σ2 / (σ1 + σ2) < 14 / 13 * max (D / L) σ1)) :
    σ1 ≤ 12 * σ2 ∧ 2 * D ≤ 13 * σ1 * L ∧ 15 * σ1 * L ≤ 26 * D := by
  push Not at h
  have h1 : 0 < σ1 := lt_of_lt_of_le h2 h21
  have hs : 0 < σ1 + σ2 := by linarith
  set X := D / L with hX
  set m := σ1 * σ2 / (σ1 + σ2) with hm
  have hXL : X * L = D := by rw [hX]; field_simp
  have hmeq : m * (σ1 + σ2) = σ1 * σ2 := by rw [hm]; field_simp
  have hm_le : m ≤ σ1 / 2 := by
    by_contra hc; push Not at hc
    nlinarith
  have hN1 : σ1 / 13 ≤ m → σ1 ≤ 12 * σ2 := by
    intro hk
    nlinarith
  have hX0 : 0 < X := div_pos hD hL
  rcases le_or_gt σ1 X with hc | hc
  · rw [max_eq_left hc] at h
    have hk : X / 13 ≤ m := by linarith
    refine ⟨hN1 (by linarith), ?_, ?_⟩
    · have : X ≤ 13 / 2 * σ1 := by linarith
      nlinarith
    · nlinarith
  · rw [max_eq_right hc.le] at h
    refine ⟨hN1 (by linarith), ?_, ?_⟩
    · nlinarith
    · have : 15 / 26 * σ1 ≤ X := by linarith
      nlinarith

/-- The integer necessary conditions at `δ = 1/13`. -/
def Nec13 (p q s α β γ : ℕ) : Prop :=
  let σ1 := max3 (vaF p q s α β γ) (vbF p q s α β γ) (vcF p q s α β γ)
  let σ2 := med3N (vaF p q s α β γ) (vbF p q s α β γ) (vcF p q s α β γ)
  let G := gF p q s α β γ * TF p q s α β γ * σ1
  σ1 ≤ 12 * σ2 ∧
  2 * AAA p q s α β γ ≤ 13 * G * V1 p q s α β γ ∧
  2 * AAA p q s α β γ ≤ 13 * G * V2 p q s α β γ ∧
  2 * AAA p q s α β γ ≤ 13 * G * V3 p q s α β γ ∧
  (15 * G * V1 p q s α β γ ≤ 26 * AAA p q s α β γ ∨
   15 * G * V2 p q s α β γ ≤ 26 * AAA p q s α β γ ∨
   15 * G * V3 p q s α β γ ≤ 26 * AAA p q s α β γ)

/-- The strict closed-form inequality at `14/13`, denominators cleared:
`13·(A·(σ₁+σ₂) + σ₁σ₂·L·gT) < 14·max(A, σ₁·L·gT)·(σ₁+σ₂)`. -/
def IneqN (p q s α β γ : ℕ) : Prop :=
  13 * (AAA p q s α β γ *
      (max3 (vaF p q s α β γ) (vbF p q s α β γ) (vcF p q s α β γ) +
        med3N (vaF p q s α β γ) (vbF p q s α β γ) (vcF p q s α β γ)) +
    max3 (vaF p q s α β γ) (vbF p q s α β γ) (vcF p q s α β γ) *
      med3N (vaF p q s α β γ) (vbF p q s α β γ) (vcF p q s α β γ) *
      min (min (V1 p q s α β γ) (V2 p q s α β γ)) (V3 p q s α β γ) *
      (gF p q s α β γ * TF p q s α β γ)) <
  14 * max (AAA p q s α β γ)
      (max3 (vaF p q s α β γ) (vbF p q s α β γ) (vcF p q s α β γ) *
        min (min (V1 p q s α β γ) (V2 p q s α β γ)) (V3 p q s α β γ) *
        (gF p q s α β γ * TF p q s α β γ)) *
    (max3 (vaF p q s α β γ) (vbF p q s α β γ) (vcF p q s α β γ) +
      med3N (vaF p q s α β γ) (vbF p q s α β γ) (vcF p q s α β γ))

/-- The failure set: `Nec13` holds and the exact inequality fails. -/
def Bad13 (p q s α β γ : ℕ) : Prop := Nec13 p q s α β γ ∧ ¬ IneqN p q s α β γ

section glue
variable {p q s α β γ : ℕ}

/-- Shared real forms of the closed-form quantities. -/
lemma cf_forms (hp : 0 < p) (hq : 0 < q) (hs : 0 < s) (hα : 1 ≤ α) (hβ : 1 ≤ β) (hγ : 1 ≤ γ) :
    sig1CF p q s α β γ = ((max3 (vaF p q s α β γ) (vbF p q s α β γ) (vcF p q s α β γ) : ℕ) : ℝ) ∧
    sig2CF p q s α β γ = ((med3N (vaF p q s α β γ) (vbF p q s α β γ) (vcF p q s α β γ) : ℕ) : ℝ) ∧
    L1CF p q s α β γ =
      ((min (min (V1 p q s α β γ) (V2 p q s α β γ)) (V3 p q s α β γ) : ℕ) : ℝ) ∧
    DeltaCF p q s α β γ =
      ((AAA p q s α β γ : ℕ) : ℝ) / ((gF p q s α β γ : ℝ) * (TF p q s α β γ : ℝ)) ∧
    0 < vaF p q s α β γ ∧ 0 < vbF p q s α β γ ∧ 0 < vcF p q s α β γ ∧
    0 < gF p q s α β γ ∧ 0 < TF p q s α β γ ∧ 0 < AAA p q s α β γ ∧
    0 < min (min (V1 p q s α β γ) (V2 p q s α β γ)) (V3 p q s α β γ) := by
  have hT0 := TF_pos p q s α β γ hα hβ hγ
  have hva : 0 < vaF p q s α β γ := F5Glue.v_pos hα hp hT0 (dvdTa p q s α β γ)
  have hvb : 0 < vbF p q s α β γ := F5Glue.v_pos hβ hq hT0 (dvdTb p q s α β γ)
  have hvc : 0 < vcF p q s α β γ := F5Glue.v_pos hγ hs hT0 (dvdTc p q s α β γ)
  have hg0 := gF_pos p q s α β γ hp hα
  have hAa : 0 < α * p ^ (α - 1) := Nat.mul_pos (by omega) (pow_pos hp _)
  have hAb : 0 < β * q ^ (β - 1) := Nat.mul_pos (by omega) (pow_pos hq _)
  have hAc : 0 < γ * s ^ (γ - 1) := Nat.mul_pos (by omega) (pow_pos hs _)
  have hV1 : 0 < V1 p q s α β γ := by
    unfold V1; exact Nat.add_pos_left (Nat.mul_pos (pow_pos hq _) hAa) _
  have hV2 : 0 < V2 p q s α β γ := by
    unfold V2; exact Nat.add_pos_left (Nat.mul_pos (pow_pos hs _) hAb) _
  have hV3 : 0 < V3 p q s α β γ := by
    unfold V3; exact Nat.add_pos_left (Nat.mul_pos (pow_pos hs _) hAa) _
  refine ⟨by simp [sig1CF, max3], by simp [sig2CF, med3, med3N], ?_, by simp [DeltaCF, AAA],
    hva, hvb, hvc, hg0, hT0, by unfold AAA; positivity, by omega⟩
  simp only [L1CF, L1F, V1, V2, V3]; push_cast; ring_nf

/-- The exact integer inequality gives the strict closed-form inequality at `14/13`. -/
theorem F5IneqS_of_ineqN (hp : 0 < p) (hq : 0 < q) (hs : 0 < s) (hα : 1 ≤ α) (hβ : 1 ≤ β)
    (hγ : 1 ≤ γ) (h : IneqN p q s α β γ) : F5IneqS (14 / 13) p q s α β γ := by
  obtain ⟨e1, e2, e3, e4, -, -, -, hg, hT, hA, hL⟩ := cf_forms hp hq hs hα hβ hγ
  have hs2 : 0 < med3N (vaF p q s α β γ) (vbF p q s α β γ) (vcF p q s α β γ) := by
    obtain ⟨-, -, -, -, h1, h2, h3, -⟩ := cf_forms hp hq hs hα hβ hγ
    exact med3N_pos h1 h2 h3
  have h21 := med3_le_max3 (vaF p q s α β γ) (vbF p q s α β γ) (vcF p q s α β γ)
  unfold F5IneqS
  rw [e1, e2, e3, e4]
  unfold IneqN at h
  set A := AAA p q s α β γ
  set s1 := max3 (vaF p q s α β γ) (vbF p q s α β γ) (vcF p q s α β γ)
  set s2 := med3N (vaF p q s α β γ) (vbF p q s α β γ) (vcF p q s α β γ)
  set L := min (min (V1 p q s α β γ) (V2 p q s α β γ)) (V3 p q s α β γ)
  set g := gF p q s α β γ
  set T := TF p q s α β γ
  have hR : ((13 * (A * (s1 + s2) + s1 * s2 * L * (g * T)) : ℕ) : ℝ) <
      ((14 * max A (s1 * L * (g * T)) * (s1 + s2) : ℕ) : ℝ) := by exact_mod_cast h
  push_cast at hR
  have hdR : (0 : ℝ) < (g : ℝ) * (T : ℝ) := by positivity
  have hLR : (0 : ℝ) < (L : ℝ) := by exact_mod_cast hL
  have hs1R : (0 : ℝ) < (s1 : ℝ) := by
    have : (0 : ℝ) < (s2 : ℝ) := by exact_mod_cast hs2
    have : (s2 : ℝ) ≤ (s1 : ℝ) := by exact_mod_cast h21
    linarith
  have hs2R : (0 : ℝ) < (s2 : ℝ) := by exact_mod_cast hs2
  set c := (g : ℝ) * (T : ℝ) * (L : ℝ) with hc
  have hc0 : 0 < c := by positivity
  set X := (A : ℝ) / ((g : ℝ) * (T : ℝ)) / (L : ℝ) with hX
  have hXc : X * c = (A : ℝ) := by rw [hX, hc]; field_simp
  set m := (s1 : ℝ) * s2 / (s1 + s2) with hm
  have hmeq : m * ((s1 : ℝ) + s2) = s1 * s2 := by rw [hm]; field_simp
  have hmax : max X (s1 : ℝ) * c = max (A : ℝ) (s1 * L * (g * T)) := by
    rw [max_mul_of_nonneg _ _ hc0.le, hXc]
    congr 1; rw [hc]; ring
  have key : (X + m) * (13 * ((s1 : ℝ) + s2) * c) <
      (14 / 13 * max X (s1 : ℝ)) * (13 * ((s1 : ℝ) + s2) * c) := by
    have l1 : (X + m) * (13 * ((s1 : ℝ) + s2) * c)
        = 13 * ((X * c) * (s1 + s2) + (m * (s1 + s2)) * c) := by ring
    have l2 : (14 / 13 * max X (s1 : ℝ)) * (13 * ((s1 : ℝ) + s2) * c)
        = 14 * (max X (s1 : ℝ) * c) * (s1 + s2) := by ring
    rw [l1, l2, hXc, hmeq, hmax, hc]
    nlinarith
  exact lt_of_mul_lt_mul_right key (by positivity)

/-- Failure of the strict inequality at `14/13` gives `Bad13`. -/
theorem bad13_of_not_F5IneqS (hp : 0 < p) (hq : 0 < q) (hs : 0 < s) (hα : 1 ≤ α) (hβ : 1 ≤ β)
    (hγ : 1 ≤ γ) (h : ¬ F5IneqS (14 / 13) p q s α β γ) : Bad13 p q s α β γ := by
  refine ⟨?_, fun hI => h (F5IneqS_of_ineqN hp hq hs hα hβ hγ hI)⟩
  obtain ⟨hsig1, hsig2, hL1, hD, hva, hvb, hvc, hg0, hT0, hAAA, hL0⟩ :=
    cf_forms hp hq hs hα hβ hγ
  set va := vaF p q s α β γ
  set vb := vbF p q s α β γ
  set vc := vcF p q s α β γ
  set T := TF p q s α β γ
  set g := gF p q s α β γ
  have hσ2 : 0 < med3N va vb vc := med3N_pos hva hvb hvc
  have hσ21 := med3_le_max3 va vb vc
  set L := min (min (V1 p q s α β γ) (V2 p q s α β γ)) (V3 p q s α β γ) with hLdef
  have hgT : (0 : ℝ) < (g : ℝ) * (T : ℝ) := by positivity
  unfold F5IneqS at h
  rw [hsig1, hsig2, hL1, hD] at h
  obtain ⟨n1, n2, n3⟩ := nec13_real _ _ _ _ (div_pos (by exact_mod_cast hAAA) hgT)
    (by exact_mod_cast hL0) (by exact_mod_cast hσ2) (by exact_mod_cast hσ21) h
  set σ1 := max3 va vb vc
  have e2 : 2 * AAA p q s α β γ ≤ 13 * (g * T * σ1) * L := by
    have : (2 : ℝ) * (AAA p q s α β γ : ℝ) ≤ 13 * σ1 * L * ((g : ℝ) * T) := by
      rw [div_eq_mul_inv] at n2
      have := mul_le_mul_of_nonneg_right n2 hgT.le
      rw [show (2 : ℝ) * ((AAA p q s α β γ : ℝ) * ((g : ℝ) * T)⁻¹) * ((g : ℝ) * T)
        = 2 * (AAA p q s α β γ : ℝ) by field_simp] at this
      exact this
    have h' : ((2 * AAA p q s α β γ : ℕ) : ℝ) ≤ ((13 * (g * T * σ1) * L : ℕ) : ℝ) := by
      push_cast; nlinarith
    exact_mod_cast h'
  have e3 : 15 * (g * T * σ1) * L ≤ 26 * AAA p q s α β γ := by
    have : 15 * σ1 * L * ((g : ℝ) * T) ≤ (26 : ℝ) * (AAA p q s α β γ : ℝ) := by
      rw [div_eq_mul_inv] at n3
      have := mul_le_mul_of_nonneg_right n3 hgT.le
      rw [show (26 : ℝ) * ((AAA p q s α β γ : ℝ) * ((g : ℝ) * T)⁻¹) * ((g : ℝ) * T)
        = 26 * (AAA p q s α β γ : ℝ) by field_simp] at this
      exact this
    have h' : ((15 * (g * T * σ1) * L : ℕ) : ℝ) ≤ ((26 * AAA p q s α β γ : ℕ) : ℝ) := by
      push_cast; nlinarith
    exact_mod_cast h'
  have hL1le : L ≤ V1 p q s α β γ := by rw [hLdef]; omega
  have hL2le : L ≤ V2 p q s α β γ := by rw [hLdef]; omega
  have hL3le : L ≤ V3 p q s α β γ := by rw [hLdef]; omega
  refine ⟨by exact_mod_cast n1, le_trans e2 (Nat.mul_le_mul_left _ hL1le),
    le_trans e2 (Nat.mul_le_mul_left _ hL2le), le_trans e2 (Nat.mul_le_mul_left _ hL3le), ?_⟩
  rcases Nat.le_total (min (V1 p q s α β γ) (V2 p q s α β γ)) (V3 p q s α β γ) with hm | hm
  · rcases Nat.le_total (V1 p q s α β γ) (V2 p q s α β γ) with hm' | hm'
    · left; have : L = V1 p q s α β γ := by rw [hLdef]; omega
      rw [← this]; exact e3
    · right; left; have : L = V2 p q s α β γ := by rw [hLdef]; omega
      rw [← this]; exact e3
  · right; right; have : L = V3 p q s α β γ := by rw [hLdef]; omega
    rw [← this]; exact e3

end glue

/-! ## Symmetry -/

theorem nec13_swap12 {p q s α β γ : ℕ} (h : Nec13 p q s α β γ) : Nec13 q p s β α γ := by
  unfold Nec13 at h ⊢
  simp only [vaF, vbF, vcF, TF_swap12, gF_swap12] at h ⊢
  simp only [max3_12, med3_12] at h ⊢
  have e1 : V1 q p s β α γ = V1 p q s α β γ := by unfold V1; ring
  have e2 : V2 q p s β α γ = V3 p q s α β γ := rfl
  have e3 : V3 q p s β α γ = V2 p q s α β γ := rfl
  have e4 : AAA q p s β α γ = AAA p q s α β γ := by unfold AAA; ring
  rw [e1, e2, e3, e4]
  obtain ⟨h1, h2, h3, h4, h5⟩ := h
  refine ⟨h1, h2, h4, h3, ?_⟩
  rcases h5 with h | h | h
  · exact Or.inl h
  · exact Or.inr (Or.inr h)
  · exact Or.inr (Or.inl h)

theorem nec13_swap23 {p q s α β γ : ℕ} (h : Nec13 p q s α β γ) : Nec13 p s q α γ β := by
  unfold Nec13 at h ⊢
  simp only [vaF, vbF, vcF, TF_swap23, gF_swap23] at h ⊢
  simp only [max3_23, med3_23] at h ⊢
  have e1 : V1 p s q α γ β = V3 p q s α β γ := rfl
  have e2 : V2 p s q α γ β = V2 p q s α β γ := by unfold V2; ring
  have e3 : V3 p s q α γ β = V1 p q s α β γ := rfl
  have e4 : AAA p s q α γ β = AAA p q s α β γ := by unfold AAA; ring
  rw [e1, e2, e3, e4]
  obtain ⟨h1, h2, h3, h4, h5⟩ := h
  refine ⟨h1, h4, h3, h2, ?_⟩
  rcases h5 with h | h | h
  · exact Or.inr (Or.inr h)
  · exact Or.inr (Or.inl h)
  · exact Or.inl h

theorem ineqN_swap12 {p q s α β γ : ℕ} (h : IneqN p q s α β γ) : IneqN q p s β α γ := by
  unfold IneqN at h ⊢
  simp only [vaF, vbF, vcF, TF_swap12, gF_swap12] at h ⊢
  simp only [max3_12, med3_12] at h ⊢
  have e1 : V1 q p s β α γ = V1 p q s α β γ := by unfold V1; ring
  have e2 : V2 q p s β α γ = V3 p q s α β γ := rfl
  have e3 : V3 q p s β α γ = V2 p q s α β γ := rfl
  have e4 : AAA q p s β α γ = AAA p q s α β γ := by unfold AAA; ring
  have e5 : min (min (V1 p q s α β γ) (V3 p q s α β γ)) (V2 p q s α β γ)
      = min (min (V1 p q s α β γ) (V2 p q s α β γ)) (V3 p q s α β γ) := by omega
  rw [e1, e2, e3, e4, e5]
  exact h

theorem ineqN_swap23 {p q s α β γ : ℕ} (h : IneqN p q s α β γ) : IneqN p s q α γ β := by
  unfold IneqN at h ⊢
  simp only [vaF, vbF, vcF, TF_swap23, gF_swap23] at h ⊢
  simp only [max3_23, med3_23] at h ⊢
  have e1 : V1 p s q α γ β = V3 p q s α β γ := rfl
  have e2 : V2 p s q α γ β = V2 p q s α β γ := by unfold V2; ring
  have e3 : V3 p s q α γ β = V1 p q s α β γ := rfl
  have e4 : AAA p s q α γ β = AAA p q s α β γ := by unfold AAA; ring
  have e5 : min (min (V3 p q s α β γ) (V2 p q s α β γ)) (V1 p q s α β γ)
      = min (min (V1 p q s α β γ) (V2 p q s α β γ)) (V3 p q s α β γ) := by omega
  rw [e1, e2, e3, e4, e5]
  exact h

theorem bad13_swap12 {p q s α β γ : ℕ} (h : Bad13 p q s α β γ) : Bad13 q p s β α γ :=
  ⟨nec13_swap12 h.1, fun hI => h.2 (by simpa using ineqN_swap12 hI)⟩

theorem bad13_swap23 {p q s α β γ : ℕ} (h : Bad13 p q s α β γ) : Bad13 p s q α γ β :=
  ⟨nec13_swap23 h.1, fun hI => h.2 (by simpa using ineqN_swap23 hI)⟩

/-! ## Per-member real forms -/

section forms
variable {p q s α β γ : ℕ}

theorem nec13_N1 (hα : 1 ≤ α) (hβ : 1 ≤ β) (hγ : 1 ≤ γ) (h : Nec13 p q s α β γ) :
    Rmax p q s α β γ ≤ 12 * Rmed p q s α β γ := by
  have h1 := h.1
  have hT := TF_pos p q s α β γ hα hβ hγ
  have h1' : ((max3 (vaF p q s α β γ) (vbF p q s α β γ) (vcF p q s α β γ) : ℕ) : ℝ) ≤
      ((12 * med3N (vaF p q s α β γ) (vbF p q s α β γ) (vcF p q s α β γ) : ℕ) : ℝ) := by
    exact_mod_cast h1
  push_cast at h1'
  rw [sig1_cast hα hβ hγ, sig2_cast hα hβ hγ] at h1'
  have hT' : (0 : ℝ) < TF p q s α β γ := by exact_mod_cast hT
  nlinarith

theorem nec13_N2_s (hp : 0 < p) (hq : 0 < q) (hα : 1 ≤ α) (hβ : 1 ≤ β) (hγ : 1 ≤ γ)
    (h : Nec13 p q s α β γ) :
    2 * (Am s γ : ℝ) ≤ 13 * (Kc p q s α β γ : ℝ) * Rmax p q s α β γ * (Rr p α + Rr q β) := by
  have h2 := h.2.1
  have h2' : ((2 * AAA p q s α β γ : ℕ) : ℝ) ≤ ((13 * (gF p q s α β γ * TF p q s α β γ *
      max3 (vaF p q s α β γ) (vbF p q s α β γ) (vcF p q s α β γ)) * V1 p q s α β γ : ℕ) : ℝ) := by
    exact_mod_cast h2
  push_cast at h2'
  rw [AAA_cast, V1_cast hα hβ, sig1_cast hα hβ hγ] at h2'
  have ha : (0 : ℝ) < Am p α := by exact_mod_cast Am_pos hp hα
  have hb : (0 : ℝ) < Am q β := by exact_mod_cast Am_pos hq hβ
  have hab : (0 : ℝ) < Am p α * Am q β := mul_pos ha hb
  unfold Kc; push_cast
  have : (Am p α * Am q β) * (2 * (Am s γ : ℝ)) ≤ (Am p α * Am q β) *
      (13 * ((gF p q s α β γ : ℝ) * (TF p q s α β γ : ℝ) ^ 2) * Rmax p q s α β γ *
        (Rr p α + Rr q β)) := by nlinarith
  exact le_of_mul_le_mul_left this hab

theorem nec13_N2p_s (hp : 0 < p) (hq : 0 < q) (hα : 1 ≤ α) (hβ : 1 ≤ β) (hγ : 1 ≤ γ)
    (h : 15 * (gF p q s α β γ * TF p q s α β γ *
      max3 (vaF p q s α β γ) (vbF p q s α β γ) (vcF p q s α β γ)) * V1 p q s α β γ
        ≤ 26 * AAA p q s α β γ) :
    15 * (Kc p q s α β γ : ℝ) * Rmax p q s α β γ * (Rr p α + Rr q β) ≤ 26 * (Am s γ : ℝ) := by
  have h' : ((15 * (gF p q s α β γ * TF p q s α β γ *
      max3 (vaF p q s α β γ) (vbF p q s α β γ) (vcF p q s α β γ)) * V1 p q s α β γ : ℕ) : ℝ) ≤
      ((26 * AAA p q s α β γ : ℕ) : ℝ) := by exact_mod_cast h
  push_cast at h'
  rw [AAA_cast, V1_cast hα hβ, sig1_cast hα hβ hγ] at h'
  have ha : (0 : ℝ) < Am p α := by exact_mod_cast Am_pos hp hα
  have hb : (0 : ℝ) < Am q β := by exact_mod_cast Am_pos hq hβ
  have hab : (0 : ℝ) < Am p α * Am q β := mul_pos ha hb
  unfold Kc; push_cast
  have : (Am p α * Am q β) * (15 * ((gF p q s α β γ : ℝ) * (TF p q s α β γ : ℝ) ^ 2) *
      Rmax p q s α β γ * (Rr p α + Rr q β)) ≤ (Am p α * Am q β) * (26 * (Am s γ : ℝ)) := by
    nlinarith
  exact le_of_mul_le_mul_left this hab

end forms

/-- **The per-member real forms of `Nec13`, all three members.** -/
structure RForms13 (p q s α β γ : ℕ) : Prop where
  n1 : Rmax p q s α β γ ≤ 12 * Rmed p q s α β γ
  np : 2 * (Am p α : ℝ) ≤ 13 * (Kc p q s α β γ : ℝ) * Rmax p q s α β γ * (Rr q β + Rr s γ)
  nq : 2 * (Am q β : ℝ) ≤ 13 * (Kc p q s α β γ : ℝ) * Rmax p q s α β γ * (Rr p α + Rr s γ)
  ns : 2 * (Am s γ : ℝ) ≤ 13 * (Kc p q s α β γ : ℝ) * Rmax p q s α β γ * (Rr p α + Rr q β)
  plus : 15 * (Kc p q s α β γ : ℝ) * Rmax p q s α β γ * (Rr q β + Rr s γ) ≤ 26 * (Am p α : ℝ) ∨
    15 * (Kc p q s α β γ : ℝ) * Rmax p q s α β γ * (Rr p α + Rr s γ) ≤ 26 * (Am q β : ℝ) ∨
    15 * (Kc p q s α β γ : ℝ) * Rmax p q s α β γ * (Rr p α + Rr q β) ≤ 26 * (Am s γ : ℝ)

theorem rforms13 {p q s α β γ : ℕ} (hp : 0 < p) (hq : 0 < q) (hs : 0 < s) (hα : 1 ≤ α)
    (hβ : 1 ≤ β) (hγ : 1 ≤ γ) (h : Nec13 p q s α β γ) : RForms13 p q s α β γ := by
  have hA : Nec13 q s p β γ α := nec13_swap23 (nec13_swap12 h)
  have hB : Nec13 p s q α γ β := nec13_swap23 h
  have np := nec13_N2_s hq hs hβ hγ hα hA
  have nq := nec13_N2_s hp hs hα hγ hβ hB
  have ns := nec13_N2_s hp hq hα hβ hγ h
  have eK1 : Kc q s p β γ α = Kc p q s α β γ := by
    rw [Kc_swap23 q p s β α γ, Kc_swap12]
  have eR1 : Rmax q s p β γ α = Rmax p q s α β γ := by
    rw [Rmax_swap23 q p s β α γ, Rmax_swap12]
  rw [eK1, eR1] at np
  rw [Kc_swap23, Rmax_swap23] at nq
  refine ⟨nec13_N1 hα hβ hγ h, np, by linarith, ns, ?_⟩
  rcases h.2.2.2.2 with h5 | h5 | h5
  · right; right; exact nec13_N2p_s hp hq hα hβ hγ h5
  · left
    have hv : 15 * (gF q s p β γ α * TF q s p β γ α *
        max3 (vaF q s p β γ α) (vbF q s p β γ α) (vcF q s p β γ α)) * V1 q s p β γ α
          ≤ 26 * AAA q s p β γ α := by
      have eT : TF q s p β γ α = TF p q s α β γ := by rw [TF_swap23, TF_swap12]
      have eg : gF q s p β γ α = gF p q s α β γ := by rw [gF_swap23, gF_swap12]
      have eA : AAA q s p β γ α = AAA p q s α β γ := by unfold AAA; ring
      have eV : V1 q s p β γ α = V2 p q s α β γ := rfl
      have em : max3 (vaF q s p β γ α) (vbF q s p β γ α) (vcF q s p β γ α)
          = max3 (vaF p q s α β γ) (vbF p q s α β γ) (vcF p q s α β γ) := by
        simp only [vaF, vbF, vcF, eT]; unfold max3; omega
      rw [eT, eg, eA, eV, em]; exact h5
    have := nec13_N2p_s hq hs hβ hγ hα hv
    rw [eK1, eR1] at this
    exact this
  · right; left
    have hv : 15 * (gF p s q α γ β * TF p s q α γ β *
        max3 (vaF p s q α γ β) (vbF p s q α γ β) (vcF p s q α γ β)) * V1 p s q α γ β
          ≤ 26 * AAA p s q α γ β := by
      have eA : AAA p s q α γ β = AAA p q s α β γ := by unfold AAA; ring
      have eV : V1 p s q α γ β = V3 p q s α β γ := rfl
      have em : max3 (vaF p s q α γ β) (vbF p s q α γ β) (vcF p s q α γ β)
          = max3 (vaF p q s α β γ) (vbF p q s α β γ) (vcF p q s α β γ) := by
        simp only [vaF, vbF, vcF, TF_swap23]; unfold max3; omega
      rw [TF_swap23, gF_swap23, eA, eV, em]; exact h5
    have := nec13_N2p_s hp hs hα hγ hβ hv
    rw [Kc_swap23, Rmax_swap23] at this
    linarith

end R106.F6Glue
