import R106.Unique

/-!
# F5 glue: necessary integer conditions for the failure of `F5IneqS` (follow-up, 2026-12-02)

If the strict closed-form A'' inequality `F5IneqS (819/704)` fails for a family-2 triple, then
three integer conditions hold (F5 §2, with `δ = 115/704`):

* (N1)  `589·σ₂ ≥ 115·σ₁` (median coordinate of `v₀` against the largest);
* (N2−) `115·A_pA_qA_s ≤ 352·g·T·σ₁·V_i` for each of the three weak-duality values `V_i`;
* (N2+) `704·A_pA_qA_s ≥ 467·g·T·σ₁·V_i` for at least one `i`.

Here everything is a natural number. No case-(ii) hypothesis is used.
-/

namespace R106.F5Glue
open R106.ClosedF2 R106.Unique

/-- Real-number core. `X = D/L`, `m = σ₁σ₂/(σ₁+σ₂)`. -/
lemma nec_real (D L σ1 σ2 : ℝ) (hD : 0 < D) (hL : 0 < L) (h2 : 0 < σ2) (h21 : σ2 ≤ σ1)
    (h : ¬ (D / L + σ1 * σ2 / (σ1 + σ2) < 819 / 704 * max (D / L) σ1)) :
    115 * σ1 ≤ 589 * σ2 ∧ 115 * D ≤ 352 * σ1 * L ∧ 467 * σ1 * L ≤ 704 * D := by
  push_neg at h
  have h1 : 0 < σ1 := lt_of_lt_of_le h2 h21
  have hs : 0 < σ1 + σ2 := by linarith
  set X := D / L with hX
  set m := σ1 * σ2 / (σ1 + σ2) with hm
  have hXL : X * L = D := by rw [hX]; field_simp
  have hmeq : m * (σ1 + σ2) = σ1 * σ2 := by rw [hm]; field_simp
  have hm_le : m ≤ σ1 / 2 := by
    by_contra hc; push_neg at hc
    nlinarith
  -- `m ≥ (115/704) σ₁` implies N1
  have hN1 : ∀ k : ℝ, 115 / 704 * σ1 ≤ m → 115 * σ1 ≤ 589 * σ2 := by
    intro _ hk
    nlinarith
  have hX0 : 0 < X := div_pos hD hL
  rcases le_or_gt σ1 X with hc | hc
  · rw [max_eq_left hc] at h
    have hk : 115 / 704 * X ≤ m := by linarith
    refine ⟨hN1 0 (by nlinarith), ?_, ?_⟩
    · have : X ≤ 352 / 115 * σ1 := by linarith
      nlinarith
    · nlinarith
  · rw [max_eq_right hc.le] at h
    refine ⟨hN1 0 (by linarith), ?_, ?_⟩
    · nlinarith
    · have : 467 / 704 * σ1 ≤ X := by linarith
      nlinarith

/-- Natural-number median and maximum of three. -/
def max3 (x y z : ℕ) : ℕ := max x (max y z)
def med3N (x y z : ℕ) : ℕ := max (min x y) (min (max x y) z)

lemma med3_le_max3 (x y z : ℕ) : med3N x y z ≤ max3 x y z := by
  unfold med3N max3; omega

lemma med3N_pos {x y z : ℕ} (hx : 0 < x) (hy : 0 < y) (hz : 0 < z) : 0 < med3N x y z := by
  unfold med3N; omega

/-- The three weak-duality values. -/
def V1 (p q s α β γ : ℕ) : ℕ := q ^ β * (α * p ^ (α - 1)) + p ^ α * (β * q ^ (β - 1))
def V2 (p q s α β γ : ℕ) : ℕ := s ^ γ * (β * q ^ (β - 1)) + q ^ β * (γ * s ^ (γ - 1))
def V3 (p q s α β γ : ℕ) : ℕ := s ^ γ * (α * p ^ (α - 1)) + p ^ α * (γ * s ^ (γ - 1))

def AAA (p q s α β γ : ℕ) : ℕ := α * p ^ (α - 1) * (β * q ^ (β - 1)) * (γ * s ^ (γ - 1))

/-- The integer necessary conditions. -/
def Nec (p q s α β γ : ℕ) : Prop :=
  let σ1 := max3 (vaF p q s α β γ) (vbF p q s α β γ) (vcF p q s α β γ)
  let σ2 := med3N (vaF p q s α β γ) (vbF p q s α β γ) (vcF p q s α β γ)
  let G := gF p q s α β γ * TF p q s α β γ * σ1
  115 * σ1 ≤ 589 * σ2 ∧
  115 * AAA p q s α β γ ≤ 352 * G * V1 p q s α β γ ∧
  115 * AAA p q s α β γ ≤ 352 * G * V2 p q s α β γ ∧
  115 * AAA p q s α β γ ≤ 352 * G * V3 p q s α β γ ∧
  (467 * G * V1 p q s α β γ ≤ 704 * AAA p q s α β γ ∨
   467 * G * V2 p q s α β γ ≤ 704 * AAA p q s α β γ ∨
   467 * G * V3 p q s α β γ ≤ 704 * AAA p q s α β γ)

lemma v_pos {e P T : ℕ} (he : 1 ≤ e) (hP : 0 < P) (hT0 : 0 < T) (hT : e / Nat.gcd e P ∣ T) :
    0 < T * P / e := by
  have hd := dvd_T_mul he hT
  exact Nat.div_pos (Nat.le_of_dvd (Nat.mul_pos hT0 hP) hd) (by omega)

lemma gF_pos (p q s α β γ : ℕ) (hp : 0 < p) (hα : 1 ≤ α) : 0 < gF p q s α β γ := by
  unfold gF
  apply Nat.gcd_pos_of_pos_left
  apply Nat.gcd_pos_of_pos_left
  exact Nat.mul_pos (by omega) (pow_pos hp _)

/-- **Glue.** Failure of the strict closed-form inequality implies the integer conditions. -/
theorem nec_of_not_F5IneqS {p q s α β γ : ℕ} (hp : 0 < p) (hq : 0 < q) (hs : 0 < s)
    (hα : 1 ≤ α) (hβ : 1 ≤ β) (hγ : 1 ≤ γ) (h : ¬ F5IneqS (819 / 704) p q s α β γ) :
    Nec p q s α β γ := by
  have hT0 := TF_pos p q s α β γ hα hβ hγ
  have hTa : α / Nat.gcd α p ∣ TF p q s α β γ :=
    (Nat.dvd_lcm_left _ _).trans (Nat.dvd_lcm_left _ _)
  have hTb : β / Nat.gcd β q ∣ TF p q s α β γ :=
    (Nat.dvd_lcm_right _ _).trans (Nat.dvd_lcm_left _ _)
  have hTc : γ / Nat.gcd γ s ∣ TF p q s α β γ := Nat.dvd_lcm_right _ _
  have hva : 0 < vaF p q s α β γ := v_pos hα hp hT0 hTa
  have hvb : 0 < vbF p q s α β γ := v_pos hβ hq hT0 hTb
  have hvc : 0 < vcF p q s α β γ := v_pos hγ hs hT0 hTc
  have hg0 := gF_pos p q s α β γ hp hα
  set va := vaF p q s α β γ
  set vb := vbF p q s α β γ
  set vc := vcF p q s α β γ
  set T := TF p q s α β γ
  set g := gF p q s α β γ
  have hAa : 0 < α * p ^ (α - 1) := Nat.mul_pos (by omega) (pow_pos hp _)
  have hAb : 0 < β * q ^ (β - 1) := Nat.mul_pos (by omega) (pow_pos hq _)
  have hAc : 0 < γ * s ^ (γ - 1) := Nat.mul_pos (by omega) (pow_pos hs _)
  have hV1 : 0 < V1 p q s α β γ := by
    unfold V1; exact Nat.add_pos_left (Nat.mul_pos (pow_pos hq _) hAa) _
  have hV2 : 0 < V2 p q s α β γ := by
    unfold V2; exact Nat.add_pos_left (Nat.mul_pos (pow_pos hs _) hAb) _
  have hV3 : 0 < V3 p q s α β γ := by
    unfold V3; exact Nat.add_pos_left (Nat.mul_pos (pow_pos hs _) hAa) _
  -- real forms
  have hsig1 : sig1CF p q s α β γ = ((max3 va vb vc : ℕ) : ℝ) := by
    simp [sig1CF, max3, va, vb, vc]
  have hsig2 : sig2CF p q s α β γ = ((med3N va vb vc : ℕ) : ℝ) := by
    simp [sig2CF, med3, med3N, va, vb, vc]
  have hL1 : L1CF p q s α β γ =
      ((min (min (V1 p q s α β γ) (V2 p q s α β γ)) (V3 p q s α β γ) : ℕ) : ℝ) := by
    simp only [L1CF, L1F, V1, V2, V3]; push_cast; ring_nf
  have hD : DeltaCF p q s α β γ = ((AAA p q s α β γ : ℕ) : ℝ) / ((g : ℝ) * (T : ℝ)) := by
    simp [DeltaCF, AAA, g, T]
  have hσ2 : 0 < med3N va vb vc := med3N_pos hva hvb hvc
  have hσ21 := med3_le_max3 va vb vc
  set L := min (min (V1 p q s α β γ) (V2 p q s α β γ)) (V3 p q s α β γ) with hLdef
  have hL0 : 0 < L := by rw [hLdef]; omega
  have hgT : (0 : ℝ) < (g : ℝ) * (T : ℝ) := by positivity
  have hAAA : 0 < AAA p q s α β γ := by unfold AAA; positivity
  unfold F5IneqS at h
  rw [hsig1, hsig2, hL1, hD] at h
  obtain ⟨n1, n2, n3⟩ := nec_real _ _ _ _ (div_pos (by exact_mod_cast hAAA) hgT)
    (by exact_mod_cast hL0) (by exact_mod_cast hσ2) (by exact_mod_cast hσ21) h
  -- clear denominators: `115 AAA ≤ 352 σ₁ L g T`, `467 σ₁ L g T ≤ 704 AAA`
  set σ1 := max3 va vb vc
  have e2 : 115 * AAA p q s α β γ ≤ 352 * (g * T * σ1) * L := by
    have : (115 : ℝ) * (AAA p q s α β γ : ℝ) ≤ 352 * σ1 * L * ((g : ℝ) * T) := by
      rw [div_eq_mul_inv] at n2
      have := mul_le_mul_of_nonneg_right n2 hgT.le
      rw [show (115 : ℝ) * ((AAA p q s α β γ : ℝ) * ((g : ℝ) * T)⁻¹) * ((g : ℝ) * T)
        = 115 * (AAA p q s α β γ : ℝ) by field_simp] at this
      exact this
    have h' : ((115 * AAA p q s α β γ : ℕ) : ℝ) ≤ ((352 * (g * T * σ1) * L : ℕ) : ℝ) := by
      push_cast; nlinarith
    exact_mod_cast h'
  have e3 : 467 * (g * T * σ1) * L ≤ 704 * AAA p q s α β γ := by
    have : 467 * σ1 * L * ((g : ℝ) * T) ≤ (704 : ℝ) * (AAA p q s α β γ : ℝ) := by
      rw [div_eq_mul_inv] at n3
      have := mul_le_mul_of_nonneg_right n3 hgT.le
      rw [show (704 : ℝ) * ((AAA p q s α β γ : ℝ) * ((g : ℝ) * T)⁻¹) * ((g : ℝ) * T)
        = 704 * (AAA p q s α β γ : ℝ) by field_simp] at this
      exact this
    have h' : ((467 * (g * T * σ1) * L : ℕ) : ℝ) ≤ ((704 * AAA p q s α β γ : ℕ) : ℝ) := by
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

end R106.F5Glue
