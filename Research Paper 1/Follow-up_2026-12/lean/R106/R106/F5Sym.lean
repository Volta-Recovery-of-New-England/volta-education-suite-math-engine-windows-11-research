import R106.F5Glue

/-!
# F5 infrastructure: symmetry of `Nec` and per-member real forms (follow-up, 2026-12-02)

* `nec_swap12`, `nec_swap23`: `Nec` is invariant under permutations of the three members.
* Per-member forms in terms of `R = P/e`, `K = g·T²`, `R_max`, `R_med`:
  - (N1)  `115·R_max ≤ 589·R_med`;
  - (N2−) `115·A_y ≤ 352·K·R_max·(R_x + R_z)` for each member `y` (with `A_y = e_y·P_y^(e_y−1)`);
  - (N2+) `467·K·R_max·(R_x + R_z) ≤ 704·A_y` for some member `y`.
-/

namespace R106.F5Sym
open R106.ClosedF2 R106.Unique R106.F5Glue

/-! ## Symmetry -/

lemma TF_swap12 (p q s α β γ : ℕ) : TF q p s β α γ = TF p q s α β γ := by
  unfold TF; rw [Nat.lcm_comm (β / _)]
lemma TF_swap23 (p q s α β γ : ℕ) : TF p s q α γ β = TF p q s α β γ := by
  unfold TF; rw [Nat.lcm_assoc, Nat.lcm_comm (γ / _), ← Nat.lcm_assoc]
lemma gF_swap12 (p q s α β γ : ℕ) : gF q p s β α γ = gF p q s α β γ := by
  unfold gF; rw [Nat.gcd_comm (β * _)]
lemma gF_swap23 (p q s α β γ : ℕ) : gF p s q α γ β = gF p q s α β γ := by
  unfold gF; rw [Nat.gcd_assoc, Nat.gcd_comm (γ * _), ← Nat.gcd_assoc]

lemma max3_12 (a b c : ℕ) : max3 b a c = max3 a b c := by unfold max3; omega
lemma max3_23 (a b c : ℕ) : max3 a c b = max3 a b c := by unfold max3; omega
lemma med3_12 (a b c : ℕ) : med3N b a c = med3N a b c := by unfold med3N; omega
lemma med3_23 (a b c : ℕ) : med3N a c b = med3N a b c := by unfold med3N; omega

theorem nec_swap12 {p q s α β γ : ℕ} (h : Nec p q s α β γ) : Nec q p s β α γ := by
  unfold Nec at h ⊢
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

theorem nec_swap23 {p q s α β γ : ℕ} (h : Nec p q s α β γ) : Nec p s q α γ β := by
  unfold Nec at h ⊢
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

/-! ## Real forms -/

noncomputable def Rr (P e : ℕ) : ℝ := (P : ℝ) / e
def Am (P e : ℕ) : ℕ := e * P ^ (e - 1)
def Kc (p q s α β γ : ℕ) : ℕ := gF p q s α β γ * TF p q s α β γ ^ 2
noncomputable def Rmax (p q s α β γ : ℕ) : ℝ := max (Rr p α) (max (Rr q β) (Rr s γ))
noncomputable def Rmed (p q s α β γ : ℕ) : ℝ := med3 (Rr p α) (Rr q β) (Rr s γ)

lemma Kc_swap12 (p q s α β γ : ℕ) : Kc q p s β α γ = Kc p q s α β γ := by
  unfold Kc; rw [TF_swap12, gF_swap12]
lemma Kc_swap23 (p q s α β γ : ℕ) : Kc p s q α γ β = Kc p q s α β γ := by
  unfold Kc; rw [TF_swap23, gF_swap23]
lemma Rmax_swap12 (p q s α β γ : ℕ) : Rmax q p s β α γ = Rmax p q s α β γ := by
  unfold Rmax; rw [← max_assoc, max_comm (Rr q β), max_assoc]
lemma Rmax_swap23 (p q s α β γ : ℕ) : Rmax p s q α γ β = Rmax p q s α β γ := by
  unfold Rmax; rw [max_comm (Rr s γ)]

lemma pow_eq_A_R {P e : ℕ} (he : 1 ≤ e) : ((P ^ e : ℕ) : ℝ) = (Am P e : ℝ) * Rr P e := by
  unfold Am Rr
  have he' : (e : ℝ) ≠ 0 := by exact_mod_cast (show e ≠ 0 by omega)
  obtain ⟨d, rfl⟩ : ∃ d, e = d + 1 := ⟨e - 1, by omega⟩
  push_cast
  try simp only [Nat.add_sub_cancel]
  field_simp
  ring

lemma v_cast {e P T : ℕ} (he : 1 ≤ e) (hT : e / Nat.gcd e P ∣ T) :
    ((T * P / e : ℕ) : ℝ) = (T : ℝ) * Rr P e := by
  have hd := dvd_T_mul he hT
  rw [Nat.cast_div hd (by exact_mod_cast (show e ≠ 0 by omega))]
  unfold Rr; push_cast; ring

section forms
variable {p q s α β γ : ℕ}

lemma dvdTa (p q s α β γ : ℕ) : α / Nat.gcd α p ∣ TF p q s α β γ :=
  (Nat.dvd_lcm_left _ _).trans (Nat.dvd_lcm_left _ _)
lemma dvdTb (p q s α β γ : ℕ) : β / Nat.gcd β q ∣ TF p q s α β γ :=
  (Nat.dvd_lcm_right _ _).trans (Nat.dvd_lcm_left _ _)
lemma dvdTc (p q s α β γ : ℕ) : γ / Nat.gcd γ s ∣ TF p q s α β γ := Nat.dvd_lcm_right _ _

lemma sig1_cast (hα : 1 ≤ α) (hβ : 1 ≤ β) (hγ : 1 ≤ γ) :
    ((max3 (vaF p q s α β γ) (vbF p q s α β γ) (vcF p q s α β γ) : ℕ) : ℝ)
      = (TF p q s α β γ : ℝ) * Rmax p q s α β γ := by
  unfold max3 Rmax vaF vbF vcF
  push_cast
  rw [v_cast hα (dvdTa p q s α β γ), v_cast hβ (dvdTb p q s α β γ), v_cast hγ (dvdTc p q s α β γ)]
  have hT : (0 : ℝ) ≤ TF p q s α β γ := by positivity
  rw [mul_max_of_nonneg _ _ hT, mul_max_of_nonneg _ _ hT]

lemma sig2_cast (hα : 1 ≤ α) (hβ : 1 ≤ β) (hγ : 1 ≤ γ) :
    ((med3N (vaF p q s α β γ) (vbF p q s α β γ) (vcF p q s α β γ) : ℕ) : ℝ)
      = (TF p q s α β γ : ℝ) * Rmed p q s α β γ := by
  unfold med3N Rmed med3 vaF vbF vcF
  push_cast
  rw [v_cast hα (dvdTa p q s α β γ), v_cast hβ (dvdTb p q s α β γ), v_cast hγ (dvdTc p q s α β γ)]
  have hT : (0 : ℝ) ≤ TF p q s α β γ := by positivity
  rw [mul_max_of_nonneg _ _ hT, mul_min_of_nonneg _ _ hT, mul_min_of_nonneg _ _ hT,
    mul_max_of_nonneg _ _ hT]

lemma V1_cast (hα : 1 ≤ α) (hβ : 1 ≤ β) :
    ((V1 p q s α β γ : ℕ) : ℝ) = (Am p α : ℝ) * (Am q β : ℝ) * (Rr p α + Rr q β) := by
  unfold V1
  push_cast
  have h1 := pow_eq_A_R (P := p) hα
  have h2 := pow_eq_A_R (P := q) hβ
  push_cast at h1 h2
  rw [h1, h2]; unfold Am; push_cast; ring

lemma AAA_cast : ((AAA p q s α β γ : ℕ) : ℝ) = (Am p α : ℝ) * (Am q β : ℝ) * (Am s γ : ℝ) := by
  unfold AAA Am; push_cast; ring

lemma Am_pos {P e : ℕ} (hP : 0 < P) (he : 1 ≤ e) : 0 < Am P e :=
  Nat.mul_pos (by omega) (pow_pos hP _)

/-- (N1) in real form. -/
theorem nec_N1 (hα : 1 ≤ α) (hβ : 1 ≤ β) (hγ : 1 ≤ γ) (h : Nec p q s α β γ) :
    115 * Rmax p q s α β γ ≤ 589 * Rmed p q s α β γ := by
  have h1 := h.1
  have hT := TF_pos p q s α β γ hα hβ hγ
  have h1' : ((115 * max3 (vaF p q s α β γ) (vbF p q s α β γ) (vcF p q s α β γ) : ℕ) : ℝ) ≤
      ((589 * med3N (vaF p q s α β γ) (vbF p q s α β γ) (vcF p q s α β γ) : ℕ) : ℝ) := by
    exact_mod_cast h1
  push_cast at h1'
  rw [sig1_cast hα hβ hγ, sig2_cast hα hβ hγ] at h1'
  have hT' : (0 : ℝ) < TF p q s α β γ := by exact_mod_cast hT
  nlinarith

/-- (N2−) at the third member `s`. -/
theorem nec_N2_s (hp : 0 < p) (hq : 0 < q) (hα : 1 ≤ α) (hβ : 1 ≤ β) (hγ : 1 ≤ γ)
    (h : Nec p q s α β γ) :
    115 * (Am s γ : ℝ) ≤ 352 * (Kc p q s α β γ : ℝ) * Rmax p q s α β γ * (Rr p α + Rr q β) := by
  have h2 := h.2.1
  have h2' : ((115 * AAA p q s α β γ : ℕ) : ℝ) ≤ ((352 * (gF p q s α β γ * TF p q s α β γ *
      max3 (vaF p q s α β γ) (vbF p q s α β γ) (vcF p q s α β γ)) * V1 p q s α β γ : ℕ) : ℝ) := by
    exact_mod_cast h2
  push_cast at h2'
  rw [AAA_cast, V1_cast hα hβ, sig1_cast hα hβ hγ] at h2'
  have ha : (0 : ℝ) < Am p α := by exact_mod_cast Am_pos hp hα
  have hb : (0 : ℝ) < Am q β := by exact_mod_cast Am_pos hq hβ
  have hab : (0 : ℝ) < Am p α * Am q β := mul_pos ha hb
  unfold Kc; push_cast
  have : (Am p α * Am q β) * (115 * (Am s γ : ℝ)) ≤ (Am p α * Am q β) *
      (352 * ((gF p q s α β γ : ℝ) * (TF p q s α β γ : ℝ) ^ 2) * Rmax p q s α β γ *
        (Rr p α + Rr q β)) := by nlinarith
  exact le_of_mul_le_mul_left this hab

/-- (N2+) at the third member `s`, from the corresponding disjunct. -/
theorem nec_N2p_s (hp : 0 < p) (hq : 0 < q) (hα : 1 ≤ α) (hβ : 1 ≤ β) (hγ : 1 ≤ γ)
    (h : 467 * (gF p q s α β γ * TF p q s α β γ *
      max3 (vaF p q s α β γ) (vbF p q s α β γ) (vcF p q s α β γ)) * V1 p q s α β γ
        ≤ 704 * AAA p q s α β γ) :
    467 * (Kc p q s α β γ : ℝ) * Rmax p q s α β γ * (Rr p α + Rr q β) ≤ 704 * (Am s γ : ℝ) := by
  have h' : ((467 * (gF p q s α β γ * TF p q s α β γ *
      max3 (vaF p q s α β γ) (vbF p q s α β γ) (vcF p q s α β γ)) * V1 p q s α β γ : ℕ) : ℝ) ≤
      ((704 * AAA p q s α β γ : ℕ) : ℝ) := by exact_mod_cast h
  push_cast at h'
  rw [AAA_cast, V1_cast hα hβ, sig1_cast hα hβ hγ] at h'
  have ha : (0 : ℝ) < Am p α := by exact_mod_cast Am_pos hp hα
  have hb : (0 : ℝ) < Am q β := by exact_mod_cast Am_pos hq hβ
  have hab : (0 : ℝ) < Am p α * Am q β := mul_pos ha hb
  unfold Kc; push_cast
  have : (Am p α * Am q β) * (467 * ((gF p q s α β γ : ℝ) * (TF p q s α β γ : ℝ) ^ 2) *
      Rmax p q s α β γ * (Rr p α + Rr q β)) ≤ (Am p α * Am q β) * (704 * (Am s γ : ℝ)) := by
    nlinarith
  exact le_of_mul_le_mul_left this hab

end forms

/-- **The per-member real forms, all three members.** -/
structure RForms (p q s α β γ : ℕ) : Prop where
  n1 : 115 * Rmax p q s α β γ ≤ 589 * Rmed p q s α β γ
  np : 115 * (Am p α : ℝ) ≤ 352 * (Kc p q s α β γ : ℝ) * Rmax p q s α β γ * (Rr q β + Rr s γ)
  nq : 115 * (Am q β : ℝ) ≤ 352 * (Kc p q s α β γ : ℝ) * Rmax p q s α β γ * (Rr p α + Rr s γ)
  ns : 115 * (Am s γ : ℝ) ≤ 352 * (Kc p q s α β γ : ℝ) * Rmax p q s α β γ * (Rr p α + Rr q β)
  plus : 467 * (Kc p q s α β γ : ℝ) * Rmax p q s α β γ * (Rr q β + Rr s γ) ≤ 704 * (Am p α : ℝ) ∨
    467 * (Kc p q s α β γ : ℝ) * Rmax p q s α β γ * (Rr p α + Rr s γ) ≤ 704 * (Am q β : ℝ) ∨
    467 * (Kc p q s α β γ : ℝ) * Rmax p q s α β γ * (Rr p α + Rr q β) ≤ 704 * (Am s γ : ℝ)

theorem rforms {p q s α β γ : ℕ} (hp : 0 < p) (hq : 0 < q) (hs : 0 < s) (hα : 1 ≤ α) (hβ : 1 ≤ β)
    (hγ : 1 ≤ γ) (h : Nec p q s α β γ) : RForms p q s α β γ := by
  -- member `p` via the permutation (q, s, p)
  have hA : Nec q s p β γ α := nec_swap23 (nec_swap12 h)
  have hB : Nec p s q α γ β := nec_swap23 h
  have np := nec_N2_s hq hs hβ hγ hα hA
  have nq := nec_N2_s hp hs hα hγ hβ hB
  have ns := nec_N2_s hp hq hα hβ hγ h
  have eK1 : Kc q s p β γ α = Kc p q s α β γ := by
    rw [Kc_swap23 q p s β α γ, Kc_swap12]
  have eR1 : Rmax q s p β γ α = Rmax p q s α β γ := by
    rw [Rmax_swap23 q p s β α γ, Rmax_swap12]
  rw [eK1, eR1] at np
  rw [Kc_swap23, Rmax_swap23] at nq
  refine ⟨nec_N1 hα hβ hγ h, np, by linarith, ns, ?_⟩
  rcases h.2.2.2.2 with h5 | h5 | h5
  · right; right; exact nec_N2p_s hp hq hα hβ hγ h5
  · -- disjunct with `V2` (pair `q, s`): member `p`, via the cyclic order (q, s, p)
    left
    have hv : 467 * (gF q s p β γ α * TF q s p β γ α *
        max3 (vaF q s p β γ α) (vbF q s p β γ α) (vcF q s p β γ α)) * V1 q s p β γ α
          ≤ 704 * AAA q s p β γ α := by
      have eT : TF q s p β γ α = TF p q s α β γ := by rw [TF_swap23, TF_swap12]
      have eg : gF q s p β γ α = gF p q s α β γ := by rw [gF_swap23, gF_swap12]
      have eA : AAA q s p β γ α = AAA p q s α β γ := by unfold AAA; ring
      have eV : V1 q s p β γ α = V2 p q s α β γ := rfl
      have em : max3 (vaF q s p β γ α) (vbF q s p β γ α) (vcF q s p β γ α)
          = max3 (vaF p q s α β γ) (vbF p q s α β γ) (vcF p q s α β γ) := by
        simp only [vaF, vbF, vcF, eT]; unfold max3; omega
      rw [eT, eg, eA, eV, em]; exact h5
    have := nec_N2p_s hq hs hβ hγ hα hv
    rw [eK1, eR1] at this
    exact this
  · -- disjunct with `V3` (pair `p, s`): member `q`, via the order (p, s, q)
    right; left
    have hv : 467 * (gF p s q α γ β * TF p s q α γ β *
        max3 (vaF p s q α γ β) (vbF p s q α γ β) (vcF p s q α γ β)) * V1 p s q α γ β
          ≤ 704 * AAA p s q α γ β := by
      have eA : AAA p s q α γ β = AAA p q s α β γ := by unfold AAA; ring
      have eV : V1 p s q α γ β = V3 p q s α β γ := rfl
      have em : max3 (vaF p s q α γ β) (vbF p s q α γ β) (vcF p s q α γ β)
          = max3 (vaF p q s α β γ) (vbF p q s α β γ) (vcF p q s α β γ) := by
        simp only [vaF, vbF, vcF, TF_swap23]; unfold max3; omega
      rw [TF_swap23, gF_swap23, eA, eV, em]; exact h5
    have := nec_N2p_s hp hs hα hγ hβ hv
    rw [Kc_swap23, Rmax_swap23] at this
    linarith

end R106.F5Sym
