import R106.F6Glue
import R106.F5Kit

/-!
# F6 class (b) at `14/13`: canonical statement, case split, kernel kit (follow-up, 2026-12-02)

* `ClassBNoBad13`: no canonical class-(b) configuration `{2^k, P^e, Q^f}` lies in `Bad13`.
* `F5IneqS13_of_noBad13`: from it, the strict closed-form inequality at `14/13` for every class-(b)
  triple (by parity one member is a power of 2; `Bad13` is symmetric).
* The ten pieces (same subcases as `F5Split`, with `¬ Bad13` in place of `¬ Nec`) and the assembly.
* `badB`: exact Boolean evaluator of `Bad13 2 P Q k e f`; `badB_false`.
* `cforms13`: per-member real forms of `Nec13` and the `K` bounds for a canonical configuration.
-/

namespace R106.F6Split
open R106.ClosedF2 R106.Unique R106.F5Glue R106.F5Sym R106.F5Base R106.F5Top R106.F6Glue

def ClassBNoBad13 : Prop := ∀ k P e Q f : ℕ, CB k P e Q f → ¬ Bad13 2 P Q k e f

/-- The strict closed-form inequality at `14/13` for every class-(b) triple. -/
theorem F5IneqS13_of_noBad13 (H : ClassBNoBad13) {p q s α β γ : ℕ} (hp : p.Prime) (hq : q.Prime)
    (hs : s.Prime) (hpq : p ≠ q) (hps : p ≠ s) (hqs : q ≠ s) (hα : 1 ≤ α) (hβ : 1 ≤ β)
    (hγ : 1 ≤ γ) (hsum : p ^ α + q ^ β = s ^ γ)
    (hnot : ¬ ((α = 1 ∧ β = 1) ∨ (α = 1 ∧ γ = 1) ∨ (β = 1 ∧ γ = 1))) :
    F5IneqS (14 / 13) p q s α β γ := by
  by_contra hF
  have hN := bad13_of_not_F5IneqS hp.pos hq.pos hs.pos hα hβ hγ hF
  by_cases h2p : p = 2
  · subst h2p
    have hq2 : q ≠ 2 := Ne.symm hpq
    have hs2 : s ≠ 2 := Ne.symm hps
    exact H α q β s γ ⟨hq, hs, hq2, hs2, hqs, hα, hβ, hγ, by omega, Or.inl hsum⟩ hN
  by_cases h2q : q = 2
  · subst h2q
    exact H β p α s γ ⟨hp, hs, h2p, Ne.symm hqs, hps, hβ, hα, hγ, by omega,
      Or.inl (by rw [← hsum]; ring)⟩ (bad13_swap12 hN)
  by_cases h2s : s = 2
  · subst h2s
    exact H γ p α q β ⟨hp, hq, h2p, h2q, hpq, hγ, hα, hβ, by omega, Or.inr (Or.inr hsum)⟩
      (bad13_swap12 (bad13_swap23 hN))
  exfalso
  have h1 : p ^ α % 2 = 1 := by rw [Nat.pow_mod, odd_of_prime_ne_two hp h2p]; simp
  have h2 : q ^ β % 2 = 1 := by rw [Nat.pow_mod, odd_of_prime_ne_two hq h2q]; simp
  have h3 : s ^ γ % 2 = 1 := by rw [Nat.pow_mod, odd_of_prime_ne_two hs h2s]; simp
  omega

lemma bad13_swapPQ {k P e Q f : ℕ} (h : Bad13 2 P Q k e f) : Bad13 2 Q P k f e := bad13_swap23 h

/-! ## The ten pieces -/

def B1A : Prop := ∀ k P e Q, CB k P e Q 1 → 2 ≤ k → 2 ≤ e → P ≤ e → ¬ Bad13 2 P Q k e 1
def B1B : Prop := ∀ k P e Q, CB k P e Q 1 → 2 ≤ k → 3 ≤ e → e < P → ¬ Bad13 2 P Q k e 1
def B1C : Prop := ∀ k P Q, CB k P 2 Q 1 → 2 ≤ k → ¬ Bad13 2 P Q k 2 1

def B2a : Prop := ∀ P e Q f, CB 1 P e Q f → Q * e ≤ P * f → P < 2 * e → ¬ Bad13 2 P Q 1 e f
def B2b : Prop := ∀ P e Q f, CB 1 P e Q f → Q * e ≤ P * f → 2 * e ≤ P → Q < 2 * f →
  ¬ Bad13 2 P Q 1 e f
def B2c : Prop := ∀ P e Q f, CB 1 P e Q f → Q * e ≤ P * f → 2 * f ≤ Q → ¬ Bad13 2 P Q 1 e f

def B3eq : Prop := ∀ k P Q e, CB k P e Q e → 2 ≤ k → 2 ≤ e → ¬ Bad13 2 P Q k e e
def B3a : Prop := ∀ k P e Q f, CB k P e Q f → 2 ≤ k → 2 ≤ e → 2 ≤ f → e ≠ f →
  Q * e ≤ P * f → k * Q ≤ 2 * f → ¬ Bad13 2 P Q k e f
def B3bi : Prop := ∀ k P e Q f, CB k P e Q f → 2 ≤ k → 2 ≤ e → 2 ≤ f → e ≠ f →
  Q * e ≤ P * f → 2 * f < k * Q → ¬ (2 ^ k < P ^ e ∧ 2 ^ k < Q ^ f) → ¬ Bad13 2 P Q k e f
def B3bii : Prop := ∀ k P e Q f, CB k P e Q f → 2 ≤ k → 2 ≤ e → 2 ≤ f → e ≠ f →
  Q * e ≤ P * f → 2 * f < k * Q → 2 ^ k < P ^ e → 2 ^ k < Q ^ f → ¬ Bad13 2 P Q k e f

structure Pieces : Prop where
  b1a : B1A
  b1b : B1B
  b1c : B1C
  b2a : B2a
  b2b : B2b
  b2c : B2c
  b3eq : B3eq
  b3a : B3a
  b3bi : B3bi
  b3bii : B3bii

lemma noBad_B1 (H : Pieces) {k P e Q : ℕ} (h : CB k P e Q 1) : ¬ Bad13 2 P Q k e 1 := by
  have hk : 2 ≤ k := by have := h.cls; have := h.hk; omega
  have he : 2 ≤ e := by have := h.cls; have := h.he; omega
  by_cases hPe : P ≤ e
  · exact H.b1a k P e Q h hk he hPe
  · by_cases he2 : e = 2
    · subst he2; exact H.b1c k P Q h hk
    · exact H.b1b k P e Q h hk (by omega) (by omega)

lemma noBad_B2_lab (H : Pieces) {P e Q f : ℕ} (h : CB 1 P e Q f) (hl : Q * e ≤ P * f) :
    ¬ Bad13 2 P Q 1 e f := by
  by_cases h1 : P < 2 * e
  · exact H.b2a P e Q f h hl h1
  · by_cases h2 : Q < 2 * f
    · exact H.b2b P e Q f h hl (by omega) h2
    · exact H.b2c P e Q f h hl (by omega)

lemma noBad_B3_lab (H : Pieces) {k P e Q f : ℕ} (h : CB k P e Q f) (hk : 2 ≤ k) (he : 2 ≤ e)
    (hf : 2 ≤ f) (hl : Q * e ≤ P * f) : ¬ Bad13 2 P Q k e f := by
  by_cases hef : e = f
  · subst hef; exact H.b3eq k P Q e h hk he
  by_cases ha : k * Q ≤ 2 * f
  · exact H.b3a k P e Q f h hk he hf hef hl ha
  by_cases hs : 2 ^ k < P ^ e ∧ 2 ^ k < Q ^ f
  · exact H.b3bii k P e Q f h hk he hf hef hl (by omega) hs.1 hs.2
  · exact H.b3bi k P e Q f h hk he hf hef hl (by omega) hs

/-- **Assembly.** The ten pieces give `ClassBNoBad13`. -/
theorem classBNoBad13_of_pieces (H : Pieces) : ClassBNoBad13 := by
  intro k P e Q f h hN
  have hcls := h.cls
  by_cases hf1 : f = 1
  · subst hf1; exact noBad_B1 H h hN
  by_cases he1 : e = 1
  · subst he1; exact noBad_B1 H h.swap (bad13_swapPQ hN)
  have he : 2 ≤ e := by have := h.he; omega
  have hf : 2 ≤ f := by have := h.hf; omega
  rcases le_total (Q * e) (P * f) with hl | hl
  · by_cases hk1 : k = 1
    · subst hk1; exact noBad_B2_lab H h hl hN
    · exact noBad_B3_lab H h (by have := h.hk; omega) he hf hl hN
  · by_cases hk1 : k = 1
    · subst hk1; exact noBad_B2_lab H h.swap hl (bad13_swapPQ hN)
    · exact noBad_B3_lab H h.swap (by have := h.hk; omega) hf he hl (bad13_swapPQ hN)

/-! ## Kernel kit -/

/-- Exact Boolean evaluator of `Bad13 2 P Q k e f`. -/
def badB (k P e Q f : ℕ) : Bool :=
  let a := vaF 2 P Q k e f
  let b := vbF 2 P Q k e f
  let c := vcF 2 P Q k e f
  let σ1 := max3 a b c
  let σ2 := med3N a b c
  let gT := gF 2 P Q k e f * TF 2 P Q k e f
  let G := gT * σ1
  let A := AAA 2 P Q k e f
  let v1 := V1 2 P Q k e f
  let v2 := V2 2 P Q k e f
  let v3 := V3 2 P Q k e f
  let L := min (min v1 v2) v3
  decide (σ1 ≤ 12 * σ2 ∧ 2 * A ≤ 13 * G * v1 ∧ 2 * A ≤ 13 * G * v2 ∧ 2 * A ≤ 13 * G * v3 ∧
    (15 * G * v1 ≤ 26 * A ∨ 15 * G * v2 ≤ 26 * A ∨ 15 * G * v3 ≤ 26 * A)) &&
  !decide (13 * (A * (σ1 + σ2) + σ1 * σ2 * L * gT) < 14 * max A (σ1 * L * gT) * (σ1 + σ2))

theorem badB_false {k P e Q f : ℕ} (h : badB k P e Q f = false) : ¬ Bad13 2 P Q k e f := by
  intro hB
  obtain ⟨hN, hI⟩ := hB
  unfold badB at h
  unfold Nec13 at hN
  unfold IneqN at hI
  simp only [Bool.and_eq_false_iff, decide_eq_false_iff_not, Bool.not_eq_false',
    decide_eq_true_eq] at h
  rcases h with h | h
  · exact h hN
  · exact hI h

/-- `2 + 25 = 27` passes `Nec13` but satisfies the exact inequality (A″ bound 47/45 < 14/13). -/
example : badB 1 5 2 3 3 = false := by decide +kernel

/-- Per-member real forms of `Nec13` and `K` bounds for a canonical configuration. -/
theorem cforms13 {k P e Q f : ℕ} (h : CB k P e Q f) (hN : Bad13 2 P Q k e f) :
    RForms13 2 P Q k e f ∧ 1 ≤ Kc 2 P Q k e f ∧ Kc 2 P Q k e f ≤ Kb k e f :=
  ⟨rforms13 (by norm_num) h.hP.pos h.hQ.pos h.hk h.he h.hf hN.1,
    Kc_pos h.hP.pos h.hQ.pos h.hk h.he h.hf,
    Kc_le_Kb h.hP h.hQ h.hP2 h.hQ2 h.hPQ h.hk h.he h.hf⟩

end R106.F6Split
