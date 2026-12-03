import R106.F5Top

/-!
# F5 class (b): the case split (follow-up, 2026-12-02)

`ClassBNoNec` is split into ten named arithmetic statements, one per subcase of F5 §3. Each says
that a canonical configuration in that subcase does not satisfy `Nec`.

* B1 (`k ≥ 2`, `f = 1`, `e ≥ 2`): `B1A` (`P ≤ e`), `B1B` (`P > e`, `e ≥ 3`), `B1C` (`e = 2`).
* B2 (`k = 1`, `e, f ≥ 2`, labelled so that `Q/f ≤ P/e`): `B2a` (`P < 2e`),
  `B2b` (`P ≥ 2e`, `Q < 2f`), `B2c` (`Q ≥ 2f`).
* B3 (`k, e, f ≥ 2`, labelled so that `Q/f ≤ P/e`): `B3eq` (`e = f`), `B3a` (`kQ ≤ 2f`),
  `B3bi` (`2f < kQ`, `2^k` not the smallest member), `B3bii` (`2f < kQ`, `2^k` the smallest).
-/

namespace R106.F5Split
open R106.ClosedF2 R106.Unique R106.F5Glue R106.F5Sym R106.F5Base R106.F5Top

def B1A : Prop := ∀ k P e Q, CB k P e Q 1 → 2 ≤ k → 2 ≤ e → P ≤ e → ¬ Nec 2 P Q k e 1
def B1B : Prop := ∀ k P e Q, CB k P e Q 1 → 2 ≤ k → 3 ≤ e → e < P → ¬ Nec 2 P Q k e 1
def B1C : Prop := ∀ k P Q, CB k P 2 Q 1 → 2 ≤ k → ¬ Nec 2 P Q k 2 1

def B2a : Prop := ∀ P e Q f, CB 1 P e Q f → Q * e ≤ P * f → P < 2 * e → ¬ Nec 2 P Q 1 e f
def B2b : Prop := ∀ P e Q f, CB 1 P e Q f → Q * e ≤ P * f → 2 * e ≤ P → Q < 2 * f →
  ¬ Nec 2 P Q 1 e f
def B2c : Prop := ∀ P e Q f, CB 1 P e Q f → Q * e ≤ P * f → 2 * f ≤ Q → ¬ Nec 2 P Q 1 e f

def B3eq : Prop := ∀ k P Q e, CB k P e Q e → 2 ≤ k → 2 ≤ e → ¬ Nec 2 P Q k e e
def B3a : Prop := ∀ k P e Q f, CB k P e Q f → 2 ≤ k → 2 ≤ e → 2 ≤ f → e ≠ f →
  Q * e ≤ P * f → k * Q ≤ 2 * f → ¬ Nec 2 P Q k e f
def B3bi : Prop := ∀ k P e Q f, CB k P e Q f → 2 ≤ k → 2 ≤ e → 2 ≤ f → e ≠ f →
  Q * e ≤ P * f → 2 * f < k * Q → ¬ (2 ^ k < P ^ e ∧ 2 ^ k < Q ^ f) → ¬ Nec 2 P Q k e f
def B3bii : Prop := ∀ k P e Q f, CB k P e Q f → 2 ≤ k → 2 ≤ e → 2 ≤ f → e ≠ f →
  Q * e ≤ P * f → 2 * f < k * Q → 2 ^ k < P ^ e → 2 ^ k < Q ^ f → ¬ Nec 2 P Q k e f

/-- The ten pieces together. -/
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

/-- B1 with `f = 1`. -/
lemma noNec_B1 (H : Pieces) {k P e Q : ℕ} (h : CB k P e Q 1) : ¬ Nec 2 P Q k e 1 := by
  have hk : 2 ≤ k := by have := h.cls; have := h.hk; omega
  have he : 2 ≤ e := by have := h.cls; have := h.he; omega
  by_cases hPe : P ≤ e
  · exact H.b1a k P e Q h hk he hPe
  · by_cases he2 : e = 2
    · subst he2; exact H.b1c k P Q h hk
    · exact H.b1b k P e Q h hk (by omega) (by omega)

/-- B2 with `k = 1`, labelled. -/
lemma noNec_B2_lab (H : Pieces) {P e Q f : ℕ} (h : CB 1 P e Q f) (hl : Q * e ≤ P * f) :
    ¬ Nec 2 P Q 1 e f := by
  by_cases h1 : P < 2 * e
  · exact H.b2a P e Q f h hl h1
  · by_cases h2 : Q < 2 * f
    · exact H.b2b P e Q f h hl (by omega) h2
    · exact H.b2c P e Q f h hl (by omega)

/-- B3 with `k, e, f ≥ 2`, labelled. -/
lemma noNec_B3_lab (H : Pieces) {k P e Q f : ℕ} (h : CB k P e Q f) (hk : 2 ≤ k) (he : 2 ≤ e)
    (hf : 2 ≤ f) (hl : Q * e ≤ P * f) : ¬ Nec 2 P Q k e f := by
  by_cases hef : e = f
  · subst hef; exact H.b3eq k P Q e h hk he
  by_cases ha : k * Q ≤ 2 * f
  · exact H.b3a k P e Q f h hk he hf hef hl ha
  by_cases hs : 2 ^ k < P ^ e ∧ 2 ^ k < Q ^ f
  · exact H.b3bii k P e Q f h hk he hf hef hl (by omega) hs.1 hs.2
  · exact H.b3bi k P e Q f h hk he hf hef hl (by omega) hs

/-- **Assembly.** The ten pieces give `ClassBNoNec`. -/
theorem classBNoNec_of_pieces (H : Pieces) : ClassBNoNec := by
  intro k P e Q f h hN
  have hcls := h.cls
  by_cases hf1 : f = 1
  · subst hf1; exact noNec_B1 H h hN
  by_cases he1 : e = 1
  · subst he1; exact noNec_B1 H h.swap (nec_swapPQ hN)
  have he : 2 ≤ e := by have := h.he; omega
  have hf : 2 ≤ f := by have := h.hf; omega
  rcases le_total (Q * e) (P * f) with hl | hl
  · by_cases hk1 : k = 1
    · subst hk1; exact noNec_B2_lab H h hl hN
    · exact noNec_B3_lab H h (by have := h.hk; omega) he hf hl hN
  · by_cases hk1 : k = 1
    · subst hk1; exact noNec_B2_lab H h.swap hl (nec_swapPQ hN)
    · exact noNec_B3_lab H h.swap (by have := h.hk; omega) hf he hl (nec_swapPQ hN)

theorem classBIneqIIS_of_pieces (H : Pieces) : ClassBIneqIIS :=
  classBIneqIIS_of_noNec (classBNoNec_of_pieces H)

end R106.F5Split
