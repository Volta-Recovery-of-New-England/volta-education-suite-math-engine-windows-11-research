import R106.F5Split
import R106.Fam1Red

/-!
# F5 toolkit for the case files (follow-up, 2026-12-02)

* `necB`: an exact Boolean evaluator of `Nec 2 P Q k e f`, for kernel checks
  (`decide +kernel`); `necB_false` turns `necB … = false` into `¬ Nec …`.
* `cforms`: the per-member real forms (`RForms`) for a canonical configuration, plus
  `1 ≤ K ≤ Kb k e f`.
* Re-exported from the F4 files: `R106.Fam1Chk.iroot`, `R106.Fam1Chk.rootOk`, and
  `R106.Fam1Red.rootOk_sound` (an exact `e`-th root is found, or a bracket certifies that none exists).
-/

namespace R106.F5Kit
open R106.ClosedF2 R106.Unique R106.F5Glue R106.F5Sym R106.F5Base R106.F5Top

/-- Exact Boolean evaluator of `Nec 2 P Q k e f`. -/
def necB (k P e Q f : ℕ) : Bool :=
  let σ1 := max3 (vaF 2 P Q k e f) (vbF 2 P Q k e f) (vcF 2 P Q k e f)
  let σ2 := med3N (vaF 2 P Q k e f) (vbF 2 P Q k e f) (vcF 2 P Q k e f)
  let G := gF 2 P Q k e f * TF 2 P Q k e f * σ1
  let A := AAA 2 P Q k e f
  decide (115 * σ1 ≤ 589 * σ2 ∧
    115 * A ≤ 352 * G * V1 2 P Q k e f ∧
    115 * A ≤ 352 * G * V2 2 P Q k e f ∧
    115 * A ≤ 352 * G * V3 2 P Q k e f ∧
    (467 * G * V1 2 P Q k e f ≤ 704 * A ∨
     467 * G * V2 2 P Q k e f ≤ 704 * A ∨
     467 * G * V3 2 P Q k e f ≤ 704 * A))

theorem necB_false {k P e Q f : ℕ} (h : necB k P e Q f = false) : ¬ Nec 2 P Q k e f := by
  intro hN
  unfold necB at h
  simp only [decide_eq_false_iff_not] at h
  exact h hN

/-- Sanity check of the evaluator on `2 + 25 = 27` (A″ bound 47/45 < 819/704). -/
example : necB 1 5 2 3 3 = false := by decide +kernel

/-- Per-member real forms and `K` bounds for a canonical configuration. -/
theorem cforms {k P e Q f : ℕ} (h : CB k P e Q f) (hN : Nec 2 P Q k e f) :
    RForms 2 P Q k e f ∧ 1 ≤ Kc 2 P Q k e f ∧ Kc 2 P Q k e f ≤ Kb k e f :=
  ⟨rforms (by norm_num) h.hP.pos h.hQ.pos h.hk h.he h.hf hN,
    Kc_pos h.hP.pos h.hQ.pos h.hk h.he h.hf,
    Kc_le_Kb h.hP h.hQ h.hP2 h.hQ2 h.hPQ h.hk h.he h.hf⟩

/-- `N = A·R` for each member, in ℝ. -/
lemma pow_AR {P e : ℕ} (he : 1 ≤ e) : ((P : ℝ) ^ e) = (Am P e : ℝ) * Rr P e := by
  have := pow_eq_A_R (P := P) he
  push_cast at this
  exact this

end R106.F5Kit
