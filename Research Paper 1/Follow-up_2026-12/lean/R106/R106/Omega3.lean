import Mathlib
import R106.Bridge
import R106.Classify

/-!
# Theorem S for every abc triple with `ω(abc) = 3`

`TheoremS lin w` says: for every `z` in the plane `lin · x = 0` with `‖z‖∞ ≤ 1` and
`W z = L₁ > 0`, every `Δ > 0` attained by `W` on `Λ = intPlane lin`, with `M` the minimum of
`‖x‖∞` over `x ∈ Λ`, `W x ≠ 0`, and `λ` the minimum over `Λ ∖ {0}`, we have
`M < (3/2) max(Δ / L₁, λ)`.

* `theoremS_perm`: the statement is invariant under permuting coordinates.
* `theoremS_omega3`: for every `0 < a < b`, `a + b = c`, `gcd(a, b) = 1` with exactly three primes
  dividing `abc`, and **every** ordering `P` of those three primes, `TheoremS` holds for
  Pasten's `lin = linP a b c P` and `w = wP a b P`.

The proof combines the classification (`Classify.lean`), the identification of `linP`/`wP`
with the explicit vectors (`Bridge.lean`), and the family theorems.
-/

namespace R106.Omega3

open R106.GeomThree R106.TheoremSFull R106.Bridge

/-- Theorem S as a property of `(lin, w)`. -/
def TheoremS (lin w : Fin 3 → ℝ) : Prop :=
  ∀ (z u : Fin 3 → ℝ) (L1 Δ M lam : ℝ),
    dot lin z = 0 → supn z ≤ 1 → dot w z = L1 → 0 < L1 →
    u ∈ intPlane lin → dot w u = Δ → 0 < Δ →
    (∃ x ∈ intPlane lin, dot w x ≠ 0 ∧ supn x = M) →
    (∀ x ∈ intPlane lin, dot w x ≠ 0 → M ≤ supn x) →
    (∃ y ∈ intPlane lin, y ≠ 0 ∧ supn y = lam) →
    (∀ y ∈ intPlane lin, y ≠ 0 → lam ≤ supn y) →
    M < 3 / 2 * max (Δ / L1) lam

lemma dot_eq_sum (f x : Fin 3 → ℝ) : dot f x = ∑ i, f i * x i := by
  simp [dot, Fin.sum_univ_three]

lemma dot_perm (σ : Equiv.Perm (Fin 3)) (f x : Fin 3 → ℝ) :
    dot (f ∘ σ) (x ∘ σ) = dot f x := by
  rw [dot_eq_sum, dot_eq_sum]
  exact Equiv.sum_comp σ (fun i => f i * x i)

lemma supn_perm (σ : Equiv.Perm (Fin 3)) (x : Fin 3 → ℝ) : supn (x ∘ σ) = supn x := by
  apply le_antisymm
  · exact supn_le fun i => abs_le_supn x (σ i)
  · apply supn_le
    intro i
    have := abs_le_supn (x ∘ σ) (σ.symm i)
    simpa using this

lemma mem_intPlane_perm (σ : Equiv.Perm (Fin 3)) (lin x : Fin 3 → ℝ) :
    x ∘ σ ∈ intPlane (lin ∘ σ) ↔ x ∈ intPlane lin := by
  rw [mem_intPlane, mem_intPlane, dot_perm]
  constructor
  · rintro ⟨h, h'⟩
    refine ⟨fun i => ?_, h'⟩
    obtain ⟨k, hk⟩ := h (σ.symm i)
    exact ⟨k, by simpa using hk⟩
  · rintro ⟨h, h'⟩
    exact ⟨fun i => h (σ i), h'⟩

lemma comp_symm (σ : Equiv.Perm (Fin 3)) (x : Fin 3 → ℝ) : (x ∘ σ.symm) ∘ σ = x := by
  funext i; simp

lemma comp_ne_zero (σ : Equiv.Perm (Fin 3)) {x : Fin 3 → ℝ} (hx : x ≠ 0) : x ∘ σ ≠ 0 := by
  intro h; apply hx; funext i
  have := congrFun h (σ.symm i); simpa using this

/-- Theorem S is invariant under permuting coordinates. -/
theorem theoremS_perm (σ : Equiv.Perm (Fin 3)) {lin w : Fin 3 → ℝ} (H : TheoremS lin w) :
    TheoremS (lin ∘ σ) (w ∘ σ) := by
  intro z u L1 Δ M lam hz hzK hWz hL1 hu hWu hΔ hM hMmin hlam hlammin
  -- transport everything by `x ↦ x ∘ σ.symm`
  have tr : ∀ x : Fin 3 → ℝ, x ∈ intPlane (lin ∘ σ) ↔ x ∘ σ.symm ∈ intPlane lin := by
    intro x
    have h := mem_intPlane_perm σ.symm (lin ∘ σ) x
    rw [show (lin ∘ σ) ∘ σ.symm = lin from by funext i; simp] at h
    exact h.symm
  have trd : ∀ f x : Fin 3 → ℝ, dot (f ∘ σ) x = dot f (x ∘ σ.symm) := by
    intro f x
    have h := dot_perm σ.symm (f ∘ σ) x
    rw [show (f ∘ σ) ∘ σ.symm = f from by funext i; simp] at h
    exact h.symm
  have trs : ∀ x : Fin 3 → ℝ, supn x = supn (x ∘ σ.symm) := fun x => (supn_perm σ.symm x).symm
  have back : ∀ x : Fin 3 → ℝ, (x ∘ σ) ∘ σ.symm = x := by intro x; funext i; simp
  apply H (z ∘ σ.symm) (u ∘ σ.symm) L1 Δ M lam
  · rw [← trd]; exact hz
  · rw [← trs]; exact hzK
  · rw [← trd]; exact hWz
  · exact hL1
  · exact (tr u).mp hu
  · rw [← trd]; exact hWu
  · exact hΔ
  · obtain ⟨x, hx, hWx, hxM⟩ := hM
    exact ⟨x ∘ σ.symm, (tr x).mp hx, by rw [← trd]; exact hWx, by rw [← trs]; exact hxM⟩
  · intro x hx hWx
    have h1 : x ∘ σ ∈ intPlane (lin ∘ σ) := (mem_intPlane_perm σ lin x).mpr hx
    have h2 : dot (w ∘ σ) (x ∘ σ) ≠ 0 := by rw [dot_perm]; exact hWx
    have := hMmin (x ∘ σ) h1 h2
    rwa [supn_perm] at this
  · obtain ⟨y, hy, hy0, hylam⟩ := hlam
    refine ⟨y ∘ σ.symm, (tr y).mp hy, comp_ne_zero σ.symm hy0, by rw [← trs]; exact hylam⟩
  · intro y hy hy0
    have h1 : y ∘ σ ∈ intPlane (lin ∘ σ) := (mem_intPlane_perm σ lin y).mpr hy
    have := hlammin (y ∘ σ) h1 (comp_ne_zero σ hy0)
    rwa [supn_perm] at this

lemma linP_comp (a b c : ℕ) (P : Fin 3 → ℕ) (σ : Equiv.Perm (Fin 3)) :
    linP a b c (P ∘ σ) = linP a b c P ∘ σ := rfl

lemma wP_comp (a b : ℕ) (P : Fin 3 → ℕ) (σ : Equiv.Perm (Fin 3)) :
    wP a b (P ∘ σ) = wP a b P ∘ σ := rfl

/-- Two injective enumerations of the same three-element set differ by a permutation. -/
lemma exists_perm {P Q : Fin 3 → ℕ} (hP : Function.Injective P) (hQ : Function.Injective Q)
    (h : Set.range P = Set.range Q) : ∃ σ : Equiv.Perm (Fin 3), P = Q ∘ σ := by
  refine ⟨(Equiv.ofInjective P hP).trans ((Set.equivOfEq h).trans (Equiv.ofInjective Q hQ).symm),
    ?_⟩
  funext i
  simp only [Function.comp_apply, Equiv.trans_apply]
  rw [Equiv.apply_ofInjective_symm hQ]
  simp

/-- **Theorem S for every abc triple with `ω(abc) = 3`**, with Pasten's `lin` and `w` and any
ordering `P` of the three primes of `abc`. -/
theorem theoremS_omega3 (a b c : ℕ) (ha : 0 < a) (hab : a < b) (hsum : a + b = c)
    (hcop : Nat.Coprime a b) (h3 : (a * b * c).primeFactors.card = 3)
    (P : Fin 3 → ℕ) (hPinj : Function.Injective P)
    (hPrange : ∀ p, p ∈ (a * b * c).primeFactors ↔ ∃ i, P i = p) :
    TheoremS (linP a b c P) (wP a b P) := by
  have ha0 : a ≠ 0 := by omega
  have hb0 : b ≠ 0 := by omega
  have hc0 : c ≠ 0 := by omega
  have habc : a * b * c ≠ 0 := mul_ne_zero (mul_ne_zero ha0 hb0) hc0
  -- reduce to a canonical ordering `Q` given by the classification
  suffices key : ∃ Q : Fin 3 → ℕ, Function.Injective Q ∧
      (∀ p, p ∈ (a * b * c).primeFactors ↔ ∃ i, Q i = p) ∧ TheoremS (linP a b c Q) (wP a b Q) by
    obtain ⟨Q, hQinj, hQrange, hS⟩ := key
    have hr : Set.range P = Set.range Q := by
      ext p; simp only [Set.mem_range]; rw [← hPrange, hQrange]
    obtain ⟨σ, rfl⟩ := exists_perm hPinj hQinj hr
    rw [linP_comp, wP_comp]
    exact theoremS_perm σ hS
  have inj3 : ∀ x y z : ℕ, x ≠ y → x ≠ z → y ≠ z → Function.Injective ![x, y, z] := by
    intro x y z hxy hxz hyz i j hij
    fin_cases i <;> fin_cases j <;> simp_all [eq_comm]
  rcases R106.Classify.classify a b c ha hab hsum hcop h3 with
    ⟨p, q, s, α, β, γ, hp, hq, hs, hpq, hps, hqs, hα, hβ, hγ, rfl, rfl, rfl⟩ |
    ⟨rfl, q, r, s, β, ρ, σ, hq, hr, hs, hqr, hqs, hrs, hβ, hρ, hσ, rfl, rfl⟩ |
    ⟨rfl, q, r, s, β, ρ, σ, hq, hr, hs, hqr, hqs, hrs, hβ, hρ, hσ, rfl, rfl⟩
  · refine ⟨![p, q, s], inj3 p q s hpq hps hqs, ?_, ?_⟩
    · intro x
      rw [Nat.mem_primeFactors]
      constructor
      · rintro ⟨hx, hdvd, -⟩
        rcases (Nat.Prime.dvd_mul hx).mp hdvd with h | h
        · rcases (Nat.Prime.dvd_mul hx).mp h with h | h
          · exact ⟨0, by simpa using ((Nat.prime_dvd_prime_iff_eq hx hp).mp
              (hx.dvd_of_dvd_pow h)).symm⟩
          · exact ⟨1, by simpa using ((Nat.prime_dvd_prime_iff_eq hx hq).mp
              (hx.dvd_of_dvd_pow h)).symm⟩
        · exact ⟨2, by simpa using ((Nat.prime_dvd_prime_iff_eq hx hs).mp
            (hx.dvd_of_dvd_pow h)).symm⟩
      · rintro ⟨i, rfl⟩
        refine ⟨?_, ?_, habc⟩
        · fin_cases i <;> simpa
        · fin_cases i
          · exact Dvd.dvd.mul_right (Dvd.dvd.mul_right (dvd_pow_self p (by omega)) _) _
          · exact Dvd.dvd.mul_right (Dvd.dvd.mul_left (dvd_pow_self q (by omega)) _) _
          · exact Dvd.dvd.mul_left (dvd_pow_self s (by omega)) _
    · intro z u L1 Δ M lam
      exact theoremS_family2_pasten p q s α β γ hp hq hs hpq hps hqs hα hβ hγ hsum z u L1 Δ M lam
  · refine ⟨![q, r, s], inj3 q r s hqr hqs hrs, ?_, ?_⟩
    · intro x
      rw [Nat.mem_primeFactors]
      constructor
      · rintro ⟨hx, hdvd, -⟩
        rcases (Nat.Prime.dvd_mul hx).mp hdvd with h | h
        · rcases (Nat.Prime.dvd_mul hx).mp h with h | h
          · exact absurd (Nat.le_of_dvd one_pos h) (by have := hx.two_le; omega)
          · exact ⟨0, by simpa using ((Nat.prime_dvd_prime_iff_eq hx hq).mp
              (hx.dvd_of_dvd_pow h)).symm⟩
        · rcases (Nat.Prime.dvd_mul hx).mp h with h | h
          · exact ⟨1, by simpa using ((Nat.prime_dvd_prime_iff_eq hx hr).mp
              (hx.dvd_of_dvd_pow h)).symm⟩
          · exact ⟨2, by simpa using ((Nat.prime_dvd_prime_iff_eq hx hs).mp
              (hx.dvd_of_dvd_pow h)).symm⟩
      · rintro ⟨i, rfl⟩
        refine ⟨?_, ?_, habc⟩
        · fin_cases i <;> simpa
        · fin_cases i
          · exact Dvd.dvd.mul_right (Dvd.dvd.mul_left (dvd_pow_self q (by omega)) _) _
          · exact Dvd.dvd.mul_left (Dvd.dvd.mul_right (dvd_pow_self r (by omega)) _) _
          · exact Dvd.dvd.mul_left (Dvd.dvd.mul_left (dvd_pow_self s (by omega)) _) _
    · intro z u L1 Δ M lam
      exact theoremS_family1a_pasten q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum z u L1 Δ M lam
  · refine ⟨![q, r, s], inj3 q r s hqr hqs hrs, ?_, ?_⟩
    · intro x
      rw [Nat.mem_primeFactors]
      constructor
      · rintro ⟨hx, hdvd, -⟩
        rcases (Nat.Prime.dvd_mul hx).mp hdvd with h | h
        · rcases (Nat.Prime.dvd_mul hx).mp h with h | h
          · exact absurd (Nat.le_of_dvd one_pos h) (by have := hx.two_le; omega)
          · rcases (Nat.Prime.dvd_mul hx).mp h with h | h
            · exact ⟨0, by simpa using ((Nat.prime_dvd_prime_iff_eq hx hq).mp
                (hx.dvd_of_dvd_pow h)).symm⟩
            · exact ⟨1, by simpa using ((Nat.prime_dvd_prime_iff_eq hx hr).mp
                (hx.dvd_of_dvd_pow h)).symm⟩
        · exact ⟨2, by simpa using ((Nat.prime_dvd_prime_iff_eq hx hs).mp
            (hx.dvd_of_dvd_pow h)).symm⟩
      · rintro ⟨i, rfl⟩
        refine ⟨?_, ?_, habc⟩
        · fin_cases i <;> simpa
        · fin_cases i
          · exact Dvd.dvd.mul_right (Dvd.dvd.mul_left
              (Dvd.dvd.mul_right (dvd_pow_self q (by omega)) _) _) _
          · exact Dvd.dvd.mul_right (Dvd.dvd.mul_left
              (Dvd.dvd.mul_left (dvd_pow_self r (by omega)) _) _) _
          · exact Dvd.dvd.mul_left (dvd_pow_self s (by omega)) _
    · intro z u L1 Δ M lam
      exact theoremS_family1b_pasten q r s β ρ σ hq hr hs hqr hqs hrs hβ hρ hσ hsum z u L1 Δ M lam

/-! ### The `a ↔ b` symmetry: dropping `a < b` -/

lemma dot_neg_left (f x : Fin 3 → ℝ) : dot (-f) x = -dot f x := by
  simp only [dot, Pi.neg_apply]; ring

lemma dot_neg_right (f x : Fin 3 → ℝ) : dot f (-x) = -dot f x := by
  simp only [dot, Pi.neg_apply]; ring

lemma supn_neg (x : Fin 3 → ℝ) : supn (-x) = supn x := by
  simp [supn, abs_neg]

/-- Theorem S is unchanged when `w` is replaced by `-w`. -/
theorem theoremS_neg {lin w : Fin 3 → ℝ} (H : TheoremS lin w) : TheoremS lin (-w) := by
  intro z u L1 Δ M lam hz hzK hWz hL1 hu hWu hΔ hM hMmin hlam hlammin
  apply H (-z) (-u) L1 Δ M lam
  · rw [dot_neg_right, hz, neg_zero]
  · rwa [supn_neg]
  · rw [dot_neg_right, ← dot_neg_left]; exact hWz
  · exact hL1
  · exact (intPlane lin).neg_mem hu
  · rw [dot_neg_right, ← dot_neg_left]; exact hWu
  · exact hΔ
  · obtain ⟨x, hx, hWx, hxM⟩ := hM
    exact ⟨x, hx, fun h => hWx (by rw [dot_neg_left, h, neg_zero]), hxM⟩
  · intro x hx hWx
    exact hMmin x hx (by rw [dot_neg_left]; exact neg_ne_zero.mpr hWx)
  · exact hlam
  · exact hlammin

lemma linP_swap (a b c : ℕ) (P : Fin 3 → ℕ) : linP b a c P = linP a b c P := by
  funext i; simp only [linP]; ring

lemma wP_swap (a b : ℕ) (P : Fin 3 → ℕ) : wP b a P = -wP a b P := by
  funext i; simp only [wP, Pi.neg_apply]; ring

/-- **Theorem S for every abc triple with `ω(abc) = 3`**, without the normalisation `a < b`. -/
theorem theoremS_omega3' (a b c : ℕ) (ha : 0 < a) (hb : 0 < b) (hsum : a + b = c)
    (hcop : Nat.Coprime a b) (h3 : (a * b * c).primeFactors.card = 3)
    (P : Fin 3 → ℕ) (hPinj : Function.Injective P)
    (hPrange : ∀ p, p ∈ (a * b * c).primeFactors ↔ ∃ i, P i = p) :
    TheoremS (linP a b c P) (wP a b P) := by
  rcases lt_trichotomy a b with hab | rfl | hab
  · exact theoremS_omega3 a b c ha hab hsum hcop h3 P hPinj hPrange
  · -- `a = b` and coprime force `a = b = 1`, `c = 2`: only one prime
    have h1 : a = 1 := by simpa using hcop
    subst h1; subst hsum
    norm_num at h3
  · have h3' : (b * a * c).primeFactors.card = 3 := by rwa [mul_comm b a]
    have hr : ∀ p, p ∈ (b * a * c).primeFactors ↔ ∃ i, P i = p := by
      intro p; rw [mul_comm b a]; exact hPrange p
    have H := theoremS_omega3 b a c hb hab (by omega) hcop.symm h3' P hPinj hr
    rw [linP_swap, wP_swap] at H
    have H' := theoremS_neg H
    rwa [neg_neg] at H'

/-! ### Non-vacuity: the hypotheses of `TheoremS` can be met -/

/-- If the plane contains a `z` with `‖z‖∞ ≤ 1`, `W z > 0` and `Λ` contains a `u` with `W u > 0`,
then values `L₁, Δ, M, λ` satisfying **all** hypotheses of `TheoremS` exist (the minima are
attained). So `TheoremS lin w` is not vacuous for such `(lin, w)`. -/
theorem hyps_satisfiable (lin w z u : Fin 3 → ℝ) (hz : dot lin z = 0) (hzK : supn z ≤ 1)
    (hWz : 0 < dot w z) (hu : u ∈ intPlane lin) (hWu : 0 < dot w u) :
    ∃ L1 Δ M lam : ℝ, dot lin z = 0 ∧ supn z ≤ 1 ∧ dot w z = L1 ∧ 0 < L1 ∧
      u ∈ intPlane lin ∧ dot w u = Δ ∧ 0 < Δ ∧
      (∃ x ∈ intPlane lin, dot w x ≠ 0 ∧ supn x = M) ∧
      (∀ x ∈ intPlane lin, dot w x ≠ 0 → M ≤ supn x) ∧
      (∃ y ∈ intPlane lin, y ≠ 0 ∧ supn y = lam) ∧
      (∀ y ∈ intPlane lin, y ≠ 0 → lam ≤ supn y) := by
  obtain ⟨x, ⟨hx, hWx⟩, hxmin⟩ := exists_min_supn
    (fun x => x ∈ intPlane lin ∧ dot w x ≠ 0) (fun x h => h.1.1) ⟨u, hu, hWu.ne'⟩
  have hu0 : u ≠ 0 := by rintro rfl; simp [dot] at hWu
  obtain ⟨y, ⟨hy, hy0⟩, hymin⟩ := exists_min_supn (fun y => y ∈ intPlane lin ∧ y ≠ 0)
    (fun y h => h.1.1) ⟨u, hu, hu0⟩
  exact ⟨_, _, supn x, supn y, hz, hzK, rfl, hWz, hu, rfl, hWu, ⟨x, hx, hWx, rfl⟩,
    fun x' hx' hWx' => hxmin x' ⟨hx', hWx'⟩, ⟨y, hy, hy0, rfl⟩,
    fun y' hy' hy0' => hymin y' ⟨hy', hy0'⟩⟩

/-- Concrete instance `2 + 25 = 27` (primes ordered `2, 5, 3`): `lin = (1, 10, -27)`,
`w = (-25, 20, 0)`; `z = (-1, 1, 1/3)` and `u = (-10, 1, 0)` witness the hypotheses. -/
example : ∃ z u : Fin 3 → ℝ, dot (linP 2 25 27 ![2, 5, 3]) z = 0 ∧ supn z ≤ 1 ∧
    0 < dot (wP 2 25 ![2, 5, 3]) z ∧ u ∈ intPlane (linP 2 25 27 ![2, 5, 3]) ∧
    0 < dot (wP 2 25 ![2, 5, 3]) u := by
  have h2 : linP 2 25 27 ![2, 5, 3] = ![1, 10, -27] := by
    have := linP_family2 (p := 2) (q := 5) (s := 3) (α := 1) (β := 2) (γ := 3)
      Nat.prime_two (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
      (by norm_num) (by norm_num) (by norm_num)
    norm_num at this
    rw [this]; funext i; fin_cases i <;> simp [R106.Family2.lin2] <;> norm_num
  have hw : wP 2 25 ![2, 5, 3] = ![-25, 20, 0] := by
    have := wP_family2 (p := 2) (q := 5) (s := 3) (α := 1) (β := 2) 3 Nat.prime_two (by norm_num)
      (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    norm_num at this
    rw [this]; funext i; fin_cases i <;> simp [R106.Family2.w2] <;> norm_num
  refine ⟨![-1, 1, 1/3], ![-10, 1, 0], ?_, ?_, ?_, ?_, ?_⟩
  · rw [h2]; simp [dot]; norm_num
  · simp [supn, abs_of_pos]; norm_num [abs_of_pos]
  · rw [hw]; simp [dot]; norm_num
  · rw [h2, mem_intPlane]
    refine ⟨fun i => ?_, by simp [dot]⟩
    fin_cases i
    · exact ⟨-10, by simp⟩
    · exact ⟨1, by simp⟩
    · exact ⟨0, by simp⟩
  · rw [hw]; simp [dot]; norm_num

end R106.Omega3
