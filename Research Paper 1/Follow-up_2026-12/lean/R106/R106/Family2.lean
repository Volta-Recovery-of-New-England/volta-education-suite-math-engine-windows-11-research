import Mathlib
import R106.TheoremSFull

/-!
# Theorem S, family (2), on the actual lattice

`a = p^α`, `b = q^β`, `c = s^γ`, `a + b = c`, with `p, q, s` distinct primes and
`α, β, γ ≥ 1`. The derivation coefficients are `A = α p^(α-1)`, `B = β q^(β-1)`,
`C = γ s^(γ-1)`. Then `lin = (A, B, -C)`, `w = (-b A, a B, 0)` and `Λ = intPlane lin`.

`hno_family2` rules out the equality configuration of `TheoremSFull.reduction`.
It assumes nothing about dominance, about which coordinates attain the maximum, or about the
exponent split. All of these are derived:

* `Λ₀` is the line through `d = (pβγ, qαγ, sαβ)`; this is `kernel_line`.
* The two maximal coordinates `i ≠ k` of `y ∈ Λ₀` force `d_i = d_k`, hence an exponent split
  (`TheoremS.exponent_split`), and `d_j ≤ d_i` gives the inequality of Lemma R.
* The signs of `z` give `L₁ = 2Km`, where `K` is the product of two of `a, b, c`.
* `λ` is at most the norm of an explicit vector of `Λ₀`. When that vector is `(1, 1, 1)`, `M`
  would equal `3/2`, which is impossible for an integer.
* Otherwise Lemma V, `delta_dvd` and `theoremS_family2_p` / `theoremS_family2_s` give the
  contradiction.

`theoremS_family2` is Theorem S for family (2). It holds for every admissible `z` (in
particular the maximiser that defines `L₁`) and every `Δ > 0` in `W(Λ)` (in particular the
generator).
-/

namespace R106.Family2

open R106.GeomThree R106.TheoremSFull

/-- `lin = (A, B, -C)`. -/
noncomputable def lin2 (p q s α β γ : ℕ) : Fin 3 → ℝ :=
  ![(α : ℝ) * (p : ℝ) ^ (α - 1), (β : ℝ) * (q : ℝ) ^ (β - 1), -((γ : ℝ) * (s : ℝ) ^ (γ - 1))]

/-- `w = (-b A, a B, 0)`. -/
noncomputable def w2 (p q s α β γ : ℕ) : Fin 3 → ℝ :=
  ![-((q : ℝ) ^ β * ((α : ℝ) * (p : ℝ) ^ (α - 1))), (p : ℝ) ^ α * ((β : ℝ) * (q : ℝ) ^ (β - 1)), 0]

lemma dot_lin2 (p q s α β γ : ℕ) (x : Fin 3 → ℝ) : dot (lin2 p q s α β γ) x =
    (α : ℝ) * (p : ℝ) ^ (α - 1) * x 0 + (β : ℝ) * (q : ℝ) ^ (β - 1) * x 1
      - (γ : ℝ) * (s : ℝ) ^ (γ - 1) * x 2 := by
  simp [dot, lin2]; ring

lemma dot_w2 (p q s α β γ : ℕ) (x : Fin 3 → ℝ) : dot (w2 p q s α β γ) x =
    -((q : ℝ) ^ β * ((α : ℝ) * (p : ℝ) ^ (α - 1))) * x 0
      + (p : ℝ) ^ α * ((β : ℝ) * (q : ℝ) ^ (β - 1)) * x 1 := by
  simp [dot, w2]

/-- The two other expressions of `W` on the plane. -/
lemma W_id (A B C a b c x0 x1 x2 : ℝ) (hs : a + b = c) (hl : A * x0 + B * x1 - C * x2 = 0) :
    -(b * A) * x0 + a * B * x1 = c * B * x1 - b * C * x2 ∧
    -(b * A) * x0 + a * B * x1 = a * C * x2 - c * A * x0 :=
  ⟨by linear_combination (-b) * hl + (B * x1) * hs, by linear_combination a * hl - (A * x0) * hs⟩

lemma opp_sign (zi zk yi yk : ℝ) (hzi : |zi| = 1) (hzk : |zk| = 1) (h1 : 0 < zi * yi)
    (h2 : zk * yk < 0) (h3 : 0 < yi * yk) : zk = -zi := by
  rcases (abs_eq zero_le_one).mp hzi with h | h <;>
    rcases (abs_eq zero_le_one).mp hzk with h' | h' <;> subst h h' <;>
    first | (exfalso; nlinarith [mul_neg_of_pos_of_neg h1 h2]) | norm_num

lemma vec_int (a b c : ℕ) : ∀ i, ∃ k : ℤ, (![(a : ℝ), (b : ℝ), (c : ℝ)] : Fin 3 → ℝ) i = k := by
  intro i
  fin_cases i
  exacts [⟨a, by simp⟩, ⟨b, by simp⟩, ⟨c, by simp⟩]

lemma vec_ne_zero (x y z : ℝ) (hy : y ≠ 0) : (![x, y, z] : Fin 3 → ℝ) ≠ 0 := fun h =>
  hy (by simpa using congrFun h 1)

lemma supn_vec (x y z : ℝ) : supn ![x, y, z] = max |x| (max |y| |z|) := rfl

lemma supn_vec_le (x y : ℕ) (h : x ≤ y) : supn ![(x : ℝ), (y : ℝ), (y : ℝ)] = y := by
  rw [supn_vec]; simp only [Nat.abs_cast, max_self]
  exact max_eq_right (by exact_mod_cast h)

lemma supn_vec_le' (x y : ℕ) (h : x ≤ y) : supn ![(y : ℝ), (x : ℝ), (y : ℝ)] = y := by
  rw [supn_vec]; simp only [Nat.abs_cast]
  rw [max_eq_right (show (x : ℝ) ≤ y by exact_mod_cast h), max_self]

lemma supn_vec_le'' (x y : ℕ) (h : x ≤ y) : supn ![(y : ℝ), (y : ℝ), (x : ℝ)] = y := by
  rw [supn_vec]; simp only [Nat.abs_cast]
  rw [max_eq_left (show (x : ℝ) ≤ y by exact_mod_cast h), max_self]

/-- `p^(e-1)` divides `n` when `n` contains `p^e` or `e p^(e-1)` as a factor. -/
lemma pow_pred_dvd_pow (p e : ℕ) : (p : ℤ) ^ (e - 1) ∣ (p : ℤ) ^ e :=
  pow_dvd_pow _ (Nat.sub_le _ _)

lemma coprime3 (p q s : ℕ) (hp : p.Prime) (hq : q.Prime) (hs : s.Prime) (hpq : p ≠ q)
    (hps : p ≠ s) (x y : ℕ) : IsCoprime (p : ℤ) ((s : ℤ) ^ x * (q : ℤ) ^ y) := by
  have h : Nat.Coprime p (s ^ x * q ^ y) :=
    Nat.Coprime.mul_right (Nat.Coprime.pow_right _ ((Nat.coprime_primes hp hs).mpr hps))
      (Nat.Coprime.pow_right _ ((Nat.coprime_primes hp hq).mpr hpq))
  have := Nat.isCoprime_iff_coprime.mpr h
  push_cast at this
  exact this

set_option maxHeartbeats 2000000 in
/-- **Family (2): there is no equality configuration.** -/
theorem hno_family2 (p q s α β γ : ℕ) (hp : p.Prime) (hq : q.Prime) (hs : s.Prime)
    (hpq : p ≠ q) (hps : p ≠ s) (hqs : q ≠ s) (hα : 1 ≤ α) (hβ : 1 ≤ β) (hγ : 1 ≤ γ)
    (hsum : p ^ α + q ^ β = s ^ γ)
    (z u : Fin 3 → ℝ) (L1 Δ M lam : ℝ)
    (hz : dot (lin2 p q s α β γ) z = 0) (hWz : dot (w2 p q s α β γ) z = L1) (hL1 : 0 < L1)
    (hu : u ∈ intPlane (lin2 p q s α β γ)) (hWu : dot (w2 p q s α β γ) u = Δ)
    (hM : ∃ x ∈ intPlane (lin2 p q s α β γ), dot (w2 p q s α β γ) x ≠ 0 ∧ supn x = M)
    (hlammin : ∀ y ∈ intPlane (lin2 p q s α β γ), y ≠ 0 → lam ≤ supn y) :
    ∀ y ∈ intPlane (lin2 p q s α β γ), y ≠ 0 → dot (w2 p q s α β γ) y = 0 → supn y = lam →
      Δ / L1 = lam → M = Δ / L1 + lam / 2 → ∀ i k : Fin 3, i ≠ k → |y i| = supn y →
      |y k| = supn y → |z i| = 1 → |z k| = 1 → 0 < z i * y i → z k * y k < 0 → False := by
  intro y hy hy0 hWy hylam hLl hMeq i k hik hyi hyk hzi hzk hzyi hzyk
  -- positivity
  have hp0 : (0 : ℝ) < p := by exact_mod_cast hp.pos
  have hq0 : (0 : ℝ) < q := by exact_mod_cast hq.pos
  have hs0 : (0 : ℝ) < s := by exact_mod_cast hs.pos
  have hα0 : (0 : ℝ) < α := by exact_mod_cast (show 0 < α by omega)
  have hβ0 : (0 : ℝ) < β := by exact_mod_cast (show 0 < β by omega)
  have hγ0 : (0 : ℝ) < γ := by exact_mod_cast (show 0 < γ by omega)
  have ha : (0 : ℝ) < (p : ℝ) ^ α := pow_pos hp0 _
  have hb : (0 : ℝ) < (q : ℝ) ^ β := pow_pos hq0 _
  have hc : (0 : ℝ) < (s : ℝ) ^ γ := pow_pos hs0 _
  have hApos : (0 : ℝ) < (α : ℝ) * (p : ℝ) ^ (α - 1) := mul_pos hα0 (pow_pos hp0 _)
  -- the identities `A p = α a`, `B q = β b`, `C s = γ c`, `a + b = c`
  have hA : (α : ℝ) * (p : ℝ) ^ (α - 1) * p = α * (p : ℝ) ^ α := by
    rw [mul_assoc, pow_sub_one_mul (by omega)]
  have hB : (β : ℝ) * (q : ℝ) ^ (β - 1) * q = β * (q : ℝ) ^ β := by
    rw [mul_assoc, pow_sub_one_mul (by omega)]
  have hC : (γ : ℝ) * (s : ℝ) ^ (γ - 1) * s = γ * (s : ℝ) ^ γ := by
    rw [mul_assoc, pow_sub_one_mul (by omega)]
  have hsumR : (p : ℝ) ^ α + (q : ℝ) ^ β = (s : ℝ) ^ γ := by exact_mod_cast hsum
  -- name the atoms
  generalize hAd : (α : ℝ) * (p : ℝ) ^ (α - 1) = A at hA hApos
  generalize hBd : (β : ℝ) * (q : ℝ) ^ (β - 1) = B at hB
  generalize hCd : (γ : ℝ) * (s : ℝ) ^ (γ - 1) = C at hC
  generalize had : (p : ℝ) ^ α = a at hA ha hsumR
  generalize hbd : (q : ℝ) ^ β = b at hB hb hsumR
  generalize hcd : (s : ℝ) ^ γ = c at hC hc hsumR
  have plane : ∀ x : Fin 3 → ℝ, dot (lin2 p q s α β γ) x = A * x 0 + B * x 1 - C * x 2 := by
    intro x; rw [dot_lin2, hAd, hBd, hCd]
  have wdef : ∀ x : Fin 3 → ℝ, dot (w2 p q s α β γ) x = -(b * A) * x 0 + a * B * x 1 := by
    intro x; rw [dot_w2, hAd, hBd, had, hbd]
  have hzl := hz; rw [plane] at hzl
  have hWz' := hWz; rw [wdef] at hWz'
  have hul := hu.2; rw [plane] at hul
  have hWu' := hWu; rw [wdef] at hWu'
  -- integer data
  obtain ⟨n, hn⟩ := supn_int hy.1
  have hlamn : lam = n := by rw [← hylam, hn]
  have hn1 : 1 ≤ n := by
    have := one_le_supn_int hy.1 hy0; rw [hn] at this; exact_mod_cast this
  obtain ⟨x, hx, -, hxM⟩ := hM
  obtain ⟨N, hN⟩ := supn_int hx.1
  have hΔlam : Δ = lam * L1 := by rw [← hLl]; field_simp
  have hMlam : (N : ℝ) = lam + lam / 2 := by rw [← hN, hxM, hMeq, hLl]
  have hlam1 : lam ≤ 1 → False := by
    intro h
    have h1 : (1 : ℝ) ≤ lam := by rw [hlamn]; exact_mod_cast hn1
    have hl : lam = 1 := le_antisymm h h1
    have : (2 * N : ℝ) = 3 := by rw [hMlam, hl]; norm_num
    have : 2 * N = 3 := by exact_mod_cast this
    omega
  obtain ⟨k0, hk0⟩ := hu.1 0
  obtain ⟨k1, hk1⟩ := hu.1 1
  obtain ⟨k2, hk2⟩ := hu.1 2
  -- `Λ₀` is the line through `d`
  set d : Fin 3 → ℝ := ![(p : ℝ) * β * γ, (q : ℝ) * α * γ, (s : ℝ) * α * β] with hd
  have hd0 : d 0 = (p : ℝ) * β * γ := rfl
  have hd1 : d 1 = (q : ℝ) * α * γ := rfl
  have hd2 : d 2 = (s : ℝ) * α * β := rfl
  have hdpos : ∀ j, 0 < d j := by
    intro j; fin_cases j
    · exact mul_pos (mul_pos hp0 hβ0) hγ0
    · exact mul_pos (mul_pos hq0 hα0) hγ0
    · exact mul_pos (mul_pos hs0 hα0) hβ0
  have hdl : dot (lin2 p q s α β γ) d = 0 := by
    rw [plane, hd0, hd1, hd2]
    linear_combination (β * γ : ℝ) * hA + (α * γ : ℝ) * hB - (α * β : ℝ) * hC
      + (α * β * γ : ℝ) * hsumR
  have hdw : dot (w2 p q s α β γ) d = 0 := by
    rw [wdef, hd0, hd1]
    linear_combination (-b * β * γ : ℝ) * hA + (a * α * γ : ℝ) * hB
  have hlin : lin2 p q s α β γ ≠ 0 := by
    intro h
    have h0 := congrFun h 0
    have e : lin2 p q s α β γ 0 = A := by rw [← hAd]; rfl
    rw [e, Pi.zero_apply] at h0
    exact hApos.ne' h0
  obtain ⟨t, ht⟩ := kernel_line _ _ z y d hlin hz (by rw [hWz]; exact hL1.ne') hy.2 hWy hdl hdw
    (fun h => (hdpos 0).ne' (by rw [h]; rfl))
  have hyj : ∀ j, y j = t * d j := fun j => by rw [ht]; rfl
  have ht0 : t ≠ 0 := by rintro rfl; apply hy0; rw [ht, zero_smul]
  have htpos : 0 < |t| := abs_pos.mpr ht0
  have habs : ∀ j, |y j| = |t| * d j := fun j => by
    rw [hyj, abs_mul, abs_of_pos (hdpos j)]
  have hdik : d i = d k := by
    have := hyi.trans hyk.symm
    rw [habs, habs] at this
    exact mul_left_cancel₀ htpos.ne' this
  have hdj : ∀ j, d j ≤ d i := fun j => by
    have h := abs_le_supn y j
    rw [← hyi, habs, habs] at h
    exact le_of_mul_le_mul_left h htpos
  have hzopp : z k = -z i := by
    refine opp_sign _ _ (y i) (y k) hzi hzk hzyi hzyk ?_
    rw [hyj i, hyj k]
    have := mul_pos (mul_self_pos.mpr ht0) (mul_pos (hdpos i) (hdpos k))
    linarith [show t * d i * (t * d k) = t * t * (d i * d k) by ring]
  ------------------------------------------------------------------------------------------
  -- pair `{q, s}` (coordinates 1, 2): `β = q m`, `γ = s m`, `p m ≤ α`
  have case12 : d 1 = d 2 → d 0 ≤ d 1 → z 2 = -z 1 → |z 1| = 1 → False := by
    intro e hle hz21 hz1
    rw [hd1, hd2] at e; rw [hd0, hd1] at hle
    have hsplit : β * s = γ * q := by
      have h : ((β * s : ℕ) : ℝ) = ((γ * q : ℕ) : ℝ) := by
        push_cast; apply mul_left_cancel₀ hα0.ne'; linear_combination -e
      exact_mod_cast h
    obtain ⟨m, rfl, rfl⟩ := TheoremS.exponent_split q s β γ hq hs hqs hsplit
    have hm : 1 ≤ m := by
      rcases Nat.eq_zero_or_pos m with h | h
      · subst h; simp at hβ
      · exact h
    have hm0 : (0 : ℝ) < m := by exact_mod_cast hm
    push_cast at hle hB hC
    have hpm : p * m ≤ α := by
      have h : ((p * m * (q * (s * m)) : ℕ) : ℝ) ≤ ((α * (q * (s * m)) : ℕ) : ℝ) := by
        push_cast; linarith [show (p : ℝ) * (q * m) * (s * m) = p * m * (q * (s * m)) by ring,
          show (q : ℝ) * α * (s * m) = α * (q * (s * m)) by ring]
      exact Nat.le_of_mul_le_mul_right (by exact_mod_cast h)
        (Nat.mul_pos hq.pos (Nat.mul_pos hs.pos hm))
    have hBm : B = m * b := by
      apply mul_right_cancel₀ hq0.ne'; linear_combination hB
    have hCm : C = m * c := by
      apply mul_right_cancel₀ hs0.ne'; linear_combination hC
    have hK : 0 < m * b * c := by positivity
    have hL1v : L1 = 2 * (m * b * c) * z 1 := by
      rw [← hWz', (W_id A B C a b c _ _ _ hsumR hzl).1, hBm, hCm, hz21]; ring
    have hz1v : z 1 = 1 := by
      rcases (abs_eq zero_le_one).mp hz1 with h | h
      · exact h
      · exfalso; rw [h] at hL1v; nlinarith
    have hΔv : Δ = m * b * c * ((k1 : ℝ) - k2) := by
      rw [← hWu', (W_id A B C a b c _ _ _ hsumR hul).1, hBm, hCm, hk1, hk2]; ring
    have hδZ : k1 - k2 = 2 * (n : ℤ) := by
      have h : (m * b * c) * ((k1 - k2 : ℤ) : ℝ) = (m * b * c) * ((2 * n : ℤ) : ℝ) := by
        push_cast; rw [← hΔv, hΔlam, hL1v, hz1v, hlamn]; ring
      exact_mod_cast mul_left_cancel₀ hK.ne' h
    -- `λ ≤ α` from `(p m, α, α) ∈ Λ₀`
    have hv : (![((p * m : ℕ) : ℝ), (α : ℝ), (α : ℝ)] : Fin 3 → ℝ) ∈ intPlane (lin2 p q s α (q * m) (s * m)) := by
      refine ⟨vec_int _ _ _, ?_⟩
      rw [plane]; simp only [Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
        Matrix.head_cons, Matrix.tail_cons]
      push_cast
      linear_combination (m : ℝ) * hA + (α * m : ℝ) * hsumR + (α : ℝ) * hBm - (α : ℝ) * hCm
    have hlamα : lam ≤ α := by
      have := hlammin _ hv (vec_ne_zero _ _ _ hα0.ne')
      rwa [supn_vec_le _ _ hpm] at this
    have hnα : n ≤ α := by rw [hlamn] at hlamα; exact_mod_cast hlamα
    rcases eq_or_lt_of_le hpm with heq | hlt
    · -- `p m = α`: `(1, 1, 1) ∈ Λ`, so `λ = 1` and `M = 3/2`
      apply hlam1
      have hAm : A = m * a := by
        apply mul_right_cancel₀ hp0.ne'
        rw [hA, ← heq]; push_cast; ring
      have h1 : (![((1 : ℕ) : ℝ), ((1 : ℕ) : ℝ), ((1 : ℕ) : ℝ)] : Fin 3 → ℝ) ∈
          intPlane (lin2 p q s α (q * m) (s * m)) := by
        refine ⟨vec_int _ _ _, ?_⟩
        rw [plane]; simp only [Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
          Matrix.head_cons, Matrix.tail_cons]
        push_cast
        linear_combination hAm + hBm - hCm + (m : ℝ) * hsumR
      have := hlammin _ h1 (vec_ne_zero _ _ _ one_ne_zero)
      rwa [supn_vec_le _ _ le_rfl, Nat.cast_one] at this
    · -- `p m < α`: Lemma V and the arithmetic chain
      have hreal : (m : ℝ) * b * c * ((k1 : ℝ) - k2) = -(b * A) * k0 + a * B * k1 := by
        rw [← hΔv, ← hWu', hk0, hk1]
      rw [← hAd, ← hBd, ← had, ← hbd, ← hcd] at hreal
      have hZ : (m : ℤ) * (q : ℤ) ^ (q * m) * (s : ℤ) ^ (s * m) * (k1 - k2) =
          -((q : ℤ) ^ (q * m) * ((α : ℤ) * (p : ℤ) ^ (α - 1))) * k0
            + (p : ℤ) ^ α * (((q * m : ℕ) : ℤ) * (q : ℤ) ^ (q * m - 1)) * k1 := by
        exact_mod_cast hreal
      have hdiv : (p : ℤ) ^ (α - 1) ∣ ((s : ℤ) ^ (s * m) * (q : ℤ) ^ (q * m)) * m * (k1 - k2) := by
        have e2 : ((s : ℤ) ^ (s * m) * (q : ℤ) ^ (q * m)) * m * (k1 - k2) =
            (m : ℤ) * (q : ℤ) ^ (q * m) * (s : ℤ) ^ (s * m) * (k1 - k2) := by ring
        rw [e2, hZ]
        apply dvd_add
        · exact Dvd.dvd.mul_right (dvd_neg.mpr (Dvd.dvd.mul_left (dvd_mul_left _ _) _)) _
        · exact Dvd.dvd.mul_right (Dvd.dvd.mul_right (pow_pred_dvd_pow p α) _) _
      have h2 := R106.ThreePrimes.delta_dvd p α m hp (by omega) _ _
        (coprime3 p q s hp hq hs hpq hps _ _) hdiv
      rw [hδZ] at h2
      have h3 : p ^ (α - 1 - multiplicity p m) ∣ 2 * n := by
        have : ((p ^ (α - 1 - multiplicity p m) : ℕ) : ℤ) ∣ ((2 * n : ℕ) : ℤ) := by
          push_cast; exact h2
        exact Int.natCast_dvd_natCast.mp this
      exact R106.ThreePrimes.theoremS_family2_p p q s m α (2 * n) n hp hq hs (Ne.symm hpq)
        (Ne.symm hps) hqs hm hlt hsum (by omega) h3 (by push_cast; ring) hnα
  ------------------------------------------------------------------------------------------
  -- pair `{p, s}` (coordinates 0, 2): `α = p m`, `γ = s m`, `q m ≤ β`
  have case02 : d 0 = d 2 → d 1 ≤ d 0 → z 2 = -z 0 → |z 0| = 1 → False := by
    intro e hle hz20 hz0
    rw [hd0, hd2] at e; rw [hd0, hd1] at hle
    have hsplit : α * s = γ * p := by
      have h : ((α * s : ℕ) : ℝ) = ((γ * p : ℕ) : ℝ) := by
        push_cast; apply mul_left_cancel₀ hβ0.ne'; linear_combination -e
      exact_mod_cast h
    obtain ⟨m, rfl, rfl⟩ := TheoremS.exponent_split p s α γ hp hs hps hsplit
    have hm : 1 ≤ m := by
      rcases Nat.eq_zero_or_pos m with h | h
      · subst h; simp at hα
      · exact h
    have hm0 : (0 : ℝ) < m := by exact_mod_cast hm
    push_cast at hle hA hC
    have hqm : q * m ≤ β := by
      have h : ((q * m * (p * (s * m)) : ℕ) : ℝ) ≤ ((β * (p * (s * m)) : ℕ) : ℝ) := by
        push_cast; linarith [show (q : ℝ) * (p * m) * (s * m) = q * m * (p * (s * m)) by ring,
          show (p : ℝ) * β * (s * m) = β * (p * (s * m)) by ring]
      exact Nat.le_of_mul_le_mul_right (by exact_mod_cast h)
        (Nat.mul_pos hp.pos (Nat.mul_pos hs.pos hm))
    have hAm : A = m * a := by
      apply mul_right_cancel₀ hp0.ne'; linear_combination hA
    have hCm : C = m * c := by
      apply mul_right_cancel₀ hs0.ne'; linear_combination hC
    have hK : 0 < m * a * c := by positivity
    have hL1v : L1 = -(2 * (m * a * c) * z 0) := by
      rw [← hWz', (W_id A B C a b c _ _ _ hsumR hzl).2, hAm, hCm, hz20]; ring
    have hz0v : z 0 = -1 := by
      rcases (abs_eq zero_le_one).mp hz0 with h | h
      · exfalso; rw [h] at hL1v; nlinarith
      · exact h
    have hΔv : Δ = m * a * c * ((k2 : ℝ) - k0) := by
      rw [← hWu', (W_id A B C a b c _ _ _ hsumR hul).2, hAm, hCm, hk0, hk2]; ring
    have hδZ : k2 - k0 = 2 * (n : ℤ) := by
      have h : (m * a * c) * ((k2 - k0 : ℤ) : ℝ) = (m * a * c) * ((2 * n : ℤ) : ℝ) := by
        push_cast; rw [← hΔv, hΔlam, hL1v, hz0v, hlamn]; ring
      exact_mod_cast mul_left_cancel₀ hK.ne' h
    have hv : (![(β : ℝ), ((q * m : ℕ) : ℝ), (β : ℝ)] : Fin 3 → ℝ) ∈ intPlane (lin2 p q s (p * m) β (s * m)) := by
      refine ⟨vec_int _ _ _, ?_⟩
      rw [plane]; simp only [Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
        Matrix.head_cons, Matrix.tail_cons]
      push_cast
      linear_combination (β : ℝ) * hAm + (m : ℝ) * hB - (β : ℝ) * hCm + (β * m : ℝ) * hsumR
    have hlamβ : lam ≤ β := by
      have := hlammin _ hv (vec_ne_zero _ _ _ (by exact_mod_cast (Nat.mul_pos hq.pos hm).ne'))
      rwa [supn_vec_le' _ _ hqm] at this
    have hnβ : n ≤ β := by rw [hlamn] at hlamβ; exact_mod_cast hlamβ
    rcases eq_or_lt_of_le hqm with heq | hlt
    · apply hlam1
      have hBm : B = m * b := by
        apply mul_right_cancel₀ hq0.ne'
        rw [hB, ← heq]; push_cast; ring
      have h1 : (![((1 : ℕ) : ℝ), ((1 : ℕ) : ℝ), ((1 : ℕ) : ℝ)] : Fin 3 → ℝ) ∈
          intPlane (lin2 p q s (p * m) β (s * m)) := by
        refine ⟨vec_int _ _ _, ?_⟩
        rw [plane]; simp only [Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
          Matrix.head_cons, Matrix.tail_cons]
        push_cast
        linear_combination hAm + hBm - hCm + (m : ℝ) * hsumR
      have := hlammin _ h1 (vec_ne_zero _ _ _ one_ne_zero)
      rwa [supn_vec_le _ _ le_rfl, Nat.cast_one] at this
    · have hreal : (m : ℝ) * a * c * ((k2 : ℝ) - k0) = -(b * A) * k0 + a * B * k1 := by
        rw [← hΔv, ← hWu', hk0, hk1]
      rw [← hAd, ← hBd, ← had, ← hbd, ← hcd] at hreal
      have hZ : (m : ℤ) * (p : ℤ) ^ (p * m) * (s : ℤ) ^ (s * m) * (k2 - k0) =
          -((q : ℤ) ^ β * (((p * m : ℕ) : ℤ) * (p : ℤ) ^ (p * m - 1))) * k0
            + (p : ℤ) ^ (p * m) * ((β : ℤ) * (q : ℤ) ^ (β - 1)) * k1 := by
        exact_mod_cast hreal
      have hdiv : (q : ℤ) ^ (β - 1) ∣ ((s : ℤ) ^ (s * m) * (p : ℤ) ^ (p * m)) * m * (k2 - k0) := by
        have e2 : ((s : ℤ) ^ (s * m) * (p : ℤ) ^ (p * m)) * m * (k2 - k0) =
            (m : ℤ) * (p : ℤ) ^ (p * m) * (s : ℤ) ^ (s * m) * (k2 - k0) := by ring
        rw [e2, hZ]
        apply dvd_add
        · exact Dvd.dvd.mul_right (dvd_neg.mpr (Dvd.dvd.mul_right (pow_pred_dvd_pow q β) _)) _
        · exact Dvd.dvd.mul_right (Dvd.dvd.mul_left (dvd_mul_left _ _) _) _
      have h2 := R106.ThreePrimes.delta_dvd q β m hq (by omega) _ _
        (coprime3 q p s hq hp hs (Ne.symm hpq) hqs _ _) hdiv
      rw [hδZ] at h2
      have h3 : q ^ (β - 1 - multiplicity q m) ∣ 2 * n := by
        have : ((q ^ (β - 1 - multiplicity q m) : ℕ) : ℤ) ∣ ((2 * n : ℕ) : ℤ) := by
          push_cast; exact h2
        exact Int.natCast_dvd_natCast.mp this
      exact R106.ThreePrimes.theoremS_family2_p q p s m β (2 * n) n hq hp hs hpq
        (Ne.symm hqs) hps hm hlt (by rw [add_comm]; exact hsum) (by omega) h3
        (by push_cast; ring) hnβ
  ------------------------------------------------------------------------------------------
  -- pair `{p, q}` (coordinates 0, 1): `α = p m`, `β = q m`, `s m ≤ γ`
  have case01 : d 0 = d 1 → d 2 ≤ d 0 → z 1 = -z 0 → |z 0| = 1 → False := by
    intro e hle hz10 hz0
    rw [hd0, hd1] at e; rw [hd0, hd2] at hle
    have hsplit : α * q = β * p := by
      have h : ((α * q : ℕ) : ℝ) = ((β * p : ℕ) : ℝ) := by
        push_cast; apply mul_left_cancel₀ hγ0.ne'; linear_combination -e
      exact_mod_cast h
    obtain ⟨m, rfl, rfl⟩ := TheoremS.exponent_split p q α β hp hq hpq hsplit
    have hm : 1 ≤ m := by
      rcases Nat.eq_zero_or_pos m with h | h
      · subst h; simp at hα
      · exact h
    have hm0 : (0 : ℝ) < m := by exact_mod_cast hm
    push_cast at hle hA hB
    have hsm : s * m ≤ γ := by
      have h : ((s * m * (p * (q * m)) : ℕ) : ℝ) ≤ ((γ * (p * (q * m)) : ℕ) : ℝ) := by
        push_cast; linarith [show (s : ℝ) * (p * m) * (q * m) = s * m * (p * (q * m)) by ring,
          show (p : ℝ) * (q * m) * γ = γ * (p * (q * m)) by ring]
      exact Nat.le_of_mul_le_mul_right (by exact_mod_cast h)
        (Nat.mul_pos hp.pos (Nat.mul_pos hq.pos hm))
    have hAm : A = m * a := by
      apply mul_right_cancel₀ hp0.ne'; linear_combination hA
    have hBm : B = m * b := by
      apply mul_right_cancel₀ hq0.ne'; linear_combination hB
    have hK : 0 < m * a * b := by positivity
    have hL1v : L1 = -(2 * (m * a * b) * z 0) := by
      rw [← hWz', hAm, hBm, hz10]; ring
    have hz0v : z 0 = -1 := by
      rcases (abs_eq zero_le_one).mp hz0 with h | h
      · exfalso; rw [h] at hL1v; nlinarith
      · exact h
    have hΔv : Δ = m * a * b * ((k1 : ℝ) - k0) := by
      rw [← hWu', hAm, hBm, hk0, hk1]; ring
    have hδZ : k1 - k0 = 2 * (n : ℤ) := by
      have h : (m * a * b) * ((k1 - k0 : ℤ) : ℝ) = (m * a * b) * ((2 * n : ℤ) : ℝ) := by
        push_cast; rw [← hΔv, hΔlam, hL1v, hz0v, hlamn]; ring
      exact_mod_cast mul_left_cancel₀ hK.ne' h
    have hv : (![(γ : ℝ), (γ : ℝ), ((s * m : ℕ) : ℝ)] : Fin 3 → ℝ) ∈ intPlane (lin2 p q s (p * m) (q * m) γ) := by
      refine ⟨vec_int _ _ _, ?_⟩
      rw [plane]; simp only [Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
        Matrix.head_cons, Matrix.tail_cons]
      push_cast
      linear_combination (γ : ℝ) * hAm + (γ : ℝ) * hBm - (m : ℝ) * hC + (γ * m : ℝ) * hsumR
    have hlamγ : lam ≤ γ := by
      have := hlammin _ hv (vec_ne_zero _ _ _ hγ0.ne')
      rwa [supn_vec_le'' _ _ hsm] at this
    have hnγ : n ≤ γ := by rw [hlamn] at hlamγ; exact_mod_cast hlamγ
    rcases eq_or_lt_of_le hsm with heq | hlt
    · apply hlam1
      have hCm : C = m * c := by
        apply mul_right_cancel₀ hs0.ne'
        rw [hC, ← heq]; push_cast; ring
      have h1 : (![((1 : ℕ) : ℝ), ((1 : ℕ) : ℝ), ((1 : ℕ) : ℝ)] : Fin 3 → ℝ) ∈
          intPlane (lin2 p q s (p * m) (q * m) γ) := by
        refine ⟨vec_int _ _ _, ?_⟩
        rw [plane]; simp only [Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
          Matrix.head_cons, Matrix.tail_cons]
        push_cast
        linear_combination hAm + hBm - hCm + (m : ℝ) * hsumR
      have := hlammin _ h1 (vec_ne_zero _ _ _ one_ne_zero)
      rwa [supn_vec_le _ _ le_rfl, Nat.cast_one] at this
    · have hreal : (m : ℝ) * a * b * ((k1 : ℝ) - k0) = a * C * k2 - c * A * k0 := by
        rw [← hΔv, ← hWu', (W_id A B C a b c _ _ _ hsumR hul).2, hk0, hk2]
      rw [← hAd, ← hCd, ← had, ← hbd, ← hcd] at hreal
      have hZ : (m : ℤ) * (p : ℤ) ^ (p * m) * (q : ℤ) ^ (q * m) * (k1 - k0) =
          (p : ℤ) ^ (p * m) * ((γ : ℤ) * (s : ℤ) ^ (γ - 1)) * k2
            - (s : ℤ) ^ γ * (((p * m : ℕ) : ℤ) * (p : ℤ) ^ (p * m - 1)) * k0 := by
        exact_mod_cast hreal
      have hdiv : (s : ℤ) ^ (γ - 1) ∣ ((p : ℤ) ^ (p * m) * (q : ℤ) ^ (q * m)) * m * (k1 - k0) := by
        have e2 : ((p : ℤ) ^ (p * m) * (q : ℤ) ^ (q * m)) * m * (k1 - k0) =
            (m : ℤ) * (p : ℤ) ^ (p * m) * (q : ℤ) ^ (q * m) * (k1 - k0) := by ring
        rw [e2, hZ]
        apply dvd_sub
        · exact Dvd.dvd.mul_right (Dvd.dvd.mul_left (dvd_mul_left _ _) _) _
        · exact Dvd.dvd.mul_right (Dvd.dvd.mul_right (pow_pred_dvd_pow s γ) _) _
      have hcop : IsCoprime (s : ℤ) ((p : ℤ) ^ (p * m) * (q : ℤ) ^ (q * m)) :=
        coprime3 s q p hs hq hp (Ne.symm hqs) (Ne.symm hps) _ _
      have h2 := R106.ThreePrimes.delta_dvd s γ m hs (by omega) _ _ hcop hdiv
      rw [hδZ] at h2
      have h3 : s ^ (γ - 1 - multiplicity s m) ∣ 2 * n := by
        have : ((s ^ (γ - 1 - multiplicity s m) : ℕ) : ℤ) ∣ ((2 * n : ℕ) : ℤ) := by
          push_cast; exact h2
        exact Int.natCast_dvd_natCast.mp this
      exact R106.ThreePrimes.theoremS_family2_s p q s m γ (2 * n) n hp hq hs hps hqs hm hlt
        hsum (by omega) h3 (by push_cast; ring) hnγ
  ------------------------------------------------------------------------------------------
  -- dispatch on the ordered pair `(i, k)`
  have hzopp' : z i = -z k := by rw [hzopp]; ring
  have hdik' : d k = d i := hdik.symm
  have hdjk : ∀ j, d j ≤ d k := fun j => hdik ▸ hdj j
  fin_cases i <;> fin_cases k <;> simp at hik
  · exact case01 hdik (hdj 2) hzopp hzi
  · exact case02 hdik (hdj 1) hzopp hzi
  · exact case01 hdik' (hdjk 2) hzopp' hzk
  · exact case12 hdik (hdj 0) hzopp hzi
  · exact case02 hdik' (hdjk 1) hzopp' hzk
  · exact case12 hdik' (hdjk 0) hzopp' hzk

/-- **Theorem S, family (2)**, on `Λ = intPlane lin` with the explicit `lin` and `w`.
Hypotheses on the abc data: distinct primes, exponents `≥ 1`, `p^α + q^β = s^γ`.
`z` is any point of the plane with `‖z‖∞ ≤ 1` and `W z = L₁ > 0` (for instance the maximiser
defining `L₁`), `Δ > 0` is any value of `W` on `Λ` (for instance its positive generator), `M`
is the minimum of `‖x‖∞` over `x ∈ Λ` with `W x ≠ 0`, and `λ` the minimum over `Λ ∖ {0}`. -/
theorem theoremS_family2 (p q s α β γ : ℕ) (hp : p.Prime) (hq : q.Prime) (hs : s.Prime)
    (hpq : p ≠ q) (hps : p ≠ s) (hqs : q ≠ s) (hα : 1 ≤ α) (hβ : 1 ≤ β) (hγ : 1 ≤ γ)
    (hsum : p ^ α + q ^ β = s ^ γ)
    (z u : Fin 3 → ℝ) (L1 Δ M lam : ℝ)
    (hz : dot (lin2 p q s α β γ) z = 0) (hzK : supn z ≤ 1)
    (hWz : dot (w2 p q s α β γ) z = L1) (hL1 : 0 < L1)
    (hu : u ∈ intPlane (lin2 p q s α β γ)) (hWu : dot (w2 p q s α β γ) u = Δ) (hΔ : 0 < Δ)
    (hM : ∃ x ∈ intPlane (lin2 p q s α β γ), dot (w2 p q s α β γ) x ≠ 0 ∧ supn x = M)
    (hMmin : ∀ x ∈ intPlane (lin2 p q s α β γ), dot (w2 p q s α β γ) x ≠ 0 → M ≤ supn x)
    (hlam : ∃ y ∈ intPlane (lin2 p q s α β γ), y ≠ 0 ∧ supn y = lam)
    (hlammin : ∀ y ∈ intPlane (lin2 p q s α β γ), y ≠ 0 → lam ≤ supn y) :
    M < 3 / 2 * max (Δ / L1) lam := by
  have hlin : lin2 p q s α β γ ≠ 0 := by
    intro h
    have h0 := congrFun h 0
    have e : lin2 p q s α β γ 0 = (α : ℝ) * (p : ℝ) ^ (α - 1) := rfl
    rw [e, Pi.zero_apply] at h0
    have : (0 : ℝ) < (α : ℝ) * (p : ℝ) ^ (α - 1) :=
      mul_pos (by exact_mod_cast (show 0 < α by omega)) (pow_pos (by exact_mod_cast hp.pos) _)
    exact this.ne' h0
  exact reduction _ _ z u L1 Δ M lam hlin hz hzK hWz hL1 hu hWu hΔ hM hMmin hlam hlammin
    (hno_family2 p q s α β γ hp hq hs hpq hps hqs hα hβ hγ hsum z u L1 Δ M lam hz hWz hL1 hu hWu
      hM hlammin)

/-- **Theorem S, family (2), with `M` and `λ` constructed rather than assumed.**
For any `z` in the plane with `‖z‖∞ ≤ 1`, `W z > 0` and any `u ∈ Λ` with `W u > 0`, there are
a minimiser `x` of `‖·‖∞` over `{x ∈ Λ : W x ≠ 0}` and a minimiser `y` over `Λ ∖ {0}`, and
`‖x‖∞ < (3/2) max(W u / W z, ‖y‖∞)`. -/
theorem theoremS_family2_min (p q s α β γ : ℕ) (hp : p.Prime) (hq : q.Prime) (hs : s.Prime)
    (hpq : p ≠ q) (hps : p ≠ s) (hqs : q ≠ s) (hα : 1 ≤ α) (hβ : 1 ≤ β) (hγ : 1 ≤ γ)
    (hsum : p ^ α + q ^ β = s ^ γ) (z u : Fin 3 → ℝ)
    (hz : dot (lin2 p q s α β γ) z = 0) (hzK : supn z ≤ 1) (hWz : 0 < dot (w2 p q s α β γ) z)
    (hu : u ∈ intPlane (lin2 p q s α β γ)) (hWu : 0 < dot (w2 p q s α β γ) u) :
    ∃ x ∈ intPlane (lin2 p q s α β γ), dot (w2 p q s α β γ) x ≠ 0 ∧
      (∀ x' ∈ intPlane (lin2 p q s α β γ), dot (w2 p q s α β γ) x' ≠ 0 → supn x ≤ supn x') ∧
      ∃ y ∈ intPlane (lin2 p q s α β γ), y ≠ 0 ∧
        (∀ y' ∈ intPlane (lin2 p q s α β γ), y' ≠ 0 → supn y ≤ supn y') ∧
        supn x < 3 / 2 * max (dot (w2 p q s α β γ) u / dot (w2 p q s α β γ) z) (supn y) := by
  set Λ := intPlane (lin2 p q s α β γ)
  obtain ⟨x, ⟨hx, hWx⟩, hxmin⟩ := exists_min_supn
    (fun x => x ∈ Λ ∧ dot (w2 p q s α β γ) x ≠ 0) (fun x h => h.1.1) ⟨u, hu, hWu.ne'⟩
  have hu0 : u ≠ 0 := by rintro rfl; simp [dot] at hWu
  obtain ⟨y, ⟨hy, hy0⟩, hymin⟩ := exists_min_supn (fun y => y ∈ Λ ∧ y ≠ 0) (fun y h => h.1.1)
    ⟨u, hu, hu0⟩
  refine ⟨x, hx, hWx, fun x' hx' hWx' => hxmin x' ⟨hx', hWx'⟩, y, hy, hy0,
    fun y' hy' hy0' => hymin y' ⟨hy', hy0'⟩, ?_⟩
  exact theoremS_family2 p q s α β γ hp hq hs hpq hps hqs hα hβ hγ hsum z u _ _ _ _ hz hzK rfl
    hWz hu rfl hWu ⟨x, hx, hWx, rfl⟩ (fun x' hx' hWx' => hxmin x' ⟨hx', hWx'⟩) ⟨y, hy, hy0, rfl⟩
    (fun y' hy' hy0' => hymin y' ⟨hy', hy0'⟩)

end R106.Family2
