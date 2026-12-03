import Mathlib

/-!
# Lemma V, prime-power case (R10.6 theory, §3.3)

Let `a = p^α`, `b = q^β`, `c = s^γ` with `a + b = c`, `p, q, s` pairwise coprime and
`α, β, γ ≥ 1`. With `c_p(n) = n · v_p(n) / p`,

* `lin = (c_p(a), c_q(b), -c_s(c)) = (α p^(α-1), β q^(β-1), -γ s^(γ-1))`,
* `w_p = a c_p(b) - b c_p(a) = -b α p^(α-1)`, `w_q = a β q^(β-1)`, `w_s = 0`.

Claim: if `lin · x = 0` then `p^(α-1) q^(β-1) s^(γ-1)` divides `W(x) = w · x`.
-/

namespace R106.LemmaV

theorem lemmaV_prime_power (p q s : ℤ) (α β γ : ℕ) (hα : 1 ≤ α) (hβ : 1 ≤ β) (hγ : 1 ≤ γ)
    (hpq : IsCoprime p q) (hps : IsCoprime p s) (hqs : IsCoprime q s)
    (hsum : p ^ α + q ^ β = s ^ γ) (xp xq xs : ℤ)
    (hlin : (α * p ^ (α - 1)) * xp + (β * q ^ (β - 1)) * xq + (-(γ * s ^ (γ - 1))) * xs = 0) :
    p ^ (α - 1) * q ^ (β - 1) * s ^ (γ - 1) ∣
      (-(q ^ β) * (α * p ^ (α - 1))) * xp + (p ^ α * (β * q ^ (β - 1))) * xq + 0 * xs := by
  set W := (-(q ^ β) * (α * p ^ (α - 1))) * xp + (p ^ α * (β * q ^ (β - 1))) * xq + 0 * xs
  have ea : p ^ α = p ^ (α - 1) * p := by rw [← pow_succ]; congr 1; omega
  have eb : q ^ β = q ^ (β - 1) * q := by rw [← pow_succ]; congr 1; omega
  have ec : s ^ γ = s ^ (γ - 1) * s := by rw [← pow_succ]; congr 1; omega
  -- p-part and q-part need nothing beyond the shape of `w`.
  have dp : p ^ (α - 1) ∣ W := ⟨-(q ^ β) * α * xp + p * (β * q ^ (β - 1)) * xq, by
    simp only [W]; rw [ea]; ring⟩
  have dq : q ^ (β - 1) ∣ W := ⟨-(q * (α * p ^ (α - 1))) * xp + p ^ α * β * xq, by
    simp only [W]; rw [eb]; ring⟩
  -- s-part: eliminate `x_q` with `lin · x = 0` and use `a + b = c`.
  have hW : W = -(s ^ γ) * (α * p ^ (α - 1)) * xp + p ^ α * (γ * s ^ (γ - 1)) * xs := by
    have : p ^ α * ((β * q ^ (β - 1)) * xq) =
        p ^ α * (-(α * p ^ (α - 1)) * xp + (γ * s ^ (γ - 1)) * xs) := by
      congr 1; linarith
    simp only [W]; rw [← hsum]; linear_combination this
  have ds : s ^ (γ - 1) ∣ W := ⟨-(s * (α * p ^ (α - 1))) * xp + p ^ α * γ * xs, by
    rw [hW, ec]; ring⟩
  have c1 : IsCoprime (p ^ (α - 1)) (q ^ (β - 1)) := hpq.pow
  have c2 : IsCoprime (p ^ (α - 1) * q ^ (β - 1)) (s ^ (γ - 1)) :=
    IsCoprime.mul_left hps.pow hqs.pow
  exact c2.mul_dvd (c1.mul_dvd dp dq) ds

end R106.LemmaV
