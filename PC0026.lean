import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Local analytic identities for static massive tori.
The elliptic existence argument and geometric conclusions are in the manuscript. -/
namespace StaticTorus

/-- Strict relativistic particle energy inequality in rescaled momentum. -/
theorem energy_cut {N γ s : ℝ} (hN : 0 < N) (hγ : 0 < γ) (h₁ : γ < 1) :
    (N * Real.sqrt (1 + γ * s) - 1) / γ < -1 ↔
      s < (((1 - γ) / N) ^ 2 - 1) / γ := by
  calc
    _ ↔ Real.sqrt (1 + γ * s) < (1 - γ) / N := by
      rw [div_lt_iff₀ hγ, lt_div_iff₀ hN, mul_comm _ N]
      constructor <;> intro h <;> linarith
    _ ↔ _ := by
      rw [Real.sqrt_lt' (div_pos (sub_pos.mpr h₁) hN), lt_div_iff₀ hγ, mul_comm s γ]
      constructor <;> intro h <;> linarith

/-- Existence of a parallel momentum. Includes the zero orbit length. -/
theorem open_fiber {a ε A : ℝ} (ha : 0 ≤ a) (he : 0 < ε) :
    (∃ v : ℝ, 0 ≤ v ∧ v ^ 2 < A ∧ ε < a * v) ↔ ε ^ 2 < A * a ^ 2 := by
  rcases ha.eq_or_lt with h | h
  · subst a
    simp [not_lt.mpr (sq_nonneg ε), not_lt.mpr he.le]
  have step : (ε / a) ^ 2 < A ↔ ε ^ 2 < A * a ^ 2 := by
    rw [div_pow, div_lt_iff₀ (pow_pos h 2)]
  rw [← step]
  constructor
  · rintro ⟨v, _, hA, hv'⟩
    have ht : ε / a < v := by rwa [div_lt_iff₀ h, mul_comm v a]
    exact lt_trans (pow_lt_pow_left₀ ht (by positivity) (by decide)) hA
  · intro hA
    obtain ⟨v, hv, hv'⟩ := exists_between (Real.lt_sqrt_of_sq_lt hA)
    have hpos : 0 ≤ v := le_trans (by positivity : 0 ≤ ε / a) hv.le
    exact ⟨v, hpos, (Real.lt_sqrt hpos).mp hv', by
      rwa [mul_comm, ← div_lt_iff₀ h]⟩

#print axioms energy_cut
#print axioms open_fiber

/-- Pohozaev derivative in the positive core. The ODE is multiplied by r. -/
theorem pohozaev {r b : ℝ} {y p : ℝ → ℝ} (hy : HasDerivAt y (p r) r)
    (hp : HasDerivAt p b r) (ode : r * b + 2 * p r + r * y r ^ 4 = 0) :
    HasDerivAt (fun t => t ^ 3 * (p t ^ 2 / 2 + y t ^ 5 / 5) +
      t ^ 2 * y t * p t / 2) (r ^ 2 * y r ^ 5 / 10) r := by
  have i := hasDerivAt_id' r
  have d := ((i.pow 3).mul (((hp.pow 2).div_const 2).add
    ((hy.pow 5).div_const 5))).add ((((i.pow 2).mul hy).mul hp).div_const 2)
  convert d using 1
  (norm_num; linear_combination -(r ^ 2 * p r + r * y r / 2) * ode)

/-- On the positive core, 2y + r y' has strictly negative derivative. -/
theorem profile_slope {r b : ℝ} {y p : ℝ → ℝ} (hr : 0 < r) (hneg : p r < 0)
    (hy : HasDerivAt y (p r) r) (hp : HasDerivAt p b r)
    (ode : r * b + 2 * p r + r * y r ^ 4 = 0) :
    HasDerivAt (fun t => 2 * y t + t * p t) (p r - r * y r ^ 4) r ∧
      p r - r * y r ^ 4 < 0 := by
  constructor
  · convert (hy.const_mul 2).add ((hasDerivAt_id' r).mul hp) using 1
    linarith
  · exact sub_neg.mpr (lt_of_lt_of_le hneg (by positivity))

/-- Radial spectral comparison, with L = ℓ(ℓ+1) and w the translation profile. -/
theorem mode_comparison {r b c L V : ℝ} {f p w q : ℝ → ℝ}
    (hf : HasDerivAt f (p r) r) (hp : HasDerivAt p b r)
    (hw : HasDerivAt w (q r) r) (hq : HasDerivAt q c r) (h : w r ≠ 0)
    (ef : r ^ 2 * b + 2 * r * p r + (V - L) * f r = 0)
    (ew : r ^ 2 * c + 2 * r * q r + (V - 2) * w r = 0) :
    HasDerivAt (fun t => t ^ 2 * f t * p t - t ^ 2 * f t ^ 2 * q t / w t)
      (r ^ 2 * (p r - f r * q r / w r) ^ 2 + (L - 2) * f r ^ 2) r := by
  have i := (hasDerivAt_id' r).pow 2
  convert ((i.mul hf).mul hp).sub (((i.mul (hf.pow 2)).mul hq).div hw h) using 1
  (norm_num; field_simp; linear_combination -f r * w r ^ 2 * ef + f r ^ 2 * w r * ew)

/-- Strict positivity of the comparison integrand wherever the mode is nonzero. -/
theorem strict_mode {r L f p q w : ℝ} (hL : 2 < L) (hf : f ≠ 0) :
    0 < r ^ 2 * (p - f * q / w) ^ 2 + (L - 2) * f ^ 2 := by
  have : 0 < L - 2 := sub_pos.mpr hL
  positivity

#print axioms pohozaev
#print axioms profile_slope
#print axioms mode_comparison
#print axioms strict_mode

open Filter Set Topology

/-- A monotone flux with vanishing endpoint limits has zero derivative. -/
theorem zero_flux_derivative {B D : ℝ → ℝ}
    (hB : ∀ x : ℝ, 0 < x → HasDerivAt B (D x) x)
    (hD : ∀ x : ℝ, 0 < x → 0 ≤ D x)
    (h₀ : Tendsto B (𝓝[>] 0) (𝓝 0)) (hT : Tendsto B atTop (𝓝 0))
    {r : ℝ} (hr : 0 < r) : D r = 0 := by
  have mono : MonotoneOn B (Ioi 0) :=
    monotoneOn_of_hasDerivWithinAt_nonneg (convex_Ioi 0)
      (fun x hx => (hB x hx).continuousAt.continuousWithinAt)
      (fun x hx => (hB x (interior_subset hx)).hasDerivWithinAt)
      (fun x hx => hD x (interior_subset hx))
  have hz : ∀ x : ℝ, 0 < x → B x = 0 := by
    intro x hx
    apply le_antisymm
    · apply ge_of_tendsto hT
      filter_upwards [eventually_ge_atTop x] with y hy
      exact mono hx (lt_of_lt_of_le hx hy) hy
    · apply le_of_tendsto h₀
      filter_upwards [self_mem_nhdsWithin, mem_nhdsWithin_of_mem_nhds (gt_mem_nhds hx)]
        with y hy hyx
      exact mono hy hx (le_of_lt hyx)
  have localZero : HasDerivAt B 0 r := by
    apply (hasDerivAt_const r (0 : ℝ)).congr_of_eventuallyEq
    filter_upwards [lt_mem_nhds hr] with x hx
    exact hz x hx
  exact (hB r hr).unique localZero

/-- Higher spherical harmonics cannot be regular at both ends. The two
hypotheses on endpoint fluxes are supplied by the radial asymptotics. -/
theorem higher_modes_vanish {L : ℝ} (hL : 2 < L)
    {f p b w q c V : ℝ → ℝ}
    (hf : ∀ x, 0 < x → HasDerivAt f (p x) x)
    (hp : ∀ x, 0 < x → HasDerivAt p (b x) x)
    (hw : ∀ x, 0 < x → HasDerivAt w (q x) x)
    (hq : ∀ x, 0 < x → HasDerivAt q (c x) x)
    (hn : ∀ x, 0 < x → w x ≠ 0)
    (ef : ∀ x, 0 < x → x ^ 2 * b x + 2 * x * p x + (V x - L) * f x = 0)
    (ew : ∀ x, 0 < x → x ^ 2 * c x + 2 * x * q x + (V x - 2) * w x = 0)
    (h₀ : Tendsto (fun t => t ^ 2 * f t * p t - t ^ 2 * f t ^ 2 * q t / w t)
      (𝓝[>] 0) (𝓝 0))
    (hT : Tendsto (fun t => t ^ 2 * f t * p t - t ^ 2 * f t ^ 2 * q t / w t)
      atTop (𝓝 0)) {r : ℝ} (hr : 0 < r) : f r = 0 := by
  let D := fun x => x ^ 2 * (p x - f x * q x / w x) ^ 2 + (L - 2) * f x ^ 2
  have hD : ∀ x : ℝ, 0 < x → 0 ≤ D x := by
    intro x _
    have : 0 < L - 2 := sub_pos.mpr hL
    dsimp [D]
    positivity
  have hz := zero_flux_derivative (fun x hx => mode_comparison (hf x hx) (hp x hx)
    (hw x hx) (hq x hx) (hn x hx) (ef x hx) (ew x hx)) hD h₀ hT hr
  by_contra h
  exact (strict_mode (r := r) (p := p r) (q := q r) (w := w r) hL h).ne' hz

#print axioms zero_flux_derivative
#print axioms higher_modes_vanish

end StaticTorus
