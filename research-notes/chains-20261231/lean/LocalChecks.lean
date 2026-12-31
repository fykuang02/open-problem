module
public import Mathlib.Analysis.SpecialFunctions.Log.Basic
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Positivity
public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.NormNum
public import Mathlib.Algebra.Order.BigOperators.Ring.Finset
public import Mathlib.Algebra.Order.BigOperators.GroupWithZero.Finset
public import Mathlib.Analysis.Real.Sqrt
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Sinc
public import Mathlib.MeasureTheory.Integral.Bochner.Set
public import Mathlib.Analysis.Calculus.Deriv.MeanValue
public import Mathlib.NumberTheory.Cyclotomic.PrimitiveRoots
public import Mathlib.LinearAlgebra.Basis.VectorSpace
public import Mathlib.LinearAlgebra.Finsupp.Defs
public import Mathlib.Data.Nat.Choose.Bounds

public section

section
-- ChainBounds.lean
open Finset

/- Conditional components of four one-dimensional chain notes.
   All operator, combinatorial, and dynamical inputs appear as hypotheses.
   No declaration is a replacement for a Physics Commons challenge. -/

namespace ChainChecks

namespace PC1199

/-- An arithmetic determinant at least one forces a lower bound on every
    remaining gap, with the exponent given by the grouped dimension. -/
theorem arithmeticGap {ι : Type*} [DecidableEq ι] (s : Finset ι)
    (w : ι → ℝ) (D : ℝ) (hD : 1 ≤ D)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hu : ∀ i ∈ s, w i ≤ 2)
    (hdet : 1 ≤ ∏ i ∈ s, D * w i)
    (i : ι) (hi : i ∈ s) :
    1 / (2 * D) ^ s.card ≤ w i := by
  have hd : 0 < D := by linarith
  have hp : (∏ j ∈ s.erase i, D * w j) ≤ (2 * D) ^ (s.erase i).card := by
    rw [← Finset.prod_const]
    apply Finset.prod_le_prod₀
    · intro j hj
      exact mul_nonneg hd.le (hw j (mem_of_mem_erase hj))
    · intro j hj
      simpa only [mul_comm D 2] using
        mul_le_mul_of_nonneg_left (hu j (mem_of_mem_erase hj)) hd.le
  rw [← Finset.prod_erase_mul s (fun j => D * w j) hi] at hdet
  have hcard : (s.erase i).card + 1 = s.card := Finset.card_erase_add_one hi
  apply (div_le_iff₀ (by positivity : 0 < (2 * D) ^ s.card)).mpr
  calc
    1 ≤ (∏ j ∈ s.erase i, D * w j) * (D * w i) := hdet
    _ ≤ (2 * D) ^ (s.erase i).card * (D * w i) :=
      mul_le_mul_of_nonneg_right hp (mul_nonneg hd.le (hw i hi))
    _ ≤ (2 * D) ^ (s.erase i).card * (2 * D * w i) :=
      mul_le_mul_of_nonneg_left
        (mul_le_mul_of_nonneg_right (by linarith : D ≤ 2 * D) (hw i hi)) (by positivity)
    _ = w i * (2 * D) ^ s.card := by rw [← hcard, pow_succ]; ring

/-- Pass from a compression gap to the uncompressed eigenvalue modulus.
    d is squared leakage, q is dephasing strength and l is the modulus. -/
theorem transferGap (q l d γ : ℝ)
    (hq : 0 < q) (hq1 : q ≤ 1)
    (hg : 0 ≤ γ) (hg1 : γ ≤ 1)
    (hleak : 1 / 2 ≤ l → q * d ≤ 10 * (1 - l ^ 2))
    (hcomp : 1 / 2 ≤ l → γ * (1 - d) ≤ 8 * d) :
    q * γ / 320 ≤ 1 - l := by
  by_cases h : 1 / 2 ≤ l
  · have h1 := hleak h
    have h2 := hcomp h
    have h3 : γ ≤ 16*d := by
      by_cases h4 : d ≤ 1 / 2
      · nlinarith [mul_nonneg hg (sub_nonneg.mpr h4)]
      · linarith
    have h4 := mul_le_mul_of_nonneg_left h3 hq.le
    nlinarith [sq_nonneg (1 - l)]
  · have h0 := mul_le_mul hq1 hg1 hg zero_le_one
    linarith

end PC1199

namespace PC2714

/-- Finite touching-path series, uniform in the iteration cutoff N. -/
theorem pathTail (a : ℝ) (ha : 0 ≤ a) (d N : ℕ) :
    (∑ k ∈ (range N).filter (fun k => d ≤ k), a^k / (k.factorial : ℝ)) ≤
      Real.exp (Real.exp 1 * a - d) := by
  let S := (range N).filter (fun k => d ≤ k)
  let b := Real.exp 1 * a
  have hb : 0 ≤ b := mul_nonneg (Real.exp_pos 1).le ha
  have tail : (∑ k ∈ S, b^k / (k.factorial : ℝ)) ≤ Real.exp b := by
    apply le_trans _ (Real.sum_le_exp_of_nonneg hb N)
    apply Finset.sum_le_sum_of_subset_of_nonneg (Finset.filter_subset _ _)
    intro k _ _
    positivity
  rw [Real.exp_sub]
  apply (le_div_iff₀ (Real.exp_pos _)).mpr
  rw [Finset.sum_mul]
  apply le_trans _ tail
  apply Finset.sum_le_sum
  intro k hk
  have hdk : d ≤ k := (mem_filter.mp hk).2
  have hp : Real.exp (d : ℝ) ≤ Real.exp 1 ^ k := by
    rw [← Real.exp_nat_mul, mul_one]
    exact Real.exp_le_exp.mpr (Nat.cast_le.mpr hdk)
  calc
    _ ≤ a^k / (k.factorial : ℝ) * Real.exp 1 ^ k :=
      mul_le_mul_of_nonneg_left hp (by positivity)
    _ = b^k / (k.factorial : ℝ) := by
      dsimp [b]
      rw [mul_pow, div_mul_eq_mul_div, mul_comm (a^k)]

/-- Cost of trimming both stars plus the finite propagation estimate. -/
theorem trimmedCone (actual trimmed a tail t : ℝ) (d N : ℕ)
    (ha : 0 ≤ a) (hchange : actual - trimmed ≤ 4 * t * tail)
    (hwalk : trimmed ≤ 4 *
      ∑ k ∈ (range N).filter (fun k => d ≤ k), a^k / (k.factorial : ℝ)) :
    actual ≤ 4 * t * tail + 4 * Real.exp (Real.exp 1 * a - d) := by
  linarith [pathTail a ha d N]

end PC2714

namespace PC3653

/-- Concentration of each Choi diagonal on at most D strings implies a
    quadratic lower bound. The index set consists only of retained strings. -/
theorem diagonalMass {ι : Type*} (s : Finset ι) (p : ι → ℝ)
    (hm : 3 / 4 ≤ ∑ i ∈ s, p i) :
    9 / 16 ≤ (s.card : ℝ) * ∑ i ∈ s, p i ^ 2 := by
  have h := Finset.sum_mul_sq_le_sq_mul_sq s (fun _ => (1:ℝ)) p
  simp only [one_mul, one_pow, sum_const, nsmul_eq_mul, mul_one] at h
  nlinarith [sq_nonneg ((∑ i ∈ s, p i) - 3/4)]

/-- Convert the history nuclear-norm estimate and Choi lower bound into
    an entropy estimate, retaining the binomial-volume term explicitly. -/
theorem entropyBound (S F A R b : ℝ) (G : ℕ)
    (hA : 0 < A) (hR : 0 < R) (hb : 0 ≤ b) (hF : 0 < F)
    (hS : S ≤ 2 * Real.log (A/F))
    (hh : A/F ≤ (4/3 : ℝ) * R * (1+16*b)^(2*G)) :
    S ≤ 2*Real.log (4/3) + 2*Real.log R + 64*(G:ℝ)*b := by
  have h := Real.log_le_log (div_pos hA hF) hh
  have hb' : 0 < 1+16*b := by linarith
  rw [Real.log_mul (by positivity) (by positivity), Real.log_mul (by norm_num) hR.ne',
      Real.log_pow] at h
  push_cast at h
  have hlog := Real.log_le_sub_one_of_pos hb'
  nlinarith [mul_le_mul_of_nonneg_left hlog (Nat.cast_nonneg (α := ℝ) G)]

end PC3653

namespace PC3774

/-- A symmetric perturbation with row sum bounded by r costs at most
    r times the squared norm. Used with the off-diagonal second differences. -/
theorem rowBound {ι : Type*} (s : Finset ι) (w : ι → ι → ℝ) (u : ι → ℝ) (r : ℝ)
    (hs : ∀ i j, w i j = w j i)
    (hp : ∀ i j, 0 ≤ w i j)
    (hr : ∀ i ∈ s, ∑ j ∈ s, w i j ≤ r) :
    -(r * ∑ i ∈ s, u i ^ 2) ≤ ∑ i ∈ s, ∑ j ∈ s, w i j * u i * u j := by
  have hsum : (∑ i ∈ s, ∑ j ∈ s, w i j * u i ^ 2) ≤ r * ∑ i ∈ s, u i ^ 2 := by
    rw [mul_sum]
    apply Finset.sum_le_sum
    intro i hi
    rw [← sum_mul]
    exact mul_le_mul_of_nonneg_right (hr i hi) (sq_nonneg _)
  have hsym : (∑ i ∈ s, ∑ j ∈ s, w i j * u j ^ 2) =
      ∑ i ∈ s, ∑ j ∈ s, w i j * u i ^ 2 := by
    rw [Finset.sum_comm]
    apply sum_congr rfl
    intro i _
    apply sum_congr rfl
    intro j _
    rw [hs j i]
  have hlocal : 0 ≤ ∑ i ∈ s, ∑ j ∈ s,
      (w i j * u i ^ 2 + w i j * u j ^ 2 + 2 * (w i j * u i * u j)) := by
    apply sum_nonneg
    intro i _
    apply sum_nonneg
    intro j _
    nlinarith [mul_nonneg (hp i j) (sq_nonneg (u i + u j))]
  simp only [sum_add_distrib, ← mul_sum] at hlocal
  linarith

/-- Negative Rayleigh estimate after the double difference identity. -/
theorem rayleigh {ι : Type*} (s : Finset ι) (w : ι → ι → ℝ) (u : ι → ℝ) (r Q : ℝ)
    (hs : ∀ i j, w i j = w j i) (hp : ∀ i j, 0 ≤ w i j)
    (hr : ∀ i ∈ s, ∑ j ∈ s, w i j ≤ r)
    (hd : Q ≤ -(2*r*(∑ i ∈ s, u i ^ 2)) - ∑ i ∈ s, ∑ j ∈ s, w i j * u i * u j) :
    Q ≤ -(r * ∑ i ∈ s, u i ^ 2) := by
  linarith [rowBound s w u r hs hp hr]

end PC3774
end ChainChecks
end

section
-- heat/Heat.lean
/-!
Conditional estimates from the three chain notes. The analytic hypotheses below
are inputs. This file does not import or replace an official Challenge.lean.
-/

open Finset

namespace Heat.PC630

/-- A finite dyadic tail estimate. The inequality on successive tails is
the stationary shell bound after multiplication by the initial radius and
the positive observability constant. -/
theorem dyadic_tail (tail : ℕ → ℝ)
    (hshell : ∀ n : ℕ, tail n - tail (n+1) ≤ 16 * (1/2 : ℝ)^n) (n : ℕ) :
    tail 0 - tail n ≤ 32 * (1 - (1/2 : ℝ)^n) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [pow_succ]
    linarith [hshell n]

/-- The projected hot and cold score inequalities and the cutoff-test
estimate imply a constructive two-sided current bound. -/
theorem current_bounds {J B hot cold D : ℝ}
    (hhot : 0 < 2 - J) (hcold : 0 < 1 + J)
    (hprojHot : J^2 ≤ 2 * (2-J) * hot)
    (hprojCold : J^2 ≤ (1+J) * cold)
    (hscore : hot + cold ≤ J/2)
    (hB : 0 < B) (hcutoff : 1/2 ≤ D)
    (htest : |D| ≤ Real.sqrt (J/2) * B) :
    1 / (2 * B^2) ≤ J ∧ J ≤ 1/2 := by
  have h1 : 0 ≤ hot := by
    by_contra! h
    have hn := mul_neg_of_pos_of_neg (mul_pos (by norm_num : (0:ℝ) < 2) hhot) h
    nlinarith [sq_nonneg J]
  have h2 : 0 ≤ cold := by
    by_contra! h
    have hn := mul_neg_of_pos_of_neg hcold h
    nlinarith [sq_nonneg J]
  have hJ : 0 ≤ J := by linarith
  have hsq : (1/2 : ℝ)^2 ≤ (Real.sqrt (J/2) * B)^2 := by
    have h := hcutoff.trans ((le_abs_self D).trans htest)
    exact pow_le_pow_left₀ (by norm_num) h 2
  rw [mul_pow, Real.sq_sqrt (by positivity : 0 ≤ J/2)] at hsq
  have hlo : 1 / (2 * B^2) ≤ J := by
    apply (div_le_iff₀ (by positivity : 0 < 2 * B^2)).2
    nlinarith
  refine ⟨hlo, ?_⟩
  have hJp : 0 < J := lt_of_lt_of_le (by positivity : 0 < 1 / (2 * B^2)) hlo
  have a := mul_le_mul_of_nonneg_left hprojHot hcold.le
  have b := mul_le_mul_of_nonneg_left hprojCold (mul_pos (by norm_num : (0:ℝ) < 2) hhot).le
  have c := mul_le_mul_of_nonneg_left hscore
    (mul_pos (mul_pos (by norm_num : (0:ℝ) < 2) hhot) hcold).le
  have key : J * (4 * J - 2) ≤ J * 0 := by linarith
  have := (mul_le_mul_iff_right₀ hJp).mp key
  linarith

end Heat.PC630

namespace Heat.PC631

/-- Set X = N^(1/18), u = (j/N)^(1/4). The averaged microscopic current
bound closes at the exponent 1/3 after multiplication by X^6. -/
theorem current_bootstrap {j X C u : ℝ} (hx : 1 ≤ X) (hc : 0 ≤ C)
    (hj : 0 ≤ j) (hu : u^4 * X^18 = j)
    (h : j ≤ C * (1 / X^9 + u)) :
    j * X^6 ≤ 2*C + 1 + (2*C)^4 := by
  have xp : 0 < X := by linarith
  have hj6 : 0 ≤ j * X^6 := by positivity
  by_cases hsmall : j ≤ 2*C / X^9
  · have h9 := (le_div_iff₀ (by positivity : 0 < X^9)).mp hsmall
    have h69 := mul_le_mul_of_nonneg_left (pow_le_pow_right₀ hx (show 6 ≤ 9 by decide)) hj
    linarith [show (0:ℝ) ≤ (2*C)^4 by positivity]
  · have hjp : 0 < j := lt_of_le_of_lt (by positivity : 0 ≤ 2*C / X^9)
      (lt_of_not_ge hsmall)
    have hju : j ≤ (2*C)*u := by
      rw [mul_add, ← mul_div_assoc, mul_one] at h
      have he : 2*C / X^9 = 2 * (C / X^9) := by ring
      rw [he] at hsmall
      linarith
    have h4 := mul_le_mul_of_nonneg_right (pow_le_pow_left₀ hj hju 4)
      (show 0 ≤ X^18 by positivity)
    have h3 : (j*X^6)^3 ≤ (2*C)^4 := by
      apply (mul_le_mul_iff_right₀ hjp).mp
      calc
        j * (j*X^6)^3 = j^4 * X^18 := by ring
        _ ≤ ((2*C)*u)^4 * X^18 := h4
        _ = j * (2*C)^4 := by rw [mul_pow, mul_assoc, hu, mul_comm]
    by_cases hm : j*X^6 ≤ 1
    · linarith [show (0:ℝ) ≤ (2*C)^4 by positivity]
    · have hpow := pow_le_pow_right₀ (le_of_not_ge hm) (show 1 ≤ 3 by decide)
      rw [pow_one] at hpow
      linarith

/-- A row with square mass at most one and local oscillations at most
C/X^3 on m consecutive entries has size O(1/X) at its first entry. -/
theorem row_entry {X C : ℝ} (u : ℕ → ℝ) (m : ℕ)
    (hx : 1 ≤ X) (hc : 0 ≤ C) (hlo : X^2 ≤ (m : ℝ))
    (hhi : (m : ℝ) ≤ 2*X^2) (hmass : ∑ k ∈ range m, (u k)^2 ≤ 1)
    (hstep : ∀ k < m, |u (k+1) - u k| ≤ C / X^3) :
    |u 0| ≤ (1+2*C)/X := by
  have xp : 0 < X := by linarith
  have mp : 0 < m := by
    have h : 0 < (m : ℝ) := lt_of_lt_of_le (by positivity : 0 < X^2) hlo
    exact_mod_cast h
  have hex : ∃ k ∈ range m, |u k| ≤ 1 / X := by
    by_contra! h
    have hsum : (∑ _k ∈ range m, (1/X)^2) < ∑ k ∈ range m, (u k)^2 := by
      apply sum_lt_sum_of_nonempty (nonempty_range_iff.mpr mp.ne')
      intro k hk
      have hlt := h k hk
      nlinarith [sq_abs (u k), abs_nonneg (u k), show 0 < 1/X by positivity]
    rw [sum_const, card_range, nsmul_eq_mul, div_pow, one_pow, ← mul_div_assoc,
      mul_one] at hsum
    have hcontra := (div_lt_iff₀ (by positivity : 0 < X^2)).mp (lt_of_lt_of_le hsum hmass)
    linarith
  obtain ⟨k,hk,huk⟩ := hex
  have htel : ∀ n ≤ m, |u n - u 0| ≤ (n:ℝ) * (C/X^3) := by
    intro n
    induction n with
    | zero => simp
    | succ n ih =>
      intro hnm
      calc
        |u (n+1) - u 0| ≤ |u (n+1) - u n| + |u n - u 0| := abs_sub_le _ _ _
        _ ≤ C/X^3 + (n:ℝ)*(C/X^3) := add_le_add (hstep n hnm) (ih (by omega))
        _ = (↑(n+1) : ℝ)*(C/X^3) := by push_cast; ring
  have hkm := (mem_range.mp hk).le
  have hdist : |u k - u 0| ≤ 2 * C / X := by
    calc
      _ ≤ (k:ℝ)*(C/X^3) := htel k hkm
      _ ≤ 2*X^2*(C/X^3) := mul_le_mul_of_nonneg_right
        (le_trans (by exact_mod_cast hkm : (k:ℝ) ≤ (m:ℝ)) hhi) (by positivity)
      _ = _ := by field_simp
  have ht := abs_sub_le (u 0) (u k) 0
  rw [sub_zero, abs_sub_comm (u 0), sub_zero] at ht
  rw [add_div]
  linarith

/-- The off-diagonal conditional Gaussian decomposition has a deterministic
rank-one term and a cross term controlled by a single stretch entry q.
Here R is the cold temperature and d the temperature difference. -/
theorem covariance_error {X N C R d q cov D : ℝ} (hx : 1 ≤ X)
    (hN : X ≤ N) (hq : |q| ≤ (1+2*C)/X)
    (hw : cov = d^2*D + R^2/(2*(N+1)^2) - R*d*q/(N+1)) :
    |N*cov - d^2*(N*D)| ≤ (R^2/2 + |R*d| * (1+2*C))/X := by
  have x0 : 0 < X := by linarith
  have n0 : 0 < N := by linarith
  have h1 : |N*R^2/(2*(N+1)^2)| ≤ (R^2/2)/X := by
    rw [abs_of_nonneg (by positivity : 0 ≤ N*R^2/(2*(N+1)^2))]
    apply (div_le_div_iff₀ (by positivity) x0).2
    have hnx : N*X ≤ (N+1)^2 := by nlinarith
    linarith [mul_le_mul_of_nonneg_right hnx (sq_nonneg R)]
  have h2 : |N/(N+1)*(R*d)*q| ≤ |R*d| * (1+2*C)/X := by
    have hl : |N/(N+1)| ≤ 1 := by
      rw [abs_of_nonneg (by positivity : 0 ≤ N/(N+1))]
      apply (div_le_iff₀ (by positivity)).2
      linarith
    rw [abs_mul, abs_mul]
    calc
      _ ≤ 1 * |R*d| * |q| := mul_le_mul_of_nonneg_right
        (mul_le_mul_of_nonneg_right hl (abs_nonneg _)) (abs_nonneg _)
      _ ≤ 1 * |R*d| * ((1+2*C)/X) := mul_le_mul_of_nonneg_left hq (by positivity)
      _ = _ := by ring
  rw [hw, show N*(d^2*D + R^2/(2*(N+1)^2) - R*d*q/(N+1)) - d^2*(N*D)
    = N*R^2/(2*(N+1)^2) - N/(N+1)*(R*d)*q by ring, add_div]
  refine le_trans ?_ (add_le_add h1 h2)
  simpa using abs_sub_le (N*R^2/(2*(N+1)^2)) 0 (N/(N+1)*(R*d)*q)

end Heat.PC631

namespace Heat.PC5592

/-- Left-endpoint contribution for b(t)^3 = b(0)^3 + t.  The index k is
q-5, so the coefficient k+3 realizes the gain of one power of q. -/
theorem cubic_step (k : ℕ) {x y : ℝ} (hx : 0 ≤ x) (hxy : x ≤ y) :
    ((k : ℝ)+3) * x^k * (y^3 - x^3) ≤ 3 * (y^(k+3) - x^(k+3)) := by
  have hy : 0 ≤ y := hx.trans hxy
  induction k with
  | zero => simp
  | succ k ih =>
    have hi := mul_le_mul_of_nonneg_left ih hx
    have d : y^3 - x^3 ≤ 3*y^2*(y-x) := by
      have h1 : y^2 + y*x + x^2 ≤ 3*y^2 := by nlinarith
      have h2 := mul_le_mul_of_nonneg_right h1 (sub_nonneg.mpr hxy)
      linarith
    have h3 := pow_le_pow_left₀ hx hxy 3
    have h4 : x^(k+1) * (y^3 - x^3) ≤ 3*y^(k+3)*(y-x) := by
      calc
        _ ≤ y^(k+1) * (y^3-x^3) :=
          mul_le_mul_of_nonneg_right (pow_le_pow_left₀ hx hxy _) (sub_nonneg.mpr h3)
        _ ≤ y^(k+1) * (3*y^2*(y-x)) := mul_le_mul_of_nonneg_left d (by positivity)
        _ = _ := by ring
    push_cast
    rw [show k+1+3 = k+3+1 by omega, pow_succ y (k+3), pow_succ x (k+3)]
    rw [pow_succ x k] at h4 ⊢
    linarith

theorem weighted_sum (k n : ℕ) (b : ℕ → ℝ) (T : ℝ)
    (hb : ∀ j, 0 ≤ b j)
    (hm : ∀ j, b j ≤ b (j+1)) (hT : ∀ j, b (j+1)^3 - b j^3 = T) :
    ((k:ℝ)+3) * T * (∑ j ∈ range n, b j^k) ≤ 3 * b n^(k+3) := by
  induction n with
  | zero =>
    rw [sum_range_zero, mul_zero]
    exact mul_nonneg (by norm_num) (pow_nonneg (hb 0) _)
  | succ n ih =>
    rw [sum_range_succ, mul_add]
    have h := cubic_step k (hb n) (hm n)
    rw [hT n] at h
    linarith

/-- One step of the time-resolved moment induction. M is the next moment,
A is the previous prefactor, B the target prefactor. The hypothesis on B
is exactly the slack after multiplying by the induction coefficient.
The auxiliary term a includes the initial and high-momentum errors. -/
theorem moment_step (k n : ℕ) (b : ℕ → ℝ) (T C A B a M : ℝ)
    (hb : ∀ j, 0 ≤ b j)
    (hm : ∀ j, b j ≤ b (j+1)) (hT : ∀ j, b (j+1)^3 - b j^3 = T)
    (hC : 0 ≤ C) (hA : 0 ≤ A)
    (hB : 6 * C * ((k:ℝ)+5)^3 * A ≤ ((k:ℝ)+3)*B)
    (ha : a ≤ B * b n^(k+3) / 2)
    (hM : M ≤ a + C * ((k:ℝ)+5)^3 * A * (T * ∑ j ∈ range n, b j^k)) :
    M ≤ B * b n^(k+3) := by
  have h1 := mul_le_mul_of_nonneg_left (weighted_sum k n b T hb hm hT)
    (show 0 ≤ C * ((k:ℝ)+5)^3 * A by positivity)
  have h2 := mul_le_mul_of_nonneg_right hB (pow_nonneg (hb n) (k+3))
  have h3 : C * ((k:ℝ)+5)^3 * A * (T * ∑ j ∈ range n, b j^k) ≤ B*b n^(k+3)/2 := by
    apply (mul_le_mul_iff_right₀ (show (0:ℝ) < (k:ℝ)+3 by positivity)).mp
    linarith only [h1, h2]
  linarith only [ha, hM, h3]

/-- At the stroboscopic maximum H of the energy drift, take r = t ω^(-8).
This absorbs both the entropy tilt and the bound E ≤ C + 2 I H. -/
theorem absorb_energy {T H C E I r : ℝ}
    (hH : 0 ≤ H) (hC : 0 ≤ C) (hE : 0 ≤ E)
    (hr : r ≤ T^2) (hsmall : 16 * C * I * T^2 ≤ 1)
    (hm : E ≤ C + 2 * I * H)
    (ht : H ≤ C * T * Real.sqrt H + C * E * (T^2 + r)) :
    H ≤ 10 * C^2 * T^2 := by
  have h0 := sq_nonneg (Real.sqrt H - C*T)
  have h1 := Real.sq_sqrt hH
  have h2 := mul_le_mul_of_nonneg_left hr (show 0 ≤ C * E by positivity)
  have h3 := mul_le_mul_of_nonneg_right hm (show 0 ≤ C * T^2 by positivity)
  have h4 := mul_le_mul_of_nonneg_right hsmall hH
  linarith only [h0,h1,h2,h3,h4,ht]

end Heat.PC5592
end

section
-- memory/Memory.lean
/-!
Two rectangular spectral windows and their zero-frequency atoms.

PC-6532 uses the triangular time filter. PC-6535 uses the normalized
finite Fejér filter on the principal frequency interval. These results
are independent of the origin of the spectral measure. Quantitative input
on the expectations of the two filters must come from the dynamics.
-/
noncomputable section
open MeasureTheory Real Set
namespace ChainMemory

def band (η : ℝ) : Set ℝ := {x | |x| ≤ η}

theorem measurable_band (η : ℝ) : MeasurableSet (band η) :=
  measurableSet_le (continuous_id.abs.measurable) measurable_const

/-- A long-time filter controls the band mass from below. A short-time
filter controls the band mass, hence the atom at zero, from above. -/
theorem filter_bounds (μ : Measure ℝ) [IsProbabilityMeasure μ]
    {η : ℝ} (hη : 0 ≤ η) {a b : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b)
    {f g : ℝ → ℝ} (hf : Integrable f μ) (hg : Integrable g μ)
    (funit : ∀ x, f x ≤ 1) (gpos : ∀ x, 0 ≤ g x)
    (far : ∀ x, η < |x| → f x ≤ a)
    (near : ∀ x, |x| ≤ η → 1 ≤ g x + b) :
    (∫ x, f x ∂μ) - a ≤ μ.real (band η) ∧
    μ.real (band η) ≤ (∫ x, g x ∂μ) + b ∧
    μ.real {0} ≤ (∫ x, g x ∂μ) + b := by
  have hi : Integrable ((band η).indicator (1 : ℝ → ℝ)) μ :=
    (integrable_const (1 : ℝ)).indicator (measurable_band η)
  have hup : μ.real (band η) ≤ (∫ x, g x ∂μ) + b := by
    have h : (band η).indicator (1 : ℝ → ℝ) ≤ (fun x => g x + b) := by
      intro x
      by_cases hx : x ∈ band η
      · rw [indicator_of_mem hx]
        exact near x hx
      · rw [indicator_of_notMem hx]
        exact add_nonneg (gpos x) hb
    have m : (∫ x, (band η).indicator (1 : ℝ → ℝ) x ∂μ) ≤ (∫ x, g x + b ∂μ) :=
      integral_mono hi (hg.add (integrable_const b)) h
    rw [integral_indicator_one (measurable_band η),
        integral_add hg (integrable_const b)] at m
    simpa using m
  refine ⟨?_, hup, (measureReal_mono ?_).trans hup⟩
  · have h : f ≤ (fun x => (band η).indicator (1 : ℝ → ℝ) x + a) := by
      intro x
      change f x ≤ (band η).indicator (1 : ℝ → ℝ) x + a
      by_cases hx : x ∈ band η
      · rw [indicator_of_mem hx]
        exact (funit x).trans (le_add_of_nonneg_right ha)
      · rw [indicator_of_notMem hx, zero_add]
        exact far x (lt_of_not_ge hx)
    have m : (∫ x, f x ∂μ) ≤ (∫ x, (band η).indicator (1 : ℝ → ℝ) x + a ∂μ) :=
      integral_mono hf (hi.add (integrable_const a)) h
    rw [integral_add hi (integrable_const a), integral_indicator_one (measurable_band η)] at m
    apply sub_le_iff_le_add.mpr
    simpa using m
  · intro x hx
    have h : x = 0 := hx
    change |x| ≤ η
    simpa [h] using hη

theorem sinc_sq_unit (u : ℝ) : sinc u ^ 2 ≤ 1 := by
  have h := pow_le_pow_left₀ (abs_nonneg _) (abs_sinc_le_one u) 2
  simpa only [sq_abs, one_pow] using h

theorem sinc_sq_near (u : ℝ) : 1 ≤ sinc u ^ 2 + u^2/3 := by
  have h : 1 - sinc u ≤ u^2 / 6 := by
    by_cases hu : u = 0
    · simp [hu]
    rw [sinc_of_ne_zero hu]
    calc
      _ = (u - sin u) / u := by field_simp
      _ ≤ |(u - sin u) / u| := le_abs_self _
      _ ≤ u^2/6 := by
        rw [abs_div, div_le_iff₀ (abs_pos.mpr hu)]
        calc
          _ ≤ |u|^3/6 := abs_sub_sin_le u
          _ = _ := by rw [pow_succ, sq_abs]; ring
  nlinarith [sq_nonneg (1 - sinc u)]

def triangular (T x : ℝ) : ℝ := sinc (T * x / 2) ^ 2

theorem triangular_far {T η x : ℝ} (hT : 0 < T) (hη : 0 < η) (hx : η < |x|) :
    triangular T x ≤ (2 / (T*η))^2 := by
  have hx0 : x ≠ 0 := abs_pos.mp (hη.trans hx)
  unfold triangular
  have hn : T*x/2 ≠ 0 := div_ne_zero (mul_ne_zero hT.ne' hx0) (by norm_num)
  apply sq_le_sq.mpr
  rw [sinc_of_ne_zero hn, abs_div, abs_div, abs_mul, abs_of_pos hT, abs_of_pos (by norm_num : (0:ℝ)<2),
      abs_of_pos (by positivity : (0:ℝ) < 2/(T*η))]
  apply (div_le_div_iff₀ (by positivity) (by positivity)).mpr
  have hs : |sin (T*x/2)| ≤ 1 := Real.abs_sin_le_one _
  calc
    _ ≤ 1 * (T*η) := mul_le_mul_of_nonneg_right hs (by positivity)
    _ ≤ _ := by nlinarith

theorem triangular_near {S η x : ℝ} (hS : 0 ≤ S) (hx : |x| ≤ η) :
    1 ≤ triangular S x + (S*η)^2 / 12 := by
  have h := pow_le_pow_left₀ (mul_nonneg hS (abs_nonneg x))
    (mul_le_mul_of_nonneg_left hx hS) 2
  rw [mul_pow, sq_abs, ← mul_pow] at h
  unfold triangular
  linarith [sinc_sq_near (S*x/2)]

/-- PC-6532, quantitative form of the two-filter implication in §4.
Set S = w and T = T_*. The explicit errors are ≤ w⁻²/12 and 4w⁻²
when w/T ≤ η ≤ w⁻². -/
theorem continuous_memory (μ : Measure ℝ) [IsProbabilityMeasure μ]
    {T S η : ℝ} (hT : 0 < T) (hS : 0 ≤ S) (hη : 0 < η)
    (hf : Integrable (triangular T) μ) (hg : Integrable (triangular S) μ) :
    (∫ x, triangular T x ∂μ) - (2/(T*η))^2 ≤ μ.real (band η) ∧
    μ.real (band η) ≤ (∫ x, triangular S x ∂μ) + (S*η)^2 / 12 ∧
    μ.real {0} ≤ (∫ x, triangular S x ∂μ) + (S*η)^2 / 12 := by
  exact filter_bounds μ hη.le (sq_nonneg _) (by positivity) hf hg
    (fun x => sinc_sq_unit _) (fun x => sq_nonneg _)
    (fun _ hx => triangular_far hT hη hx) (fun _ hx => triangular_near hS hx)


/-- Elementary bound for all integer multiples, including the zeros of sin. -/
theorem sin_nsmul (n : ℕ) (x : ℝ) : |sin (n*x)| ≤ n * |sin x| := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Nat.cast_succ, add_mul, one_mul, sin_add, add_mul, one_mul]
    refine (abs_add_le _ _).trans ?_
    rw [abs_mul, abs_mul]
    apply add_le_add
    · exact (mul_le_of_le_one_right (abs_nonneg _) (Real.abs_cos_le_one _)).trans ih
    · exact mul_le_of_le_one_left (abs_nonneg _) (Real.abs_cos_le_one _)

/-- Normalized Fejér kernel, using principal angles for the circle.
The argument outside [-π,π] is assigned zero. -/
def fejer (n : ℕ) (x : ℝ) : ℝ :=
  if |x| ≤ π then
    if x = 0 then 1 else (sin (n*(x/2)) / (n * sin (x/2)))^2
  else 0

theorem fejer_nonneg (n : ℕ) (x : ℝ) : 0 ≤ fejer n x := by
  unfold fejer
  split
  · split
    · exact zero_le_one
    · exact sq_nonneg _
  · exact le_rfl

theorem fejer_le_one (n : ℕ) (x : ℝ) : fejer n x ≤ 1 := by
  unfold fejer
  split
  · split
    · exact le_rfl
    · have h : |sin (n * (x/2)) / (n * sin (x/2))| ≤ 1 := by
        rw [abs_div, abs_mul, Nat.abs_cast]
        apply div_le_of_le_mul₀ (by positivity) zero_le_one
        simpa using sin_nsmul n (x/2)
      simpa only [sq_abs, one_pow] using pow_le_pow_left₀ (abs_nonneg _) h 2
  · exact zero_le_one

theorem sin_lower {x : ℝ} (hx : |x| ≤ π) : |x| / π ≤ |sin (x/2)| := by
  have hu : |x/2| = |x| / 2 := by rw [abs_div, abs_of_pos (by norm_num : (0:ℝ)<2)]
  calc
    _ = 2 / π * |x/2| := by rw [hu]; ring
    _ ≤ _ := Real.mul_abs_le_abs_sin (by rw [hu]; linarith)

theorem fejer_far {N : ℕ} {η x : ℝ} (hn : 0 < N) (hη : 0 < η) (hx : η < |x|) :
    fejer N x ≤ (π / (N*η))^2 := by
  have hn' : (0 : ℝ) < N := by exact_mod_cast hn
  have hx' : 0 < |x| := hη.trans hx
  unfold fejer
  split
  · rename_i hxπ
    rw [ite_eq_right (abs_pos.mp hx')]
    have hsin := sin_lower hxπ
    have hsin' : 0 < |sin (x/2)| := (div_pos hx' pi_pos).trans_le hsin
    apply sq_le_sq.mpr
    rw [abs_div, abs_mul, Nat.abs_cast, abs_of_pos (by positivity : 0 < π / (N*η))]
    apply (div_le_div_iff₀ (by positivity) (by positivity)).mpr
    calc
      _ ≤ 1 * (N*η) :=
        mul_le_mul_of_nonneg_right (Real.abs_sin_le_one _) (by positivity)
      _ ≤ N*(|sin (x/2)| * π) := by
        rw [one_mul]
        exact mul_le_mul_of_nonneg_left (hx.le.trans ((div_le_iff₀ pi_pos).mp hsin)) hn'.le
      _ = _ := by ring
  · exact sq_nonneg _

theorem fejer_near {M : ℕ} {η x : ℝ} (hm : 0 < M) (hη : η ≤ π) (hx : |x| ≤ η) :
    1 ≤ fejer M x + (M*η)^2 / 12 := by
  have hm' : (0:ℝ) < M := by exact_mod_cast hm
  have hxπ := hx.trans hη
  have h := triangular_near hm'.le hx
  refine h.trans (add_le_add ?_ le_rfl)
  unfold fejer triangular
  rw [ite_eq_left hxπ]
  by_cases hx0 : x = 0
  · simp [hx0]
  rw [ite_eq_right hx0, mul_div_assoc]
  have hsin : 0 < |sin (x/2)| :=
    (div_pos (abs_pos.mpr hx0) pi_pos).trans_le (sin_lower hxπ)
  have hm0 : (M:ℝ) * (x/2) ≠ 0 := mul_ne_zero hm'.ne' (div_ne_zero hx0 (by norm_num))
  rw [sinc_of_ne_zero hm0]
  apply sq_le_sq.mpr
  rw [abs_div, abs_div, abs_mul, abs_mul, Nat.abs_cast]
  exact div_le_div_of_nonneg_left (abs_nonneg _) (mul_pos hm' hsin)
    (mul_le_mul_of_nonneg_left Real.abs_sin_le_abs hm'.le)

/-- PC-6535, quantitative filter estimate in §5 of the research note.
N is the long window and M is the short window. The outside error
is π²/(Nη)², the inside error is (Mη)²/12. -/
theorem floquet_memory (μ : Measure ℝ) [IsProbabilityMeasure μ]
    {N M : ℕ} {η : ℝ} (hn : 0 < N) (hm : 0 < M) (hη : 0 < η) (hπ : η ≤ π)
    (hf : Integrable (fejer N) μ) (hg : Integrable (fejer M) μ) :
    (∫ x, fejer N x ∂μ) - (π/(N*η))^2 ≤ μ.real (band η) ∧
    μ.real (band η) ≤ (∫ x, fejer M x ∂μ) + (M*η)^2 / 12 ∧
    μ.real {0} ≤ (∫ x, fejer M x ∂μ) + (M*η)^2 / 12 := by
  exact filter_bounds μ hη.le (sq_nonneg _) (by positivity) hf hg
    (fejer_le_one _) (fejer_nonneg _)
    (fun _ hx => fejer_far hn hη hx) (fun _ hx => fejer_near hm hπ hx)


end ChainMemory
end
end

section
-- certs/PC2707.lean
/-! PC-2707. Local interval and peak certificates for 0.1-wide time cells.
The hypotheses are true endpoint and curvature enclosures. This file does
not construct the PXP propagator or verify the external sparse products. -/

open Set
namespace PC2707

variable {f d c : ℝ → ℝ} {a b t : ℝ}

theorem increment (hf : ∀ x, HasDerivAt f (d x) x) (h : a < b) :
    ∃ u ∈ Ioo a b, d u * (b - a) = f b - f a := by
  obtain ⟨u, hu, e⟩ := exists_hasDerivAt_eq_slope f d h
    (fun x _ => (hf x).continuousAt.continuousWithinAt) (fun x _ => hf x)
  exact ⟨u, hu, (eq_div_iff (sub_pos.mpr h).ne').mp e⟩

/-- Parabolic barrier proof of the 1/400 interpolation allowance.
Only the lower curvature bound is needed for the upper enclosure. -/
theorem upper (hf : ∀ x, HasDerivAt f (d x) x)
    (hd : ∀ x, HasDerivAt d (c x) x) (hw : b - a = 1 / 10)
    (hc : ∀ x ∈ Icc a b, -2 ≤ c x) {M : ℝ} (ha : f a ≤ M) (hb : f b ≤ M)
    (ht : t ∈ Icc a b) : f t ≤ M + 1 / 400 := by
  let g := fun x => f x + (x - a) * (x - b)
  let dg := fun x => d x + (1 * (x - b) + (x - a) * 1)
  have hg : ∀ x, HasDerivAt g (dg x) x := by
    intro x
    exact (hf x).add (((hasDerivAt_id' x).sub_const a).mul
      ((hasDerivAt_id' x).sub_const b))
  have mono : ∀ x y, a ≤ x → x < y → y ≤ b → dg x ≤ dg y := by
    intro x y ax xy yb
    obtain ⟨u, hu, e⟩ := increment hd xy
    have h := mul_le_mul_of_nonneg_right
      (hc u ⟨ax.trans hu.1.le, hu.2.le.trans yb⟩) (sub_nonneg.mpr xy.le)
    dsimp [dg]
    linarith only [e, h]
  have ga : g a ≤ M := by simpa [g] using ha
  have gb : g b ≤ M := by simpa [g] using hb
  have gt : g t ≤ M := by
    rcases ht.1.eq_or_lt with e | at'
    · exact e ▸ ga
    rcases ht.2.eq_or_lt with e | tb
    · exact e.symm ▸ gb
    rcases le_total 0 (dg t) with ph | nh
    · obtain ⟨u, hu, e⟩ := increment hg tb
      have h := mul_nonneg (ph.trans (mono t u ht.1 hu.1 hu.2.le)) (sub_nonneg.mpr ht.2)
      linarith only [h, e, gb]
    · obtain ⟨u, hu, e⟩ := increment hg at'
      have h := mul_nonpos_of_nonpos_of_nonneg ((mono u t hu.1.le hu.2 ht.2).trans nh)
        (sub_nonneg.mpr ht.1)
      linarith only [h, e, ga]
  have eb : b = a + 1/10 := by linarith only [hw]
  dsimp [g] at gt
  rw [eb] at gt
  nlinarith only [gt, sq_nonneg (t-a-1/20)]

theorem derivative_control (hd : ∀ x, HasDerivAt d (c x) x)
    (hc : ∀ x ∈ Icc a b, |c x| ≤ 2)
    {x y : ℝ} (ax : a ≤ x) (xy : x < y) (yb : y ≤ b) :
    |d y - d x| ≤ 2 * (y - x) := by
  obtain ⟨u, hu, e⟩ := increment hd xy
  rw [← e, abs_mul, abs_of_pos (sub_pos.mpr xy)]
  exact mul_le_mul_of_nonneg_right (hc u ⟨ax.trans hu.1.le, hu.2.le.trans yb⟩)
    (sub_nonneg.mpr xy.le)

/-- When both endpoint derivatives exceed the same positive margin,
even an uncontrolled curvature sign cannot hide a critical point. -/
theorem positive_cell (hd : ∀ x, HasDerivAt d (c x) x)
    (hc : ∀ x ∈ Icc a b, |c x| ≤ 2) (hw : b - a = 1/10)
    (ha : 1/10 < d a) (hb : 1/10 < d b) (ht : t ∈ Ioo a b) : 0 < d t := by
  have h := (abs_le.mp (derivative_control hd hc le_rfl ht.1 ht.2.le)).1
  have k := (abs_le.mp (derivative_control hd hc ht.1.le ht.2 le_rfl)).2
  linarith only [hw, ha, hb, h, k]

/-- The PXP pair inequality implies c < 0 when f > 1/2.
The two validated endpoint values alone suffice to invoke it on a cell. -/
theorem concave_cell (hf : ∀ x, HasDerivAt f (d x) x)
    (hd : ∀ x, HasDerivAt d (c x) x)
    (hc : ∀ x ∈ Icc a b, c x ≤ 2)
    (hp : ∀ x ∈ Icc a b, 1/2 < f x → c x < 0)
    (hw : b - a = 1/10) (ha : 1/2 + 1/400 < f a) (hb : 1/2 + 1/400 < f b) :
    StrictAntiOn d (Icc a b) := by
  have hneg : ∀ x ∈ Icc a b, c x < 0 := by
    intro x hx
    have h := upper (f := fun y => -f y) (d := fun y => -d y) (c := fun y => -c y)
      (fun y => (hf y).neg) (fun y => (hd y).neg) hw
      (fun y hy => neg_le_neg (hc y hy)) (M := -(min (f a) (f b)))
      (neg_le_neg (min_le_left _ _)) (neg_le_neg (min_le_right _ _)) hx
    exact hp x hx (by linarith only [h, lt_min ha hb])
  intro x hx y hy hxy
  obtain ⟨u, hu, e⟩ := increment hd hxy
  have p := mul_neg_of_neg_of_pos
    (hneg u ⟨hx.1.trans hu.1.le, hu.2.le.trans hy.2⟩) (sub_pos.mpr hxy)
  linarith only [e, p]

theorem unique_zero (hd : ∀ x, HasDerivAt d (c x) x) (hab : a < b)
    (dec : StrictAntiOn d (Icc a b)) (ha : 0 < d a) (hb : d b < 0) :
    ∃! u, u ∈ Ioo a b ∧ d u = 0 := by
  have cont : ContinuousOn d (Icc a b) :=
    fun x _ => (hd x).continuousAt.continuousWithinAt
  obtain ⟨u, hu, e⟩ := intermediate_value_Icc' hab.le cont
    (show (0 : ℝ) ∈ Icc (d b) (d a) from ⟨hb.le, ha.le⟩)
  have au : a < u := lt_of_le_of_ne hu.1 (by intro eq; rw [eq] at ha; linarith)
  have ub : u < b := lt_of_le_of_ne hu.2 (by intro eq; rw [← eq] at hb; linarith)
  refine ⟨u, ⟨⟨au,ub⟩,e⟩, ?_⟩
  intro v hv
  exact dec.injOn (Ioo_subset_Icc_self hv.1) hu (hv.2.trans e.symm)

theorem peak_bounds (hf : ∀ x, HasDerivAt f (d x) x)
    (dec : StrictAntiOn d (Icc a b)) (ht : t ∈ Ioo a b) (hz : d t = 0) :
    max (f a) (f b) < f t ∧
    f t ≤ min (f a + d a * (t-a)) (f b - d b * (b-t)) := by
  have ha : a ∈ Icc a b := ⟨le_rfl,(ht.1.trans ht.2).le⟩
  have hb : b ∈ Icc a b := ⟨(ht.1.trans ht.2).le,le_rfl⟩
  have hit : t ∈ Icc a b := Ioo_subset_Icc_self ht
  obtain ⟨u, hu, eu⟩ := increment hf ht.1
  obtain ⟨v, hv, ev⟩ := increment hf ht.2
  have hiu : u ∈ Icc a b := ⟨hu.1.le,(hu.2.trans ht.2).le⟩
  have hiv : v ∈ Icc a b := ⟨(ht.1.trans hv.1).le,hv.2.le⟩
  have pu := mul_pos (show 0 < d u by rw [← hz]; exact dec hiu hit hu.2) (sub_pos.mpr ht.1)
  have nv := mul_neg_of_neg_of_pos (show d v < 0 by rw [← hz]; exact dec hit hiv hv.1)
    (sub_pos.mpr ht.2)
  have su := mul_lt_mul_of_pos_right (dec ha hiu hu.1) (sub_pos.mpr ht.1)
  have sv := mul_lt_mul_of_pos_right (dec hiv hb hv.2) (sub_pos.mpr ht.2)
  exact ⟨max_lt (by linarith only [pu,eu]) (by linarith only [nv,ev]),
    le_min (by linarith only [su,eu]) (by linarith only [sv,ev])⟩

theorem tangent_intersection {A B p q x y : ℝ}
    (hp : 0 ≤ p) (hq : q ≤ 0) (hi : A+p*y = B-q*(1/10-y)) :
    min (A+p*x) (B-q*(1/10-x)) ≤ A+p*y := by
  rcases le_total x y with h|h
  · exact (min_le_left _ _).trans (by linarith only [mul_le_mul_of_nonneg_left h hp])
  · exact (min_le_right _ _).trans (by linarith only [hi,mul_le_mul_of_nonpos_left h hq])

end PC2707
end

section
-- certs/PXPCert.lean
/-! PC-2707. Exact integer checks of the finite-size certificate summaries.
The endpoint enclosures are inputs copied from the numerical certificate.
All ratios in the first section have been cleared of positive denominators.
No foreign arithmetic or external decision procedure is called. -/
namespace PXPCert

def factorial : Nat → Nat
  | 0 => 1
  | n + 1 => (n + 1) * factorial n

-- A common denominator for the order-32 exponential tail and the rounding terms.
def den : Nat := factorial 33 * 2^48
def errorNum : Nat := 2 * 3^33 * 2^48 + 21 * 32 * 1365 * factorial 33

theorem rounded_dimension : 1860498 < 1365^2 := by decide

theorem step_bound : 2 * 103 * errorNum * 10000 < den := by decide

theorem int64_headroom :
    30 * 32 * 2^48 < 2^63 ∧ 33 * 32 * 2^48 < 2^63 := by decide

/-- Inductive global budget in the common numerator units.
The one-step error hypothesis encodes nonamplification by the exact dynamics. -/
theorem global_error (e : Nat → Nat) (init : e 0 = 0)
    (step : ∀ n < 103, e (n+1) ≤ e n + errorNum) :
    ∀ n ≤ 103, 2 * e n * 10000 < den := by
  have growth : ∀ n ≤ 103, e n ≤ n * errorNum := by
    intro n
    induction n with
    | zero => intro _; simp [init]
    | succ k ih =>
      intro h
      rw [Nat.succ_mul]
      exact Nat.le_trans (step k h) (Nat.add_le_add_right (ih (Nat.le_of_succ_le h)) errorNum)
  intro n hn
  have h := Nat.le_trans (growth n hn) (Nat.mul_le_mul_right errorNum hn)
  have finalBound := step_bound
  rw [Nat.mul_assoc 2 103 errorNum] at finalBound
  exact Nat.lt_of_le_of_lt (Nat.mul_le_mul_right 10000 (Nat.mul_le_mul_left 2 h)) finalBound

structure Peaks where
  n : Nat
  firstLo : Nat
  firstHi : Nat
  secondLo : Nat
  secondHi : Nat

-- Time windows 48 and 95 (tenths). Heights are measured in millionths.
def data : List Peaks := [
  ⟨12,909729,909797,813709,816210⟩,
  ⟨14,909441,909494,817763,819660⟩,
  ⟨16,909449,909503,815619,817360⟩,
  ⟨18,909447,909501,815682,817396⟩,
  ⟨20,909447,909501,815464,817186⟩,
  ⟨22,909447,909502,815454,817178⟩,
  ⟨24,909447,909503,815449,817174⟩,
  ⟨26,909447,909505,815448,817175⟩,
  ⟨28,909446,909507,815447,817178⟩,
  ⟨30,909445,909512,815446,817183⟩ ]

theorem sizes : data.map Peaks.n = [12,14,16,18,20,22,24,26,28,30] := by rfl

theorem all_drops : ∀ r ∈ data,
    r.firstLo ≤ r.firstHi ∧ r.secondLo ≤ r.secondHi ∧
    89780 < r.firstLo - r.secondHi ∧
    (20 ≤ r.n → 909440 ≤ r.firstLo ∧ r.firstHi ≤ 909520 ∧
      815440 ≤ r.secondLo ∧ r.secondHi ≤ 817190 ∧
      92260 < r.firstLo - r.secondHi) := by decide

theorem second_nonmonotone :
    data[0].secondHi + 1553 ≤ data[1].secondLo ∧
    data[2].secondHi + 403 ≤ data[1].secondLo := by decide

end PXPCert
end

section
-- certs/PC6272.lean
/-! PC-6272. Exact nonresonance of the 16 distinct harmonic shells in
the 32-site periodic FPUT chain. The primitive-root expression reverses
the index, with k = 16-j for mode j. No analytic normal form is assumed
in the linear independence theorem. -/

namespace PC6272
open Polynomial

theorem shell_independence {K : Type*} [Field K] [CharZero K]
    {z : K} (hz : IsPrimitiveRoot z 64) :
    LinearIndependent ℚ (fun i : Fin 16 => z ^ i.val - z ^ (32-i.val)) := by
  have degree : (minpoly ℚ z).natDegree = 32 := by
    rw [← hz.minpoly_eq_cyclotomic_of_irreducible
      (cyclotomic.irreducible_rat (by decide : 0 < 64)), natDegree_cyclotomic]
    exact Nat.totient_prime_pow_succ Nat.prime_two 5
  have minus : z ^ 32 = -1 := by
    have hs : (z^32)^2 = 1 := by rw [← pow_mul]; exact hz.pow_eq_one
    exact (sq_eq_one_iff.mp hs).resolve_left
      (fun h => (by decide : ¬ 64 ∣ 32) ((hz.pow_eq_one_iff_dvd 32).mp h))
  have independent : LinearIndependent ℚ (fun i : Fin 32 => z ^ i.val) := by
    have p := linearIndependent_pow (K := ℚ) z
    rw [degree] at p
    exact p
  obtain ⟨g,hg⟩ := independent.repr.exists_extend
  have coord (i : Fin 32) : g (z^i.val) = Finsupp.single i 1 := by
    let x : Submodule.span ℚ (Set.range (fun k : Fin 32 => z ^ k.val)) :=
      ⟨z^i.val, Submodule.subset_span ⟨i,rfl⟩⟩
    exact (LinearMap.congr_fun hg x).trans (independent.repr_eq_single i x rfl)
  refine Fintype.linearIndependent_iff.mpr ?_
  intro a ha k
  let j : Fin 32 := ⟨k.val, by omega⟩
  let φ : K →ₗ[ℚ] ℚ := (Finsupp.lapply j).comp g
  have atPow (i : Fin 32) : φ (z^i.val) = if i = j then 1 else 0 := by
    change g (z^i.val) j = _
    rw [coord, Finsupp.single_apply]
  have atShell (i : Fin 16) :
      φ (z^i.val - z^(32-i.val)) = if i=k then (if k.val=0 then 2 else 1) else 0 := by
    let b : Fin 32 := ⟨i.val, by omega⟩
    have e : b = j ↔ i = k := by
      simp only [b, j, Fin.ext_iff]
    have main : φ (z^i.val) = if i=k then 1 else 0 := by
      have h := atPow b
      simp only [e] at h
      exact h
    rw [map_sub,main]
    by_cases iz : i.val = 0
    · have one : φ 1 = if i=k then 1 else 0 := by
        simpa only [iz, pow_zero] using main
      rw [iz, Nat.sub_zero, minus, map_neg, one]
      by_cases eq : i=k
      · have kz : k.val=0 := eq ▸ iz
        norm_num [eq,kz]
      · simp [eq]
    · let u : Fin 32 := ⟨32-i.val, by omega⟩
      have ne : u ≠ j := by
        intro eq
        have h := congrArg Fin.val eq
        dsimp [u,j] at h
        omega
      have tail : φ (z^(32-i.val)) = 0 := by
        exact (atPow u).trans (ite_eq_right ne)
      rw [tail,sub_zero]
      by_cases eq : i=k
      · have kz : k.val ≠ 0 := eq ▸ iz
        simp [eq,kz]
      · simp [eq]
  have h := congrArg φ ha
  simp only [map_sum, map_smul, atShell, map_zero, smul_eq_mul] at h
  rw [Finset.sum_eq_single k] at h
  · by_cases kz : k.val=0
    · norm_num [kz] at h
      exact h
    · simpa [kz] using h
  · intro i _ neq
    simp [neq]
  · simp

/-- Given the field-norm product certificate, the other 15 conjugates
supply the power 15 in the small-divisor bound. -/
theorem small_divisor (m w : ℝ) (hm : 0 < m)
    (others : Fin 15 → ℝ)
    (bound : ∀ i, |others i| ≤ 2*m)
    (integralNorm : 1 ≤ |w| * ∏ i, |others i|) :
    1/(2*m)^15 ≤ |w| := by
  have hp : (∏ i, |others i|) ≤ (2*m)^15 := by
    calc
      _ ≤ ∏ _i : Fin 15, 2*m :=
        Finset.prod_le_prod₀ (fun _ _ => abs_nonneg _) (fun i _ => bound i)
      _ = _ := by simp
  exact (div_le_iff₀ (by positivity : 0 < (2*m)^15)).mpr
    (integralNorm.trans (mul_le_mul_of_nonneg_left hp (abs_nonneg _)))

/-- Virial identity + symmetry of 31 momentum coordinates and a finite
time alternating-energy upper bound imply separation from equilibrium. -/
theorem target_gap (ε kinetic v₂ v₄ target observed : ℝ)
    (e : 0 < ε) (energy : kinetic + v₂ + v₄ = 32*ε)
    (virial : kinetic = v₂ + 2*v₄) (quartic : 0 ≤ v₄)
    (momentum : kinetic/31 ≤ target)
    (finiteTime : observed ≤ ε/10) :
    2*ε/5 < target - observed := by
  linarith

end PC6272
end

section
-- Extensions.lean
namespace ChainChecks

open Finset

namespace PC1199

/-- End-to-end scalar step, assuming the determinant, sector size and leakage bounds. -/
theorem groupedGap {ι : Type*} [DecidableEq ι] (s : Finset ι)
    (w : ι → ℝ) (D : ℝ) (hD : 1 ≤ D)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hu : ∀ i ∈ s, w i ≤ 2)
    (hdet : 1 ≤ ∏ i ∈ s, D * w i)
    (i : ι) (hi : i ∈ s) (hsmall : w i ≤ 1)
    (B : ℕ) (hdim : s.card ≤ B)
    (q l d : ℝ) (hq : 0 < q) (hq1 : q ≤ 1)
    (hleak : 1 / 2 ≤ l → q * d ≤ 10 * (1 - l ^ 2))
    (hcomp : 1 / 2 ≤ l → w i * (1 - d) ≤ 8 * d) :
    q * (1 / (2 * D) ^ B) / 320 ≤ 1 - l := by
  have h2 : 1 ≤ 2 * D := by linarith
  have hp := pow_le_pow_right₀ h2 hdim
  have hm := one_div_le_one_div_of_le (pow_pos (by linarith : 0 < 2 * D) s.card) hp
  have lower := hm.trans (arithmeticGap s w D hD hw hu hdet i hi)
  apply le_trans _ (transferGap q l d (w i) hq hq1 (hw i hi) hsmall hleak hcomp)
  exact div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left lower hq.le) (by norm_num)

end PC1199

namespace PC2714

/-- Uniform inverse-square tail after trimming each controlled star. -/
theorem starTail (r n : ℕ) (hr : 0 < r) :
    (∑ k ∈ range n, 1 / ((r:ℝ) + k + 1)^2) ≤ 1 / (r:ℝ) - 1 / ((r:ℝ) + n) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ, Nat.cast_succ, ← add_assoc]
    let x := (r:ℝ) + n
    have hx : 0 < x := by dsimp [x]; positivity
    have step : 1 / (x+1)^2 ≤ 1/x - 1/(x+1) := by
      have hy : 0 < x+1 := by positivity
      field_simp
      nlinarith
    dsimp [x] at step
    linarith

end PC2714

namespace PC3653

/-- Combinatorial size of the Hamming ball in the normalization estimate.
    Terms beyond t automatically vanish. -/
theorem outputCount (t k : ℕ) :
    (∑ i ∈ range (k+1), t.choose i) ≤ (1+t)^k := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [sum_range_succ]
    have h : t.choose (k+1) ≤ (1+t)^k * t := by
      apply le_trans (Nat.choose_le_pow t (k+1))
      rw [pow_succ]
      exact Nat.mul_le_mul_right t (Nat.pow_le_pow_left (by omega : t ≤ 1+t) k)
    rw [pow_succ,mul_add,mul_one]
    exact Nat.add_le_add ih h

/-- The complete pair-of-histories sum in the nuclear norm estimate. -/
theorem doubledHistory (G : ℕ) (b : ℝ) :
    (∑ j ∈ range (2*G+1), (16*b)^j * ((2*G).choose j:ℝ)) = (1+16*b)^(2*G) := by
  rw [add_comm (1:ℝ),add_pow]
  simp

end PC3653

namespace PC3774

/-- Discrete integration by parts with the two boundary values exposed. -/
theorem parts (n : ℕ) (u f : ℕ → ℝ) (hu : u 0 = 0) (hv : u (n+1) = 0) :
    (∑ i ∈ range (n+1), (u i - u (i+1)) * f i) =
    ∑ i ∈ range n, u (i+1) * (f (i+1) - f i) := by
  simp only [sub_mul,mul_sub,sum_sub_distrib]
  rw [sum_range_succ' (fun i => u i * f i),
      sum_range_succ (fun i => u (i+1) * f i)]
  simp [hu,hv]

/-- Double summation by parts for an arbitrary kernel. -/
theorem twice (n : ℕ) (K : ℕ → ℕ → ℝ) (u v : ℕ → ℝ)
    (hu : u 0 = 0) (hu' : u (n+1) = 0) (hv : v 0 = 0) (hv' : v (n+1) = 0) :
    (∑ i ∈ range (n+1), ∑ j ∈ range (n+1),
      (u i - u (i+1)) * ((v j - v (j+1)) * K i j)) =
    ∑ i ∈ range n, ∑ j ∈ range n,
      u (i+1) * (v (j+1) * ((K (i+1) (j+1) - K i (j+1)) - (K (i+1) j - K i j))) := by
  simp only [← mul_sum]
  rw [parts n u _ hu hu']
  apply sum_congr rfl
  intro i _
  rw [← sum_sub_distrib]
  simp only [← mul_sub]
  rw [parts n v (fun j => K (i+1) j - K i j) hv hv']

/-- For a Toeplitz kernel the mixed difference is the negative second difference. -/
theorem toeplitz (g : ℤ → ℝ) (i j : ℕ) :
    (g (((i+1:ℕ):ℤ) - ((j+1:ℕ):ℤ)) - g ((i:ℤ) - ((j+1:ℕ):ℤ))) -
      (g (((i+1:ℕ):ℤ) - j) - g ((i:ℤ) - j)) =
      -(g ((i:ℤ)-j+1) - 2*g ((i:ℤ)-j) + g ((i:ℤ)-j-1)) := by
  push_cast
  rw [show (i:ℤ)+1-(j+1) = (i:ℤ)-j by ring,
      show (i:ℤ)-(j+1) = (i:ℤ)-j-1 by ring,
      show (i:ℤ)+1-j = (i:ℤ)-j+1 by ring]
  ring

end PC3774
end ChainChecks
end

#print axioms ChainChecks.PC1199.arithmeticGap
#print axioms ChainChecks.PC1199.transferGap
#print axioms ChainChecks.PC2714.pathTail
#print axioms ChainChecks.PC2714.trimmedCone
#print axioms ChainChecks.PC3653.diagonalMass
#print axioms ChainChecks.PC3653.entropyBound
#print axioms ChainChecks.PC3774.rowBound
#print axioms ChainChecks.PC3774.rayleigh
#print axioms Heat.PC630.dyadic_tail
#print axioms Heat.PC630.current_bounds
#print axioms Heat.PC631.current_bootstrap
#print axioms Heat.PC631.row_entry
#print axioms Heat.PC631.covariance_error
#print axioms Heat.PC5592.cubic_step
#print axioms Heat.PC5592.weighted_sum
#print axioms Heat.PC5592.moment_step
#print axioms Heat.PC5592.absorb_energy
#print axioms ChainMemory.measurable_band
#print axioms ChainMemory.filter_bounds
#print axioms ChainMemory.sinc_sq_unit
#print axioms ChainMemory.sinc_sq_near
#print axioms ChainMemory.triangular_far
#print axioms ChainMemory.triangular_near
#print axioms ChainMemory.continuous_memory
#print axioms ChainMemory.sin_nsmul
#print axioms ChainMemory.fejer_nonneg
#print axioms ChainMemory.fejer_le_one
#print axioms ChainMemory.sin_lower
#print axioms ChainMemory.fejer_far
#print axioms ChainMemory.fejer_near
#print axioms ChainMemory.floquet_memory
#print axioms PC2707.increment
#print axioms PC2707.upper
#print axioms PC2707.derivative_control
#print axioms PC2707.positive_cell
#print axioms PC2707.concave_cell
#print axioms PC2707.unique_zero
#print axioms PC2707.peak_bounds
#print axioms PC2707.tangent_intersection
#print axioms PXPCert.rounded_dimension
#print axioms PXPCert.step_bound
#print axioms PXPCert.int64_headroom
#print axioms PXPCert.global_error
#print axioms PXPCert.sizes
#print axioms PXPCert.all_drops
#print axioms PXPCert.second_nonmonotone
#print axioms PC6272.shell_independence
#print axioms PC6272.small_divisor
#print axioms PC6272.target_gap
#print axioms ChainChecks.PC1199.groupedGap
#print axioms ChainChecks.PC2714.starTail
#print axioms ChainChecks.PC3653.outputCount
#print axioms ChainChecks.PC3653.doubledHistory
#print axioms ChainChecks.PC3774.parts
#print axioms ChainChecks.PC3774.twice
#print axioms ChainChecks.PC3774.toeplitz
