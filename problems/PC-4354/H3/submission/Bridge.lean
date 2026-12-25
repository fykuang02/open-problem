import H3Base
import Ground

/-! H13 energy bound, H3 trial, and the limiting functional.
    EnergyUpperBound is an explicit theorem argument. No axioms are added. -/
namespace LocalH3
open Hubbard HB HB.An

theorem trial_of_energy {a e : ℝ} (ha : EnergyUpperBound 8 a) (he : -a < e) :
    Trial e := by
  obtain ⟨m₀, h⟩ := ha (e + a) (by linarith)
  refine ⟨m₀, ?_⟩
  intro m hm
  have hc : eighthDoped m ≤ Fintype.card (Site m) := by
    have hsize : Fintype.card (Site m) = (side m)^2 := by simp [sq]
    rw [hsize]
    unfold side eighthDoped
    rw [mul_pow]
    exact Nat.mul_le_mul_right _ (by decide)
  obtain ⟨ψ,hψ⟩ := exists_ground hc 8
  refine ⟨toV ψ, inSec_toV ψ, ground_norm hψ, ?_⟩
  have henergy := h m hm ψ hψ
  unfold energyPerSite at henergy
  rw [expectation_eq, show (-a + (e + a)) = e by ring] at henergy
  have hv : (0 : ℝ) < (volume m : ℝ) := by unfold volume side; positivity
  have hx := (div_le_iff₀ hv).mp henergy
  have hc' : (volume m : ℝ) = Vol m := by simp only [Vol, volume, Nat.cast_pow]
  rw [hc'] at hx
  exact hx

theorem h3_trial (h13 : EnergyUpperBound 8 (3606723 / 5000000 : ℝ)) :
    Trial (-(11271 : ℝ) / 15625) :=
  trial_of_energy h13 (by norm_num)

theorem h3_analysis (h13 : EnergyUpperBound 8 (3606723 / 5000000 : ℝ)) :
    AnalysisStatementE (-(11271 : ℝ) / 15625) :=
  analysisE (h3_trial h13)

end LocalH3

#print axioms LocalH3.h3_trial
#print axioms LocalH3.h3_analysis
