import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas
import Mathlib.Topology.MetricSpace.Contracting

open Set Metric
open scoped NNReal

section

variable {E V : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
  [CompleteSpace E] [FiniteDimensional ℝ E]
  [NormedAddCommGroup V] [NormedSpace ℝ V] [FiniteDimensional ℝ V]

/-- A preconditioned contraction with a small central residual has a nondegenerate zero. -/
theorem exists_nondegenerate_of_preconditioned_contraction
    (F : E → V) (A : E → E →L[ℝ] V) (Y : V →L[ℝ] E)
    (center : E) (r : ℝ) (q : ℝ≥0) (hr : 0 ≤ r) (hq : q < 1)
    (hdim : Module.finrank ℝ E = Module.finrank ℝ V)
    (hD : ∀ x ∈ closedBall center r, HasFDerivAt F (A x) x)
    (hbound : ∀ x ∈ closedBall center r,
      ‖ContinuousLinearMap.id ℝ E - Y.comp (A x)‖₊ ≤ q)
    (hshift : ‖Y (F center)‖ + q * r ≤ r) :
    ∃ x ∈ closedBall center r, F x = 0 ∧ Function.Bijective (A x) := by
  let g : E → E := fun x => x - Y (F x)
  have hgD (x) (hx : x ∈ closedBall center r) :
      HasFDerivAt g (ContinuousLinearMap.id ℝ E - Y.comp (A x)) x :=
    (hasFDerivAt_id x).sub (Y.hasFDerivAt.comp x (hD x hx))
  have hlip : LipschitzOnWith q g (closedBall center r) :=
    (convex_closedBall center r).lipschitzOnWith_of_nnnorm_hasFDerivWithin_le
      (fun x hx => (hgD x hx).hasFDerivWithinAt) hbound
  have hc : center ∈ closedBall center r := mem_closedBall_self hr
  have hmaps : MapsTo g (closedBall center r) (closedBall center r) := by
    intro x hx
    have hx' : dist x center ≤ r := hx
    have hdiff : dist (g x) (g center) ≤ q * r :=
      (hlip.dist_le_mul x hx center hc).trans (mul_le_mul_of_nonneg_left hx' q.coe_nonneg)
    have hcenter : dist (g center) center = ‖Y (F center)‖ := by
      rw [dist_eq_norm]
      dsimp [g]
      rw [sub_sub_cancel_left, norm_neg]
    apply mem_closedBall.mpr
    calc
      dist (g x) center ≤ dist (g x) (g center) + dist (g center) center := dist_triangle ..
      _ ≤ q * r + ‖Y (F center)‖ := by rw [hcenter]; gcongr
      _ ≤ r := by rwa [add_comm]
  have hcontract : ContractingWith q (hmaps.restrict g _ _) :=
    ⟨hq, fun a b => hlip a.property b.property⟩
  obtain ⟨x, hx, hfixed, _⟩ :=
    hcontract.exists_fixedPoint' isClosed_closedBall.isComplete hmaps hc (edist_ne_top _ _)
  have hinj : Function.Injective (Y.comp (A x)) := by
    apply (Y.comp (A x)).toLinearMap.ker_eq_bot.mp
    rw [Submodule.eq_bot_iff]
    intro w hw
    have hw' : Y (A x w) = 0 := hw
    have hle := (ContinuousLinearMap.id ℝ E - Y.comp (A x)).le_opNorm w
    have hval : (ContinuousLinearMap.id ℝ E - Y.comp (A x)) w = w := by
      simp [hw']
    rw [hval] at hle
    have hb : ‖ContinuousLinearMap.id ℝ E - Y.comp (A x)‖ ≤ (q : ℝ) := hbound x hx
    have hlt : (q : ℝ) < 1 := hq
    have hn := norm_nonneg w
    have hnzero : ‖w‖ = 0 := by nlinarith
    exact norm_eq_zero.mp hnzero
  have hAi : Function.Injective (A x) := fun _ _ h => hinj (congrArg Y h)
  have hAs : Function.Surjective (A x) :=
    (LinearMap.injective_iff_surjective_of_finrank_eq_finrank hdim).1 hAi
  have hYi : Function.Injective Y := by
    intro a b hab
    obtain ⟨u, rfl⟩ := hAs a
    obtain ⟨v, rfl⟩ := hAs b
    exact congrArg (A x) (hinj hab)
  have hzero : Y (F x) = 0 := by
    have hxg : x - Y (F x) = x := hfixed
    exact sub_eq_self.mp hxg
  exact ⟨x, hx, hYi (by simpa only [map_zero] using hzero), ⟨hAi, hAs⟩⟩


/-- A central derivative defect and a derivative Lipschitz estimate suffice on the ball. -/
theorem exists_nondegenerate_of_center_bounds
    (F : E → V) (A : E → E →L[ℝ] V) (Y : V →L[ℝ] E)
    (center : E) (r L : ℝ) (q : ℝ≥0) (hr : 0 ≤ r) (hL : 0 ≤ L) (hq : q < 1)
    (hdim : Module.finrank ℝ E = Module.finrank ℝ V)
    (hD : ∀ x ∈ closedBall center r, HasFDerivAt F (A x) x)
    (hlip : ∀ x ∈ closedBall center r, ‖A x - A center‖ ≤ L * ‖x - center‖)
    (hq_bound : ‖ContinuousLinearMap.id ℝ E - Y.comp (A center)‖ + ‖Y‖ * (L * r) ≤ q)
    (hshift : ‖Y (F center)‖ + q * r ≤ r) :
    ∃ x ∈ closedBall center r, F x = 0 ∧ Function.Bijective (A x) := by
  apply exists_nondegenerate_of_preconditioned_contraction F A Y center r q hr hq hdim hD
    (hshift := hshift)
  intro x hx
  have hxr : ‖x - center‖ ≤ r := by simpa only [mem_closedBall, dist_eq_norm] using hx
  have hA : ‖A x - A center‖ ≤ L * r :=
    (hlip x hx).trans (mul_le_mul_of_nonneg_left hxr hL)
  change ‖ContinuousLinearMap.id ℝ E - Y.comp (A x)‖ ≤ (q : ℝ)
  have hrew :
      ContinuousLinearMap.id ℝ E - Y.comp (A x) =
        (ContinuousLinearMap.id ℝ E - Y.comp (A center)) - Y.comp (A x - A center) := by
    ext u
    simp
  rw [hrew]
  have hp : ‖Y.comp (A x - A center)‖ ≤ ‖Y‖ * ‖A x - A center‖ :=
    Y.opNorm_comp_le (A x - A center)
  have hm : ‖Y‖ * ‖A x - A center‖ ≤ ‖Y‖ * (L * r) :=
    mul_le_mul_of_nonneg_left hA (norm_nonneg Y)
  exact (norm_sub_le _ _).trans ((add_le_add le_rfl (hp.trans hm)).trans hq_bound)

end

#print axioms exists_nondegenerate_of_center_bounds
#print axioms exists_nondegenerate_of_preconditioned_contraction
