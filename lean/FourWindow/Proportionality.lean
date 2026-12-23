import Mathlib.Algebra.Field.Defs
import Mathlib.LinearAlgebra.Dual.Defs
import Mathlib.LinearAlgebra.TensorProduct.Basic

/-!
# Consecutive top lines in standard four-window coordinates

The three shared factors are grouped into U. In the second window they
precede V, so the rotation is the linear equivalence swapping V and U.
See sections/four_window.tex, lem:all-isom-projective-four.
-/

open scoped TensorProduct

namespace FourWindow

noncomputable section

variable {k : Type*} [Field k]
variable {V V' U U' : Type*}
  [AddCommGroup V] [Module k V] [AddCommGroup V'] [Module k V']
  [AddCommGroup U] [Module k U] [AddCommGroup U'] [Module k U']

/-- The hypothesis is about the image of a subspace, with no chosen multiplier. -/
def CarriesLine (e : V ≃ₗ[k] V') (x : V) (y : V') : Prop :=
  (Submodule.span k {x}).map e.toLinearMap = Submodule.span k {y}

theorem CarriesLine.multiplier {e : V ≃ₗ[k] V'} {x : V} {y : V'}
    (h : CarriesLine e x y) (hx : x ≠ 0) :
    ∃ c : k, c ≠ 0 ∧ e x = c • y := by
  have he : e x ∈ Submodule.span k {y} := by
    unfold CarriesLine at h
    rw [← h]
    exact ⟨x, Submodule.mem_span_singleton_self x, rfl⟩
  obtain ⟨c, hc⟩ := Submodule.mem_span_singleton.mp he
  refine ⟨c, ?_, hc.symm⟩
  intro hz
  apply hx
  apply e.injective
  rw [← hc, hz, zero_smul, map_zero]

/-- Contract all but the first factor, using the full algebraic dual. -/
def contract : V ⊗[k] U →ₗ[k] Module.Dual k U →ₗ[k] V :=
  TensorProduct.lift (LinearMap.smulRightₗ.comp (Module.Dual.eval k U)).flip

@[simp] theorem contract_tmul (v : V) (u : U) (ξ : Module.Dual k U) :
    contract (v ⊗ₜ[k] u) ξ = ξ u • v := rfl

/-- Pull back the functional along the map on the three shared factors. -/
theorem contract_map (A : V →ₗ[k] V') (P : U →ₗ[k] U') (w : V ⊗[k] U) :
    contract (TensorProduct.map A P w) =
      A.comp ((contract w).comp P.dualMap) := by
  apply LinearMap.ext
  intro ξ
  change contract (TensorProduct.map A P w) ξ = A (contract w (P.dualMap ξ))
  induction w using TensorProduct.induction_on with
  | zero => simp
  | tmul v u => simp [LinearMap.dualMap_apply]
  | add x y hx hy => simp only [map_add, LinearMap.add_apply, hx, hy]

theorem contract_congr (A : V ≃ₗ[k] V') (P : U ≃ₗ[k] U') (w : V ⊗[k] U) :
    contract (TensorProduct.congr A P w) =
      A.toLinearMap.comp ((contract w).comp P.dualMap.toLinearMap) :=
  contract_map A.toLinearMap P.toLinearMap w

/-- Moving the last arrow back to the first slot commutes with transport. -/
theorem rotate_congr (A : V ≃ₗ[k] V') (P : U ≃ₗ[k] U') (w : V ⊗[k] U) :
    TensorProduct.congr P A (TensorProduct.comm k V U w) =
      TensorProduct.comm k V' U' (TensorProduct.congr A P w) :=
  TensorProduct.map_comm P.toLinearMap A.toLinearMap w

/-- Cancel a common surjective contraction after a change of dual coordinates.
This step does not need either multiplier to be a unit. -/
theorem cancel_contraction
    (F : Module.Dual k U →ₗ[k] V) (F' : Module.Dual k U' →ₗ[k] V')
    (B : Module.Dual k U' ≃ₗ[k] Module.Dual k U)
    (A A' : V →ₗ[k] V') (c d : k)
    (onto : Function.Surjective F)
    (hc : A.comp (F.comp B.toLinearMap) = c • F')
    (hd : A'.comp (F.comp B.toLinearMap) = d • F') :
    c • A' = d • A := by
  apply LinearMap.ext
  intro v
  obtain ⟨u, rfl⟩ := onto v
  obtain ⟨ξ, rfl⟩ := B.surjective u
  have h := DFunLike.congr_fun hc ξ
  have h' := DFunLike.congr_fun hd ξ
  change A (F (B ξ)) = c • F' ξ at h
  change A' (F (B ξ)) = d • F' ξ at h'
  change c • A' (F (B ξ)) = d • A (F (B ξ))
  rw [h, h', smul_comm]

/-- The same multipliers as in the two top-line equations compare the
first and fifth arrows. Neither equation after contraction is assumed. -/
theorem projectiveFour
    (A A' : V ≃ₗ[k] V') (P : U ≃ₗ[k] U')
    (w : V ⊗[k] U) (wNext : U ⊗[k] V)
    (w' : V' ⊗[k] U') (wNext' : U' ⊗[k] V')
    (hw : w ≠ 0)
    (rot : wNext = TensorProduct.comm k V U w)
    (rot' : wNext' = TensorProduct.comm k V' U' w')
    (onto : Function.Surjective (contract w))
    (line : CarriesLine (TensorProduct.congr A P) w w')
    (lineNext : CarriesLine (TensorProduct.congr P A') wNext wNext') :
    ∃ c d : k, c ≠ 0 ∧ d ≠ 0 ∧
      TensorProduct.congr A P w = c • w' ∧
      TensorProduct.congr P A' wNext = d • wNext' ∧
      c • A'.toLinearMap = d • A.toLinearMap := by
  have hn : wNext ≠ 0 := by
    rw [rot]
    exact fun h => hw ((TensorProduct.comm k V U).injective (h.trans (map_zero _).symm))
  obtain ⟨c, hc, e⟩ := line.multiplier hw
  obtain ⟨d, hd, eNext⟩ := lineNext.multiplier hn
  refine ⟨c, d, hc, hd, e, eNext, ?_⟩
  have e' : TensorProduct.congr A' P w = d • w' := by
    apply (TensorProduct.comm k V' U').injective
    rw [← rotate_congr, ← rot, eNext, rot', map_smul]
  apply cancel_contraction (contract w) (contract w') P.dualMap
    A.toLinearMap A'.toLinearMap c d onto
  · rw [← contract_congr, e, map_smul]
  · rw [← contract_congr, e', map_smul]

end
end FourWindow
