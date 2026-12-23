import FourWindow.Proportionality
import Mathlib.LinearAlgebra.Basis.VectorSpace

/-!
# From the common length-three space to four individual factors

F represents the length-three intersection, embedded in U. The complementary
products give perfect pairings on F, not on the entire threefold tensor product.
-/

open scoped TensorProduct

namespace FourWindow

noncomputable section

variable {k : Type*} [Field k]
variable {V V' F U : Type*}
  [AddCommGroup V] [Module k V] [AddCommGroup V'] [Module k V']
  [AddCommGroup F] [Module k F] [AddCommGroup U] [Module k U]

/-- Expansion using the coordinates of the common length-three space. -/
theorem expand_contract {ι : Type*} [Fintype ι] (b : Module.Basis ι k F)
    (x : V ⊗[k] F) :
    ∑ i, contract x (b.coord i) ⊗ₜ[k] b i = x := by
  induction x using TensorProduct.induction_on with
  | zero => simp
  | tmul v f =>
    simp only [contract_tmul, Module.Basis.coord_apply, TensorProduct.smul_tmul,
      ← TensorProduct.tmul_sum, Module.Basis.sum_repr]
  | add x y hx hy =>
    simp only [map_add, LinearMap.add_apply, TensorProduct.add_tmul, Finset.sum_add_distrib, hx, hy]

/-- In the coordinates V ⊗ F and F ⊗ V', comparing the two perfect
contractions by R ∘ L⁻¹ sends the first generator to the second after rotation.
Here V' is the space four positions later in the *same* algebra. -/
theorem topRotation {ι : Type*} [Fintype ι] (b : Module.Basis ι k F)
    (x : V ⊗[k] F) (y : F ⊗[k] V')
    (L : Module.Dual k F ≃ₗ[k] V) (R : Module.Dual k F ≃ₗ[k] V')
    (left : contract x = L.toLinearMap)
    (right : contract ((TensorProduct.comm k V' F).symm y) = R.toLinearMap) :
    y = TensorProduct.comm k V' F
      (TensorProduct.congr (L.symm.trans R) (LinearEquiv.refl k F) x) := by
  apply (TensorProduct.comm k V' F).symm.injective
  rw [LinearEquiv.symm_apply_apply]
  have same : contract ((TensorProduct.comm k V' F).symm y) =
      contract (TensorProduct.congr (L.symm.trans R) (LinearEquiv.refl k F) x) := by
    rw [right, contract_congr, left]
    apply LinearMap.ext
    intro ξ
    change R ξ = R (L.symm (L ξ))
    rw [LinearEquiv.symm_apply_apply]
  exact (expand_contract b _).symm.trans
    ((congrArg (fun T : Module.Dual k F →ₗ[k] V' =>
      ∑ i, T (b.coord i) ⊗ₜ[k] b i) same).trans (expand_contract b _))

/-- A functional on the shared subspace extends to the threefold product. -/
theorem fullContraction (j : F →ₗ[k] U) (hj : Function.Injective j)
    (x : V ⊗[k] F) (hx : Function.Surjective (contract x)) :
    Function.Surjective (contract (TensorProduct.map LinearMap.id j x)) := by
  rw [contract_map]
  obtain ⟨r, hr⟩ := j.exists_leftInverse_of_injective (LinearMap.ker_eq_bot.mpr hj)
  intro v
  obtain ⟨ξ, rfl⟩ := hx v
  refine ⟨ξ.comp r, ?_⟩
  change contract x (j.dualMap (ξ.comp r)) = contract x ξ
  have he : j.dualMap (ξ.comp r) = ξ := by
    change ξ.comp (r.comp j) = ξ
    rw [hr, LinearMap.comp_id]
  rw [he]

/-- A pair of generators **before embedding** in the full fourfold tensors.
The common contraction L encodes standard coordinates: in the original
coordinates the two perfect contractions may have different targets.
No rotation identity on tensors is a field of this structure. -/
structure StandardPair (k V U F : Type*) [Field k] [AddCommGroup V] [Module k V]
    [AddCommGroup U] [Module k U] [AddCommGroup F] [Module k F] where
  basis : Module.Basis (Fin 4) k F
  j : F →ₗ[k] U
  inj : Function.Injective j
  x : V ⊗[k] F
  y : F ⊗[k] V
  L : Module.Dual k F ≃ₗ[k] V
  left : contract x = L.toLinearMap
  right : contract ((TensorProduct.comm k V F).symm y) = L.toLinearMap

namespace StandardPair

/-- Put an arbitrary pair of perfect contractions into standard coordinates.
The last factor of the second generator is transported by L ∘ R⁻¹. -/
def ofPerfect (b : Module.Basis (Fin 4) k F)
    (j : F →ₗ[k] U) (hj : Function.Injective j)
    (x : V ⊗[k] F) (y : F ⊗[k] V')
    (L : Module.Dual k F ≃ₗ[k] V) (R : Module.Dual k F ≃ₗ[k] V')
    (hl : contract x = L.toLinearMap)
    (hr : contract ((TensorProduct.comm k V' F).symm y) = R.toLinearMap) :
    StandardPair k V U F where
  basis := b
  j := j
  inj := hj
  x := x
  y := TensorProduct.congr (LinearEquiv.refl k F) (R.symm.trans L) y
  L := L
  left := hl
  right := by
    rw [← (TensorProduct.comm k V' F).apply_symm_apply y, rotate_congr,
      LinearEquiv.symm_apply_apply, contract_congr, hr]
    apply LinearMap.ext
    intro ξ
    change L (R.symm (R ξ)) = L ξ
    rw [LinearEquiv.symm_apply_apply]

variable (s : StandardPair k V U F)

def first : V ⊗[k] U := TensorProduct.map LinearMap.id s.j s.x

def second : U ⊗[k] V := TensorProduct.map s.j LinearMap.id s.y

theorem onto : Function.Surjective (contract s.first) := by
  apply fullContraction s.j s.inj s.x
  rw [s.left]
  exact s.L.surjective

theorem first_ne_zero : s.first ≠ 0 := by
  have hn : s.basis.coord 0 ≠ 0 := by
    intro hz
    have h : s.basis.coord 0 (s.basis 0) = 1 := by
      rw [Module.Basis.coord_apply, Module.Basis.repr_self, Finsupp.single_eq_same]
    rw [hz, LinearMap.zero_apply] at h
    exact zero_ne_one h
  obtain ⟨ξ, hξ⟩ := s.onto (s.L (s.basis.coord 0))
  intro he
  apply s.L.map_ne_zero_iff.mpr hn
  rw [← hξ, he, map_zero, LinearMap.zero_apply]

theorem rotation : s.second = TensorProduct.comm k V U s.first := by
  have hy := topRotation s.basis s.x s.y s.L s.L s.left s.right
  rw [LinearEquiv.symm_trans_self, TensorProduct.congr_refl_refl, LinearEquiv.refl_apply] at hy
  unfold first second
  rw [hy, TensorProduct.map_comm]

end StandardPair

variable {F' X Y Z X' Y' Z' : Type*}
  [AddCommGroup F'] [Module k F']
  [AddCommGroup X] [Module k X] [AddCommGroup Y] [Module k Y]
  [AddCommGroup Z] [Module k Z] [AddCommGroup X'] [Module k X']
  [AddCommGroup Y'] [Module k Y'] [AddCommGroup Z'] [Module k Z']

/-- The maps on the three common arrows are identical in both comparisons. -/
def triple (p : X ≃ₗ[k] X') (q : Y ≃ₗ[k] Y') (r : Z ≃ₗ[k] Z') :
    X ⊗[k] (Y ⊗[k] Z) ≃ₗ[k] X' ⊗[k] (Y' ⊗[k] Z') :=
  TensorProduct.congr p (TensorProduct.congr q r)

/-- Five consecutive arrows between two standard windows. Only the images
of the two lines are given. Their generators, the rotation of either pair,
the multipliers and the full contraction equations are kept distinct. -/
theorem fourFactors
    (f₀ : V ≃ₗ[k] V') (f₁ : X ≃ₗ[k] X') (f₂ : Y ≃ₗ[k] Y')
    (f₃ : Z ≃ₗ[k] Z') (f₄ : V ≃ₗ[k] V')
    (s : StandardPair k V (X ⊗[k] (Y ⊗[k] Z)) F)
    (t : StandardPair k V' (X' ⊗[k] (Y' ⊗[k] Z')) F')
    (h₀ : CarriesLine (TensorProduct.congr f₀ (triple f₁ f₂ f₃)) s.first t.first)
    (h₁ : CarriesLine (TensorProduct.congr (triple f₁ f₂ f₃) f₄) s.second t.second) :
    ∃ a : k, a ≠ 0 ∧ f₄.toLinearMap = a • f₀.toLinearMap := by
  obtain ⟨c, d, hc, hd, _, _, h⟩ :=
    projectiveFour f₀ f₄ (triple f₁ f₂ f₃) s.first s.second t.first t.second
      s.first_ne_zero s.rotation t.rotation s.onto h₀ h₁
  refine ⟨c⁻¹ * d, mul_ne_zero (inv_ne_zero hc) hd, ?_⟩
  rw [mul_smul, ← h, inv_smul_smul₀ hc]

end
end FourWindow
