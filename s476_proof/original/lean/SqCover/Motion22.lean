import SqCover.Blocks22
/-! Restate the finite result for rigid motions of the closed standard square.
Uses asa.jp's geometric equivalence in SqCover.Packing, MIT license. -/

namespace Motion22
open Set

noncomputable def tile (c : ℝ × ℝ) (θ : ℝ) : Set (ℝ × ℝ) :=
  (fun q : ℝ × ℝ =>
    (c.1 + (q.1 * Real.cos θ - q.2 * Real.sin θ),
     c.2 + (q.1 * Real.sin θ + q.2 * Real.cos θ))) ''
    (Icc (-(1 / 2)) (1 / 2) ×ˢ Icc (-(1 / 2)) (1 / 2))

def fits (L : ℝ) : Prop :=
  ∃ (c : Fin 476 → ℝ × ℝ) (θ : Fin 476 → ℝ),
    (∀ i, tile (c i) (θ i) ⊆ Icc 0 L ×ˢ Icc 0 L) ∧
    ∀ i j, i ≠ j → Disjoint (interior (tile (c i) (θ i))) (interior (tile (c j) (θ j)))

theorem sameProblem (L : ℝ) : fits L ↔ SqCover.Packs 476 L := by
  simp only [fits, tile, SqCover.Packs, SqCover.unitSquare_eq_image]

theorem fits_iff (L : ℝ) : fits L ↔ 22 ≤ L := by
  rw [sameProblem]
  have opt := SqCover.Block22.verified
  constructor
  · intro h
    exact opt.2 (show L ∈ {x : ℝ | SqCover.Packs 476 x} from h)
  · intro h
    obtain ⟨c, θ, box, sep⟩ := (show SqCover.Packs 476 22 from opt.1)
    refine ⟨c, θ, fun i => ?_, sep⟩
    exact (box i).trans (Set.prod_mono (Icc_subset_Icc le_rfl h) (Icc_subset_Icc le_rfl h))

theorem optimum : sInf {L : ℝ | fits L} = 22 := by
  have obj : IsLeast {L : ℝ | fits L} 22 := by
    refine ⟨(fits_iff 22).mpr le_rfl, ?_⟩
    exact fun L h => (fits_iff L).mp h
  exact obj.csInf_eq

#print axioms fits_iff
#print axioms optimum
end Motion22
