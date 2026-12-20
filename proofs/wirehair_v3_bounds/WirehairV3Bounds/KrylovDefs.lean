module

public import WirehairV3Bounds.Defs

@[expose] public section

namespace WirehairV3Bounds

/-- Multi-chain upper block-triangular Krylov companion matrix on
$\Sigma_{i : \mathrm{Fin}\,c} \mathrm{Fin}(d_i + 1)$ (`codec/v3/wh3_pencil_solver.cpp:4170-4212`):
diagonal block $i$ is `companionMatrixF2 (d i) (coeff i)`, while off-diagonal block $(i_1, i_2)$
($i_1 < i_2$) is nonzero exclusively in the final column $j_2 = d_{i_2}$ (`earlier i₁ i₂`),
matching `dep_mask & ((1ULL << start_i) - 1)`. -/
def upperCompanionChainMatrix {c : ℕ} (d : Fin c → ℕ)
    (coeff : ∀ i : Fin c, Fin (d i + 1) → ZMod 2)
    (earlier : ∀ (i₁ _i₂ : Fin c), Fin (d i₁ + 1) → ZMod 2) :
    Matrix (Σ i : Fin c, Fin (d i + 1)) (Σ i : Fin c, Fin (d i + 1)) (ZMod 2) :=
  fun ⟨i₁, j₁⟩ ⟨i₂, j₂⟩ =>
    if h : i₁ = i₂ then
      companionMatrixF2 (d i₁) (coeff i₁) j₁ (h ▸ j₂)
    else if i₁ < i₂ ∧ j₂.1 = d i₂ then
      earlier i₁ i₂ j₁
    else
      0

end WirehairV3Bounds
