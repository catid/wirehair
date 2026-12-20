module

public meta import Lean
public import Solution

@[expose] public section

/-!
# Compile-Time Kernel & Axiom Audit (`WirehairV3Bounds`)

Enforces six fail-closed compile-time invariants across `Challenge`, `Solution`, `comparator.json`,
`formalization.yaml`, and `WirehairV3Bounds`:
1. `Challenge.lean` physical size caps (`<= 1,000` lines, `<= 102,400` bytes / `100 KiB`) and strict
   import isolation (`Init` / `Std` / `Lean` / `Mathlib.*` only — zero `WirehairV3Bounds` imports).
2. Zero `sorryAx` in any definition (`ConstantInfo.defnInfo`) in `Challenge`.
3. Cross-environment kernel/Meta definitional equality (`isDefEq`) and list uniqueness across all
   `17` public definitions/abbreviations (`16` `def` + `1` `abbrev`, both `type` and `value`) and
   all `18` advertised public theorems (`type` and `levelParams.length`), cross-checked against
   both `comparator.json` and `formalization.yaml`.
4. Transitive `Lean.collectAxioms` audit on all `18` public theorems and all `18` ground
   non-vacuity witnesses: strictly `⊆ {propext, Quot.sound, Classical.choice}` (`0`
   `Lean.ofReduceBool`, `0` `Lean.trustCompiler`, `0` `sorryAx`).
5. Full-module constant scan across `WirehairV3Bounds*`, `Solution`, and `AxiomAudit` rejecting
   any custom `axiomInfo`, `opaqueInfo`, `unsafe` declaration, compiler-trust reduction, proof
   hole, or vacuous `True` theorem.
6. Constructive ground non-vacuity witnesses (`witness_01` .. `witness_18`) instantiating every
   public theorem (`1` .. `18`) in Lean's kernel with genuinely nontrivial parameters.
-/

open scoped BigOperators Matrix Polynomial

namespace WirehairV3Bounds.AxiomAudit

open Lean Meta Elab Command
open WirehairV3Bounds

/-! ## Constructive Ground Non-Vacuity Witnesses (`witness_01` .. `witness_18`) -/

private lemma pencil01_det_eq_X :
    (binaryPencilPoly (0 : Matrix (Fin 1) (Fin 1) (ZMod 2)) 1).det = Polynomial.X := by
  rw [Matrix.det_fin_one]
  simp [binaryPencilPoly]

theorem witness_01 :
    (Finset.univ.filter (fun α : ZMod 2 =>
      (binaryPencilEval (ZMod 2) α (0 : Matrix (Fin 1) (Fin 1) (ZMod 2)) 1).det = 0)).card ≤ 1 := by
  have hdet : (binaryPencilPoly (0 : Matrix (Fin 1) (Fin 1) (ZMod 2)) 1).det ≠ 0 := by
    rw [pencil01_det_eq_X]
    exact Polynomial.X_ne_zero
  exact (binary_pencil_schwartz_zippel_root_bound
    (L := ZMod 2) (0 : Matrix (Fin 1) (Fin 1) (ZMod 2)) 1 hdet).2.2

theorem witness_02 :
    ∃ (A B : Matrix (Fin 32) (Fin 32) (ZMod 2)),
      (binaryPencilPoly A B).det ≠ 0 ∧
      (binaryPencilEval (AdjoinRoot rsBytePoly8) (AdjoinRoot.root rsBytePoly8) A B).det = 0 ∧
      ({rsBytePoly8} : Finset (Polynomial (ZMod 2))).card ≤ 32 / 8 := by
  obtain ⟨hrs_mon, hrs_deg, hrs_irr⟩ := rsBytePoly8_monic_deg_and_irreducible
  obtain ⟨_, _, A, B, _, hdet_eq, hdet_rs, _⟩ :=
    gf256_0x11D_vs_gf2_64_0x1B_concrete_separation (H := 32) (by decide)
  have hdet_ne : (binaryPencilPoly A B).det ≠ 0 := by
    rw [hdet_eq]
    exact hrs_irr.ne_zero
  have hS : ∀ p ∈ ({rsBytePoly8} : Finset (Polynomial (ZMod 2))),
      p.Monic ∧ p.natDegree = 8 ∧ Irreducible p ∧
        (binaryPencilEval (AdjoinRoot p) (AdjoinRoot.root p) A B).det = 0 := by
    intro p hp
    rw [Finset.mem_singleton] at hp
    subst hp
    exact ⟨hrs_mon, hrs_deg, hrs_irr, hdet_rs⟩
  have hbound := binary_pencil_bad_irreducible_moduli_bound (f := 32) (m := 8) (by decide)
    A B hdet_ne {rsBytePoly8} hS
  exact ⟨A, B, hdet_ne, hdet_rs, hbound.2.2.1⟩

theorem witness_03 :
    ∀ v : Fin 1 → AdjoinRoot rsBytePoly8,
      (binaryPencilEval (AdjoinRoot rsBytePoly8) (AdjoinRoot.root rsBytePoly8)
        (Matrix.of ![![1], ![0]] : Matrix (Fin 2) (Fin 1) (ZMod 2)) 0).mulVec v = 0 → v = 0 := by
  obtain ⟨_, hrs_deg, hrs_irr⟩ := rsBytePoly8_monic_deg_and_irreducible
  let _ : Fact (Irreducible rsBytePoly8) := ⟨hrs_irr⟩
  have hθ : Polynomial.aeval (AdjoinRoot.root rsBytePoly8) rsBytePoly8 = 0 := by
    rw [AdjoinRoot.aeval_eq, AdjoinRoot.mk_self]
  have hrank : hasFullPolyColRank
      (Matrix.of ![![1], ![0]] : Matrix (Fin 2) (Fin 1) (ZMod 2)) 0 := by
    refine ⟨⟨![0], by intro i j _; exact Subsingleton.elim i j⟩, ?_⟩
    rw [Matrix.det_fin_one]
    simp only [binaryPencilPoly, Matrix.submatrix_apply, id_eq, Matrix.add_apply,
      Matrix.smul_apply, Matrix.map_apply, Matrix.zero_apply, map_zero, smul_zero, add_zero]
    dsimp
    exact one_ne_zero
  exact (rectangular_binary_pencil_full_col_rank_iff_of_deg_gt
    (Matrix.of ![![1], ![0]] : Matrix (Fin 2) (Fin 1) (ZMod 2)) 0
    hrs_irr (AdjoinRoot.root rsBytePoly8) hθ (by omega)).mpr hrank

theorem witness_04 :
    ∃ A B : Matrix (Fin 16) (Fin 16) (ZMod 2),
      (binaryPencilPoly A B).det = rsBytePoly8 ∧
      (binaryPencilEval (AdjoinRoot rsBytePoly8) (AdjoinRoot.root rsBytePoly8) A B).det = 0 ∧
      (binaryPencilEval (AdjoinRoot wh3MainPoly64) (AdjoinRoot.root wh3MainPoly64) A B).det ≠ 0 := by
  obtain ⟨hrs_mon, hrs_deg, hrs_irr⟩ := rsBytePoly8_monic_deg_and_irreducible
  obtain ⟨_, h64_deg, h64_irr⟩ := wh3_all_eight_extension_polys_irreducible 8 (by decide)
  have hS_irr : ∀ p ∈ ({rsBytePoly8} : Finset (Polynomial (ZMod 2))),
      p.Monic ∧ p.natDegree = 8 ∧ Irreducible p := by
    intro p hp
    rw [Finset.mem_singleton] at hp
    subst hp
    exact ⟨hrs_mon, hrs_deg, hrs_irr⟩
  obtain ⟨A, B, hdet_eq, _, _, hbad, hgood⟩ :=
    binary_pencil_small_field_collapse_and_tight_moduli (H := 16) (m := 8) (by decide)
      {rsBytePoly8} hS_irr (by decide)
  rw [Finset.prod_singleton] at hdet_eq
  refine ⟨A, B, hdet_eq, hbad rsBytePoly8 (Finset.mem_singleton_self _),
    hgood wh3MainPoly64 h64_irr ?_⟩
  have h64 : wh3MainPoly64.natDegree = 64 := h64_deg
  omega

theorem witness_05 :
    Irreducible rsBytePoly8 ∧ Irreducible wh3MainPoly64 ∧
    ∃ A B : Matrix (Fin 48) (Fin 48) (ZMod 2),
      hasFullPolyColRank A B ∧
      (binaryPencilEval (AdjoinRoot rsBytePoly8) (AdjoinRoot.root rsBytePoly8) A B).det = 0 ∧
      (binaryPencilEval (AdjoinRoot wh3MainPoly64) (AdjoinRoot.root wh3MainPoly64) A B).det ≠ 0 := by
  obtain ⟨⟨h1, _, h2, _⟩, _, A, B, hrank, _, h0, hne⟩ :=
    gf256_0x11D_vs_gf2_64_0x1B_concrete_separation (H := 48) (by decide)
  exact ⟨h1, h2, A, B, hrank, h0, hne⟩

private noncomputable def polyDeg2F2 : Polynomial (ZMod 2) :=
  Polynomial.X ^ 2 + Polynomial.X + 1

private lemma polyDeg2F2_monic_deg_irr :
    polyDeg2F2.Monic ∧ polyDeg2F2.natDegree = 2 ∧ Irreducible polyDeg2F2 := by
  have h1_lt : (Polynomial.X + 1 : Polynomial (ZMod 2)).natDegree <
      (Polynomial.X ^ 2 : Polynomial (ZMod 2)).natDegree := by
    have hX1 : (Polynomial.X + 1 : Polynomial (ZMod 2)).natDegree ≤ 1 := by
      calc (Polynomial.X + 1 : Polynomial (ZMod 2)).natDegree
          ≤ max (Polynomial.X : Polynomial (ZMod 2)).natDegree
              (1 : Polynomial (ZMod 2)).natDegree := Polynomial.natDegree_add_le _ _
        _ ≤ 1 := by simp
    rw [Polynomial.natDegree_X_pow]
    omega
  have hassoc : polyDeg2F2 = Polynomial.X ^ 2 + (Polynomial.X + 1) := by
    unfold polyDeg2F2
    rw [add_assoc]
  have hdeg : polyDeg2F2.natDegree = 2 := by
    rw [hassoc, Polynomial.natDegree_add_eq_left_of_natDegree_lt h1_lt, Polynomial.natDegree_X_pow]
  have hmon : polyDeg2F2.Monic := by
    rw [Polynomial.Monic.def, Polynomial.leadingCoeff, hdeg]
    simp [polyDeg2F2, Polynomial.coeff_X, Polynomial.coeff_one]
  have htwo : (2 : Polynomial (ZMod 2)) = 0 := by
    change ((2 : ℕ) : Polynomial (ZMod 2)) = 0
    exact CharP.cast_eq_zero (Polynomial (ZMod 2)) 2
  have hfrob : polyDeg2F2 ∣ (Polynomial.X ^ (2 ^ polyDeg2F2.natDegree) + Polynomial.X) := by
    rw [hdeg]
    refine ⟨Polynomial.X ^ 2 + Polynomial.X, ?_⟩
    show Polynomial.X ^ 4 + Polynomial.X =
      (Polynomial.X ^ 2 + Polynomial.X + 1) * (Polynomial.X ^ 2 + Polynomial.X)
    have hring :
        (Polynomial.X ^ 2 + Polynomial.X + 1 : Polynomial (ZMod 2)) *
          (Polynomial.X ^ 2 + Polynomial.X) =
        Polynomial.X ^ 4 + 2 * Polynomial.X ^ 3 + 2 * Polynomial.X ^ 2 + Polynomial.X := by
      ring
    rw [hring, htwo]
    ring
  have hprimes : ∀ q : ℕ, Nat.Prime q → q ∣ polyDeg2F2.natDegree →
      IsCoprime polyDeg2F2 (Polynomial.X ^ (2 ^ (polyDeg2F2.natDegree / q)) + Polynomial.X) := by
    intro q hq hqdvd
    rw [hdeg] at hqdvd ⊢
    have hq2 : q = 2 := (Nat.dvd_prime Nat.prime_two).mp hqdvd |>.resolve_left hq.ne_one
    subst hq2
    refine ⟨1, 1, ?_⟩
    show (1 : Polynomial (ZMod 2)) * (Polynomial.X ^ 2 + Polynomial.X + 1) +
        1 * (Polynomial.X ^ 2 + Polynomial.X) = 1
    have hring :
        (1 : Polynomial (ZMod 2)) * (Polynomial.X ^ 2 + Polynomial.X + 1) +
          1 * (Polynomial.X ^ 2 + Polynomial.X) =
        2 * Polynomial.X ^ 2 + 2 * Polynomial.X + 1 := by
      ring
    rw [hring, htwo]
    ring
  exact ⟨hmon, hdeg, rabin_irreducibility_criterion_f2 polyDeg2F2 hmon (by omega) hfrob hprimes⟩

theorem witness_06 :
    ∃ (L : Type) (_ : Field L) (_ : Fintype L) (_ : DecidableEq L) (_ : Algebra (ZMod 2) L)
      (θ : L),
      1 < ((Finset.range 2).image (fun k : ℕ => θ ^ (2 ^ k))).card ∧
      ∀ k : ℕ,
        (binaryPencilEval L (θ ^ (2 ^ k)) (0 : Matrix (Fin 1) (Fin 1) (ZMod 2)) 1).det ≠ 0 := by
  obtain ⟨_, _, hirr⟩ := polyDeg2F2_monic_deg_irr
  have : Fact (Irreducible polyDeg2F2) := ⟨hirr⟩
  let pb := AdjoinRoot.powerBasis hirr.ne_zero
  have : Finite (AdjoinRoot polyDeg2F2) := Finite.of_equiv _ pb.basis.equivFun.symm.toEquiv
  let ftype : Fintype (AdjoinRoot polyDeg2F2) := Fintype.ofFinite (AdjoinRoot polyDeg2F2)
  let decEq : DecidableEq (AdjoinRoot polyDeg2F2) := Classical.decEq _
  let θ : AdjoinRoot polyDeg2F2 := AdjoinRoot.root polyDeg2F2
  have hdet : (binaryPencilPoly (0 : Matrix (Fin 1) (Fin 1) (ZMod 2)) 1).det ≠ 0 := by
    rw [pencil01_det_eq_X]
    exact Polynomial.X_ne_zero
  have hne : θ ≠ θ ^ 2 := by
    intro heq
    have hp : polyDeg2F2 = Polynomial.X ^ 2 + Polynomial.X + 1 := rfl
    have hexpand : θ ^ 2 + θ + 1 = 0 := by
      have hroot : Polynomial.aeval θ
          (Polynomial.X ^ 2 + Polynomial.X + 1 : Polynomial (ZMod 2)) = 0 := by
        rw [← hp, AdjoinRoot.aeval_eq, AdjoinRoot.mk_self]
      simpa only [map_add, map_pow, map_one, Polynomial.aeval_X] using hroot
    have htwoθ : θ + θ = 0 := by
      have h11 : (1 + 1 : ZMod 2) = 0 := by decide
      calc θ + θ = algebraMap (ZMod 2) (AdjoinRoot polyDeg2F2) 1 * θ +
              algebraMap (ZMod 2) (AdjoinRoot polyDeg2F2) 1 * θ := by simp
        _ = algebraMap (ZMod 2) (AdjoinRoot polyDeg2F2) (1 + 1) * θ := by rw [← add_mul, map_add]
        _ = 0 := by rw [h11, map_zero, zero_mul]
    rw [← heq, htwoθ, zero_add] at hexpand
    exact one_ne_zero hexpand
  have horbit :
      1 < (@Finset.image _ _ decEq (fun k : ℕ => θ ^ (2 ^ k)) (Finset.range 2)).card := by
    have hr2 : Finset.range 2 = {0, 1} := by decide
    rw [hr2, Finset.image_insert, Finset.image_singleton]
    dsimp
    rw [pow_one, Finset.card_pair hne]
    decide
  refine ⟨AdjoinRoot polyDeg2F2, inferInstance, ftype, decEq, inferInstance, θ, horbit, ?_⟩
  exact (@frobenius_orbit_binary_pencil_invariance_and_nonsingularity 1 (AdjoinRoot polyDeg2F2)
    inferInstance ftype decEq inferInstance θ (0 : Matrix (Fin 1) (Fin 1) (ZMod 2)) 1).2
    2 hdet horbit

/-- Strengthened `witness_07` (`P1-4`): $A = I_2$, $B = \begin{pmatrix} 1 & 1 \\ 0 & 0 \end{pmatrix}$,
$v = (1, 1)$, $p = q = 1$, ensuring **both** binary deflation involutions $V$ and $E$ are
strictly non-identity ($V \neq I_2$, $E \neq I_2$). -/
theorem witness_07 :
    let A : Matrix (Fin 2) (Fin 2) (ZMod 2) := 1
    let B : Matrix (Fin 2) (Fin 2) (ZMod 2) := Matrix.of ![![1, 1], ![0, 0]]
    let v : Fin 2 → ZMod 2 := ![1, 1]
    B.mulVec v = 0 ∧
    deflationColMatrix v 1 ≠ 1 ∧
    deflationRowMatrix (A.mulVec v) 1 ≠ 1 ∧
    deflationColMatrix v 1 * deflationColMatrix v 1 = 1 ∧
    deflationRowMatrix (A.mulVec v) 1 * deflationRowMatrix (A.mulVec v) 1 = 1 := by
  let A : Matrix (Fin 2) (Fin 2) (ZMod 2) := 1
  let B : Matrix (Fin 2) (Fin 2) (ZMod 2) := Matrix.of ![![1, 1], ![0, 0]]
  let v : Fin 2 → ZMod 2 := ![1, 1]
  have hBv : B.mulVec v = 0 := by decide
  have hvq : v 1 = 1 := rfl
  have hAp : (A.mulVec v) 1 = 1 := by decide
  have hV_ne : deflationColMatrix v 1 ≠ 1 := by
    intro h
    have h01 : deflationColMatrix v 1 0 1 = (1 : Matrix (Fin 2) (Fin 2) (ZMod 2)) 0 1 :=
      congrFun (congrFun h 0) 1
    revert h01; decide
  have hE_ne : deflationRowMatrix (A.mulVec v) 1 ≠ 1 := by
    intro h
    have h01 : deflationRowMatrix (A.mulVec v) 1 0 1 = (1 : Matrix (Fin 2) (Fin 2) (ZMod 2)) 0 1 :=
      congrFun (congrFun h 0) 1
    revert h01; decide
  have hdef := (singular_B_binary_deflation_step (L := ZMod 2) (1 : ZMod 2) A B v 1 hBv hvq).2
    1 hAp
  exact ⟨hBv, hV_ne, hE_ne, hdef.1, hdef.2.1⟩

theorem witness_08 :
    (companionPolyF2 1 (![1, 1] : Fin 2 → ZMod 2)).Monic ∧
    (companionPolyF2 1 (![1, 1] : Fin 2 → ZMod 2)).natDegree = 2 ∧
    (binaryPencilEval (ZMod 2) (1 : ZMod 2)
      (companionMatrixF2 1 (![1, 1] : Fin 2 → ZMod 2)) 1).det =
      Polynomial.aeval (1 : ZMod 2) (companionPolyF2 1 (![1, 1] : Fin 2 → ZMod 2)) := by
  have h := companion_pencil_det_eq_aeval (R := ZMod 2) (1 : ZMod 2) 1 (![1, 1] : Fin 2 → ZMod 2)
  exact ⟨h.1, h.2.1, h.2.2.2⟩

/-- Strengthened `witness_09` (`P1-4`): exercises `companion_horner_one_mul_solve_iff` over
$\mathbb{F}_4 = \mathbb{F}_2[\theta]/(\theta^2 + \theta + 1)$ with **nonzero** extension generator
$\theta \neq 0$, nontrivial inverse $p_{\mathrm{inv}} = \theta + 1$, and $y = (1, \theta)^\top$. -/
theorem witness_09 :
    ∃ (R : Type) (_ : CommRing R) (_ : Algebra (ZMod 2) R) (θ p_inv : R)
      (c : Fin 2 → ZMod 2) (y : Fin 2 → R),
      θ ≠ 0 ∧
      Polynomial.aeval θ (companionPolyF2 1 c) * p_inv = 1 ∧
      (binaryPencilEval R θ (companionMatrixF2 1 c) 1).mulVec
        (krylovBackwardSolve θ c y (krylovHornerFold θ y * p_inv)) = y := by
  obtain ⟨_, _, hirr⟩ := polyDeg2F2_monic_deg_irr
  have : Fact (Irreducible polyDeg2F2) := ⟨hirr⟩
  let R := AdjoinRoot polyDeg2F2
  let θ : R := AdjoinRoot.root polyDeg2F2
  let p_inv : R := θ + 1
  let c : Fin 2 → ZMod 2 := ![1, 0]
  let y : Fin 2 → R := ![1, θ]
  have hp : polyDeg2F2 = Polynomial.X ^ 2 + Polynomial.X + 1 := rfl
  have hexpand : θ ^ 2 + θ + 1 = 0 := by
    have hroot : Polynomial.aeval θ
        (Polynomial.X ^ 2 + Polynomial.X + 1 : Polynomial (ZMod 2)) = 0 := by
      rw [← hp, AdjoinRoot.aeval_eq, AdjoinRoot.mk_self]
    simpa only [map_add, map_pow, map_one, Polynomial.aeval_X] using hroot
  have haeval : Polynomial.aeval θ (companionPolyF2 1 c) * p_inv = 1 := by
    have hcpoly : Polynomial.aeval θ (companionPolyF2 1 c) = θ ^ 2 + 1 := by
      simp [companionPolyF2, Fin.sum_univ_two, c]
    rw [hcpoly]
    dsimp [p_inv]
    calc (θ ^ 2 + 1) * (θ + 1)
        = θ * (θ ^ 2 + θ + 1) + 1 := by ring
      _ = θ * 0 + 1 := by rw [hexpand]
      _ = 1 := by ring
  have hθ_ne : θ ≠ 0 := by
    intro h0
    rw [h0] at hexpand
    simp at hexpand
  refine ⟨R, inferInstance, inferInstance, θ, p_inv, c, y, hθ_ne, haeval, ?_⟩
  exact ((companion_horner_one_mul_solve_iff (R := R) θ 1 c y).2 p_inv haeval _).mpr rfl

theorem witness_10 :
    let T : Matrix (Fin 2) (Fin 2) (ZMod 2) := companionMatrixF2 1 (![1, 1] : Fin 2 → ZMod 2)
    ∃ (L : ℕ) (c : Fin (L + 1) → ZMod 2),
      L + 1 ≤ 2 ∧ companionPolyF2 L c ∣ T.charpoly := by
  let T : Matrix (Fin 2) (Fin 2) (ZMod 2) := companionMatrixF2 1 (![1, 1] : Fin 2 → ZMod 2)
  let v : Fin 2 → ZMod 2 := ![1, 0]
  have hv : v ≠ 0 := by
    intro h
    have h0 : v 0 = 0 := congrFun h 0
    exact one_ne_zero h0
  obtain ⟨L, c, hL1, hLm, _, _, _, _, _, hdvd⟩ := cyclic_krylov_orbit_minimal_companion T v hv
  exact ⟨L, c, le_trans hL1 hLm, hdvd⟩

theorem witness_11 :
    let d : Fin 2 → ℕ := ![0, 0]
    let coeff : ∀ i : Fin 2, Fin (d i + 1) → ZMod 2 := fun _ _ => 1
    let earlier : ∀ (i₁ _i₂ : Fin 2), Fin (d i₁ + 1) → ZMod 2 := fun _ _ _ => 1
    ((upperCompanionChainMatrix d coeff earlier).map (algebraMap (ZMod 2) (ZMod 2)) +
      (0 : ZMod 2) • 1).det = 1 := by
  let d : Fin 2 → ℕ := ![0, 0]
  let coeff : ∀ i : Fin 2, Fin (d i + 1) → ZMod 2 := fun _ _ => 1
  let earlier : ∀ (i₁ _i₂ : Fin 2), Fin (d i₁ + 1) → ZMod 2 := fun _ _ _ => 1
  have h := (upper_companion_chain_decomposition_bounds_and_det
    (R := ZMod 2) (0 : ZMod 2) d coeff earlier).2.2.2.1
  dsimp only
  rw [h]
  simp [companionPolyF2, d, coeff]
  decide

theorem witness_12 :
    let d : Fin 2 → ℕ := ![0, 0]
    let coeff : ∀ i : Fin 2, Fin (d i + 1) → ZMod 2 := fun _ _ => 1
    let earlier : ∀ (i₁ _i₂ : Fin 2), Fin (d i₁ + 1) → ZMod 2 :=
      fun i₁ i₂ _ => if i₁ < i₂ then 1 else 0
    ∃! x : (Σ i : Fin 2, Fin (d i + 1)) → ZMod 2,
      ((upperCompanionChainMatrix d coeff earlier).map (algebraMap (ZMod 2) (ZMod 2)) +
        (0 : ZMod 2) • 1).mulVec x = (fun _ => 1) := by
  let d : Fin 2 → ℕ := ![0, 0]
  let coeff : ∀ i : Fin 2, Fin (d i + 1) → ZMod 2 := fun _ _ => 1
  let earlier : ∀ (i₁ _i₂ : Fin 2), Fin (d i₁ + 1) → ZMod 2 :=
    fun i₁ i₂ _ => if i₁ < i₂ then 1 else 0
  have hinv : ∀ i : Fin 2,
      (Polynomial.aeval (0 : ZMod 2) (companionPolyF2 (d i) (coeff i))) * (1 : ZMod 2) = 1 := by
    intro i
    fin_cases i <;> (simp [companionPolyF2, d, coeff]; decide)
  exact (multi_chain_reverse_backsubstitution_equivalence
    (R := ZMod 2) (0 : ZMod 2) d coeff earlier (fun _ => 1) hinv (fun _ => 1)).2

theorem witness_13 :
    Irreducible (Polynomial.X ^ 2 + Polynomial.X + 1 : Polynomial (ZMod 2)) :=
  polyDeg2F2_monic_deg_irr.2.2

theorem witness_14 :
    Irreducible (wh3LanePoly 7) ∧ Irreducible (wh3LanePoly 8) ∧
    Irreducible (wh3LanePoly 9) ∧ Irreducible (wh3LanePoly 10) ∧
    Irreducible (wh3LanePoly 11) ∧ Irreducible (wh3LanePoly 12) ∧
    Irreducible (wh3LanePoly 13) ∧ Irreducible (wh3LanePoly 14) :=
  ⟨(wh3_all_eight_extension_polys_irreducible 7 (by decide)).2.2,
   (wh3_all_eight_extension_polys_irreducible 8 (by decide)).2.2,
   (wh3_all_eight_extension_polys_irreducible 9 (by decide)).2.2,
   (wh3_all_eight_extension_polys_irreducible 10 (by decide)).2.2,
   (wh3_all_eight_extension_polys_irreducible 11 (by decide)).2.2,
   (wh3_all_eight_extension_polys_irreducible 12 (by decide)).2.2,
   (wh3_all_eight_extension_polys_irreducible 13 (by decide)).2.2,
   (wh3_all_eight_extension_polys_irreducible 14 (by decide)).2.2⟩

theorem witness_15 :
    1409 = 8 * wh3MainLanes 1409 + wh3TailBytes 1409 ∧
    56 ≤ 8 * wh3TailBytes 1409 ∧ 8 * wh3TailBytes 1409 ≤ 112 := by
  have h := unpadded_tail_partition_complete_and_bounded (S := 1409) (by decide)
  have hnz : wh3TailBytes 1409 ≠ 0 := by decide
  exact ⟨h.1, (h.2.2 hnz).1, (h.2.2 hnz).2.1⟩

theorem witness_16 :
    Nat.card (AdjoinRoot (wh3LanePoly 7)) = 2 ^ 56 ∧
    Polynomial.aeval (AdjoinRoot.root (wh3LanePoly 7))
      (Polynomial.X + 1 : Polynomial (ZMod 2)) ≠ 0 := by
  have h := s_tail_krylov_schedule_invariance_and_rank_equivalence
    (h := 1) (f := 1) (by decide) (by decide)
    (1 : Matrix (Fin 1) (Fin 1) (ZMod 2)) 0 (t := 7) (by decide)
  have hmon : (Polynomial.X + 1 : Polynomial (ZMod 2)).Monic :=
    Polynomial.monic_X_add_C 1
  have hdeg : (Polynomial.X + 1 : Polynomial (ZMod 2)).natDegree ≤ 1 := by
    calc (Polynomial.X + 1 : Polynomial (ZMod 2)).natDegree
        ≤ max (Polynomial.X : Polynomial (ZMod 2)).natDegree
            (1 : Polynomial (ZMod 2)).natDegree := Polynomial.natDegree_add_le _ _
      _ ≤ 1 := by simp
  exact ⟨h.2.2.1, (h.2.1 (Polynomial.X + 1) hmon hdeg).1⟩

/-- Strengthened `witness_17` (`P1-4`, `P0-2`, `P1-2`): exercises
`two_stage_schur_pencil_unique_recovery_iff` on a genuinely rectangular $2 \times 1$ Schur pencil
over $\mathbb{F}_{2^{64}}$ (`t = 8`) with **nonzero** $U_p$, $A_{\mathrm{piv}}$, $B_{\mathrm{piv}}$,
$w$, and **nonzero** consistent peeled-symbol heavy-row RHS $z_{\mathrm{peel}}$, plus the square
$f = h = 1$ unconditional `∃!` corollary. -/
theorem witness_17 :
    let L_8 := AdjoinRoot (wh3LanePoly 8)
    let θ_8 : L_8 := AdjoinRoot.root (wh3LanePoly 8)
    (∃ (U_p : Matrix (Fin 1) (Fin 1) (ZMod 2))
       (A_piv B_piv A_free B_free : Matrix (Fin 2) (Fin 1) (ZMod 2))
       (w : Fin 1 → L_8) (z_peel : Fin 2 → L_8)
       (D_piv₀ D_free₀ : Fin 1 → L_8),
      U_p ≠ 0 ∧ A_piv ≠ 0 ∧ B_piv ≠ 0 ∧ w ≠ 0 ∧ z_peel ≠ 0 ∧
      D_piv₀ = w + (U_p.map (algebraMap (ZMod 2) L_8)).mulVec D_free₀ ∧
      (binaryPencilEval L_8 θ_8 A_piv B_piv).mulVec D_piv₀ +
        (binaryPencilEval L_8 θ_8 A_free B_free).mulVec D_free₀ = z_peel ∧
      ∀ (D_piv D_free : Fin 1 → L_8),
        D_piv = w + (U_p.map (algebraMap (ZMod 2) L_8)).mulVec D_free →
        (binaryPencilEval L_8 θ_8 A_piv B_piv).mulVec D_piv +
          (binaryPencilEval L_8 θ_8 A_free B_free).mulVec D_free = z_peel →
        D_piv = D_piv₀ ∧ D_free = D_free₀) ∧
    (∃! p : (Fin 1 → L_8) × (Fin 1 → L_8),
      p.1 = (fun _ : Fin 1 => (1 : L_8)) + ((1 : Matrix (Fin 1) (Fin 1) (ZMod 2)).map
        (algebraMap (ZMod 2) L_8)).mulVec p.2 ∧
      (binaryPencilEval L_8 θ_8 (1 : Matrix (Fin 1) (Fin 1) (ZMod 2)) 0).mulVec p.1 +
        (binaryPencilEval L_8 θ_8 (0 : Matrix (Fin 1) (Fin 1) (ZMod 2)) 0).mulVec p.2 =
          (fun _ => θ_8)) := by
  let L_8 := AdjoinRoot (wh3LanePoly 8)
  let θ_8 : L_8 := AdjoinRoot.root (wh3LanePoly 8)
  obtain ⟨_, _, h64_irr⟩ := wh3_all_eight_extension_polys_irreducible 8 (by decide)
  have : Fact (Irreducible (wh3LanePoly 8)) := ⟨h64_irr⟩
  constructor
  · let U_p : Matrix (Fin 1) (Fin 1) (ZMod 2) := 1
    let A_piv : Matrix (Fin 2) (Fin 1) (ZMod 2) := Matrix.of ![![1], ![0]]
    let B_piv : Matrix (Fin 2) (Fin 1) (ZMod 2) := Matrix.of ![![0], ![1]]
    let A_free : Matrix (Fin 2) (Fin 1) (ZMod 2) := Matrix.of ![![0], ![1]]
    let B_free : Matrix (Fin 2) (Fin 1) (ZMod 2) := 0
    let w : Fin 1 → L_8 := fun _ => 1
    let D_free₀ : Fin 1 → L_8 := fun _ => 0
    let D_piv₀ : Fin 1 → L_8 := w + (U_p.map (algebraMap (ZMod 2) L_8)).mulVec D_free₀
    let z_peel : Fin 2 → L_8 :=
      (binaryPencilEval L_8 θ_8 A_piv B_piv).mulVec D_piv₀ +
        (binaryPencilEval L_8 θ_8 A_free B_free).mulVec D_free₀
    have hU_ne : U_p ≠ 0 := by
      intro h; have h0 : U_p 0 0 = 0 := congrFun (congrFun h 0) 0; revert h0; decide
    have hAp_ne : A_piv ≠ 0 := by
      intro h; have h0 : A_piv 0 0 = 0 := congrFun (congrFun h 0) 0; revert h0; decide
    have hBp_ne : B_piv ≠ 0 := by
      intro h; have h0 : B_piv 1 0 = 0 := congrFun (congrFun h 1) 0; revert h0; decide
    have hw_ne : w ≠ 0 := by
      intro h; have h0 : w 0 = 0 := congrFun h 0; exact one_ne_zero h0
    have hz_ne : z_peel ≠ 0 := by
      intro h
      have h0 : z_peel 0 = 0 := congrFun h 0
      have hz0 : z_peel 0 = 1 := by
        simp [z_peel, D_piv₀, D_free₀, w, U_p, A_piv, B_piv, A_free, B_free,
          binaryPencilEval, Matrix.mulVec, dotProduct]
      rw [hz0] at h0
      exact one_ne_zero h0
    have hrank : hasFullPolyColRank (A_free + A_piv * U_p) (B_free + B_piv * U_p) := by
      let r : Fin 1 ↪ Fin 2 := ⟨fun _ => 0, by intro i j _; exact Subsingleton.elim i j⟩
      have hr0 : r 0 = 0 := rfl
      have hA0 : (A_free + A_piv * U_p) (r 0) 0 = 1 := by rw [hr0]; decide
      have hB0 : (B_free + B_piv * U_p) (r 0) 0 = 0 := by rw [hr0]; decide
      refine ⟨r, ?_⟩
      rw [Matrix.det_fin_one]
      simp only [binaryPencilPoly, Matrix.submatrix_apply, id_eq, Matrix.add_apply,
        Matrix.smul_apply, Matrix.map_apply, hA0, hB0, map_one, map_zero, smul_zero, add_zero]
      exact (one_ne_zero : (1 : Polynomial (ZMod 2)) ≠ 0)
    have hthm := (two_stage_schur_pencil_unique_recovery_iff
      (r := 1) (f := 1) (h := 2) (by decide) (by decide)
      U_p A_piv B_piv A_free B_free (t := 8) (by decide) w z_peel).2.1 hrank
    refine ⟨U_p, A_piv, B_piv, A_free, B_free, w, z_peel, D_piv₀, D_free₀,
      hU_ne, hAp_ne, hBp_ne, hw_ne, hz_ne, rfl, rfl, ?_⟩
    intro D_piv D_free hdp hdf
    exact hthm D_piv D_piv₀ D_free D_free₀ hdp hdf rfl rfl
  · have hrank_sq : hasFullPolyColRank
        ((0 : Matrix (Fin 1) (Fin 1) (ZMod 2)) + 1 * 1)
        ((0 : Matrix (Fin 1) (Fin 1) (ZMod 2)) + 0 * 1) := by
      refine ⟨Equiv.refl (Fin 1) |>.toEmbedding, ?_⟩
      rw [Matrix.det_fin_one]
      simp [binaryPencilPoly]
      exact (one_ne_zero : (1 : Polynomial (ZMod 2)) ≠ 0)
    exact (two_stage_schur_pencil_unique_recovery_iff
      (r := 1) (f := 1) (h := 1) (by decide) (by decide)
      1 1 0 0 0 (t := 8) (by decide) (fun _ : Fin 1 => (1 : L_8)) (fun _ : Fin 1 => θ_8)).2.2 rfl hrank_sq

/-- Strengthened `witness_18` (`P1-4`): exercises **all four** conjuncts of
`nonvacuous_wirehair_v3_end_to_end_witness` (MTU $S = 1409$ partition, $H = 48$ `GF(2^8)` collapse
vs all-8-lane survival, non-identity binary deflation involutions $V \neq I_2 \land E \neq I_2$,
and coupled 2-chain Krylov solve with `earlier 0 1 ≠ 0` over $\mathbb{F}_{2^{64}}$). -/
theorem witness_18 :
    (1409 = 8 * wh3MainLanes 1409 + wh3TailBytes 1409 ∧
      (wh3TailBytes 1409 = 0 ∨ wh3TailBytes 1409 ∈ wh3ValidTailWidths)) ∧
    (∃ A B : Matrix (Fin 48) (Fin 48) (ZMod 2),
      hasFullPolyColRank A B ∧
      (binaryPencilEval (AdjoinRoot rsBytePoly8) (AdjoinRoot.root rsBytePoly8) A B).det = 0 ∧
      (∀ t ∈ wh3AllLaneWidths,
        (binaryPencilEval (AdjoinRoot (wh3LanePoly t))
          (AdjoinRoot.root (wh3LanePoly t)) A B).det ≠ 0)) ∧
    (∃ (A₂ B₂ : Matrix (Fin 2) (Fin 2) (ZMod 2)) (v : Fin 2 → ZMod 2),
      B₂.mulVec v = 0 ∧
      deflationColMatrix v 1 ≠ 1 ∧
      deflationRowMatrix (A₂.mulVec v) 1 ≠ 1 ∧
      deflationColMatrix v 1 * deflationColMatrix v 1 = 1 ∧
      deflationRowMatrix (A₂.mulVec v) 1 * deflationRowMatrix (A₂.mulVec v) 1 = 1) ∧
    (∃ (d : Fin 2 → ℕ) (coeff : ∀ i : Fin 2, Fin (d i + 1) → ZMod 2)
       (earlier : ∀ (i₁ _i₂ : Fin 2), Fin (d i₁ + 1) → ZMod 2)
       (y : (Σ i : Fin 2, Fin (d i + 1)) → AdjoinRoot wh3MainPoly64),
      earlier 0 1 ≠ 0 ∧
      ∃! x : (Σ i : Fin 2, Fin (d i + 1)) → AdjoinRoot wh3MainPoly64,
        ((upperCompanionChainMatrix d coeff earlier).map
            (algebraMap (ZMod 2) (AdjoinRoot wh3MainPoly64)) +
          (AdjoinRoot.root wh3MainPoly64) • 1).mulVec x = y) := by
  obtain ⟨h1, h2, ⟨A₂, B₂, v, _, _, hBv, _, _, hVne, hEne, hV2, hE2⟩, h4⟩ :=
    nonvacuous_wirehair_v3_end_to_end_witness
  exact ⟨h1 1409 (by decide), h2, ⟨A₂, B₂, v, hBv, hVne, hEne, hV2, hE2⟩, h4⟩

/-! ## Compile-Time Metaprogramming Audit (`#run_wirehair_axiom_audit`) -/

meta def publicDefinitions : List Name :=
  [ `WirehairV3Bounds.binaryPencilPoly
  , `WirehairV3Bounds.binaryPencilEval
  , `WirehairV3Bounds.hasFullPolyColRank
  , `WirehairV3Bounds.deflationColMatrix
  , `WirehairV3Bounds.deflationRowMatrix
  , `WirehairV3Bounds.companionMatrixF2
  , `WirehairV3Bounds.companionPolyF2
  , `WirehairV3Bounds.krylovHornerFold
  , `WirehairV3Bounds.krylovBackwardSolve
  , `WirehairV3Bounds.upperCompanionChainMatrix
  , `WirehairV3Bounds.wh3TailBytes
  , `WirehairV3Bounds.wh3MainLanes
  , `WirehairV3Bounds.wh3ValidTailWidths
  , `WirehairV3Bounds.wh3AllLaneWidths
  , `WirehairV3Bounds.wh3LanePoly
  , `WirehairV3Bounds.wh3MainPoly64
  , `WirehairV3Bounds.rsBytePoly8 ]

meta def publicTheorems : List Name :=
  [ `WirehairV3Bounds.binary_pencil_schwartz_zippel_root_bound
  , `WirehairV3Bounds.binary_pencil_bad_irreducible_moduli_bound
  , `WirehairV3Bounds.rectangular_binary_pencil_full_col_rank_iff_of_deg_gt
  , `WirehairV3Bounds.binary_pencil_small_field_collapse_and_tight_moduli
  , `WirehairV3Bounds.gf256_0x11D_vs_gf2_64_0x1B_concrete_separation
  , `WirehairV3Bounds.frobenius_orbit_binary_pencil_invariance_and_nonsingularity
  , `WirehairV3Bounds.singular_B_binary_deflation_step
  , `WirehairV3Bounds.companion_pencil_det_eq_aeval
  , `WirehairV3Bounds.companion_horner_one_mul_solve_iff
  , `WirehairV3Bounds.cyclic_krylov_orbit_minimal_companion
  , `WirehairV3Bounds.upper_companion_chain_decomposition_bounds_and_det
  , `WirehairV3Bounds.multi_chain_reverse_backsubstitution_equivalence
  , `WirehairV3Bounds.rabin_irreducibility_criterion_f2
  , `WirehairV3Bounds.wh3_all_eight_extension_polys_irreducible
  , `WirehairV3Bounds.unpadded_tail_partition_complete_and_bounded
  , `WirehairV3Bounds.s_tail_krylov_schedule_invariance_and_rank_equivalence
  , `WirehairV3Bounds.two_stage_schur_pencil_unique_recovery_iff
  , `WirehairV3Bounds.nonvacuous_wirehair_v3_end_to_end_witness ]

meta def groundWitnesses : List Name :=
  [ `WirehairV3Bounds.AxiomAudit.witness_01
  , `WirehairV3Bounds.AxiomAudit.witness_02
  , `WirehairV3Bounds.AxiomAudit.witness_03
  , `WirehairV3Bounds.AxiomAudit.witness_04
  , `WirehairV3Bounds.AxiomAudit.witness_05
  , `WirehairV3Bounds.AxiomAudit.witness_06
  , `WirehairV3Bounds.AxiomAudit.witness_07
  , `WirehairV3Bounds.AxiomAudit.witness_08
  , `WirehairV3Bounds.AxiomAudit.witness_09
  , `WirehairV3Bounds.AxiomAudit.witness_10
  , `WirehairV3Bounds.AxiomAudit.witness_11
  , `WirehairV3Bounds.AxiomAudit.witness_12
  , `WirehairV3Bounds.AxiomAudit.witness_13
  , `WirehairV3Bounds.AxiomAudit.witness_14
  , `WirehairV3Bounds.AxiomAudit.witness_15
  , `WirehairV3Bounds.AxiomAudit.witness_16
  , `WirehairV3Bounds.AxiomAudit.witness_17
  , `WirehairV3Bounds.AxiomAudit.witness_18 ]

meta def permittedAxioms : List Name :=
  [ `propext, `Quot.sound, `Classical.choice ]

meta def forbiddenKernelRefs : List Name :=
  [ `sorryAx, `Lean.ofReduceBool, `Lean.trustCompiler ]

meta def isAllowedChallengeImport (m : Name) : Bool :=
  let root := m.getRoot
  root == `Init || root == `Std || root == `Lean || root == `Mathlib || root == `Batteries ||
    root == `Aesop || root == `Qq || root == `ProofWidgets || root == `ImportGraph ||
    root == `Plausible || root == `LeanSearchClient

meta def isProjectModule (m : Name) : Bool :=
  let root := m.getRoot
  root == `WirehairV3Bounds || m == `Solution || m == `AxiomAudit

meta def countPhysicalLines (s : String) : Nat :=
  let nl := s.foldl (fun acc c => if c == '\n' then acc + 1 else acc) 0
  if !s.isEmpty && !s.endsWith "\n" then nl + 1 else nl

meta def extractYamlAlignmentTheorems (yamlText : String) : List Name :=
  yamlText.splitOn "\n" |>.filterMap fun line =>
    let trimmed := line.trimAsciiStart.toString
    if trimmed.startsWith "#" || !trimmed.startsWith "lean: \"" then
      none
    else
      match trimmed.splitOn "lean: \"" with
      | ["", rest] =>
        match rest.splitOn "\"" with
        | nameStr :: _ => some nameStr.toName
        | [] => none
      | _ => none

meta def auditSingleConstant (mName : Name) (ci : ConstantInfo) : CommandElabM Unit := do
  match ci with
  | .axiomInfo _ =>
    throwError "AxiomAudit: custom declaration '{ci.name}' in '{mName}' uses forbidden axiomInfo"
  | .opaqueInfo _ =>
    throwError "AxiomAudit: declaration '{ci.name}' in '{mName}' uses forbidden opaqueInfo"
  | .thmInfo tv =>
    if tv.type.isConstOf `True then
      throwError "AxiomAudit: vacuous True theorem '{ci.name}' in '{mName}'"
  | _ => pure ()
  if ci.isUnsafe then
    throwError "AxiomAudit: unsafe declaration '{ci.name}' in '{mName}'"
  for used in ci.type.getUsedConstants do
    if forbiddenKernelRefs.contains used then
      throwError "AxiomAudit: forbidden reference '{used}' in type of '{ci.name}' ('{mName}')"
  if let some val := ci.value? then
    for used in val.getUsedConstants do
      if forbiddenKernelRefs.contains used then
        throwError "AxiomAudit: forbidden reference '{used}' in body of '{ci.name}' ('{mName}')"

elab "#run_wirehair_axiom_audit" : command => do
  -- 1. Challenge.lean physical line & 100 KiB (102,400 B) limits + list cardinality & uniqueness
  let challBytes ← liftIO <| IO.FS.readBinFile "Challenge.lean"
  let challText ← liftIO <| IO.FS.readFile "Challenge.lean"
  let challLines := countPhysicalLines challText
  if challLines > 1000 then
    throwError "AxiomAudit: Challenge.lean has {challLines} physical lines (max 1000)"
  if challBytes.size > 102400 then
    throwError "AxiomAudit: Challenge.lean has {challBytes.size} bytes (max 102400)"

  if publicDefinitions.length != 17 || publicDefinitions.eraseDups.length != 17 then
    throwError "AxiomAudit: expected exactly 17 unique public definitions"
  if publicTheorems.length != 18 || publicTheorems.eraseDups.length != 18 then
    throwError "AxiomAudit: expected exactly 18 unique public theorems"
  if groundWitnesses.length != 18 || groundWitnesses.eraseDups.length != 18 then
    throwError "AxiomAudit: expected exactly 18 unique ground witnesses"

  -- Cross-check both comparator.json and formalization.yaml alignment table
  let compRaw ← liftIO <| IO.FS.readFile "comparator.json"
  let compJson ← match Json.parse compRaw with
    | .ok j => pure j
    | .error e => throwError "AxiomAudit: invalid comparator.json: {e}"
  let compThms ← match compJson.getObjValAs? (Array String) "theorem_names" with
    | .ok arr => pure (arr.toList.map String.toName)
    | .error e => throwError "AxiomAudit: comparator.json missing theorem_names: {e}"
  if compThms != publicTheorems then
    throwError "AxiomAudit: comparator.json theorem_names mismatch against publicTheorems"

  let yamlRaw ← liftIO <| IO.FS.readFile "formalization.yaml"
  let yamlThms := extractYamlAlignmentTheorems yamlRaw
  if yamlThms != publicTheorems then
    throwError "AxiomAudit: formalization.yaml alignment statements ({yamlThms.length}) mismatch against publicTheorems"

  -- 2. Load Challenge & full Solution (all private/proof parts) environments
  let envCur ← getEnv
  let envSol ← liftIO <| importModules #[{ module := `Solution, importAll := true }] {}
  let envChall ← liftIO <| importModules #[{ module := `Challenge, importAll := true }] {}
  let challModNames := envChall.header.moduleNames
  let challModData := envChall.header.moduleData
  for idx in [:challModNames.size] do
    let mName := challModNames[idx]!
    if mName != `Challenge && !isAllowedChallengeImport mName then
      throwError "AxiomAudit: Challenge.lean imports non-Mathlib/project module '{mName}'"
    if mName == `Challenge then
      for ci in challModData[idx]!.constants do
        match ci with
        | .defnInfo dv =>
          for used in dv.type.getUsedConstants ++ dv.value.getUsedConstants do
            if forbiddenKernelRefs.contains used then
              throwError "AxiomAudit: Challenge definition '{ci.name}' references '{used}'"
        | .axiomInfo _ =>
          throwError "AxiomAudit: Challenge contains custom axiom '{ci.name}'"
        | .opaqueInfo _ =>
          throwError "AxiomAudit: Challenge contains opaque '{ci.name}'"
        | _ => pure ()

  -- 3. Cross-environment isDefEq between Challenge and Solution (17 defs + 18 theorems)
  for dName in publicDefinitions do
    let ciChall ← match envChall.find? dName with
      | some ci => pure ci
      | none => throwError "AxiomAudit: definition '{dName}' missing in Challenge"
    let ciSol ← match envSol.find? dName with
      | some ci => pure ci
      | none => throwError "AxiomAudit: definition '{dName}' missing in Solution"
    if ciChall.levelParams.length != ciSol.levelParams.length then
      throwError "AxiomAudit: universe param arity mismatch on definition '{dName}'"
    let lvls := ciSol.levelParams.map Level.param
    let tyEq ← liftTermElabM <|
      Meta.isDefEq (ciChall.instantiateTypeLevelParams lvls) (ciSol.instantiateTypeLevelParams lvls)
    if !tyEq then
      throwError "AxiomAudit: definition '{dName}' type mismatch between Challenge and Solution"
    if !ciChall.hasValue || !ciSol.hasValue then
      throwError "AxiomAudit: definition '{dName}' missing value in Challenge or Solution"
    let valEq ← liftTermElabM <|
      Meta.isDefEq (ciChall.instantiateValueLevelParams! lvls)
        (ciSol.instantiateValueLevelParams! lvls)
    if !valEq then
      throwError "AxiomAudit: definition '{dName}' body mismatch between Challenge and Solution"

  for tName in publicTheorems do
    let tvChall ← match envChall.find? tName with
      | some (.thmInfo tv) => pure tv
      | _ => throwError "AxiomAudit: '{tName}' missing or not a theorem in Challenge"
    let tvSol ← match envSol.find? tName with
      | some (.thmInfo tv) => pure tv
      | _ => throwError "AxiomAudit: '{tName}' missing or not a theorem in Solution"
    if tvSol.type.isConstOf `True then
      throwError "AxiomAudit: '{tName}' has vacuous True statement"
    if tvChall.levelParams.length != tvSol.levelParams.length then
      throwError "AxiomAudit: universe param arity mismatch on theorem '{tName}'"
    let lvls := tvSol.levelParams.map Level.param
    let tyEq ← liftTermElabM <|
      Meta.isDefEq
        (tvChall.toConstantVal.instantiateTypeLevelParams lvls)
        (tvSol.toConstantVal.instantiateTypeLevelParams lvls)
    if !tyEq then
      throwError "AxiomAudit: theorem '{tName}' statement mismatch between Challenge and Solution"

  -- 4. Transitive Lean.collectAxioms audit across all 18 theorems and all 18 witnesses
  for checkName in publicTheorems ++ groundWitnesses do
    let axs ← liftCoreM (Lean.collectAxioms checkName)
    for ax in axs do
      if !permittedAxioms.contains ax then
        throwError "AxiomAudit: forbidden axiom '{ax}' in transitive closure of '{checkName}'"

  -- 5. Full-module constant scan across all WirehairV3Bounds*, Solution, and AxiomAudit modules
  let modNames := envSol.header.moduleNames
  let modData := envSol.header.moduleData
  let mut scannedModules : Nat := 0
  for idx in [:modNames.size] do
    let mName := modNames[idx]!
    if isProjectModule mName then
      scannedModules := scannedModules + 1
      for ci in modData[idx]!.constants do
        auditSingleConstant mName ci
  for (_, ci) in envCur.constants.map₂.toList do
    auditSingleConstant `AxiomAudit ci
  if scannedModules < 8 then
    throwError "AxiomAudit: expected at least 8 project modules scanned, got {scannedModules}"

  logInfo m!"AxiomAudit PASS: Challenge ({challLines} lines, {challBytes.size} B <= 102400 B), 17/17 unique defs & 18/18 unique theorems isDefEq + JSON/YAML synced, 18/18 ground witnesses, axioms ⊆ \{propext, Quot.sound, Classical.choice}, {scannedModules + 1} modules clean."

#run_wirehair_axiom_audit

end WirehairV3Bounds.AxiomAudit
