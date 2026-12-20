module

public import WirehairV3Bounds.BinaryPencilSeparation
public import Mathlib.LinearAlgebra.Matrix.NonsingularInverse

@[expose] public section

open scoped BigOperators Matrix Polynomial

namespace WirehairV3Bounds

/-!
# Unpadded `S-TAIL` Exact-Field Embeddings, Schedule Invariance & Schur Unique Recovery

Formalizes Pillar III (Theorems 15–18) for Wirehair V3 (`docs/math/04-unpadded-tail-and-parallel.md`):
1. `unpadded_tail_partition_complete_and_bounded`: Every packet size $S \ge 7$ partitions without
   wire padding as $S = 8 \ell + t$ with $t \in \{0\} \cup \{7, 9, 10, 11, 12, 13, 14\}$ and
   $48 < 56 \le 8 t \le 112$ whenever $t \neq 0$.
2. `s_tail_krylov_schedule_invariance_and_rank_equivalence`: Algebraic rank equivalence,
   unconditional degree-$\le h$ companion-polynomial invertibility with Fermat inverse
   $p(\theta_t)^{2^{8t}-2}$, field cardinality $2^{8t}$, and singular-evaluation bounds supporting
   `S-TAIL` Krylov schedule reuse across all seven tail widths $t \in \{7, 9..14\}$.
3. `two_stage_schur_pencil_unique_recovery_iff`: Two-stage binary pivot elimination
   ($D_{\mathrm{piv}} = w + U_p D_{\mathrm{free}}$) with explicit peeled-symbol heavy-row RHS
   $z_{\mathrm{peel}}$ ($Z = z_{\mathrm{peel}} + (A_{\mathrm{piv}} + \theta_t B_{\mathrm{piv}}) w$),
   establishing that full polynomial column rank (`hasFullPolyColRank A_f B_f`) guarantees at most
   one solution (hence unique recovery for every consistent RHS) for $f \le h \le 48$, and when
   the reduced pencil is also square ($f = h$), every RHS admits exactly one solution (`∃!`) across
   all eight lane widths $t \in \{7..14\}$.
4. `nonvacuous_wirehair_v3_end_to_end_witness`: Multi-pillar constructive non-vacuity witness
   bundle covering MTU sizes $S \in [1407, 1414]$, $H = 48$ `GF(2^8)` collapse vs all-8-lane
   survival, non-identity binary singular-$B'$ involution deflation ($V \neq I_2, E \neq I_2$),
   and coupled 2-chain Krylov companion solve with nonzero `earlier` coupling over $\mathbb{F}_{2^{64}}$.
-/

/-! ### 1. Zero-Padding Unpadded Byte Partition ($S \ge 7$) -/

/-- **Zero-Padding Unpadded Byte Partition ($S \ge 7$).**
Every packet length $S \ge 7$ decomposes without wire padding as
$S = 8 \cdot \mathrm{wh3MainLanes}(S) + \mathrm{wh3TailBytes}(S)$ with
$\mathrm{wh3TailBytes}(S) \in \{0\} \cup \{7, 9, 10, 11, 12, 13, 14\}$, and whenever
$\mathrm{wh3TailBytes}(S) \neq 0$, its bit width $\delta = 8 \cdot \mathrm{wh3TailBytes}(S)$
satisfies $48 < 56 \le \delta \le 112$. -/
theorem unpadded_tail_partition_complete_and_bounded
    {S : ℕ} (hS : 7 ≤ S) :
    S = 8 * wh3MainLanes S + wh3TailBytes S ∧
    (wh3TailBytes S = 0 ∨ wh3TailBytes S ∈ wh3ValidTailWidths) ∧
    (wh3TailBytes S ≠ 0 →
      56 ≤ 8 * wh3TailBytes S ∧ 8 * wh3TailBytes S ≤ 112 ∧ 48 < 8 * wh3TailBytes S) := by
  have hmod : S % 8 < 8 := Nat.mod_lt S (by decide)
  have hdiv : 8 * (S / 8) + S % 8 = S := Nat.div_add_mod S 8
  rcases (by omega : S % 8 = 0 ∨ S % 8 = 7 ∨ (1 ≤ S % 8 ∧ S % 8 ≤ 6)) with h0 | h7 | h16
  · have hMain : wh3MainLanes S = S / 8 := by simp [wh3MainLanes, h0]
    have hTail : wh3TailBytes S = 0 := by simp [wh3TailBytes, h0]
    refine ⟨by omega, Or.inl hTail, fun hne => False.elim (hne hTail)⟩
  · have hMain : wh3MainLanes S = S / 8 := by simp [wh3MainLanes, h7]
    have hTail : wh3TailBytes S = 7 := by simp [wh3TailBytes, h7]
    have hMem : (7 : ℕ) ∈ wh3ValidTailWidths := by decide
    refine ⟨by omega, Or.inr (hTail ▸ hMem), fun _ => by omega⟩
  · have hge8 : 8 ≤ S := by omega
    have hq_pos : 1 ≤ S / 8 := Nat.div_pos hge8 (by decide)
    have hne0 : S % 8 ≠ 0 := by omega
    have hne7 : S % 8 ≠ 7 := by omega
    have hMain : wh3MainLanes S = S / 8 - 1 := by simp [wh3MainLanes, hne0, hne7]
    have hTail : wh3TailBytes S = S % 8 + 8 := by simp [wh3TailBytes, hne0, hne7]; omega
    have hMem : wh3TailBytes S ∈ wh3ValidTailWidths := by
      rw [hTail]
      rcases (by omega : S % 8 = 1 ∨ S % 8 = 2 ∨ S % 8 = 3 ∨ S % 8 = 4 ∨ S % 8 = 5 ∨ S % 8 = 6) with
        hr | hr | hr | hr | hr | hr <;> simp [hr, wh3ValidTailWidths]
    refine ⟨by omega, Or.inr hMem, fun _ => by omega⟩

/-! ### 2. `S-TAIL` Algebraic Rank Equivalence & Companion Invertibility -/

private lemma tail_in_all_lanes {t : ℕ} (ht : t ∈ wh3ValidTailWidths) :
    t ∈ wh3AllLaneWidths := by
  simp only [wh3ValidTailWidths, wh3AllLaneWidths, Finset.mem_insert, Finset.mem_singleton] at ht ⊢
  rcases ht with rfl | rfl | rfl | rfl | rfl | rfl | rfl <;> simp

private lemma tail_deg_bounds {t : ℕ} (ht : t ∈ wh3ValidTailWidths) :
    56 ≤ 8 * t ∧ 8 * t ≤ 112 := by
  simp only [wh3ValidTailWidths, Finset.mem_insert, Finset.mem_singleton] at ht
  rcases ht with rfl | rfl | rfl | rfl | rfl | rfl | rfl <;> omega

private lemma all_lanes_deg_ge_56 {t : ℕ} (ht : t ∈ wh3AllLaneWidths) :
    56 ≤ 8 * t := by
  simp only [wh3AllLaneWidths, Finset.mem_insert, Finset.mem_singleton] at ht
  rcases ht with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;> omega

/-- **Theorem 4.1 (`S-TAIL` Algebraic Rank Equivalence, Companion Invertibility & Root Bounds).**
For every heavy-core size $h \le 48$, free-column count $f \le h$, rectangular binary pencil
$A, B \in \mathbb{F}_2^{h \times f}$, and unpadded tail width $t \in \{7, 9, 10, 11, 12, 13, 14\}$:
1. $A + \theta_{8t} B$ has full column rank over $\mathbb{F}_2[X]/(g_{8t})$ **if and only if**
   $A + \theta_{64} B$ has full column rank over $\mathbb{F}_2[X]/(g_{64})$ (both equivalent to
   `hasFullPolyColRank A B`);
2. Every monic binary companion polynomial $p \in \mathbb{F}_2[X]$ of degree $\le h$ evaluates to a
   nonzero element $p(\theta_{8t}) \neq 0$ whose Fermat power $p(\theta_{8t})^{2^{8t} - 2}$ satisfies
   $p(\theta_{8t}) \cdot p(\theta_{8t})^{2^{8t} - 2} = 1$ (`wh3_tail_inv`);
3. $|\mathbb{F}_2[X]/(g_{8t})| = 2^{8t}$, and any square $f \times f$ binary pencil with
   $\det(A_{\mathrm{sq}} + X B_{\mathrm{sq}}) \neq 0$ has at most $f \le h$ singular evaluation
   points in $\mathbb{F}_2[X]/(g_{8t})$. -/
theorem s_tail_krylov_schedule_invariance_and_rank_equivalence
    {h f : ℕ} (hf_le : f ≤ h) (hh_le : h ≤ 48)
    (A B : Matrix (Fin h) (Fin f) (ZMod 2))
    {t : ℕ} (ht : t ∈ wh3ValidTailWidths) :
    ((∀ v : Fin f → AdjoinRoot (wh3LanePoly t),
        (binaryPencilEval (AdjoinRoot (wh3LanePoly t))
          (AdjoinRoot.root (wh3LanePoly t)) A B).mulVec v = 0 → v = 0) ↔
      (∀ v : Fin f → AdjoinRoot wh3MainPoly64,
        (binaryPencilEval (AdjoinRoot wh3MainPoly64)
          (AdjoinRoot.root wh3MainPoly64) A B).mulVec v = 0 → v = 0)) ∧
    (∀ (p : Polynomial (ZMod 2)), p.Monic → p.natDegree ≤ h →
      let θ_t : AdjoinRoot (wh3LanePoly t) := AdjoinRoot.root (wh3LanePoly t)
      Polynomial.aeval θ_t p ≠ 0 ∧
      (Polynomial.aeval θ_t p) * (Polynomial.aeval θ_t p) ^ (2 ^ (8 * t) - 2) = 1) ∧
    (Nat.card (AdjoinRoot (wh3LanePoly t)) = 2 ^ (8 * t) ∧
      ∀ (A_sq B_sq : Matrix (Fin f) (Fin f) (ZMod 2)),
        (binaryPencilPoly A_sq B_sq).det ≠ 0 →
        ∀ (S_roots : Finset (AdjoinRoot (wh3LanePoly t))),
          (∀ α ∈ S_roots, (binaryPencilEval (AdjoinRoot (wh3LanePoly t)) α A_sq B_sq).det = 0) →
          S_roots.card ≤ f ∧ S_roots.card ≤ h) := by
  rcases wh3_all_eight_extension_polys_irreducible 8 (by decide) with ⟨_, h64_deg, h64_irr⟩
  rcases wh3_all_eight_extension_polys_irreducible t (tail_in_all_lanes ht) with ⟨_, ht_deg, ht_irr⟩
  rcases tail_deg_bounds ht with ⟨ht_ge56, _⟩
  have _inst64 : Fact (Irreducible wh3MainPoly64) := ⟨h64_irr⟩
  have _instT : Fact (Irreducible (wh3LanePoly t)) := ⟨ht_irr⟩
  have hroot64 : Polynomial.aeval (AdjoinRoot.root wh3MainPoly64) wh3MainPoly64 = 0 := by
    rw [AdjoinRoot.aeval_eq, AdjoinRoot.mk_self]
  have hrootT : Polynomial.aeval (AdjoinRoot.root (wh3LanePoly t)) (wh3LanePoly t) = 0 := by
    rw [AdjoinRoot.aeval_eq, AdjoinRoot.mk_self]
  have hiffT := rectangular_binary_pencil_full_col_rank_iff_of_deg_gt A B ht_irr
    (AdjoinRoot.root (wh3LanePoly t)) hrootT (by omega)
  have hiff64 := rectangular_binary_pencil_full_col_rank_iff_of_deg_gt A B h64_irr
    (AdjoinRoot.root wh3MainPoly64) hroot64 (by have : wh3MainPoly64.natDegree = 64 := h64_deg; omega)
  let pb := AdjoinRoot.powerBasis ht_irr.ne_zero
  have eLin : AdjoinRoot (wh3LanePoly t) ≃ₗ[ZMod 2] (Fin pb.dim → ZMod 2) := pb.basis.equivFun
  have _instFinite : Finite (AdjoinRoot (wh3LanePoly t)) :=
    Finite.of_equiv _ eLin.symm.toEquiv
  let instFin : Fintype (AdjoinRoot (wh3LanePoly t)) := Fintype.ofFinite _
  have hcard : Nat.card (AdjoinRoot (wh3LanePoly t)) = 2 ^ (8 * t) := by
    rw [Nat.card_congr eLin.toEquiv, Nat.card_fun, Nat.card_zmod, Nat.card_fin,
      AdjoinRoot.powerBasis_dim, ht_deg]
  have hcard_fin : @Fintype.card (AdjoinRoot (wh3LanePoly t)) instFin = 2 ^ (8 * t) := by
    rw [← @Nat.card_eq_fintype_card _ instFin, hcard]
  refine ⟨hiffT.trans hiff64.symm, ?_, ⟨hcard, ?_⟩⟩
  · intro p hp_mon hp_deg
    dsimp only
    let θ_t : AdjoinRoot (wh3LanePoly t) := AdjoinRoot.root (wh3LanePoly t)
    have hne : Polynomial.aeval θ_t p ≠ 0 := by
      intro hzero
      have hdvd : wh3LanePoly t ∣ p := by
        rw [← AdjoinRoot.mk_eq_zero, ← AdjoinRoot.aeval_eq]
        exact hzero
      have hle := Polynomial.natDegree_le_of_dvd hdvd hp_mon.ne_zero
      omega
    refine ⟨hne, ?_⟩
    have hpow_card : (Polynomial.aeval θ_t p) ^ (2 ^ (8 * t) - 1) = 1 := by
      rw [← hcard_fin]
      exact @FiniteField.pow_card_sub_one_eq_one (AdjoinRoot (wh3LanePoly t)) _ instFin _ hne
    have h2_le : 2 ≤ 2 ^ (8 * t) := by
      calc
        2 = 2 ^ 1 := by norm_num
        _ ≤ 2 ^ (8 * t) := Nat.pow_le_pow_right (by decide) (by omega)
    calc
      (Polynomial.aeval θ_t p) * (Polynomial.aeval θ_t p) ^ (2 ^ (8 * t) - 2)
          = (Polynomial.aeval θ_t p) ^ (1 + (2 ^ (8 * t) - 2)) := by rw [pow_add, pow_one]
      _ = (Polynomial.aeval θ_t p) ^ (2 ^ (8 * t) - 1) := by congr 1; omega
      _ = 1 := hpow_card
  · intro A_sq B_sq hdet_sq S_roots hS_roots
    let instDec : DecidableEq (AdjoinRoot (wh3LanePoly t)) := Classical.decEq _
    have hsz := @binary_pencil_schwartz_zippel_root_bound f (AdjoinRoot (wh3LanePoly t))
      _ instFin instDec _ A_sq B_sq hdet_sq
    have hsub : S_roots ⊆
        @Finset.filter (AdjoinRoot (wh3LanePoly t))
          (fun α => (binaryPencilEval (AdjoinRoot (wh3LanePoly t)) α A_sq B_sq).det = 0)
          (fun α => instDec _ _) (@Finset.univ _ instFin) := by
      intro α hα
      exact @Finset.mem_filter _ _ _ _ α |>.mpr ⟨@Finset.mem_univ _ instFin α, hS_roots α hα⟩
    have hle_f : S_roots.card ≤ f := (Finset.card_le_card hsub).trans hsz.2.2
    exact ⟨hle_f, hle_f.trans hf_le⟩

/-! ### 3. Two-Stage Binary Schur-Complement Elimination & Solution Uniqueness -/

/-- **Two-Stage Binary Schur-Complement Elimination, Rectangular Uniqueness & Square Recovery.**
For any active Wirehair V3 lane width $t \in \{7, 8, 9, 10, 11, 12, 13, 14\}$, binary pivot-expansion
matrix $U_p \in \mathbb{F}_2^{r \times f}$ ($D_{\mathrm{piv}} = w + U_p D_{\mathrm{free}}$), heavy
binary pencil $([A_{\mathrm{piv}} \mid A_{\mathrm{free}}] + \theta_t [B_{\mathrm{piv}} \mid
B_{\mathrm{free}}])$ ($f \le h \le 48$), and peeled-symbol heavy-row RHS contribution
$z_{\mathrm{peel}} \in L_t^h$ (`docs/math/02-peeling-m4ri-and-panels.md:96-97`,
`codec/v3/wh3_pencil_solver.cpp:4443-4485`):
1. Eliminating $D_{\mathrm{piv}}$ reduces $(A_{\mathrm{piv}} + \theta_t B_{\mathrm{piv}})
   D_{\mathrm{piv}} + (A_{\mathrm{free}} + \theta_t B_{\mathrm{free}}) D_{\mathrm{free}} =
   z_{\mathrm{peel}}$ identically to $(A_f + \theta_t B_f) D_{\mathrm{free}} = z_{\mathrm{peel}} +
   (A_{\mathrm{piv}} + \theta_t B_{\mathrm{piv}}) w$ where $A_f = A_{\mathrm{free}} +
   A_{\mathrm{piv}} U_p$ and $B_f = B_{\mathrm{free}} + B_{\mathrm{piv}} U_p$;
2. Whenever `hasFullPolyColRank A_f B_f` holds over $\mathbb{F}_2[X]$, the system has **at most one**
   solution (any two solutions coincide, guaranteeing unique recovery for every consistent RHS); and
3. When $f = h$ (square reduced pencil) and `hasFullPolyColRank A_f B_f` holds, a **unique** solution
   $(D_{\mathrm{piv}}, D_{\mathrm{free}})$ exists unconditionally for every $(w, z_{\mathrm{peel}})$. -/
theorem two_stage_schur_pencil_unique_recovery_iff
    {r f h : ℕ} (hf_le : f ≤ h) (hh_le : h ≤ 48)
    (U_p : Matrix (Fin r) (Fin f) (ZMod 2))
    (A_piv B_piv : Matrix (Fin h) (Fin r) (ZMod 2))
    (A_free B_free : Matrix (Fin h) (Fin f) (ZMod 2))
    {t : ℕ} (ht : t ∈ wh3AllLaneWidths)
    (w : Fin r → AdjoinRoot (wh3LanePoly t))
    (z_peel : Fin h → AdjoinRoot (wh3LanePoly t)) :
    let A_f : Matrix (Fin h) (Fin f) (ZMod 2) := A_free + A_piv * U_p
    let B_f : Matrix (Fin h) (Fin f) (ZMod 2) := B_free + B_piv * U_p
    let L_t := AdjoinRoot (wh3LanePoly t)
    let θ_t : L_t := AdjoinRoot.root (wh3LanePoly t)
    let U_L : Matrix (Fin r) (Fin f) L_t := U_p.map (algebraMap (ZMod 2) L_t)
    (∀ (D_piv : Fin r → L_t) (D_free : Fin f → L_t),
      (D_piv = w + U_L.mulVec D_free ∧
        (binaryPencilEval L_t θ_t A_piv B_piv).mulVec D_piv +
          (binaryPencilEval L_t θ_t A_free B_free).mulVec D_free = z_peel) ↔
      (D_piv = w + U_L.mulVec D_free ∧
        (binaryPencilEval L_t θ_t A_f B_f).mulVec D_free =
          z_peel + (binaryPencilEval L_t θ_t A_piv B_piv).mulVec w)) ∧
    (hasFullPolyColRank A_f B_f →
      ∀ (D_piv₁ D_piv₂ : Fin r → L_t) (D_free₁ D_free₂ : Fin f → L_t),
        D_piv₁ = w + U_L.mulVec D_free₁ →
        (binaryPencilEval L_t θ_t A_piv B_piv).mulVec D_piv₁ +
          (binaryPencilEval L_t θ_t A_free B_free).mulVec D_free₁ = z_peel →
        D_piv₂ = w + U_L.mulVec D_free₂ →
        (binaryPencilEval L_t θ_t A_piv B_piv).mulVec D_piv₂ +
          (binaryPencilEval L_t θ_t A_free B_free).mulVec D_free₂ = z_peel →
        D_piv₁ = D_piv₂ ∧ D_free₁ = D_free₂) ∧
    (f = h → hasFullPolyColRank A_f B_f →
      ∃! p : (Fin r → L_t) × (Fin f → L_t),
        p.1 = w + U_L.mulVec p.2 ∧
        (binaryPencilEval L_t θ_t A_piv B_piv).mulVec p.1 +
          (binaryPencilEval L_t θ_t A_free B_free).mulVec p.2 = z_peel) := by
  dsimp only
  let A_f : Matrix (Fin h) (Fin f) (ZMod 2) := A_free + A_piv * U_p
  let B_f : Matrix (Fin h) (Fin f) (ZMod 2) := B_free + B_piv * U_p
  let L_t := AdjoinRoot (wh3LanePoly t)
  let θ_t : L_t := AdjoinRoot.root (wh3LanePoly t)
  let U_L : Matrix (Fin r) (Fin f) L_t := U_p.map (algebraMap (ZMod 2) L_t)
  have hpencil_ident :
      binaryPencilEval L_t θ_t A_f B_f =
        binaryPencilEval L_t θ_t A_free B_free +
          (binaryPencilEval L_t θ_t A_piv B_piv) * U_L := by
    ext i j
    simp only [A_f, B_f, U_L, binaryPencilEval, Matrix.add_apply, Matrix.smul_apply,
      Matrix.map_apply, Matrix.mul_apply, map_add, map_sum, map_mul, smul_eq_mul,
      add_mul, Finset.sum_add_distrib]
    have hsum_comm :
        (∑ x : Fin r, θ_t * algebraMap (ZMod 2) L_t (B_piv i x) * algebraMap (ZMod 2) L_t (U_p x j)) =
          θ_t * ∑ x : Fin r, algebraMap (ZMod 2) L_t (B_piv i x) * algebraMap (ZMod 2) L_t (U_p x j) := by
      rw [Finset.mul_sum]
      exact Finset.sum_congr rfl fun x _ => by ring
    rw [hsum_comm]
    ring
  have hschur_step : ∀ (D_free : Fin f → L_t),
      (binaryPencilEval L_t θ_t A_piv B_piv).mulVec (w + U_L.mulVec D_free) +
        (binaryPencilEval L_t θ_t A_free B_free).mulVec D_free =
      (binaryPencilEval L_t θ_t A_piv B_piv).mulVec w +
        (binaryPencilEval L_t θ_t A_f B_f).mulVec D_free := by
    intro D_free
    rw [Matrix.mulVec_add, hpencil_ident, Matrix.add_mulVec, ← Matrix.mulVec_mulVec]
    ext i; simp only [Pi.add_apply]; ring
  have hchar2_shift : ∀ (u v z : Fin h → L_t), u + v = z ↔ v = z + u := by
    intro u v z
    constructor
    · intro huv
      ext i
      have hi := congrFun huv i
      simp only [Pi.add_apply] at hi ⊢
      calc
        v i = (u i + u i) + v i := by rw [char2_add_self_eq_zero, zero_add]
        _ = (u i + v i) + u i := by ring
        _ = z i + u i := by rw [hi]
    · intro hvu
      rw [hvu]
      ext i
      simp only [Pi.add_apply]
      calc
        u i + (z i + u i) = (u i + u i) + z i := by ring
        _ = z i := by rw [char2_add_self_eq_zero, zero_add]
  have hpart1 : ∀ (D_piv : Fin r → L_t) (D_free : Fin f → L_t),
      (D_piv = w + U_L.mulVec D_free ∧
        (binaryPencilEval L_t θ_t A_piv B_piv).mulVec D_piv +
          (binaryPencilEval L_t θ_t A_free B_free).mulVec D_free = z_peel) ↔
      (D_piv = w + U_L.mulVec D_free ∧
        (binaryPencilEval L_t θ_t A_f B_f).mulVec D_free =
          z_peel + (binaryPencilEval L_t θ_t A_piv B_piv).mulVec w) := by
    intro D_piv D_free
    constructor
    · rintro ⟨hpiv, hsys⟩
      rw [hpiv, hschur_step, hchar2_shift] at hsys
      exact ⟨hpiv, hsys⟩
    · rintro ⟨hpiv, hred⟩
      refine ⟨hpiv, ?_⟩
      rw [hpiv, hschur_step, hchar2_shift]
      exact hred
  have huniq : hasFullPolyColRank A_f B_f →
      ∀ (D_piv₁ D_piv₂ : Fin r → L_t) (D_free₁ D_free₂ : Fin f → L_t),
        D_piv₁ = w + U_L.mulVec D_free₁ →
        (binaryPencilEval L_t θ_t A_piv B_piv).mulVec D_piv₁ +
          (binaryPencilEval L_t θ_t A_free B_free).mulVec D_free₁ = z_peel →
        D_piv₂ = w + U_L.mulVec D_free₂ →
        (binaryPencilEval L_t θ_t A_piv B_piv).mulVec D_piv₂ +
          (binaryPencilEval L_t θ_t A_free B_free).mulVec D_free₂ = z_peel →
        D_piv₁ = D_piv₂ ∧ D_free₁ = D_free₂ := by
    intro hrank D_piv₁ D_piv₂ D_free₁ D_free₂ hp1 hs1 hp2 hs2
    have hr1 := ((hpart1 D_piv₁ D_free₁).mp ⟨hp1, hs1⟩).2
    have hr2 := ((hpart1 D_piv₂ D_free₂).mp ⟨hp2, hs2⟩).2
    rcases wh3_all_eight_extension_polys_irreducible t ht with ⟨_, ht_deg, ht_irr⟩
    have hge56 := all_lanes_deg_ge_56 ht
    let _ : Fact (Irreducible (wh3LanePoly t)) := ⟨ht_irr⟩
    have hrootT : Polynomial.aeval θ_t (wh3LanePoly t) = 0 := by
      dsimp [θ_t]; rw [AdjoinRoot.aeval_eq, AdjoinRoot.mk_self]
    have hinj := (rectangular_binary_pencil_full_col_rank_iff_of_deg_gt A_f B_f
      ht_irr θ_t hrootT (by omega)).mpr hrank
    have hdiff0 : (binaryPencilEval L_t θ_t A_f B_f).mulVec (D_free₁ - D_free₂) = 0 := by
      rw [Matrix.mulVec_sub, hr1, hr2, sub_self]
    have hfree_eq : D_free₁ = D_free₂ := sub_eq_zero.mp (hinj (D_free₁ - D_free₂) hdiff0)
    refine ⟨?_, hfree_eq⟩
    rw [hp1, hp2, hfree_eq]
  refine ⟨hpart1, huniq, ?_⟩
  intro hf_eq hrank
  subst hf_eq
  rcases wh3_all_eight_extension_polys_irreducible t ht with ⟨_, ht_deg, ht_irr⟩
  have hge56 := all_lanes_deg_ge_56 ht
  let _ : Fact (Irreducible (wh3LanePoly t)) := ⟨ht_irr⟩
  have hrootT : Polynomial.aeval θ_t (wh3LanePoly t) = 0 := by
    dsimp [θ_t]; rw [AdjoinRoot.aeval_eq, AdjoinRoot.mk_self]
  have hinj := (rectangular_binary_pencil_full_col_rank_iff_of_deg_gt A_f B_f
    ht_irr θ_t hrootT (by omega)).mpr hrank
  let M : Matrix (Fin f) (Fin f) L_t := binaryPencilEval L_t θ_t A_f B_f
  have hdet_ne : M.det ≠ 0 := by
    intro hdet0
    obtain ⟨v, hv_ne, hMv⟩ := Matrix.exists_mulVec_eq_zero_iff.mpr hdet0
    exact hv_ne (hinj v hMv)
  have hUnit : IsUnit M.det := isUnit_iff_ne_zero.mpr hdet_ne
  let rhs : Fin f → L_t := z_peel + (binaryPencilEval L_t θ_t A_piv B_piv).mulVec w
  let D_free₀ : Fin f → L_t := M⁻¹.mulVec rhs
  let D_piv₀ : Fin r → L_t := w + U_L.mulVec D_free₀
  have hM_sol : M.mulVec D_free₀ = rhs := by
    dsimp [D_free₀]
    rw [Matrix.mulVec_mulVec, M.mul_nonsing_inv hUnit, Matrix.one_mulVec]
  have hsol₀ : D_piv₀ = w + U_L.mulVec D_free₀ ∧
      (binaryPencilEval L_t θ_t A_piv B_piv).mulVec D_piv₀ +
        (binaryPencilEval L_t θ_t A_free B_free).mulVec D_free₀ = z_peel :=
    (hpart1 D_piv₀ D_free₀).mpr ⟨rfl, hM_sol⟩
  refine ⟨(D_piv₀, D_free₀), hsol₀, ?_⟩
  rintro ⟨dp, df⟩ ⟨hdp, hdf⟩
  have heq := huniq hrank dp D_piv₀ df D_free₀ hdp hdf hsol₀.1 hsol₀.2
  exact Prod.ext heq.1 heq.2

/-! ### 4. Constructive Multi-Pillar Non-Vacuity Witness Bundle -/

/-- **Constructive Multi-Pillar Wirehair V3 Non-Vacuity Witness Bundle.**
Independently inhabits each pillar's key algebraic phenomenon in Lean's kernel:
1. All eight MTU datagram sizes $S \in \{1407, \dots, 1414\}$ partition with zero wire padding;
2. At production core height $H = 48$, there exists an explicit $48 \times 48$ full-$\mathbb{F}_2[X]$-rank
   binary pencil that collapses over `GF(2^8)` (`0x11D`) while remaining simultaneously invertible
   across **all eight** production Wirehair V3 fields ($t \in \{7..14\}$);
3. There exists a concrete $2 \times 2$ singular-$B'$ pencil ($A_2 = I_2$,
   $B_2 = \begin{pmatrix} 1 & 1 \\ 0 & 0 \end{pmatrix}$, $v = (1, 1)$) whose binary deflation
   involutions are **both non-identity** ($V \neq I_2$, $E \neq I_2$) while satisfying
   $V^2 = I_2$ and $E^2 = I_2$; and
4. There exists a concrete 2-chain coupled Krylov companion system with **nonzero off-diagonal
   `earlier` coupling** uniquely solved over $\mathbb{F}_{2^{64}}$ (`0x1B`) via
   `multi_chain_reverse_backsubstitution_equivalence`. -/
theorem nonvacuous_wirehair_v3_end_to_end_witness :
    (∀ S ∈ ({1407, 1408, 1409, 1410, 1411, 1412, 1413, 1414} : Finset ℕ),
      S = 8 * wh3MainLanes S + wh3TailBytes S ∧
      (wh3TailBytes S = 0 ∨ wh3TailBytes S ∈ wh3ValidTailWidths)) ∧
    (∃ A B : Matrix (Fin 48) (Fin 48) (ZMod 2),
      hasFullPolyColRank A B ∧
      (binaryPencilEval (AdjoinRoot rsBytePoly8) (AdjoinRoot.root rsBytePoly8) A B).det = 0 ∧
      (∀ t ∈ wh3AllLaneWidths,
        (binaryPencilEval (AdjoinRoot (wh3LanePoly t))
          (AdjoinRoot.root (wh3LanePoly t)) A B).det ≠ 0)) ∧
    (∃ (A₂ B₂ : Matrix (Fin 2) (Fin 2) (ZMod 2)) (v : Fin 2 → ZMod 2),
      B₂ ≠ 0 ∧ v ≠ 0 ∧ B₂.mulVec v = 0 ∧ v 1 = 1 ∧ (A₂.mulVec v) 1 = 1 ∧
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
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro S hS
    have hge7 : 7 ≤ S := by
      simp only [Finset.mem_insert, Finset.mem_singleton] at hS
      rcases hS with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;> omega
    exact ⟨(unpadded_tail_partition_complete_and_bounded hge7).1,
      (unpadded_tail_partition_complete_and_bounded hge7).2.1⟩
  · rcases rsBytePoly8_monic_deg_and_irreducible with ⟨hrs_mon, hrs_deg, hrs_irr⟩
    have hcard : ({rsBytePoly8} : Finset (Polynomial (ZMod 2))).card ≤ 48 / 8 := by decide
    have hS : ∀ p ∈ ({rsBytePoly8} : Finset (Polynomial (ZMod 2))),
        p.Monic ∧ p.natDegree = 8 ∧ Irreducible p := by
      intro p hp; rw [Finset.mem_singleton] at hp; subst hp; exact ⟨hrs_mon, hrs_deg, hrs_irr⟩
    obtain ⟨A, B, _, hdet_ne, _, hbad, hgood⟩ :=
      binary_pencil_small_field_collapse_and_tight_moduli (H := 48) (m := 8) (by decide)
        {rsBytePoly8} hS hcard
    have hfull : hasFullPolyColRank A B := by
      refine ⟨Equiv.refl (Fin 48) |>.toEmbedding, ?_⟩
      have hsub : (binaryPencilPoly A B).submatrix (Equiv.refl (Fin 48) |>.toEmbedding) id =
          binaryPencilPoly A B := by ext i j; rfl
      rw [hsub]; exact hdet_ne
    refine ⟨A, B, hfull, hbad rsBytePoly8 (Finset.mem_singleton_self _), ?_⟩
    intro t ht
    rcases wh3_all_eight_extension_polys_irreducible t ht with ⟨_, ht_deg, ht_irr⟩
    have hge56 := all_lanes_deg_ge_56 ht
    exact hgood (wh3LanePoly t) ht_irr (by omega)
  · let A₂ : Matrix (Fin 2) (Fin 2) (ZMod 2) := 1
    let B₂ : Matrix (Fin 2) (Fin 2) (ZMod 2) := Matrix.of ![![1, 1], ![0, 0]]
    let v : Fin 2 → ZMod 2 := ![1, 1]
    have hB_ne : B₂ ≠ 0 := by
      intro hz; have : B₂ 0 0 = 0 := congrFun (congrFun hz 0) 0; revert this; decide
    have hv_ne : v ≠ 0 := by
      intro hz; have : v 1 = 0 := congrFun hz 1; revert this; decide
    have hBv : B₂.mulVec v = 0 := by decide
    have hv1 : v 1 = 1 := rfl
    have hAv1 : (A₂.mulVec v) 1 = 1 := by decide
    have hV_ne : deflationColMatrix v 1 ≠ 1 := by
      intro hz
      have h01 : deflationColMatrix v 1 0 1 = (1 : Matrix (Fin 2) (Fin 2) (ZMod 2)) 0 1 :=
        congrFun (congrFun hz 0) 1
      revert h01; decide
    have hE_ne : deflationRowMatrix (A₂.mulVec v) 1 ≠ 1 := by
      intro hz
      have h01 : deflationRowMatrix (A₂.mulVec v) 1 0 1 = (1 : Matrix (Fin 2) (Fin 2) (ZMod 2)) 0 1 :=
        congrFun (congrFun hz 0) 1
      revert h01; decide
    rcases wh3_all_eight_extension_polys_irreducible 8 (by decide) with ⟨_, _, h64_irr⟩
    let _ : Fact (Irreducible wh3MainPoly64) := ⟨h64_irr⟩
    have hdef := (singular_B_binary_deflation_step (AdjoinRoot.root wh3MainPoly64)
      A₂ B₂ v 1 hBv hv1).2 1 hAv1
    exact ⟨A₂, B₂, v, hB_ne, hv_ne, hBv, hv1, hAv1, hV_ne, hE_ne, hdef.1, hdef.2.1⟩
  · rcases wh3_all_eight_extension_polys_irreducible 8 (by decide) with ⟨_, h64_deg, h64_irr⟩
    let _ : Fact (Irreducible wh3MainPoly64) := ⟨h64_irr⟩
    let d : Fin 2 → ℕ := ![1, 1]
    let coeff : ∀ i : Fin 2, Fin (d i + 1) → ZMod 2 := fun _ _ => 1
    let earlier : ∀ (i₁ _i₂ : Fin 2), Fin (d i₁ + 1) → ZMod 2 :=
      fun i₁ i₂ j₁ => if i₁ = 0 ∧ i₂ = 1 ∧ j₁.1 = 0 then 1 else 0
    have hearlier_ne : earlier 0 1 ≠ 0 := by
      intro hz
      have h0 : earlier 0 1 ⟨0, by decide⟩ = 0 := congrFun hz ⟨0, by decide⟩
      dsimp [earlier] at h0
      exact one_ne_zero h0
    let θ : AdjoinRoot wh3MainPoly64 := AdjoinRoot.root wh3MainPoly64
    have hp_ne : ∀ i : Fin 2,
        Polynomial.aeval θ (companionPolyF2 (d i) (coeff i)) ≠ 0 := by
      intro i hz
      rcases companion_pencil_det_eq_aeval θ (d i) (coeff i) with ⟨hmon, hdeg_p, _, _⟩
      have hdvd : wh3MainPoly64 ∣ companionPolyF2 (d i) (coeff i) := by
        rw [← AdjoinRoot.mk_eq_zero, ← AdjoinRoot.aeval_eq]; exact hz
      have hle := Polynomial.natDegree_le_of_dvd hdvd hmon.ne_zero
      have h64_d : wh3MainPoly64.natDegree = 8 * 8 := h64_deg
      rw [h64_d, hdeg_p] at hle
      have hdi : d i ≤ 1 := by fin_cases i <;> decide
      omega
    let p_inv : Fin 2 → AdjoinRoot wh3MainPoly64 :=
      fun i => (Polynomial.aeval θ (companionPolyF2 (d i) (coeff i)))⁻¹
    have hinv : ∀ i : Fin 2,
        (Polynomial.aeval θ (companionPolyF2 (d i) (coeff i))) * p_inv i = 1 :=
      fun i => mul_inv_cancel₀ (hp_ne i)
    let y : (Σ i : Fin 2, Fin (d i + 1)) → AdjoinRoot wh3MainPoly64 := fun _ => 1
    have huniq := (multi_chain_reverse_backsubstitution_equivalence θ d coeff earlier p_inv hinv y).2
    exact ⟨d, coeff, earlier, y, hearlier_ne, huniq⟩

end WirehairV3Bounds
