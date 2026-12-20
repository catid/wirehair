module

public import WirehairV3Bounds.KrylovDefs
public import WirehairV3Bounds.RabinCert
public import Mathlib.LinearAlgebra.Matrix.Block
public import Mathlib.LinearAlgebra.Matrix.Charpoly.Basic
public import Mathlib.LinearAlgebra.Matrix.Charpoly.Minpoly

@[expose] public section

open scoped BigOperators Matrix Polynomial

namespace WirehairV3Bounds

/-!
# Pillar II: Recursive Singular-$B'$ Deflation & Cyclic Krylov Companion-Chain Decomposition

Formalizes the exact binary-to-extension reduction of `codec/v3/wh3_pencil_solver.cpp` (Ch. 3):
1. `singular_B_binary_deflation_step` (Theorem 3.1)
2. `companion_pencil_det_eq_aeval`
3. `companion_horner_one_mul_solve_iff` (Theorem 3.2(2))
4. `cyclic_krylov_orbit_minimal_companion`
5. `upper_companion_chain_decomposition_bounds_and_det`
6. `multi_chain_reverse_backsubstitution_equivalence`
-/

lemma aeval_det_binaryPencil {n : Type*} [Fintype n] [DecidableEq n]
    {R : Type*} [CommRing R] [Algebra (ZMod 2) R]
    (A B : Matrix n n (ZMod 2)) (θ : R) :
    Polynomial.aeval θ (A.map Polynomial.C + (Polynomial.X : Polynomial (ZMod 2)) • B.map Polynomial.C).det =
      (A.map (algebraMap (ZMod 2) R) + θ • B.map (algebraMap (ZMod 2) R)).det := by
  have hmap := RingHom.map_det (Polynomial.aeval θ).toRingHom
    (A.map Polynomial.C + (Polynomial.X : Polynomial (ZMod 2)) • B.map Polynomial.C)
  convert hmap using 2
  ext i j
  simp [RingHom.mapMatrix_apply, Matrix.map_apply, smul_eq_mul, Algebra.algebraMap_eq_smul_one]

private lemma zmod2_add_self (x : ZMod 2) : x + x = 0 := by
  fin_cases x <;> rfl

private lemma map_mul_f2 {ι₁ ι₂ ι₃ : Type*} [Fintype ι₂]
    {R : Type*} [CommRing R] [Algebra (ZMod 2) R]
    (M : Matrix ι₁ ι₂ (ZMod 2)) (N : Matrix ι₂ ι₃ (ZMod 2)) :
    (M * N).map (algebraMap (ZMod 2) R) =
      M.map (algebraMap (ZMod 2) R) * N.map (algebraMap (ZMod 2) R) := by
  ext i j
  simp [Matrix.mul_apply]

/-! ### 1. Singular-$B'$ Involutive Binary Deflation (Theorem 3.1) -/

private lemma deflationColMatrix_sq {f : ℕ} (v : Fin f → ZMod 2) (q : Fin f)
    (hvq : v q = 1) :
    deflationColMatrix v q * deflationColMatrix v q = 1 := by
  ext i j
  simp only [Matrix.mul_apply, deflationColMatrix, Matrix.one_apply]
  by_cases hjq : j = q
  · subst hjq
    rw [← Finset.add_sum_erase Finset.univ _ (Finset.mem_univ j)]
    simp only [↓reduceIte, hvq, mul_one]
    have hrest : ∑ x ∈ Finset.univ.erase j,
        (if x = j then v i else if i = x then 1 else 0) * v x =
        if i = j then 0 else v i := by
      by_cases hij : i = j
      · subst hij
        refine (Finset.sum_eq_zero fun x hx => ?_).trans (by simp)
        have hne : x ≠ i := Finset.ne_of_mem_erase hx
        have hne' : i ≠ x := hne.symm
        simp [hne, hne']
      · have hmem : i ∈ Finset.univ.erase j := Finset.mem_erase.mpr ⟨hij, Finset.mem_univ i⟩
        rw [Finset.sum_eq_single i]
        · simp [hij]
        · intro x hx hxi
          have hxj : x ≠ j := Finset.ne_of_mem_erase hx
          have hix : i ≠ x := fun h => hxi h.symm
          simp [hxj, hix]
        · intro hnot; exact (hnot hmem).elim
    rw [hrest]
    by_cases hij : i = j
    · subst hij; simp [hvq]
    · simp [hij, zmod2_add_self]
  · rw [Finset.sum_eq_single j]
    · simp [hjq]
    · intro x _ hxj
      simp [hjq, hxj]
    · simp

private lemma deflationRowMatrix_sq {h : ℕ} (a : Fin h → ZMod 2) (p : Fin h) :
    deflationRowMatrix a p * deflationRowMatrix a p = 1 := by
  ext r s
  simp only [Matrix.mul_apply, deflationRowMatrix, Matrix.one_apply]
  have hterm : ∀ k : Fin h,
      ((if r = k then (1 : ZMod 2) else 0) + (if r ≠ p ∧ k = p then a r else 0)) *
        ((if k = s then 1 else 0) + (if k ≠ p ∧ s = p then a k else 0)) =
      (if r = k ∧ r = s then 1 else 0) +
        (if r = k ∧ r ≠ p ∧ s = p then a r else 0) +
        (if k = p ∧ r ≠ p ∧ s = p then a r else 0) := by
    intro k
    by_cases hrk : r = k
    · subst hrk
      by_cases hkp : r = p <;> by_cases hsp : s = p <;> simp [hkp, hsp]
    · by_cases hkp : k = p
      · subst hkp
        by_cases hsp : s = k <;> simp [hrk, hsp, eq_comm]
      · by_cases hrp : r = p
        · subst hrp
          by_cases hks : k = s <;> by_cases hsp : s = r <;> simp [hrk, hkp, hks, hsp]
        · by_cases hks : k = s <;> by_cases hsp : s = p <;> simp [hrk, hkp, hks, hrp, hsp]
  simp_rw [hterm, Finset.sum_add_distrib]
  have hs1 : (∑ k : Fin h, if r = k ∧ r = s then (1 : ZMod 2) else 0) = if r = s then 1 else 0 := by
    rw [Finset.sum_eq_single r]
    · simp
    · intro k _ hkr; have hrk : r ≠ k := hkr.symm; simp [hrk]
    · simp
  have hs2 : (∑ k : Fin h, if r = k ∧ r ≠ p ∧ s = p then a r else 0) =
      if r ≠ p ∧ s = p then a r else 0 := by
    rw [Finset.sum_eq_single r]
    · simp
    · intro k _ hkr; have hrk : r ≠ k := hkr.symm; simp [hrk]
    · simp
  have hs3 : (∑ k : Fin h, if k = p ∧ r ≠ p ∧ s = p then a r else 0) =
      if r ≠ p ∧ s = p then a r else 0 := by
    rw [Finset.sum_eq_single p]
    · simp
    · intro k _ hkp; simp [hkp]
    · simp
  rw [hs1, hs2, hs3, add_assoc, zmod2_add_self, add_zero]

private lemma mul_deflationCol_col {h f : ℕ} (M : Matrix (Fin h) (Fin f) (ZMod 2))
    (v : Fin f → ZMod 2) (q : Fin f) (r : Fin h) :
    (M * deflationColMatrix v q) r q = (M.mulVec v) r := by
  simp [Matrix.mul_apply, Matrix.mulVec, dotProduct, deflationColMatrix]

/-- **Theorem 3.1 (Recursive Singular-$B'$ Deflation over $\mathbb{F}_2$).**
Let $A, B \in \mathbb{F}_2^{h \times f}$ and $v \in \ker(B)$ with $v_q = 1$.
1. If $A v = 0$, $v$ embeds as a nonzero nullvector of $A + \theta B$ over *every* nontrivial
   $\mathbb{F}_2$-algebra $L$ and $\theta \in L$.
2. If $(A v)_p = 1$, $V = \mathrm{deflationColMatrix}(v, q)$ and
   $E = \mathrm{deflationRowMatrix}(A v, p)$ satisfy $V^2 = I_f$, $E^2 = I_h$, column $q$ of
   $E B V$ vanishes, column $q$ of $E A V$ is $e_p$, and $(A + \theta B) x = y$ stands in exact
   bijection with the $(h - 1) \times (f - 1)$ deflated sub-pencil plus the decoupled row-$p$
   back-substitution equation. -/
theorem singular_B_binary_deflation_step
    {h f : ℕ} {L : Type*} [CommRing L] [Nontrivial L] [Algebra (ZMod 2) L]
    (θ : L) (A B : Matrix (Fin h) (Fin f) (ZMod 2))
    (v : Fin f → ZMod 2) (q : Fin f) (hBv : B.mulVec v = 0) (hvq : v q = 1) :
    (A.mulVec v = 0 →
      let vL : Fin f → L := fun j => algebraMap (ZMod 2) L (v j)
      vL ≠ 0 ∧ (binaryPencilEval L θ A B).mulVec vL = 0) ∧
    (∀ p : Fin h, (A.mulVec v) p = 1 →
      let a := A.mulVec v
      let V := deflationColMatrix v q
      let E := deflationRowMatrix a p
      V * V = 1 ∧ E * E = 1 ∧
      (∀ r : Fin h, (E * B * V) r q = 0) ∧
      (∀ r : Fin h, (E * A * V) r q = if r = p then 1 else 0) ∧
      (∀ (x : Fin f → L) (y : Fin h → L),
        let w : Fin f → L := (V.map (algebraMap (ZMod 2) L)).mulVec x
        let y' : Fin h → L := (E.map (algebraMap (ZMod 2) L)).mulVec y
        let P' := binaryPencilEval L θ (E * A * V) (E * B * V)
        ((binaryPencilEval L θ A B).mulVec x = y ↔
          (∀ r : Fin h, r ≠ p →
            ∑ j ∈ Finset.univ.erase q, P' r j * w j = y' r) ∧
          w q = y' p + ∑ j ∈ Finset.univ.erase q, P' p j * w j))) := by
  refine ⟨?_, ?_⟩
  · intro hAv
    dsimp
    refine ⟨?_, ?_⟩
    · intro hz
      have h1 : algebraMap (ZMod 2) L (v q) = 0 := congrFun hz q
      rw [hvq, map_one] at h1
      exact one_ne_zero h1
    · ext r
      simp only [binaryPencilEval, Matrix.mulVec, dotProduct, Matrix.add_apply,
        Matrix.smul_apply, Matrix.map_apply, smul_eq_mul, Pi.zero_apply]
      have hsplit :
          (∑ j : Fin f, (algebraMap (ZMod 2) L (A r j) + θ * algebraMap (ZMod 2) L (B r j)) *
            algebraMap (ZMod 2) L (v j)) =
          algebraMap (ZMod 2) L (∑ j : Fin f, A r j * v j) +
            θ * algebraMap (ZMod 2) L (∑ j : Fin f, B r j * v j) := by
        simp only [map_sum, map_mul, Finset.mul_sum]
        rw [← Finset.sum_add_distrib]
        refine Finset.sum_congr rfl fun j _ => by ring
      rw [hsplit]
      have hA0 : (∑ j : Fin f, A r j * v j) = (A.mulVec v) r := rfl
      have hB0 : (∑ j : Fin f, B r j * v j) = (B.mulVec v) r := rfl
      rw [hA0, hB0, hAv, hBv]
      simp
  · intro p hap
    let a := A.mulVec v
    let V := deflationColMatrix v q
    let E := deflationRowMatrix a p
    have hV2 : V * V = 1 := deflationColMatrix_sq v q hvq
    have hE2 : E * E = 1 := deflationRowMatrix_sq a p
    have hEBV : ∀ r : Fin h, (E * B * V) r q = 0 := by
      intro r
      change ((E * B) * deflationColMatrix v q) r q = 0
      rw [mul_deflationCol_col (E * B) v q r, ← Matrix.mulVec_mulVec, hBv, Matrix.mulVec_zero]
      rfl
    have hEAV : ∀ r : Fin h, (E * A * V) r q = if r = p then 1 else 0 := by
      intro r
      change ((E * A) * deflationColMatrix v q) r q = if r = p then 1 else 0
      rw [mul_deflationCol_col (E * A) v q r, ← Matrix.mulVec_mulVec]
      change (E.mulVec a) r = if r = p then 1 else 0
      simp only [E, deflationRowMatrix, Matrix.mulVec, dotProduct, add_mul, Finset.sum_add_distrib]
      have hs1 : (∑ s : Fin h, (if r = s then (1 : ZMod 2) else 0) * a s) = a r := by
        rw [Finset.sum_eq_single r]
        · simp
        · intro s _ hsr; have hrs : r ≠ s := hsr.symm; simp [hrs]
        · simp
      have hs2 : (∑ s : Fin h, (if r ≠ p ∧ s = p then a r else 0) * a s) =
          if r ≠ p then a r * a p else 0 := by
        rw [Finset.sum_eq_single p]
        · by_cases hrp : r = p <;> simp [hrp]
        · intro s _ hsp; simp [hsp]
        · simp
      rw [hs1, hs2]
      by_cases hrp : r = p
      · subst hrp; simp [a, hap]
      · simp [hrp, a, hap, zmod2_add_self]
    refine ⟨hV2, hE2, hEBV, hEAV, ?_⟩
    intro x y
    let VL := V.map (algebraMap (ZMod 2) L)
    let EL := E.map (algebraMap (ZMod 2) L)
    let w := VL.mulVec x
    let y' := EL.mulVec y
    let P := binaryPencilEval L θ A B
    let P' := binaryPencilEval L θ (E * A * V) (E * B * V)
    have hVL2 : VL * VL = 1 := by
      dsimp [VL]; rw [← map_mul_f2, hV2]; ext i j; simp [Matrix.one_apply]
    have hEL2 : EL * EL = 1 := by
      dsimp [EL]; rw [← map_mul_f2, hE2]; ext i j; simp [Matrix.one_apply]
    have hP'_eq : P' = EL * P * VL := by
      dsimp [P', P, binaryPencilEval, EL, VL]
      simp only [map_mul_f2, Matrix.add_mul, Matrix.mul_add,
        Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_assoc]
    have hP'_mul : ∀ z : Fin f → L, P'.mulVec z = EL.mulVec (P.mulVec (VL.mulVec z)) := by
      intro z
      rw [hP'_eq, ← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec]
    have hx_eq : VL.mulVec w = x := by
      dsimp [w]; rw [Matrix.mulVec_mulVec, hVL2, Matrix.one_mulVec]
    have hequiv : P.mulVec x = y ↔ P'.mulVec w = y' := by
      constructor
      · intro hxy
        rw [hP'_mul w, hx_eq, hxy]
      · intro hw
        have h1 := congrArg EL.mulVec hw
        rw [hP'_mul w, hx_eq, Matrix.mulVec_mulVec, hEL2, Matrix.one_mulVec] at h1
        have hy_eq : EL.mulVec y' = y := by
          dsimp [y']; rw [Matrix.mulVec_mulVec, hEL2, Matrix.one_mulVec]
        rwa [hy_eq] at h1
    change P.mulVec x = y ↔ (∀ r : Fin h, r ≠ p → ∑ j ∈ Finset.univ.erase q, P' r j * w j = y' r) ∧ w q = y' p + ∑ j ∈ Finset.univ.erase q, P' p j * w j
    rw [hequiv]
    have hcol_q : ∀ r : Fin h, P' r q = if r = p then 1 else 0 := by
      intro r
      change algebraMap (ZMod 2) L ((E * A * V) r q) +
          θ * algebraMap (ZMod 2) L ((E * B * V) r q) = if r = p then 1 else 0
      rw [hEAV r, hEBV r, map_zero, mul_zero, add_zero]
      by_cases hrp : r = p <;> simp [hrp]
    have hrow_split : ∀ r : Fin h,
        (P'.mulVec w) r = P' r q * w q + ∑ j ∈ Finset.univ.erase q, P' r j * w j := by
      intro r
      dsimp [Matrix.mulVec, dotProduct]
      rw [← Finset.add_sum_erase Finset.univ (fun j => P' r j * w j) (Finset.mem_univ q)]
    constructor
    · intro hPw
      refine ⟨?_, ?_⟩
      · intro r hrp
        have hr := congrFun hPw r
        rw [hrow_split r, hcol_q r] at hr
        simp only [hrp, ↓reduceIte, zero_mul, zero_add] at hr
        exact hr
      · have hp := congrFun hPw p
        rw [hrow_split p, hcol_q p] at hp
        simp only [↓reduceIte, one_mul] at hp
        set S := ∑ j ∈ Finset.univ.erase q, P' p j * w j
        calc
          w q = (w q + S) + S := by rw [add_assoc, char2_add_self_eq_zero, add_zero]
          _ = y' p + S := by rw [hp]
    · rintro ⟨hoff, hpiv⟩
      ext r
      rw [hrow_split r, hcol_q r]
      by_cases hrp : r = p
      · subst hrp
        simp only [↓reduceIte, one_mul]
        rw [hpiv]
        set S := ∑ j ∈ Finset.univ.erase q, P' r j * w j
        rw [add_assoc, char2_add_self_eq_zero, add_zero]
      · simp only [hrp, ↓reduceIte, zero_mul, zero_add]
        exact hoff r hrp

/-! ### 2. Companion Matrix Pencil Determinant Identity -/

private lemma companionPolyF2_monic_and_deg (L : ℕ) (c : Fin (L + 1) → ZMod 2) :
    (companionPolyF2 L c).Monic ∧ (companionPolyF2 L c).natDegree = L + 1 := by
  dsimp [companionPolyF2]
  set low : Polynomial (ZMod 2) := ∑ j : Fin (L + 1), Polynomial.C (c j) * Polynomial.X ^ j.1
  have hdegX : (Polynomial.X ^ (L + 1) : Polynomial (ZMod 2)).natDegree = L + 1 :=
    Polynomial.natDegree_X_pow (L + 1)
  have hmonX : (Polynomial.X ^ (L + 1) : Polynomial (ZMod 2)).Monic :=
    Polynomial.monic_X_pow (L + 1)
  have hdeg_eq : (Polynomial.X ^ (L + 1) : Polynomial (ZMod 2)).degree = (L + 1 : ℕ) :=
    Polynomial.degree_X_pow (L + 1)
  have hlow_le : low.natDegree ≤ L := by
    refine (Polynomial.natDegree_sum_le _ _).trans ?_
    rw [Finset.fold_max_le]
    refine ⟨Nat.zero_le L, fun j _ => ?_⟩
    refine (Polynomial.natDegree_C_mul_X_pow_le (c j) j.1).trans ?_
    exact Nat.lt_succ_iff.mp j.2
  have hlt : low.degree < (Polynomial.X ^ (L + 1) : Polynomial (ZMod 2)).degree := by
    by_cases h0 : low = 0
    · rw [h0, Polynomial.degree_zero, hdeg_eq]
      exact WithBot.bot_lt_coe (L + 1)
    · rw [Polynomial.degree_eq_natDegree h0, hdeg_eq]
      exact WithBot.coe_lt_coe.mpr (Nat.lt_succ_of_le hlow_le)
  exact ⟨Polynomial.Monic.add_of_left hmonX hlt,
    (Polynomial.natDegree_add_eq_left_of_degree_lt hlt).trans hdegX⟩

private lemma neg_one_pow_char2 {R : Type*} [CommRing R] [Algebra (ZMod 2) R] (k : ℕ) :
    (-1 : R) ^ k = 1 := by
  have hneg : (-1 : R) = 1 := by
    calc
      (-1 : R) = (-1 : R) + (1 + 1) := by rw [char2_add_self_eq_zero, add_zero]
      _ = 1 := by ring
  rw [hneg, one_pow]

/-- **Companion Matrix Pencil Determinant Identity over Characteristic 2.**
For any binary companion block $C = \mathrm{companionMatrixF2}(L, c)$ and monic polynomial
$p(X) = \mathrm{companionPolyF2}(L, c)$, $p$ is monic of degree $L + 1$,
$\det(C + X I_{L+1}) = p(X)$ in $\mathbb{F}_2[X]$, and $\det(C + \theta I_{L+1}) = p(\theta)$
in every characteristic-2 algebra $R$. -/
theorem companion_pencil_det_eq_aeval
    {R : Type*} [CommRing R] [Algebra (ZMod 2) R]
    (θ : R) (L : ℕ) (c : Fin (L + 1) → ZMod 2) :
    (companionPolyF2 L c).Monic ∧
    (companionPolyF2 L c).natDegree = L + 1 ∧
    (binaryPencilPoly (companionMatrixF2 L c) 1).det = companionPolyF2 L c ∧
    (binaryPencilEval R θ (companionMatrixF2 L c) 1).det =
      Polynomial.aeval θ (companionPolyF2 L c) := by
  rcases companionPolyF2_monic_and_deg L c with ⟨hmon, hdeg⟩
  have hdet : ∀ (n : ℕ) (cn : Fin (n + 1) → ZMod 2),
      (binaryPencilPoly (companionMatrixF2 n cn) 1).det = companionPolyF2 n cn := by
    intro n
    induction n with
    | zero =>
      intro cn
      rw [Matrix.det_fin_one]
      simp [binaryPencilPoly, companionMatrixF2, companionPolyF2, add_comm]
    | succ n ih =>
      intro cn
      let M := binaryPencilPoly (companionMatrixF2 (n + 1) cn) 1
      change M.det = _
      rw [Matrix.det_succ_row_zero]
      simp_rw [neg_one_pow_char2, one_mul]
      rw [Fin.sum_univ_succ]
      have hM00 : M 0 0 = Polynomial.X := by
        simp [M, binaryPencilPoly, companionMatrixF2]
      have hsub0 : M.submatrix Fin.succ (Fin.succAbove 0) =
          binaryPencilPoly (companionMatrixF2 n (fun k => cn k.succ)) 1 := by
        ext i j
        simp [M, binaryPencilPoly, companionMatrixF2, Matrix.one_apply, Fin.succ_inj]
      rw [hM00, hsub0, ih (fun k => cn k.succ)]
      rw [Fin.sum_univ_castSucc]
      have hmid : ∑ k : Fin n,
          M 0 k.castSucc.succ *
            (M.submatrix Fin.succ k.castSucc.succ.succAbove).det = 0 := by
        refine Finset.sum_eq_zero fun k _ => ?_
        have hk_ne_n : k.1 ≠ n := Nat.ne_of_lt k.2
        have hk_ne_zero : (0 : Fin (n + 2)) ≠ k.castSucc.succ := (Fin.succ_ne_zero _).symm
        have hM0k : M 0 k.castSucc.succ = 0 := by
          simp [M, binaryPencilPoly, companionMatrixF2, hk_ne_n, hk_ne_zero]
        rw [hM0k, zero_mul]
      rw [hmid, zero_add]
      have hlast_eq : (Fin.last n).succ = Fin.last (n + 1) := rfl
      rw [hlast_eq]
      have h0_ne_last : (0 : Fin (n + 2)) ≠ Fin.last (n + 1) := by
        intro h0
        have : (0 : ℕ) = n + 1 := congrArg Fin.val h0
        omega
      have hM0last : M 0 (Fin.last (n + 1)) = Polynomial.C (cn 0) := by
        simp [M, binaryPencilPoly, companionMatrixF2, Fin.val_last, h0_ne_last]
      let N := M.submatrix Fin.succ (Fin.last (n + 1)).succAbove
      have hN_ut : N.IsUpperTriangular := by
        intro i j hij
        have hij_val : j.1 < i.1 := hij
        dsimp [N, M, binaryPencilPoly, companionMatrixF2]
        rw [Fin.succAbove_last]
        have hj_ne_n1 : j.1 ≠ n + 1 := by omega
        have hji : j.1 ≠ i.1 := Nat.ne_of_lt hij_val
        have hi1_ne_j : (i.succ : Fin (n + 2)) ≠ j.castSucc := by
          intro heq
          have : i.1 + 1 = j.1 := congrArg Fin.val heq
          omega
        simp [hj_ne_n1, hji, hi1_ne_j]
      have hN_diag : ∀ i : Fin (n + 1), N i i = 1 := by
        intro i
        dsimp [N, M, binaryPencilPoly, companionMatrixF2]
        rw [Fin.succAbove_last]
        have hi_ne_n1 : i.1 ≠ n + 1 := Nat.ne_of_lt i.2
        have hi_succ_ne : (i.succ : Fin (n + 2)) ≠ i.castSucc := by
          intro heq
          have : i.1 + 1 = i.1 := congrArg Fin.val heq
          omega
        simp [hi_ne_n1, hi_succ_ne]
      have hN_det : N.det = 1 := by
        rw [Matrix.det_of_isUpperTriangular hN_ut]
        simp [hN_diag]
      change Polynomial.X * companionPolyF2 n (fun k => cn k.succ) +
          M 0 (Fin.last (n + 1)) * N.det = _
      rw [hM0last, hN_det, mul_one]
      dsimp [companionPolyF2]
      rw [mul_add, Finset.mul_sum]
      conv_rhs => rw [Fin.sum_univ_succ]
      simp only [Fin.val_zero, pow_zero, mul_one, Fin.val_succ]
      have hpow1 : Polynomial.X * Polynomial.X ^ (n + 1) =
          (Polynomial.X : Polynomial (ZMod 2)) ^ (n + 1 + 1) := by ring
      have hsum_x :
          (∑ x : Fin (n + 1),
            Polynomial.X * (Polynomial.C (cn x.succ) * Polynomial.X ^ x.1)) =
          ∑ x : Fin (n + 1), Polynomial.C (cn x.succ) * Polynomial.X ^ (x.1 + 1) :=
        Finset.sum_congr rfl fun x _ => by ring
      rw [hpow1, hsum_x]
      ring
  refine ⟨hmon, hdeg, hdet L c, ?_⟩
  have haev := aeval_det_binaryPencil (companionMatrixF2 L c) 1 θ
  change Polynomial.aeval θ (binaryPencilPoly (companionMatrixF2 L c) 1).det =
    (binaryPencilEval R θ (companionMatrixF2 L c) 1).det at haev
  rw [← haev, hdet L c]

/-! ### 3. Exact 1-Multiply Companion Horner + Backward-Shift Schedule (Theorem 3.2(2)) -/

private lemma krylovHornerFold_eq_sum {R : Type*} [CommRing R] (θ : R) :
    ∀ {n : ℕ} (y : Fin (n + 1) → R),
      krylovHornerFold θ y = ∑ i : Fin (n + 1), θ ^ i.1 * y i
  | 0, y => by simp [krylovHornerFold]
  | n + 1, y => by
    dsimp [krylovHornerFold]
    rw [krylovHornerFold_eq_sum θ (fun j : Fin (n + 1) => y j.succ), Finset.mul_sum]
    conv_rhs => rw [Fin.sum_univ_succ]
    simp only [Fin.val_zero, pow_zero, one_mul, Fin.val_succ]
    congr 1
    exact Finset.sum_congr rfl fun j _ => by ring

private lemma krylovBackwardSolve_last {R : Type*} [CommRing R] [Algebra (ZMod 2) R]
    (θ : R) : ∀ (n : ℕ) (c : Fin (n + 1) → ZMod 2) (y : Fin (n + 1) → R) (xTop : R),
      krylovBackwardSolve θ c y xTop (Fin.last n) = xTop
  | 0, _, _, _ => rfl
  | n + 1, c, y, xTop => by
    dsimp [krylovBackwardSolve]
    exact krylovBackwardSolve_last θ n (fun j => c j.succ) (fun j => y j.succ) xTop

private lemma krylovBackwardSolve_castSucc {R : Type*} [CommRing R] [Algebra (ZMod 2) R]
    (θ : R) : ∀ (n : ℕ) (c : Fin (n + 1) → ZMod 2) (y : Fin (n + 1) → R)
      (xTop : R) (j : Fin n),
      krylovBackwardSolve θ c y xTop j.castSucc =
        θ * krylovBackwardSolve θ c y xTop j.succ +
          algebraMap (ZMod 2) R (c j.succ) * xTop + y j.succ
  | 0, _, _, _, j => Fin.elim0 j
  | n + 1, c, y, xTop, j => by
    refine Fin.cases ?_ (fun k => ?_) j
    · simp [krylovBackwardSolve]
    · simp only [krylovBackwardSolve, Fin.castSucc_succ, Fin.cons_succ]
      exact krylovBackwardSolve_castSucc θ n (fun i => c i.succ) (fun i => y i.succ) xTop k

private lemma companion_row_zero {R : Type*} [CommRing R] [Algebra (ZMod 2) R]
    (θ : R) (L : ℕ) (c : Fin (L + 1) → ZMod 2) (x : Fin (L + 1) → R) :
    ((binaryPencilEval R θ (companionMatrixF2 L c) 1).mulVec x) 0 =
      θ * x 0 + algebraMap (ZMod 2) R (c 0) * x (Fin.last L) := by
  dsimp [binaryPencilEval, companionMatrixF2, Matrix.mulVec, dotProduct]
  cases L with
  | zero =>
    rw [Fin.sum_univ_one]
    have hlast0 : (Fin.last 0 : Fin 1) = 0 := rfl
    rw [hlast0]
    simp only [Matrix.one_apply, Fin.val_zero, ↓reduceIte, add_zero, map_one]
    ring
  | succ n =>
    rw [← Finset.add_sum_erase Finset.univ _ (Finset.mem_univ 0)]
    have h0_ne : (0 : ℕ) ≠ n + 1 := by omega
    simp only [Matrix.one_apply, Fin.val_zero, h0_ne, ↓reduceIte, zero_add,
      map_zero, map_one, mul_one]
    have h0_ne_last : (Fin.last (n + 1)) ≠ 0 := by
      intro h0; have : n + 1 = 0 := congrArg Fin.val h0; omega
    have hmem_last : Fin.last (n + 1) ∈ Finset.univ.erase (0 : Fin (n + 2)) :=
      Finset.mem_erase.mpr ⟨h0_ne_last, Finset.mem_univ _⟩
    rw [Finset.sum_eq_single (Fin.last (n + 1))]
    · simp [Fin.val_last, h0_ne_last.symm]
    · intro k hk hkl
      have hk0 : k ≠ 0 := Finset.ne_of_mem_erase hk
      have hk_val_ne : k.1 ≠ n + 1 := fun hv => hkl (Fin.ext (hv.trans (Fin.val_last _).symm))
      simp [hk_val_ne, hk0.symm]
    · intro hnot; exact (hnot hmem_last).elim

private lemma companion_row_succ {R : Type*} [CommRing R] [Algebra (ZMod 2) R]
    (θ : R) (L : ℕ) (c : Fin (L + 1) → ZMod 2) (x : Fin (L + 1) → R) (j : Fin L) :
    ((binaryPencilEval R θ (companionMatrixF2 L c) 1).mulVec x) j.succ =
      x j.castSucc + θ * x j.succ + algebraMap (ZMod 2) R (c j.succ) * x (Fin.last L) := by
  dsimp [binaryPencilEval, companionMatrixF2, Matrix.mulVec, dotProduct]
  have hterm : ∀ k : Fin (L + 1),
      (algebraMap (ZMod 2) R
          ((if k.1 = L then c j.succ else 0) + if k.1 + 1 = j.1 + 1 then 1 else 0) +
        θ * algebraMap (ZMod 2) R (if j.succ = k then 1 else 0)) * x k =
      (if k = Fin.last L then algebraMap (ZMod 2) R (c j.succ) * x k else 0) +
      (if k = j.castSucc then x k else 0) +
      (if k = j.succ then θ * x k else 0) := by
    intro k
    have hk_last : (k.1 = L) ↔ (k = Fin.last L) :=
      ⟨fun h => Fin.ext (h.trans (Fin.val_last L).symm), fun h => h ▸ Fin.val_last L⟩
    have hk_cs : (k.1 + 1 = j.1 + 1) ↔ (k = j.castSucc) :=
      ⟨fun h => Fin.ext (Nat.succ.inj h), fun h => by rw [h]; rfl⟩
    have hk_s : (j.succ = k) ↔ (k = j.succ) := eq_comm
    simp only [hk_last, hk_cs, hk_s, map_add, apply_ite (algebraMap (ZMod 2) R),
      map_zero, map_one, add_mul, ite_mul, mul_ite, one_mul, zero_mul, mul_one, mul_zero]
  simp only [Matrix.one_apply]
  simp_rw [hterm, Finset.sum_add_distrib]
  have hs1 : (∑ k : Fin (L + 1), if k = Fin.last L then algebraMap (ZMod 2) R (c j.succ) * x k else 0) =
      algebraMap (ZMod 2) R (c j.succ) * x (Fin.last L) := by
    rw [Finset.sum_eq_single (Fin.last L)] <;> simp (config := { contextual := true })
  have hs2 : (∑ k : Fin (L + 1), if k = j.castSucc then x k else 0) = x j.castSucc := by
    rw [Finset.sum_eq_single j.castSucc] <;> simp (config := { contextual := true })
  have hs3 : (∑ k : Fin (L + 1), if k = j.succ then θ * x k else 0) = θ * x j.succ := by
    rw [Finset.sum_eq_single j.succ] <;> simp (config := { contextual := true })
  rw [hs1, hs2, hs3]
  ring

private lemma companion_weighted_row_sum {R : Type*} [CommRing R] [Algebra (ZMod 2) R]
    (θ : R) (L : ℕ) (c : Fin (L + 1) → ZMod 2) (x : Fin (L + 1) → R) :
    (∑ i : Fin (L + 1), θ ^ i.1 * ((binaryPencilEval R θ (companionMatrixF2 L c) 1).mulVec x) i) =
      (Polynomial.aeval θ (companionPolyF2 L c)) * x (Fin.last L) := by
  rw [Fin.sum_univ_succ, companion_row_zero]
  simp_rw [companion_row_succ, Fin.val_zero, pow_zero, one_mul, Fin.val_succ]
  have hsplit :
      (∑ j : Fin L, θ ^ (j.1 + 1) *
        (x j.castSucc + θ * x j.succ + algebraMap (ZMod 2) R (c j.succ) * x (Fin.last L))) =
      (∑ j : Fin L, θ ^ (j.1 + 1) * x j.castSucc) +
      (∑ j : Fin L, θ ^ (j.1 + 2) * x j.succ) +
      (∑ j : Fin L, (algebraMap (ZMod 2) R (c j.succ) * θ ^ (j.1 + 1)) * x (Fin.last L)) := by
    simp_rw [mul_add, Finset.sum_add_distrib]
    congr 1
    · congr 1
      exact Finset.sum_congr rfl fun j _ => by ring
    · exact Finset.sum_congr rfl fun j _ => by ring
  rw [hsplit]
  have htele :
      (θ * x 0 + ∑ j : Fin L, θ ^ (j.1 + 1) * x j.castSucc) +
        (∑ j : Fin L, θ ^ (j.1 + 2) * x j.succ) =
      θ ^ (L + 1) * x (Fin.last L) := by
    have h1 : θ * x 0 + ∑ j : Fin L, θ ^ (j.1 + 2) * x j.succ =
        ∑ i : Fin (L + 1), θ ^ (i.1 + 1) * x i := by
      conv_rhs => rw [Fin.sum_univ_succ]
      rw [Fin.val_zero, zero_add, pow_one]
      rfl
    have h2 : ∑ i : Fin (L + 1), θ ^ (i.1 + 1) * x i =
        (∑ j : Fin L, θ ^ (j.1 + 1) * x j.castSucc) + θ ^ (L + 1) * x (Fin.last L) := by
      rw [Fin.sum_univ_castSucc, Fin.val_last]
      rfl
    calc
      (θ * x 0 + ∑ j : Fin L, θ ^ (j.1 + 1) * x j.castSucc) +
          (∑ j : Fin L, θ ^ (j.1 + 2) * x j.succ)
        = (θ * x 0 + ∑ j : Fin L, θ ^ (j.1 + 2) * x j.succ) +
            ∑ j : Fin L, θ ^ (j.1 + 1) * x j.castSucc := by ring
      _ = ((∑ j : Fin L, θ ^ (j.1 + 1) * x j.castSucc) + θ ^ (L + 1) * x (Fin.last L)) +
            ∑ j : Fin L, θ ^ (j.1 + 1) * x j.castSucc := by rw [h1, h2]
      _ = θ ^ (L + 1) * x (Fin.last L) +
            ((∑ j : Fin L, θ ^ (j.1 + 1) * x j.castSucc) +
              ∑ j : Fin L, θ ^ (j.1 + 1) * x j.castSucc) := by ring
      _ = θ ^ (L + 1) * x (Fin.last L) := by rw [char2_add_self_eq_zero, add_zero]
  have hpoly :
      (Polynomial.aeval θ (companionPolyF2 L c)) * x (Fin.last L) =
        θ ^ (L + 1) * x (Fin.last L) +
        algebraMap (ZMod 2) R (c 0) * x (Fin.last L) +
        ∑ j : Fin L, (algebraMap (ZMod 2) R (c j.succ) * θ ^ (j.1 + 1)) * x (Fin.last L) := by
    dsimp [companionPolyF2]
    rw [Fin.sum_univ_succ]
    simp only [Fin.val_zero, pow_zero, mul_one, Fin.val_succ, map_add, map_pow,
      map_sum, map_mul, Polynomial.aeval_X, Polynomial.aeval_C, add_mul, Finset.sum_mul]
    ring
  rw [hpoly]
  calc
    (θ * x 0 + algebraMap (ZMod 2) R (c 0) * x (Fin.last L)) +
        ((∑ j : Fin L, θ ^ (j.1 + 1) * x j.castSucc) +
          (∑ j : Fin L, θ ^ (j.1 + 2) * x j.succ) +
          (∑ j : Fin L, (algebraMap (ZMod 2) R (c j.succ) * θ ^ (j.1 + 1)) * x (Fin.last L)))
      = ((θ * x 0 + ∑ j : Fin L, θ ^ (j.1 + 1) * x j.castSucc) +
          (∑ j : Fin L, θ ^ (j.1 + 2) * x j.succ)) +
        algebraMap (ZMod 2) R (c 0) * x (Fin.last L) +
        ∑ j : Fin L, (algebraMap (ZMod 2) R (c j.succ) * θ ^ (j.1 + 1)) * x (Fin.last L) := by ring
    _ = θ ^ (L + 1) * x (Fin.last L) +
        algebraMap (ZMod 2) R (c 0) * x (Fin.last L) +
        ∑ j : Fin L, (algebraMap (ZMod 2) R (c j.succ) * θ ^ (j.1 + 1)) * x (Fin.last L) := by
          rw [htele]

/-- **Theorem 3.2(2) (Exact Equivalence of 1-Multiply Horner + Backward-Shift Companion Solve).**
Over any characteristic-2 algebra $R$ and $\theta \in R$, $(C + \theta I_{L+1}) x = y$ holds if and
only if $p(\theta) x_L = \mathrm{krylovHornerFold}(\theta, y)$ and
$x = \mathrm{krylovBackwardSolve}(\theta, c, y, x_L)$. When $p(\theta) \cdot p_{\mathrm{inv}} = 1$,
the unique solution is $\mathrm{krylovBackwardSolve}(\theta, c, y,
\mathrm{krylovHornerFold}(\theta, y) \cdot p_{\mathrm{inv}})$ (1 scalar product + $2 L$ shifts). -/
theorem companion_horner_one_mul_solve_iff
    {R : Type*} [CommRing R] [Algebra (ZMod 2) R]
    (θ : R) (L : ℕ) (c : Fin (L + 1) → ZMod 2) (y : Fin (L + 1) → R) :
    (∀ x : Fin (L + 1) → R,
      (binaryPencilEval R θ (companionMatrixF2 L c) 1).mulVec x = y ↔
        (Polynomial.aeval θ (companionPolyF2 L c)) * x (Fin.last L) = krylovHornerFold θ y ∧
        x = krylovBackwardSolve θ c y (x (Fin.last L))) ∧
    (∀ p_inv : R, (Polynomial.aeval θ (companionPolyF2 L c)) * p_inv = 1 →
      ∀ x : Fin (L + 1) → R,
        (binaryPencilEval R θ (companionMatrixF2 L c) 1).mulVec x = y ↔
          x = krylovBackwardSolve θ c y (krylovHornerFold θ y * p_inv)) := by
  have hpart1 : ∀ x : Fin (L + 1) → R,
      (binaryPencilEval R θ (companionMatrixF2 L c) 1).mulVec x = y ↔
        (Polynomial.aeval θ (companionPolyF2 L c)) * x (Fin.last L) = krylovHornerFold θ y ∧
        x = krylovBackwardSolve θ c y (x (Fin.last L)) := by
    intro x
    let M := binaryPencilEval R θ (companionMatrixF2 L c) 1
    constructor
    · intro hMx
      have hhorner : (Polynomial.aeval θ (companionPolyF2 L c)) * x (Fin.last L) =
          krylovHornerFold θ y := by
        rw [← companion_weighted_row_sum θ L c x, hMx, krylovHornerFold_eq_sum]
      refine ⟨hhorner, ?_⟩
      have hback : ∀ (k : ℕ) (i : Fin (L + 1)), L - i.1 = k →
          x i = krylovBackwardSolve θ c y (x (Fin.last L)) i := by
        intro k
        induction k with
        | zero =>
          intro i hi
          have hi_last : i = Fin.last L := Fin.ext (by rw [Fin.val_last]; have := i.2; omega)
          rw [hi_last, krylovBackwardSolve_last]
        | succ k ih =>
          intro i hi
          have hi_lt : i.1 < L := by omega
          let j : Fin L := ⟨i.1, hi_lt⟩
          have hi_cs : i = j.castSucc := Fin.ext rfl
          rw [hi_cs, krylovBackwardSolve_castSucc]
          have hih : x j.succ = krylovBackwardSolve θ c y (x (Fin.last L)) j.succ :=
            ih j.succ (by simp [j]; omega)
          rw [← hih]
          set S := θ * x j.succ + algebraMap (ZMod 2) R (c j.succ) * x (Fin.last L)
          calc
            x j.castSucc = (x j.castSucc + S) + S := by
              rw [add_assoc, char2_add_self_eq_zero, add_zero]
            _ = y j.succ + S := by
              have hrow : x j.castSucc + S = (M.mulVec x) j.succ := by
                dsimp [M, S]; rw [companion_row_succ]; ring
              rw [hrow, congrFun hMx j.succ]
            _ = θ * x j.succ + algebraMap (ZMod 2) R (c j.succ) * x (Fin.last L) + y j.succ := by
              dsimp [S]; ring
      ext i
      exact hback (L - i.1) i rfl
    · rintro ⟨hhorner, hx_eq⟩
      have hsucc_rows : ∀ j : Fin L, (M.mulVec x) j.succ = y j.succ := by
        intro j
        dsimp [M]
        rw [companion_row_succ]
        have hxj : x j.castSucc =
            θ * x j.succ + algebraMap (ZMod 2) R (c j.succ) * x (Fin.last L) + y j.succ := by
          conv_lhs => rw [hx_eq]
          rw [krylovBackwardSolve_castSucc]
          conv_rhs => rw [hx_eq]
          simp [krylovBackwardSolve_last]
        rw [hxj]
        set S := θ * x j.succ + algebraMap (ZMod 2) R (c j.succ) * x (Fin.last L)
        calc
          (S + y j.succ) + θ * x j.succ + algebraMap (ZMod 2) R (c j.succ) * x (Fin.last L)
            = y j.succ + (S + S) := by dsimp [S]; ring
          _ = y j.succ := by rw [char2_add_self_eq_zero, add_zero]
      have hrow0_eq : (M.mulVec x) 0 = y 0 := by
        have hsum_Mx := companion_weighted_row_sum θ L c x
        change (∑ i : Fin (L + 1), θ ^ i.1 * (M.mulVec x) i) = _ at hsum_Mx
        rw [hhorner, krylovHornerFold_eq_sum] at hsum_Mx
        rw [Fin.sum_univ_succ, Fin.sum_univ_succ] at hsum_Mx
        simp only [Fin.val_zero, pow_zero, one_mul, Fin.val_succ] at hsum_Mx
        have htail_eq :
            (∑ j : Fin L, θ ^ (j.1 + 1) * (M.mulVec x) j.succ) =
              ∑ j : Fin L, θ ^ (j.1 + 1) * y j.succ :=
          Finset.sum_congr rfl fun j _ => by rw [hsucc_rows j]
        rw [htail_eq] at hsum_Mx
        exact add_right_cancel hsum_Mx
      ext i
      exact Fin.cases hrow0_eq hsucc_rows i
  refine ⟨hpart1, ?_⟩
  intro p_inv hinv x
  rw [hpart1 x]
  constructor
  · rintro ⟨hhorner, hx_eq⟩
    have hx_top : x (Fin.last L) = krylovHornerFold θ y * p_inv := by
      calc
        x (Fin.last L) = x (Fin.last L) * ((Polynomial.aeval θ (companionPolyF2 L c)) * p_inv) := by
          rw [hinv, mul_one]
        _ = ((Polynomial.aeval θ (companionPolyF2 L c)) * x (Fin.last L)) * p_inv := by ring
        _ = krylovHornerFold θ y * p_inv := by rw [hhorner]
    rwa [hx_top] at hx_eq
  · intro hx_sol
    have hx_top : x (Fin.last L) = krylovHornerFold θ y * p_inv := by
      rw [hx_sol, krylovBackwardSolve_last]
    refine ⟨?_, ?_⟩
    · rw [hx_top]
      calc
        (Polynomial.aeval θ (companionPolyF2 L c)) * (krylovHornerFold θ y * p_inv)
          = krylovHornerFold θ y * ((Polynomial.aeval θ (companionPolyF2 L c)) * p_inv) := by ring
        _ = krylovHornerFold θ y := by rw [hinv, mul_one]
    · rwa [hx_top]

/-! ### 4. Cyclic Krylov Orbit Minimal Companion Block Theorem -/

private lemma aeval_matrix_mulVec_sum {m : ℕ} (T : Matrix (Fin m) (Fin m) (ZMod 2))
    (v : Fin m → ZMod 2) (P : Polynomial (ZMod 2)) (N : ℕ) (hdeg : P.natDegree < N) :
    (Polynomial.aeval T P).mulVec v =
      ∑ j : Fin N, P.coeff j.1 • (T ^ j.1).mulVec v := by
  have hP : P = ∑ j ∈ Finset.range N, Polynomial.C (P.coeff j) * Polynomial.X ^ j := by
    ext k
    simp only [Polynomial.finsetSum_coeff, Polynomial.coeff_C_mul, Polynomial.coeff_X_pow,
      mul_ite, mul_one, mul_zero]
    by_cases hk : k < N
    · rw [Finset.sum_eq_single k]
      · simp
      · intro b _ hbk; simp [hbk.symm]
      · intro hnot; exact (hnot (Finset.mem_range.mpr hk)).elim
    · have hsum0 : ∑ x ∈ Finset.range N, (if k = x then P.coeff x else 0) = 0 :=
        Finset.sum_eq_zero fun b hb => by
          rw [Finset.mem_range] at hb
          have hkb : k ≠ b := by omega
          simp [hkb]
      rw [hsum0]
      exact Polynomial.coeff_eq_zero_of_natDegree_lt (lt_of_lt_of_le hdeg (by omega))
  conv_lhs => rw [hP]
  simp only [map_sum, map_mul, map_pow, Polynomial.aeval_X]
  have halg : ∀ a : ZMod 2, Polynomial.aeval T (Polynomial.C a) = a • (1 : Matrix (Fin m) (Fin m) (ZMod 2)) := by
    intro a; simp [Algebra.algebraMap_eq_smul_one]
  simp_rw [halg, smul_mul_assoc, one_mul]
  have hsum_mv : ∀ (s : Finset ℕ) (f : ℕ → Matrix (Fin m) (Fin m) (ZMod 2)),
      (∑ j ∈ s, f j).mulVec v = ∑ j ∈ s, (f j).mulVec v := by
    intro s f
    induction s using Finset.cons_induction with
    | empty => simp
    | cons a s _ ih => rw [Finset.sum_cons, Finset.sum_cons, Matrix.add_mulVec, ih]
  rw [hsum_mv, ← Fin.sum_univ_eq_sum_range]
  refine Finset.sum_congr rfl fun j _ => ?_
  simp [Matrix.smul_mulVec]

/-- **Cyclic Krylov Orbit Minimal Companion Theorem over $\mathbb{F}_2$.**
For any $T \in \mathbb{F}_2^{m \times m}$ and nonzero seed vector $v \in \mathbb{F}_2^m \setminus \{0\}$,
there exist $L \in \mathbb{N}$ and unique binary coefficients $c : \mathrm{Fin}(L + 1) \to \mathbb{F}_2$
such that $L + 1 \le \deg \mathrm{minpoly}_{\mathbb{F}_2}(T) \le m$, the Krylov vectors
$(v, T v, \dots, T^L v)$ are $\mathbb{F}_2$-linearly independent, $T^{L+1} v = \sum_{j=0}^L c_j T^j v$,
$T$ acts on the Krylov basis identically as `companionMatrixF2 L c`, and
`companionPolyF2 L c` divides both $\mathrm{minpoly}_{\mathbb{F}_2}(T)$ and $T.\mathrm{charpoly}$. -/
theorem cyclic_krylov_orbit_minimal_companion
    {m : ℕ} (T : Matrix (Fin m) (Fin m) (ZMod 2))
    (v : Fin m → ZMod 2) (hv : v ≠ 0) :
    ∃ (L : ℕ) (c : Fin (L + 1) → ZMod 2),
      L + 1 ≤ (minpoly (ZMod 2) T).natDegree ∧
      (minpoly (ZMod 2) T).natDegree ≤ m ∧
      LinearIndependent (ZMod 2) (fun j : Fin (L + 1) => (T ^ j.1).mulVec v) ∧
      (T ^ (L + 1)).mulVec v = ∑ j : Fin (L + 1), c j • (T ^ j.1).mulVec v ∧
      (∀ c' : Fin (L + 1) → ZMod 2,
        (T ^ (L + 1)).mulVec v = ∑ j : Fin (L + 1), c' j • (T ^ j.1).mulVec v → c' = c) ∧
      (∀ j : Fin (L + 1),
        T.mulVec ((T ^ j.1).mulVec v) =
          ∑ i : Fin (L + 1), companionMatrixF2 L c i j • (T ^ i.1).mulVec v) ∧
      companionPolyF2 L c ∣ minpoly (ZMod 2) T ∧
      companionPolyF2 L c ∣ T.charpoly := by
  classical
  let AnnPred : ℕ → Prop := fun d =>
    ∃ P : Polynomial (ZMod 2), P.Monic ∧ P.natDegree = d ∧ (Polynomial.aeval T P).mulVec v = 0
  have hchar_mon : T.charpoly.Monic := Matrix.charpoly_monic T
  have hchar_deg : T.charpoly.natDegree = m := (Matrix.charpoly_natDegree_eq_dim T).trans (Fintype.card_fin m)
  have hchar_ann : (Polynomial.aeval T T.charpoly).mulVec v = 0 := by
    rw [Matrix.aeval_self_charpoly T, Matrix.zero_mulVec]
  have hex_ann : ∃ d, AnnPred d := ⟨m, T.charpoly, hchar_mon, hchar_deg, hchar_ann⟩
  let d := Nat.find hex_ann
  obtain ⟨P, hP_mon, hP_deg, hP_ann⟩ := Nat.find_spec hex_ann
  have hd_pos : 1 ≤ d := by
    by_contra h0
    have hd0 : d = 0 := by omega
    have hP0 : P.natDegree = 0 := hP_deg.trans hd0
    have hP1 : P = 1 := Polynomial.eq_one_of_monic_natDegree_zero hP_mon hP0
    rw [hP1, map_one, Matrix.one_mulVec] at hP_ann
    exact hv hP_ann
  have hann_lt_zero : ∀ Q : Polynomial (ZMod 2),
      Q.natDegree < d → (Polynomial.aeval T Q).mulVec v = 0 → Q = 0 := by
    intro Q hQ_lt hQ_ann
    by_contra hQ_ne
    have hlc : Q.leadingCoeff = 1 := by
      have hne0 : Q.leadingCoeff ≠ 0 := Polynomial.leadingCoeff_ne_zero.mpr hQ_ne
      have hf2 : ∀ a : ZMod 2, a ≠ 0 → a = 1 := by
        intro a ha
        fin_cases a
        · exact (ha rfl).elim
        · rfl
      exact hf2 Q.leadingCoeff hne0
    have hQ_mon : Q.Monic := hlc
    exact Nat.find_min hex_ann hQ_lt ⟨Q, hQ_mon, rfl, hQ_ann⟩
  let L := d - 1
  have hd_eq : d = L + 1 := by omega
  let c : Fin (L + 1) → ZMod 2 := fun j => P.coeff j.1
  have hP_eq_comp : P = companionPolyF2 L c := by
    ext k
    simp only [companionPolyF2, Polynomial.coeff_add, Polynomial.coeff_X_pow,
      Polynomial.finsetSum_coeff, Polynomial.coeff_C_mul, mul_ite, mul_one, mul_zero]
    by_cases hk_lt : k < L + 1
    · have hkne : ¬ (k = L + 1) := by omega
      simp only [hkne, ↓reduceIte, zero_add]
      let jk : Fin (L + 1) := ⟨k, hk_lt⟩
      rw [Finset.sum_eq_single jk]
      · simp [jk, c]
      · intro b _ hbk
        have : ¬ (k = b.1) := fun h => hbk (Fin.ext h.symm)
        simp [this]
      · intro hnot; exact (hnot (Finset.mem_univ jk)).elim
    · have hsum0 : ∑ x : Fin (L + 1), (if k = x.1 then c x else 0) = 0 :=
        Finset.sum_eq_zero fun b _ => by
          have hkb : ¬ (k = b.1) := by omega
          simp [hkb]
      rw [hsum0, add_zero]
      by_cases hk_eq : k = L + 1
      · simp only [hk_eq, ↓reduceIte]
        rw [← hd_eq]
        dsimp [d]
        rw [← hP_deg]
        exact hP_mon.leadingCoeff
      · simp only [hk_eq, ↓reduceIte]
        exact Polynomial.coeff_eq_zero_of_natDegree_lt (by omega)
  let w : Fin (L + 1) → (Fin m → ZMod 2) := fun j => (T ^ j.1).mulVec v
  have hw_li : LinearIndependent (ZMod 2) w := by
    rw [Fintype.linearIndependent_iff]
    intro g hg
    let Q : Polynomial (ZMod 2) := ∑ j : Fin (L + 1), Polynomial.C (g j) * Polynomial.X ^ j.1
    have hQ_le : Q.natDegree ≤ L := by
      refine (Polynomial.natDegree_sum_le _ _).trans ?_
      rw [Finset.fold_max_le]
      refine ⟨Nat.zero_le L, fun j _ => ?_⟩
      exact (Polynomial.natDegree_C_mul_X_pow_le _ _).trans (Nat.lt_succ_iff.mp j.2)
    have hQ_lt : Q.natDegree < d := by omega
    have hQ_coeff : ∀ j : Fin (L + 1), Q.coeff j.1 = g j := by
      intro j
      simp only [Q, Polynomial.finsetSum_coeff, Polynomial.coeff_C_mul, Polynomial.coeff_X_pow,
        mul_ite, mul_one, mul_zero]
      rw [Finset.sum_eq_single j]
      · simp
      · intro b _ hbj; have : ¬ (j.1 = b.1) := fun h => hbj (Fin.ext h.symm); simp [this]
      · simp
    have hQ_ann : (Polynomial.aeval T Q).mulVec v = 0 := by
      rw [aeval_matrix_mulVec_sum T v Q (L + 1) (by omega)]
      simpa [hQ_coeff, w] using hg
    have hQ0 : Q = 0 := hann_lt_zero Q hQ_lt hQ_ann
    intro j
    rw [← hQ_coeff j, hQ0, Polynomial.coeff_zero]
  have hrec : (T ^ (L + 1)).mulVec v = ∑ j : Fin (L + 1), c j • w j := by
    have hann2 := hP_ann
    rw [hP_eq_comp] at hann2
    dsimp [companionPolyF2] at hann2
    rw [map_add, map_pow, Polynomial.aeval_X, Matrix.add_mulVec] at hann2
    let low := ∑ j : Fin (L + 1), Polynomial.C (c j) * Polynomial.X ^ j.1
    have hlow_lt : low.natDegree < L + 1 := by
      refine Nat.lt_succ_of_le ((Polynomial.natDegree_sum_le _ _).trans ?_)
      rw [Finset.fold_max_le]
      exact ⟨Nat.zero_le L, fun j _ =>
        (Polynomial.natDegree_C_mul_X_pow_le _ _).trans (Nat.lt_succ_iff.mp j.2)⟩
    have hlow_coeff : ∀ j : Fin (L + 1), low.coeff j.1 = c j := by
      intro j
      simp only [low, Polynomial.finsetSum_coeff, Polynomial.coeff_C_mul, Polynomial.coeff_X_pow,
        mul_ite, mul_one, mul_zero]
      rw [Finset.sum_eq_single j]
      · simp
      · intro b _ hbj; have : ¬ (j.1 = b.1) := fun h => hbj (Fin.ext h.symm); simp [this]
      · simp
    change (T ^ (L + 1)).mulVec v + (Polynomial.aeval T low).mulVec v = 0 at hann2
    rw [aeval_matrix_mulVec_sum T v low (L + 1) hlow_lt] at hann2
    simp_rw [hlow_coeff] at hann2
    let S := ∑ j : Fin (L + 1), c j • (T ^ j.1).mulVec v
    ext r
    have hr := congrFun hann2 r
    simp only [Pi.add_apply, Pi.zero_apply] at hr
    calc
      ((T ^ (L + 1)).mulVec v) r = (((T ^ (L + 1)).mulVec v) r + S r) + S r := by
        rw [add_assoc, zmod2_add_self, add_zero]
      _ = S r := by rw [hr, zero_add]
  have huniq : ∀ c' : Fin (L + 1) → ZMod 2,
      (T ^ (L + 1)).mulVec v = ∑ j : Fin (L + 1), c' j • w j → c' = c := by
    intro c' hc'
    have hdiff : ∑ j : Fin (L + 1), (c' j - c j) • w j = 0 := by
      simp_rw [sub_smul, Finset.sum_sub_distrib, ← hc', ← hrec, sub_self]
    have hli := Fintype.linearIndependent_iff.mp hw_li (fun j => c' j - c j) hdiff
    ext j
    exact sub_eq_zero.mp (hli j)
  have hcomp_act : ∀ j : Fin (L + 1),
      T.mulVec (w j) = ∑ i : Fin (L + 1), companionMatrixF2 L c i j • w i := by
    intro j
    have hTw : T.mulVec (w j) = (T ^ (j.1 + 1)).mulVec v := by
      dsimp [w]
      rw [Matrix.mulVec_mulVec, ← pow_succ']
    rw [hTw]
    by_cases hjL : j.1 = L
    · rw [hjL, hrec]
      refine Finset.sum_congr rfl fun i _ => ?_
      have hnot : ¬ (L + 1 = i.1) := by have := i.2; omega
      simp [companionMatrixF2, hjL, hnot]
    · have hj_lt : j.1 + 1 < L + 1 := by have := j.2; omega
      let i_next : Fin (L + 1) := ⟨j.1 + 1, hj_lt⟩
      rw [Finset.sum_eq_single i_next]
      · simp [companionMatrixF2, hjL, i_next, w]
      · intro i _ hij
        have hnot : ¬ (j.1 + 1 = i.1) := fun h => hij (Fin.ext h.symm)
        simp [companionMatrixF2, hjL, hnot]
      · simp
  -- Over the field `ZMod 2`, `Q = P * (Q / P) + (Q % P)` via EuclideanDomain!
  have hdvd_of_ann : ∀ Q : Polynomial (ZMod 2),
      (Polynomial.aeval T Q) = 0 → companionPolyF2 L c ∣ Q := by
    intro Q hQ0
    rw [← hP_eq_comp]
    have hdiv_eq : P * (Q / P) + (Q % P) = Q := EuclideanDomain.div_add_mod Q P
    have hR_ann : (Polynomial.aeval T (Q % P)).mulVec v = 0 := by
      have h1 := congrArg (fun M : Matrix (Fin m) (Fin m) (ZMod 2) => M.mulVec v)
        (congrArg (Polynomial.aeval T) hdiv_eq)
      rw [map_add, map_mul, hQ0, Matrix.zero_mulVec, Matrix.add_mulVec] at h1
      have hPQ0 : (Polynomial.aeval T P * Polynomial.aeval T (Q / P)).mulVec v = 0 := by
        rw [← Polynomial.aeval_mul, mul_comm P _, Polynomial.aeval_mul,
            ← Matrix.mulVec_mulVec, hP_ann, Matrix.mulVec_zero]
      rw [hPQ0, zero_add] at h1
      exact h1
    have hR0 : Q % P = 0 := by
      by_contra hR_ne
      have hdeg_lt : (Q % P).degree < P.degree :=
        Polynomial.degree_mod_lt Q hP_mon.ne_zero
      have hnat_lt : (Q % P).natDegree < d := by
        rw [Polynomial.degree_eq_natDegree hR_ne, Polynomial.degree_eq_natDegree hP_mon.ne_zero,
            hP_deg] at hdeg_lt
        exact WithBot.coe_lt_coe.mp hdeg_lt
      exact hR_ne (hann_lt_zero (Q % P) hnat_lt hR_ann)
    rw [hR0, add_zero] at hdiv_eq
    exact ⟨Q / P, hdiv_eq.symm⟩
  have hdvd_min : companionPolyF2 L c ∣ minpoly (ZMod 2) T :=
    hdvd_of_ann (minpoly (ZMod 2) T) (minpoly.aeval (ZMod 2) T)
  have hdvd_char : companionPolyF2 L c ∣ T.charpoly :=
    hdvd_of_ann T.charpoly (Matrix.aeval_self_charpoly T)
  have hmin_dvd_char : minpoly (ZMod 2) T ∣ T.charpoly := Matrix.minpoly_dvd_charpoly T
  have hmin_ne : minpoly (ZMod 2) T ≠ 0 := by
    intro hz
    rw [hz] at hmin_dvd_char
    exact hchar_mon.ne_zero (zero_dvd_iff.mp hmin_dvd_char)
  have hL_le_min : L + 1 ≤ (minpoly (ZMod 2) T).natDegree := by
    have h1 := Polynomial.natDegree_le_of_dvd hdvd_min hmin_ne
    rwa [(companionPolyF2_monic_and_deg L c).2] at h1
  have hmin_le_m : (minpoly (ZMod 2) T).natDegree ≤ m := by
    have h1 := Polynomial.natDegree_le_of_dvd hmin_dvd_char hchar_mon.ne_zero
    rwa [hchar_deg] at h1
  exact ⟨L, c, hL_le_min, hmin_le_m, hw_li, hrec, huniq, hcomp_act, hdvd_min, hdvd_char⟩

/-! ### 5. Multi-Chain Upper Companion Decomposition Bounds & Determinant Factorization -/

private lemma upperCompanionChainMatrix_det_eval
    {R : Type*} [CommRing R] [Algebra (ZMod 2) R]
    {c : ℕ} (d : Fin c → ℕ)
    (coeff : ∀ i : Fin c, Fin (d i + 1) → ZMod 2)
    (earlier : ∀ (i₁ _i₂ : Fin c), Fin (d i₁ + 1) → ZMod 2) (θ : R) :
    ((upperCompanionChainMatrix d coeff earlier).map (algebraMap (ZMod 2) R) +
      θ • (1 : Matrix (Σ i : Fin c, Fin (d i + 1)) (Σ i : Fin c, Fin (d i + 1)) R)).det =
      ∏ i : Fin c, Polynomial.aeval θ (companionPolyF2 (d i) (coeff i)) := by
  let U := upperCompanionChainMatrix d coeff earlier
  let M : Matrix (Σ i : Fin c, Fin (d i + 1)) (Σ i : Fin c, Fin (d i + 1)) R :=
    U.map (algebraMap (ZMod 2) R) + θ • 1
  have hbt : M.BlockTriangular Sigma.fst := by
    intro a b hab
    rcases a with ⟨i₁, j₁⟩
    rcases b with ⟨i₂, j₂⟩
    dsimp at hab
    have hne : i₁ ≠ i₂ := ne_of_gt hab
    have hnot_lt : ¬ (i₁ < i₂) := not_lt_of_gt hab
    have hne_pair : (⟨i₁, j₁⟩ : Σ i : Fin c, Fin (d i + 1)) ≠ ⟨i₂, j₂⟩ :=
      fun h => hne (congrArg Sigma.fst h)
    simp [M, U, upperCompanionChainMatrix, hne, hnot_lt, hne_pair]
  change M.det = _
  rw [Matrix.BlockTriangular.det_fintype hbt]
  refine Finset.prod_congr rfl fun k _ => ?_
  let ek : Fin (d k + 1) ≃ {x : Σ i : Fin c, Fin (d i + 1) // x.1 = k} :=
    { toFun := fun j => ⟨⟨k, j⟩, rfl⟩
      invFun := fun x => x.2 ▸ x.1.2
      left_inv := fun _ => rfl
      right_inv := fun ⟨⟨_, _⟩, h⟩ => by subst h; rfl }
  have hblk : Matrix.reindex ek.symm ek.symm (M.toSquareBlock Sigma.fst k) =
      binaryPencilEval R θ (companionMatrixF2 (d k) (coeff k)) 1 := by
    ext j₁ j₂
    simp [Matrix.reindex_apply, Matrix.toSquareBlock_def, ek, M, U,
      upperCompanionChainMatrix, binaryPencilEval, Matrix.one_apply]
  rw [← Matrix.det_reindex_self ek.symm (M.toSquareBlock Sigma.fst k), hblk,
      (companion_pencil_det_eq_aeval θ (d k) (coeff k)).2.2.2]

/-- **Multi-Chain Krylov Companion Decomposition Bounds & Block-Triangular Determinant Theorem.**
For a $c$-chain upper block-triangular companion matrix
$U = \mathrm{upperCompanionChainMatrix}(d, \mathrm{coeff}, \mathrm{earlier})$ of total core size
$m_c = \sum_{i=0}^{c-1} (d_i + 1)$:
1. $c \le m_c$, total core Horner + backward shift count satisfies
   $2 \sum_{i=0}^{c-1} d_i + 2 c = 2 m_c$ (i.e. $2(m_c - c)$ shifts), and every chain polynomial
   $p_i = \mathrm{companionPolyF2}(d_i, \mathrm{coeff}_i)$ has $1 \le \deg p_i \le m_c$;
2. Over any characteristic-2 algebra $R$ and $\theta \in R$,
   $\det(U + \theta I) = \prod_{i=0}^{c-1} p_i(\theta)$ (independent of `earlier` off-diagonal
   couplings!), and any $\mathrm{GL}_{m_c}(\mathbb{F}_2)$-conjugate binary core $T$ shares the
   identical determinant factorization $\det(T + \theta I_{m_c}) = \prod_{i=0}^{c-1} p_i(\theta)$. -/
theorem upper_companion_chain_decomposition_bounds_and_det
    {R : Type*} [CommRing R] [Algebra (ZMod 2) R] (θ : R)
    {c : ℕ} (d : Fin c → ℕ)
    (coeff : ∀ i : Fin c, Fin (d i + 1) → ZMod 2)
    (earlier : ∀ (i₁ _i₂ : Fin c), Fin (d i₁ + 1) → ZMod 2) :
    let m_c : ℕ := ∑ i : Fin c, (d i + 1)
    c ≤ m_c ∧
    2 * (∑ i : Fin c, d i) + 2 * c = 2 * m_c ∧
    (∀ i : Fin c, 1 ≤ (companionPolyF2 (d i) (coeff i)).natDegree ∧
      (companionPolyF2 (d i) (coeff i)).natDegree ≤ m_c) ∧
    ((upperCompanionChainMatrix d coeff earlier).map (algebraMap (ZMod 2) R) +
      θ • (1 : Matrix (Σ i : Fin c, Fin (d i + 1)) (Σ i : Fin c, Fin (d i + 1)) R)).det =
        ∏ i : Fin c, Polynomial.aeval θ (companionPolyF2 (d i) (coeff i)) ∧
    (∀ (m : ℕ) (e : (Σ i : Fin c, Fin (d i + 1)) ≃ Fin m)
       (T W W_inv : Matrix (Fin m) (Fin m) (ZMod 2)),
      W_inv * W = 1 →
      W_inv * T * W = Matrix.reindex e e (upperCompanionChainMatrix d coeff earlier) →
      (binaryPencilEval R θ T 1).det =
        ∏ i : Fin c, Polynomial.aeval θ (companionPolyF2 (d i) (coeff i))) := by
  dsimp only
  let m_c : ℕ := ∑ i : Fin c, (d i + 1)
  have hc_le : c ≤ m_c := by
    calc
      c = ∑ _i : Fin c, 1 := by simp
      _ ≤ ∑ i : Fin c, (d i + 1) := Finset.sum_le_sum fun i _ => by omega
  have hshifts : 2 * (∑ i : Fin c, d i) + 2 * c = 2 * m_c := by
    have hsum : (∑ i : Fin c, d i) + c = m_c := by
      dsimp [m_c]
      rw [Finset.sum_add_distrib]
      simp
    omega
  have hdegs : ∀ i : Fin c, 1 ≤ (companionPolyF2 (d i) (coeff i)).natDegree ∧
      (companionPolyF2 (d i) (coeff i)).natDegree ≤ m_c := by
    intro i
    rw [(companionPolyF2_monic_and_deg (d i) (coeff i)).2]
    exact ⟨by omega, Finset.single_le_sum (fun k _ => Nat.zero_le (d k + 1)) (Finset.mem_univ i)⟩
  refine ⟨hc_le, hshifts, hdegs,
    upperCompanionChainMatrix_det_eval d coeff earlier θ, ?_⟩
  intro m e T W W_inv hWinv hconj
  let WL := W.map (algebraMap (ZMod 2) R)
  let WinvL := W_inv.map (algebraMap (ZMod 2) R)
  have hWinvL : WinvL * WL = 1 := by
    dsimp [WinvL, WL]
    rw [← map_mul_f2, hWinv]
    ext i j; simp [Matrix.one_apply]
  have hdet_prod1 : WinvL.det * WL.det = 1 := by
    rw [← Matrix.det_mul, hWinvL, Matrix.det_one]
  have hconj_eval :
      WinvL * (binaryPencilEval R θ T 1) * WL =
        Matrix.reindex e e
          ((upperCompanionChainMatrix d coeff earlier).map (algebraMap (ZMod 2) R) + θ • 1) := by
    dsimp [binaryPencilEval]
    rw [Matrix.mul_add, Matrix.add_mul, Matrix.mul_smul, Matrix.smul_mul]
    have hmap_one : ((1 : Matrix (Fin m) (Fin m) (ZMod 2))).map (algebraMap (ZMod 2) R) = 1 := by
      ext i j; simp [Matrix.one_apply]
    rw [hmap_one]
    have h1 : WinvL * (1 : Matrix (Fin m) (Fin m) R) * WL = 1 := by
      rw [Matrix.mul_one, hWinvL]
    have hT : WinvL * T.map (algebraMap (ZMod 2) R) * WL =
        (W_inv * T * W).map (algebraMap (ZMod 2) R) := by
      dsimp [WinvL, WL]; simp only [map_mul_f2]
    rw [h1, hT, hconj]
    ext i j
    simp [Matrix.reindex_apply, Matrix.one_apply, e.symm.injective.eq_iff]
  have hdet_conj := congrArg Matrix.det hconj_eval
  rw [Matrix.det_mul, Matrix.det_mul, mul_right_comm WinvL.det _ WL.det,
      hdet_prod1, one_mul, Matrix.det_reindex_self e] at hdet_conj
  rw [hdet_conj]
  exact upperCompanionChainMatrix_det_eval d coeff earlier θ

/-! ### 6. Reverse-Chain `earlier`-Column Back-Substitution Equivalence -/

/-- **Reverse-Chain Multi-Block 1-Multiply Companion Back-Substitution Equivalence.**
When every chain polynomial $p_i(\theta)$ has an inverse $p_{\mathrm{inv}, i} \in R$
($p_i(\theta) p_{\mathrm{inv}, i} = 1$), the coupled multi-chain system
$(\mathrm{upperCompanionChainMatrix}(d, \mathrm{coeff}, \mathrm{earlier}) + \theta I) x = y$
has a **unique** global solution $x$ over $R$, characterized by the exact reverse-chain 1-multiply
schedule of `codec/v3/wh3_pencil_solver.cpp:4170-4212`: for every chain $i_1$, adding the solved
final-column contributions `earlier i₁ i₂ j₁ * x ⟨i₂, last⟩` ($i_1 < i_2$) to $y_{i_1}$ and
executing one Horner-fold + 1 scalar product by $p_{\mathrm{inv}, i_1}$ + one backward shift pass. -/
theorem multi_chain_reverse_backsubstitution_equivalence
    {R : Type*} [CommRing R] [Algebra (ZMod 2) R]
    {c : ℕ} (θ : R) (d : Fin c → ℕ)
    (coeff : ∀ i : Fin c, Fin (d i + 1) → ZMod 2)
    (earlier : ∀ (i₁ _i₂ : Fin c), Fin (d i₁ + 1) → ZMod 2)
    (p_inv : Fin c → R)
    (hinv : ∀ i : Fin c,
      (Polynomial.aeval θ (companionPolyF2 (d i) (coeff i))) * p_inv i = 1)
    (y : (Σ i : Fin c, Fin (d i + 1)) → R) :
    let U := upperCompanionChainMatrix d coeff earlier
    let M : Matrix (Σ i : Fin c, Fin (d i + 1)) (Σ i : Fin c, Fin (d i + 1)) R :=
      U.map (algebraMap (ZMod 2) R) + θ • 1
    let yAdj (x : (Σ i : Fin c, Fin (d i + 1)) → R) (i₁ : Fin c) : Fin (d i₁ + 1) → R :=
      fun j₁ =>
        y ⟨i₁, j₁⟩ +
          ∑ i₂ ∈ Finset.univ.filter (fun i₂ : Fin c => i₁ < i₂),
            algebraMap (ZMod 2) R (earlier i₁ i₂ j₁) * x ⟨i₂, Fin.last (d i₂)⟩
    (∀ x : (Σ i : Fin c, Fin (d i + 1)) → R,
      M.mulVec x = y ↔
        ∀ i₁ : Fin c,
          (fun j₁ => x ⟨i₁, j₁⟩) =
            krylovBackwardSolve θ (coeff i₁) (yAdj x i₁)
              (krylovHornerFold θ (yAdj x i₁) * p_inv i₁)) ∧
    (∃! x : (Σ i : Fin c, Fin (d i + 1)) → R, M.mulVec x = y) := by
  dsimp only
  let U := upperCompanionChainMatrix d coeff earlier
  let M : Matrix (Σ i : Fin c, Fin (d i + 1)) (Σ i : Fin c, Fin (d i + 1)) R :=
    U.map (algebraMap (ZMod 2) R) +
      θ • (1 : Matrix (Σ i : Fin c, Fin (d i + 1)) (Σ i : Fin c, Fin (d i + 1)) R)
  let yAdj (x : (Σ i : Fin c, Fin (d i + 1)) → R) (i₁ : Fin c) : Fin (d i₁ + 1) → R :=
    fun j₁ =>
      y ⟨i₁, j₁⟩ +
        ∑ i₂ ∈ Finset.univ.filter (fun i₂ : Fin c => i₁ < i₂),
          algebraMap (ZMod 2) R (earlier i₁ i₂ j₁) * x ⟨i₂, Fin.last (d i₂)⟩
  have hblock_row : ∀ (x : (Σ i : Fin c, Fin (d i + 1)) → R) (i₁ : Fin c) (j₁ : Fin (d i₁ + 1)),
      (M.mulVec x) ⟨i₁, j₁⟩ =
        ((binaryPencilEval R θ (companionMatrixF2 (d i₁) (coeff i₁)) 1).mulVec
          (fun j₂ => x ⟨i₁, j₂⟩)) j₁ +
        ∑ i₂ ∈ Finset.univ.filter (fun i₂ : Fin c => i₁ < i₂),
          algebraMap (ZMod 2) R (earlier i₁ i₂ j₁) * x ⟨i₂, Fin.last (d i₂)⟩ := by
    intro x i₁ j₁
    dsimp [M, Matrix.mulVec, dotProduct]
    rw [Fintype.sum_sigma]
    rw [← Finset.add_sum_erase Finset.univ _ (Finset.mem_univ i₁)]
    have hdiag :
        (∑ j₂ : Fin (d i₁ + 1),
          (algebraMap (ZMod 2) R (U ⟨i₁, j₁⟩ ⟨i₁, j₂⟩) +
            θ * (1 : Matrix (Σ i : Fin c, Fin (d i + 1)) (Σ i : Fin c, Fin (d i + 1)) R) ⟨i₁, j₁⟩ ⟨i₁, j₂⟩) * x ⟨i₁, j₂⟩) =
        ((binaryPencilEval R θ (companionMatrixF2 (d i₁) (coeff i₁)) 1).mulVec
          (fun j₂ => x ⟨i₁, j₂⟩)) j₁ := by
      dsimp [binaryPencilEval, Matrix.mulVec, dotProduct, U, upperCompanionChainMatrix]
      refine Finset.sum_congr rfl fun j₂ _ => ?_
      simp [Matrix.one_apply]
    change (∑ j₂ : Fin (d i₁ + 1), (algebraMap (ZMod 2) R (U ⟨i₁, j₁⟩ ⟨i₁, j₂⟩) + θ * (1 : Matrix (Σ i : Fin c, Fin (d i + 1)) (Σ i : Fin c, Fin (d i + 1)) R) ⟨i₁, j₁⟩ ⟨i₁, j₂⟩) * x ⟨i₁, j₂⟩) + (∑ i₂ ∈ Finset.univ.erase i₁, ∑ j₂ : Fin (d i₂ + 1), (algebraMap (ZMod 2) R (U ⟨i₁, j₁⟩ ⟨i₂, j₂⟩) + θ * (1 : Matrix (Σ i : Fin c, Fin (d i + 1)) (Σ i : Fin c, Fin (d i + 1)) R) ⟨i₁, j₁⟩ ⟨i₂, j₂⟩) * x ⟨i₂, j₂⟩) = _
    rw [hdiag]
    congr 1
    have hoff :
        (∑ i₂ ∈ Finset.univ.erase i₁,
          ∑ j₂ : Fin (d i₂ + 1),
            (algebraMap (ZMod 2) R (U ⟨i₁, j₁⟩ ⟨i₂, j₂⟩) +
              θ * (1 : Matrix (Σ i : Fin c, Fin (d i + 1)) (Σ i : Fin c, Fin (d i + 1)) R) ⟨i₁, j₁⟩ ⟨i₂, j₂⟩) * x ⟨i₂, j₂⟩) =
        ∑ i₂ ∈ Finset.univ.erase i₁,
          if i₁ < i₂ then
            algebraMap (ZMod 2) R (earlier i₁ i₂ j₁) * x ⟨i₂, Fin.last (d i₂)⟩
          else 0 := by
      refine Finset.sum_congr rfl fun i₂ hi₂ => ?_
      have hne : i₁ ≠ i₂ := (Finset.ne_of_mem_erase hi₂).symm
      by_cases hlt : i₁ < i₂
      · simp only [hlt, ↓reduceIte]
        rw [Finset.sum_eq_single (Fin.last (d i₂))]
        · have hne_sig : (⟨i₁, j₁⟩ : Σ i : Fin c, Fin (d i + 1)) ≠ ⟨i₂, Fin.last (d i₂)⟩ :=
            fun h => hne (congrArg Sigma.fst h)
          simp [U, upperCompanionChainMatrix, hne, hlt, Fin.val_last, hne_sig]
        · intro j₂ _ hj₂
          have hj_ne : j₂.1 ≠ d i₂ := fun hv => hj₂ (Fin.ext (hv.trans (Fin.val_last _).symm))
          have hne_sig : (⟨i₁, j₁⟩ : Σ i : Fin c, Fin (d i + 1)) ≠ ⟨i₂, j₂⟩ :=
            fun h => hne (congrArg Sigma.fst h)
          simp [U, upperCompanionChainMatrix, hne, hj_ne, hne_sig]
        · simp
      · simp only [hlt, ↓reduceIte]
        refine Finset.sum_eq_zero fun j₂ _ => ?_
        have hne_sig : (⟨i₁, j₁⟩ : Σ i : Fin c, Fin (d i + 1)) ≠ ⟨i₂, j₂⟩ :=
          fun h => hne (congrArg Sigma.fst h)
        simp [U, upperCompanionChainMatrix, hne, hlt, hne_sig]
    rw [hoff, ← Finset.sum_filter]
    refine Finset.sum_congr ?_ (fun _ _ => rfl)
    ext i₂
    simp only [Finset.mem_filter, Finset.mem_erase, Finset.mem_univ, true_and, and_true]
    exact ⟨fun ⟨_, hlt⟩ => hlt, fun hlt => ⟨ne_of_gt hlt, hlt⟩⟩
  have hiff : ∀ x : (Σ i : Fin c, Fin (d i + 1)) → R,
      M.mulVec x = y ↔
        ∀ i₁ : Fin c,
          (fun j₁ => x ⟨i₁, j₁⟩) =
            krylovBackwardSolve θ (coeff i₁) (yAdj x i₁)
              (krylovHornerFold θ (yAdj x i₁) * p_inv i₁) := by
    intro x
    have hsys : M.mulVec x = y ↔
        ∀ i₁ : Fin c,
          (binaryPencilEval R θ (companionMatrixF2 (d i₁) (coeff i₁)) 1).mulVec
            (fun j₂ => x ⟨i₁, j₂⟩) = yAdj x i₁ := by
      constructor
      · intro hMx i₁
        ext j₁
        have hr := congrFun hMx ⟨i₁, j₁⟩
        rw [hblock_row] at hr
        set Off := ∑ i₂ ∈ Finset.univ.filter (fun i₂ : Fin c => i₁ < i₂),
          algebraMap (ZMod 2) R (earlier i₁ i₂ j₁) * x ⟨i₂, Fin.last (d i₂)⟩
        calc
          ((binaryPencilEval R θ (companionMatrixF2 (d i₁) (coeff i₁)) 1).mulVec
              (fun j₂ => x ⟨i₁, j₂⟩)) j₁
            = (((binaryPencilEval R θ (companionMatrixF2 (d i₁) (coeff i₁)) 1).mulVec
                (fun j₂ => x ⟨i₁, j₂⟩)) j₁ + Off) + Off := by
                  rw [add_assoc, char2_add_self_eq_zero, add_zero]
          _ = y ⟨i₁, j₁⟩ + Off := by rw [hr]
      · intro hblk
        ext x; rcases x with ⟨i₁, j₁⟩
        rw [hblock_row]
        have hr := congrFun (hblk i₁) j₁
        rw [hr]
        dsimp [yAdj]
        set Off := ∑ i₂ ∈ Finset.univ.filter (fun i₂ : Fin c => i₁ < i₂),
          algebraMap (ZMod 2) R (earlier i₁ i₂ j₁) * x ⟨i₂, Fin.last (d i₂)⟩
        rw [add_assoc, char2_add_self_eq_zero, add_zero]
    rw [hsys]
    exact forall_congr' fun i₁ =>
      (companion_horner_one_mul_solve_iff θ (d i₁) (coeff i₁) (yAdj x i₁)).2
        (p_inv i₁) (hinv i₁) (fun j₁ => x ⟨i₁, j₁⟩)
  refine ⟨hiff, ?_⟩
  have huniq : ∀ x₁ x₂ : (Σ i : Fin c, Fin (d i + 1)) → R,
      M.mulVec x₁ = y → M.mulVec x₂ = y → x₁ = x₂ := by
    intro x₁ x₂ hx₁ hx₂
    rw [hiff] at hx₁ hx₂
    have hstep : ∀ (k : ℕ) (i₁ : Fin c), c - 1 - i₁.1 < k →
        ∀ j₁ : Fin (d i₁ + 1), x₁ ⟨i₁, j₁⟩ = x₂ ⟨i₁, j₁⟩ := by
      intro k
      induction k with
      | zero => intros _ hk; omega
      | succ k ih =>
        intro i₁ hk
        have hy_eq : yAdj x₁ i₁ = yAdj x₂ i₁ := by
          ext j₁
          dsimp [yAdj]
          congr 1
          refine Finset.sum_congr rfl fun i₂ hi₂ => ?_
          rw [Finset.mem_filter] at hi₂
          have hi₂_lt : c - 1 - i₂.1 < k := by have := i₂.2; omega
          rw [ih i₂ hi₂_lt (Fin.last (d i₂))]
        intro j₁
        have hb1 := congrFun (hx₁ i₁) j₁
        have hb2 := congrFun (hx₂ i₁) j₁
        rw [hb1, hb2, hy_eq]
    ext x; rcases x with ⟨i₁, j₁⟩
    exact hstep c i₁ (by have := i₁.2; omega) j₁
  have hex_k : ∀ k : ℕ, k ≤ c →
      ∃ x : (Σ i : Fin c, Fin (d i + 1)) → R,
        ∀ i₁ : Fin c, c - k ≤ i₁.1 →
          (fun j₁ => x ⟨i₁, j₁⟩) =
            krylovBackwardSolve θ (coeff i₁) (yAdj x i₁)
              (krylovHornerFold θ (yAdj x i₁) * p_inv i₁) := by
    intro k
    induction k with
    | zero =>
      intro _
      refine ⟨fun _ => 0, fun i₁ hi₁ => ?_⟩
      have := i₁.2; omega
    | succ k ih =>
      intro hkc
      obtain ⟨xPrev, hxPrev⟩ := ih (by omega)
      let iCur : Fin c := ⟨c - (k + 1), by omega⟩
      let curBlock : Fin (d iCur + 1) → R :=
        krylovBackwardSolve θ (coeff iCur) (yAdj xPrev iCur)
          (krylovHornerFold θ (yAdj xPrev iCur) * p_inv iCur)
      let xNext : (Σ i : Fin c, Fin (d i + 1)) → R := fun ⟨i, j⟩ =>
        if h : i = iCur then curBlock (h ▸ j) else xPrev ⟨i, j⟩
      refine ⟨xNext, fun i₁ hi₁ => ?_⟩
      have hy_same : ∀ i₀ : Fin c, iCur.1 ≤ i₀.1 → yAdj xNext i₀ = yAdj xPrev i₀ := by
        intro i₀ hi₀
        ext j₀
        dsimp [yAdj]
        congr 1
        refine Finset.sum_congr rfl fun i₂ hi₂ => ?_
        rw [Finset.mem_filter] at hi₂
        have hne : i₂ ≠ iCur := by
          intro heq
          have : i₂.1 = iCur.1 := congrArg Fin.val heq
          have : i₀.1 < i₂.1 := hi₂.2
          omega
        simp [xNext, hne]
      by_cases hcur : i₁ = iCur
      · subst hcur
        rw [hy_same iCur (le_refl _)]
        ext j₁
        simp [xNext, curBlock]
      · have hgt : c - k ≤ i₁.1 := by
          have hne_val : i₁.1 ≠ c - (k + 1) := fun hv => hcur (Fin.ext hv)
          omega
        have hprev := hxPrev i₁ hgt
        rw [hy_same i₁ (by dsimp [iCur]; omega)]
        ext j₁
        simp only [xNext, hcur, ↓reduceDIte]
        exact congrFun hprev j₁
  obtain ⟨xSol, hxSol⟩ := hex_k c (le_refl c)
  have hxSol_all : M.mulVec xSol = y :=
    (hiff xSol).mpr fun i₁ => hxSol i₁ (by simp)
  exact ExistsUnique.intro xSol hxSol_all (fun x' hx' => huniq x' xSol hx' hxSol_all)

end WirehairV3Bounds
