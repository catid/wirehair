module

public import WirehairV3Bounds.KrylovCompanion
public import Mathlib.Algebra.Polynomial.Roots
public import Mathlib.LinearAlgebra.Basis.Basic
public import Mathlib.LinearAlgebra.Dimension.Constructions
public import Mathlib.LinearAlgebra.Dual.Lemmas
public import Mathlib.LinearAlgebra.Matrix.NonsingularInverse

@[expose] public section

open scoped BigOperators Matrix Polynomial

namespace WirehairV3Bounds

/-!
# Pillar I: Binary Matrix Pencil Rank-Deficit Separation over $\mathbb{F}_{2^m}$ (`m = 64` vs `m = 8`)

Proves the six core algebraic separation theorems explaining why confining Wirehair V3's dense core
to an $h \times f$ ($f \le h \le 48$) **binary** matrix pencil $A_f + \theta B_f$ over
$\mathbb{F}_{2^{64}}$ eliminates the $\Theta(2^{-8})$ dense-core rank deficit of byte-field
fountain solvers:
1. `binary_pencil_schwartz_zippel_root_bound`: Degree bound $\le f$ and Schwartz–Zippel
   singular-evaluation bound $\#\{\alpha \in L : \det(A + \alpha B) = 0\} \le \deg \det(A + X B) \le f$.
2. `binary_pencil_bad_irreducible_moduli_bound`: Fixed-generator irreducible-modulus divisibility
   equivalence and sharp counting bound $|S| \le \lfloor f / m \rfloor$ (collapsing to $S = \emptyset$
   whenever $f < m$).
3. `rectangular_binary_pencil_full_col_rank_iff_of_deg_gt`: Exact equivalence between extension-field
   column injectivity of $A + \theta B \in L^{h \times f}$ and $\mathbb{F}_2[X]$-minor non-vanishing
   whenever $\deg p > f$.
4. `binary_pencil_small_field_collapse_and_tight_moduli`: Tightness theorem constructing for *any*
   set $S$ of up to $\lfloor H / m \rfloor$ monic irreducible degree-$m$ polynomials an $H \times H$
   full-$\mathbb{F}_2[X]$-rank binary pencil that simultaneously collapses over every
   $\mathbb{F}_2[X]/(p)$ ($p \in S$) while remaining invertible over every degree-$M$ extension
   with $M > m$.
5. `gf256_0x11D_vs_gf2_64_0x1B_concrete_separation`: Concrete production separation at $H \in \{32, 48\}$
   between byte-field Reed–Solomon `GF(2^8)` (`0x11D`) and Wirehair V3's `GF(2^64)` (`0x1B`).
6. `frobenius_orbit_binary_pencil_invariance_and_nonsingularity`: Galois/Frobenius orbit invariance
   $\det(A + \theta^{2^k} B) = (\det(A + \theta B))^{2^k}$ and Frobenius-conjugate nonsingularity.
-/

/-! ### Polynomial-Determinant Degree Bound for Binary Pencils -/

private lemma natDegree_zsmul_unit_le
    {R : Type*} [CommRing R] (u : ℤˣ) (q : Polynomial R) :
    ((u : ℤ) • q).natDegree ≤ q.natDegree := by
  rcases Int.units_eq_one_or u with rfl | rfl <;> simp

lemma natDegree_det_binaryPencilPoly_le {f : ℕ}
    (A B : Matrix (Fin f) (Fin f) (ZMod 2)) :
    (binaryPencilPoly A B).det.natDegree ≤ f := by
  let M := binaryPencilPoly A B
  have hentry : ∀ i j : Fin f, (M i j).natDegree ≤ 1 := by
    intro i j
    dsimp [M, binaryPencilPoly]
    refine (Polynomial.natDegree_add_le _ _).trans ?_
    rw [Polynomial.natDegree_C, max_le_iff]
    refine ⟨Nat.zero_le 1, ?_⟩
    simpa [smul_eq_mul] using
      (Polynomial.natDegree_mul_le (p := (Polynomial.X : Polynomial (ZMod 2)))
        (q := Polynomial.C (B i j))).trans (by simp)
  change M.det.natDegree ≤ f
  rw [Matrix.det_apply]
  refine (Polynomial.natDegree_sum_le _ _).trans ?_
  rw [Finset.fold_max_le]
  refine ⟨Nat.zero_le f, fun σ _ => ?_⟩
  refine (natDegree_zsmul_unit_le (Equiv.Perm.sign σ) _).trans ?_
  refine (Polynomial.natDegree_prod_le _ _).trans ?_
  calc
    (∑ i : Fin f, (M (σ i) i).natDegree) ≤ ∑ _i : Fin f, 1 :=
      Finset.sum_le_sum fun i _ => hentry (σ i) i
    _ = f := by simp

/-! ### 1. Schwartz–Zippel Singular-Evaluation Root Bound -/

/-- **Binary Matrix Pencil Schwartz–Zippel Root-Count Bound.**
For any square $f \times f$ binary pencil $A, B \in \mathbb{F}_2^{f \times f}$ with
$\det(A + X B) \neq 0 \in \mathbb{F}_2[X]$ and any finite field extension $L / \mathbb{F}_2$,
$\deg \det(A + X B) \le f$ and at most $\deg \det(A + X B) \le f$ evaluation points $\alpha \in L$
can make $A + \alpha B$ singular (yielding singular fraction $\le f / |L| \le H / 2^m$). -/
theorem binary_pencil_schwartz_zippel_root_bound
    {f : ℕ} {L : Type*} [Field L] [Fintype L] [DecidableEq L] [Algebra (ZMod 2) L]
    (A B : Matrix (Fin f) (Fin f) (ZMod 2))
    (hdet : (binaryPencilPoly A B).det ≠ 0) :
    (binaryPencilPoly A B).det.natDegree ≤ f ∧
    (Finset.univ.filter (fun α : L => (binaryPencilEval L α A B).det = 0)).card ≤
      (binaryPencilPoly A B).det.natDegree ∧
    (Finset.univ.filter (fun α : L => (binaryPencilEval L α A B).det = 0)).card ≤ f := by
  have hdeg_le : (binaryPencilPoly A B).det.natDegree ≤ f :=
    natDegree_det_binaryPencilPoly_le A B
  let P : Polynomial (ZMod 2) := (binaryPencilPoly A B).det
  let PL : Polynomial L := P.map (algebraMap (ZMod 2) L)
  have hinj : Function.Injective (algebraMap (ZMod 2) L) := RingHom.injective _
  have hPL_ne : PL ≠ 0 := Polynomial.map_ne_zero_iff hinj |>.mpr hdet
  have hPL_deg : PL.natDegree = P.natDegree := Polynomial.natDegree_map_eq_of_injective hinj P
  have hsub : Finset.univ.filter (fun α : L => (binaryPencilEval L α A B).det = 0) ⊆
      PL.roots.toFinset := by
    intro α hα
    rw [Finset.mem_filter] at hα
    rw [Multiset.mem_toFinset, Polynomial.mem_roots hPL_ne, Polynomial.IsRoot.def]
    have haev := aeval_det_binaryPencil A B α
    change Polynomial.aeval α P = (binaryPencilEval L α A B).det at haev
    rw [Polynomial.aeval_def, Polynomial.eval₂_eq_eval_map] at haev
    change PL.eval α = (binaryPencilEval L α A B).det at haev
    rw [haev, hα.2]
  have hcard : (Finset.univ.filter (fun α : L => (binaryPencilEval L α A B).det = 0)).card ≤
      P.natDegree := by
    calc
      (Finset.univ.filter (fun α : L => (binaryPencilEval L α A B).det = 0)).card
        ≤ PL.roots.toFinset.card := Finset.card_le_card hsub
      _ ≤ PL.roots.card := Multiset.toFinset_card_le PL.roots
      _ ≤ PL.natDegree := Polynomial.card_roots' PL
      _ = P.natDegree := hPL_deg
  exact ⟨hdeg_le, hcard, hcard.trans hdeg_le⟩

/-! ### 2. Fixed-Generator Irreducible-Modulus Counting Bound -/

lemma binary_pencil_det_eq_zero_iff_of_irreducible
    {f : ℕ} {L : Type*} [CommRing L] [Nontrivial L] [Algebra (ZMod 2) L]
    (A B : Matrix (Fin f) (Fin f) (ZMod 2))
    {p : Polynomial (ZMod 2)} (hp : Irreducible p)
    (θ : L) (hθ : Polynomial.aeval θ p = 0)
    (hdeg : f < p.natDegree) :
    (binaryPencilEval L θ A B).det = 0 ↔ (binaryPencilPoly A B).det = 0 := by
  let P := (binaryPencilPoly A B).det
  have haev := aeval_det_binaryPencil A B θ
  change Polynomial.aeval θ P = (binaryPencilEval L θ A B).det at haev
  rw [← haev]
  constructor
  · intro heval
    by_contra hP
    have hnot_dvd : ¬ (p ∣ P) := by
      intro hdvd
      have hle := Polynomial.natDegree_le_of_dvd hdvd hP
      have hP_le : P.natDegree ≤ f := natDegree_det_binaryPencilPoly_le A B
      omega
    have hcop : IsCoprime p P := hp.coprime_iff_not_dvd.mpr hnot_dvd
    rcases hcop with ⟨u, v, huv⟩
    have h1 : Polynomial.aeval θ (u * p + v * P) = Polynomial.aeval θ (1 : Polynomial (ZMod 2)) :=
      congrArg (Polynomial.aeval θ) huv
    simp [hθ, heval] at h1
  · intro hP
    dsimp [P]
    rw [hP, map_zero]

lemma adjoinRoot_binaryPencil_det_eq_zero_iff_dvd
    {f : ℕ} (A B : Matrix (Fin f) (Fin f) (ZMod 2))
    (p : Polynomial (ZMod 2)) :
    (binaryPencilEval (AdjoinRoot p) (AdjoinRoot.root p) A B).det = 0 ↔
      p ∣ (binaryPencilPoly A B).det := by
  have haev := aeval_det_binaryPencil A B (AdjoinRoot.root p)
  change Polynomial.aeval (AdjoinRoot.root p) (binaryPencilPoly A B).det =
    (binaryPencilEval (AdjoinRoot p) (AdjoinRoot.root p) A B).det at haev
  rw [← haev, AdjoinRoot.aeval_eq]
  exact AdjoinRoot.mk_eq_zero

private lemma monic_irreducibles_coprime {p q : Polynomial (ZMod 2)}
    (_hp_mon : p.Monic) (hp_irr : Irreducible p)
    (hq_mon : q.Monic) (hq_irr : Irreducible q) (hne : p ≠ q) :
    IsCoprime p q := by
  refine hp_irr.coprime_iff_not_dvd.mpr ?_
  intro hdvd
  rcases hdvd with ⟨c, hc⟩
  have hq_ne : q ≠ 0 := hq_mon.ne_zero
  have hc_ne : c ≠ 0 := by intro hz; rw [hz, mul_zero] at hc; exact hq_ne hc
  rcases hq_irr.isUnit_or_isUnit hc with hp_u | hc_u
  · exact hp_irr.not_isUnit hp_u
  · have hc_deg0 : c.natDegree = 0 := Polynomial.natDegree_eq_zero_of_isUnit hc_u
    have hc0_ne : c.coeff 0 ≠ 0 := by
      intro h0
      apply hc_ne
      rw [Polynomial.eq_C_of_natDegree_eq_zero hc_deg0, h0, map_zero]
    have hc0_one : c.coeff 0 = 1 := by
      have hf2 : ∀ a : ZMod 2, a ≠ 0 → a = 1 := by
        intro a ha
        fin_cases a
        · exact (ha rfl).elim
        · rfl
      exact hf2 (c.coeff 0) hc0_ne
    have hc1 : c = 1 := by
      rw [Polynomial.eq_C_of_natDegree_eq_zero hc_deg0, hc0_one, map_one]
    rw [hc1, mul_one] at hc
    exact hne hc.symm

private lemma prod_monic_irreducibles_dvd_and_deg
    {m : ℕ} {P : Polynomial (ZMod 2)}
    (S : Finset (Polynomial (ZMod 2)))
    (hS : ∀ p ∈ S, p.Monic ∧ p.natDegree = m ∧ Irreducible p ∧ p ∣ P) :
    (∏ p ∈ S, p).Monic ∧
    (∏ p ∈ S, p).natDegree = m * S.card ∧
    (∏ p ∈ S, p) ∣ P := by
  classical
  induction S using Finset.induction_on with
  | empty =>
    simp
  | @insert p₀ S' hp₀_not ih =>
    have hS' : ∀ p ∈ S', p.Monic ∧ p.natDegree = m ∧ Irreducible p ∧ p ∣ P :=
      fun p hp => hS p (Finset.mem_insert_of_mem hp)
    rcases ih hS' with ⟨hprod_mon, hprod_deg, hprod_dvd⟩
    rcases hS p₀ (Finset.mem_insert_self p₀ S') with ⟨hp₀_mon, hp₀_deg, hp₀_irr, hp₀_dvd⟩
    rw [Finset.prod_insert hp₀_not, Finset.card_insert_of_notMem hp₀_not]
    have hmon_new : (p₀ * ∏ p ∈ S', p).Monic := hp₀_mon.mul hprod_mon
    have hdeg_new : (p₀ * ∏ p ∈ S', p).natDegree = m * (S'.card + 1) := by
      rw [Polynomial.natDegree_mul hp₀_mon.ne_zero hprod_mon.ne_zero, hp₀_deg, hprod_deg]
      ring
    have hcop_prod : IsCoprime p₀ (∏ p ∈ S', p) := by
      refine IsCoprime.prod_right fun q hq => ?_
      rcases hS' q hq with ⟨hq_mon, _, hq_irr, _⟩
      have hne : p₀ ≠ q := fun heq => hp₀_not (heq ▸ hq)
      exact monic_irreducibles_coprime hp₀_mon hp₀_irr hq_mon hq_irr hne
    exact ⟨hmon_new, hdeg_new, hcop_prod.mul_dvd hp₀_dvd hprod_dvd⟩

/-- **Fixed-Generator Irreducible-Modulus Counting Bound.**
For any square $f \times f$ binary pencil $A, B \in \mathbb{F}_2^{f \times f}$ with
$\det(A + X B) \neq 0 \in \mathbb{F}_2[X]$ and any extension degree $m \ge 1$:
1. $A + \theta_p B$ is singular in $\mathbb{F}_2[X]/(p)$ if and only if $p \mid \det(A + X B)$;
2. Any finite set $S$ of monic irreducible degree-$m$ polynomials making $A + \theta_p B$ singular
   satisfies $m \cdot |S| \le \deg \det(A + X B) \le f$ and $|S| \le \lfloor f / m \rfloor$
   (collapsing to $S = \emptyset$ whenever $f < m$). -/
theorem binary_pencil_bad_irreducible_moduli_bound
    {f m : ℕ} (hm : 1 ≤ m)
    (A B : Matrix (Fin f) (Fin f) (ZMod 2))
    (hdet : (binaryPencilPoly A B).det ≠ 0)
    (S : Finset (Polynomial (ZMod 2)))
    (hS : ∀ p ∈ S, p.Monic ∧ p.natDegree = m ∧ Irreducible p ∧
      (binaryPencilEval (AdjoinRoot p) (AdjoinRoot.root p) A B).det = 0) :
    (∀ p : Polynomial (ZMod 2),
      ((binaryPencilEval (AdjoinRoot p) (AdjoinRoot.root p) A B).det = 0 ↔
        p ∣ (binaryPencilPoly A B).det)) ∧
    m * S.card ≤ (binaryPencilPoly A B).det.natDegree ∧
    S.card ≤ f / m ∧
    (f < m → S = ∅) := by
  have hiff : ∀ p : Polynomial (ZMod 2),
      ((binaryPencilEval (AdjoinRoot p) (AdjoinRoot.root p) A B).det = 0 ↔
        p ∣ (binaryPencilPoly A B).det) :=
    adjoinRoot_binaryPencil_det_eq_zero_iff_dvd A B
  have hS_dvd : ∀ p ∈ S, p.Monic ∧ p.natDegree = m ∧ Irreducible p ∧
      p ∣ (binaryPencilPoly A B).det := by
    intro p hp
    rcases hS p hp with ⟨h1, h2, h3, h4⟩
    exact ⟨h1, h2, h3, (hiff p).mp h4⟩
  rcases prod_monic_irreducibles_dvd_and_deg S hS_dvd with ⟨_, hprod_deg, hprod_dvd⟩
  have hmul_le_deg : m * S.card ≤ (binaryPencilPoly A B).det.natDegree := by
    rw [← hprod_deg]
    exact Polynomial.natDegree_le_of_dvd hprod_dvd hdet
  have hdeg_le_f : (binaryPencilPoly A B).det.natDegree ≤ f :=
    natDegree_det_binaryPencilPoly_le A B
  have hmul_le_f : S.card * m ≤ f := by
    rw [mul_comm]; exact hmul_le_deg.trans hdeg_le_f
  have hcard_le : S.card ≤ f / m :=
    (Nat.le_div_iff_mul_le (by omega)).mpr hmul_le_f
  refine ⟨hiff, hmul_le_deg, hcard_le, ?_⟩
  intro hlt
  have hdiv0 : f / m = 0 := Nat.div_eq_of_lt hlt
  rw [hdiv0] at hcard_le
  exact Finset.card_eq_zero.mp (Nat.eq_zero_of_le_zero hcard_le)

/-! ### 3. Rectangular $h \times f$ Full-Column-Rank Equivalence When $\deg p > f$ -/

private lemma mulVec_injective_iff_exists_emb_minor_ne_zero
    {L : Type*} [Field L] {h f : ℕ} (M : Matrix (Fin h) (Fin f) L) :
    (∀ v : Fin f → L, M.mulVec v = 0 → v = 0) ↔
      ∃ r : Fin f ↪ Fin h, (M.submatrix r id).det ≠ 0 := by
  classical
  constructor
  · intro hinj
    let W : Submodule L (Fin f → L) := Submodule.span L (Set.range fun i : Fin h => M i)
    let Φ : (Fin f → L) →ₗ[L] Module.Dual L W :=
      { toFun := fun v =>
          { toFun := fun w => dotProduct w.1 v
            map_add' := fun w₁ w₂ => add_dotProduct w₁.1 w₂.1 v
            map_smul' := fun c w => smul_dotProduct c w.1 v }
        map_add' := fun v₁ v₂ => by ext w; exact dotProduct_add w.1 v₁ v₂
        map_smul' := fun c v => by ext w; exact dotProduct_smul c w.1 v }
    have hΦ_inj : Function.Injective Φ := by
      rw [← LinearMap.ker_eq_bot, Submodule.eq_bot_iff]
      intro v hv
      apply hinj v
      ext i
      have hi : M i ∈ W := Submodule.subset_span ⟨i, rfl⟩
      have h0 : Φ v ⟨M i, hi⟩ = 0 := by
        rw [LinearMap.mem_ker.mp hv]
        rfl
      simpa [Matrix.mulVec, Φ] using h0
    have hle1 : Module.finrank L (Fin f → L) ≤ Module.finrank L (Module.Dual L W) :=
      LinearMap.finrank_le_finrank_of_injective hΦ_inj
    rw [Subspace.dual_finrank_eq, Module.finrank_pi, Fintype.card_fin] at hle1
    have hle2 : Module.finrank L W ≤ f := by
      simpa [Module.finrank_pi, Fintype.card_fin] using W.finrank_le
    have hW_top : W = ⊤ := by
      apply Submodule.eq_top_of_finrank_eq
      rw [Module.finrank_pi, Fintype.card_fin]
      omega
    obtain ⟨s, hs_sub, hs_span, hs_lin⟩ := exists_linearIndependent L (Set.range fun i : Fin h => M i)
    have hs_top : Submodule.span L s = ⊤ := hs_span.trans hW_top
    let b : Module.Basis s L (Fin f → L) :=
      Module.Basis.mk hs_lin (by rw [Subtype.range_coe, hs_top])
    let _ : Fintype s := ((Set.finite_range fun i : Fin h => M i).subset hs_sub).fintype
    have hcard_s : Fintype.card s = f := by
      have hfr := Module.finrank_eq_card_basis b
      rw [Module.finrank_pi, Fintype.card_fin] at hfr
      exact hfr.symm
    let e : Fin f ≃ s := Fintype.equivOfCardEq (by simp [hcard_s])
    have hex_g : ∀ k : Fin f, ∃ i : Fin h, M i = (e k).1 :=
      fun k => hs_sub (e k).2
    choose g hg using hex_g
    have hdet_ne : (M.submatrix g id).det ≠ 0 := by
      have hlin_g : LinearIndependent L (fun k : Fin f => M (g k)) := by
        have hcomp : (fun k : Fin f => M (g k)) = (fun x : s => (x : Fin f → L)) ∘ e := by
          funext k; exact hg k
        rw [hcomp]
        exact hs_lin.comp e e.injective
      intro hdet0
      have hdetT : (M.submatrix g id)ᵀ.det = 0 := by rw [Matrix.det_transpose, hdet0]
      obtain ⟨c, hc_ne, hc_mul⟩ := Matrix.exists_mulVec_eq_zero_iff.mpr hdetT
      have hsum0 : ∑ k : Fin f, c k • M (g k) = 0 := by
        ext j
        have hj := congrFun hc_mul j
        simp [Matrix.mulVec, dotProduct, mul_comm] at hj ⊢
        exact hj
      exact hc_ne (funext (Fintype.linearIndependent_iff.mp hlin_g c hsum0))
    have hg_inj : Function.Injective g := by
      intro k₁ k₂ hk
      by_contra hne
      apply hdet_ne
      exact Matrix.det_zero_of_row_eq hne (by ext j; simp [hk])
    exact ⟨⟨g, hg_inj⟩, hdet_ne⟩
  · rintro ⟨r, hdet⟩ v hv
    have hsub : (M.submatrix r id).mulVec v = 0 := by
      ext k
      have hk := congrFun hv (r k)
      simpa [Matrix.mulVec, dotProduct] using hk
    by_contra hv_ne
    exact hdet (Matrix.exists_mulVec_eq_zero_iff.mp ⟨v, hv_ne, hsub⟩)

/-- **Exact Rectangular $h \times f$ Binary-Pencil Rank Equivalence When $\deg p > f$.**
For any rectangular $h \times f$ binary pencil $A, B \in \mathbb{F}_2^{h \times f}$ and any field
extension $L / \mathbb{F}_2$ containing a root $\theta$ of an irreducible polynomial
$p \in \mathbb{F}_2[X]$ with $\deg p > f$, $A + \theta B$ has full column rank (trivial kernel) over
$L$ if and only if $A + X B$ has a nonzero $f \times f$ minor in $\mathbb{F}_2[X]$. -/
theorem rectangular_binary_pencil_full_col_rank_iff_of_deg_gt
    {h f : ℕ} {L : Type*} [Field L] [Algebra (ZMod 2) L]
    (A B : Matrix (Fin h) (Fin f) (ZMod 2))
    {p : Polynomial (ZMod 2)} (hp : Irreducible p)
    (θ : L) (hθ : Polynomial.aeval θ p = 0)
    (hdeg : f < p.natDegree) :
    (∀ v : Fin f → L, (binaryPencilEval L θ A B).mulVec v = 0 → v = 0) ↔
      hasFullPolyColRank A B := by
  rw [mulVec_injective_iff_exists_emb_minor_ne_zero]
  dsimp [hasFullPolyColRank]
  refine exists_congr fun r => ?_
  have hsub_eval : (binaryPencilEval L θ A B).submatrix r id =
      binaryPencilEval L θ (A.submatrix r id) (B.submatrix r id) := by
    ext i j; simp [binaryPencilEval]
  have hsub_poly : (binaryPencilPoly A B).submatrix r id =
      binaryPencilPoly (A.submatrix r id) (B.submatrix r id) := by
    ext i j; simp [binaryPencilPoly]
  rw [hsub_eval, hsub_poly]
  exact not_congr (binary_pencil_det_eq_zero_iff_of_irreducible
    (A.submatrix r id) (B.submatrix r id) hp θ hθ hdeg)

/-! ### 4. Small-Field Collapse & Tight $\lfloor H / m \rfloor$ Moduli Achievability -/

private lemma monic_eq_companionPolyF2 {L : ℕ} {p : Polynomial (ZMod 2)}
    (hp_mon : p.Monic) (hp_deg : p.natDegree = L + 1) :
    p = companionPolyF2 L (fun j => p.coeff j.1) := by
  ext k
  simp only [companionPolyF2, Polynomial.coeff_add, Polynomial.coeff_X_pow,
    Polynomial.finsetSum_coeff, Polynomial.coeff_C_mul, mul_ite, mul_one, mul_zero]
  by_cases hk_lt : k < L + 1
  · have hkne : ¬ (k = L + 1) := by omega
    simp only [hkne, ↓reduceIte, zero_add]
    let jk : Fin (L + 1) := ⟨k, hk_lt⟩
    rw [Finset.sum_eq_single jk]
    · simp [jk]
    · intro b _ hbk; have : ¬ (k = b.1) := fun h => hbk (Fin.ext h.symm); simp [this]
    · simp
  · have hsum0 : ∑ x : Fin (L + 1), (if k = x.1 then p.coeff x.1 else 0) = 0 :=
      Finset.sum_eq_zero fun b _ => by
        have hkb : ¬ (k = b.1) := by omega
        simp [hkb]
    rw [hsum0, add_zero]
    by_cases hk_eq : k = L + 1
    · simp only [hk_eq, ↓reduceIte]
      rw [← hp_deg]
      exact hp_mon.leadingCoeff
    · simp only [hk_eq, ↓reduceIte]
      exact Polynomial.coeff_eq_zero_of_natDegree_lt (by omega)

/-- **Small-Field Collapse & Tight $\lfloor H / m \rfloor$ Moduli Achievability Theorem.**
For *every* $1 \le m$, *every* core size $H$, and *every* finite set $S$ of monic irreducible
degree-$m$ polynomials with $|S| \le \lfloor H / m \rfloor$, there exists an explicit $H \times H$
binary matrix pencil $(A, B)$ with $\det(A + X B) = \prod_{p \in S} p \neq 0$ (degree $m |S| \le H$)
that is **simultaneously singular** over $\mathbb{F}_2[X]/(p)$ for every $p \in S$ while remaining
**invertible** over $\mathbb{F}_2[X]/(q)$ for every irreducible $q \in \mathbb{F}_2[X]$ of degree
$\deg q > m$ (showing Theorem 2's $|S| \le \lfloor H / m \rfloor$ ceiling is tight). -/
theorem binary_pencil_small_field_collapse_and_tight_moduli
    {H m : ℕ} (hm : 1 ≤ m)
    (S : Finset (Polynomial (ZMod 2)))
    (hS_irr : ∀ p ∈ S, p.Monic ∧ p.natDegree = m ∧ Irreducible p)
    (hS_card : S.card ≤ H / m) :
    ∃ A B : Matrix (Fin H) (Fin H) (ZMod 2),
      (binaryPencilPoly A B).det = ∏ p ∈ S, p ∧
      (binaryPencilPoly A B).det ≠ 0 ∧
      (binaryPencilPoly A B).det.natDegree = m * S.card ∧
      (∀ p ∈ S,
        (binaryPencilEval (AdjoinRoot p) (AdjoinRoot.root p) A B).det = 0) ∧
      (∀ q : Polynomial (ZMod 2), Irreducible q → m < q.natDegree →
        (binaryPencilEval (AdjoinRoot q) (AdjoinRoot.root q) A B).det ≠ 0) := by
  classical
  have hmul_le : m * S.card ≤ H := by
    rw [mul_comm]
    exact (Nat.le_div_iff_mul_le (by omega)).mp hS_card
  -- Construct `(A, B)` inductively over `S` for arbitrary `H ≥ m * S.card`:
  have hbuild : ∀ (T : Finset (Polynomial (ZMod 2))) (n : ℕ),
      (∀ p ∈ T, p.Monic ∧ p.natDegree = m) →
      m * T.card ≤ n →
      ∃ A B : Matrix (Fin n) (Fin n) (ZMod 2),
        (binaryPencilPoly A B).det = ∏ p ∈ T, p := by
    intro T
    induction T using Finset.induction_on with
    | empty =>
      intro n _ _
      refine ⟨1, 0, ?_⟩
      have h1 : binaryPencilPoly (1 : Matrix (Fin n) (Fin n) (ZMod 2)) 0 = 1 := by
        ext i j; simp [binaryPencilPoly, Matrix.one_apply]
      rw [h1, Matrix.det_one, Finset.prod_empty]
    | @insert p₀ T' hp₀_not ih =>
      intro n hT hmn
      rw [Finset.card_insert_of_notMem hp₀_not, Nat.mul_add, Nat.mul_one] at hmn
      have hm_le_n : m ≤ n := by omega
      have hmn' : m * T'.card ≤ n - m := by omega
      have hT' : ∀ p ∈ T', p.Monic ∧ p.natDegree = m :=
        fun p hp => hT p (Finset.mem_insert_of_mem hp)
      obtain ⟨A', B', hdet'⟩ := ih (n - m) hT' hmn'
      rcases hT p₀ (Finset.mem_insert_self p₀ T') with ⟨hp₀_mon, hp₀_deg⟩
      let L := m - 1
      have hLm : L + 1 = m := by omega
      let c₀ : Fin (L + 1) → ZMod 2 := fun j => p₀.coeff j.1
      have hp₀_eq : p₀ = companionPolyF2 L c₀ :=
        monic_eq_companionPolyF2 hp₀_mon (hp₀_deg.trans hLm.symm)
      let eL : Fin (L + 1) ≃ Fin m := finCongr hLm
      let A₀ : Matrix (Fin m) (Fin m) (ZMod 2) := Matrix.reindex eL eL (companionMatrixF2 L c₀)
      let B₀ : Matrix (Fin m) (Fin m) (ZMod 2) := 1
      have hdet₀ : (binaryPencilPoly A₀ B₀).det = p₀ := by
        have hre : binaryPencilPoly A₀ B₀ =
            Matrix.reindex eL eL (binaryPencilPoly (companionMatrixF2 L c₀) 1) := by
          ext i j
          simp [A₀, B₀, binaryPencilPoly, Matrix.reindex_apply, Matrix.one_apply,
            eL.symm.injective.eq_iff]
        rw [hre, Matrix.det_reindex_self,
            (companion_pencil_det_eq_aeval (0 : Polynomial (ZMod 2)) L c₀).2.2.1, ← hp₀_eq]
      let eSum : Fin m ⊕ Fin (n - m) ≃ Fin n :=
        finSumFinEquiv.trans (finCongr (by omega : m + (n - m) = n))
      let A_blk : Matrix (Fin m ⊕ Fin (n - m)) (Fin m ⊕ Fin (n - m)) (ZMod 2) :=
        Matrix.fromBlocks A₀ 0 0 A'
      let B_blk : Matrix (Fin m ⊕ Fin (n - m)) (Fin m ⊕ Fin (n - m)) (ZMod 2) :=
        Matrix.fromBlocks B₀ 0 0 B'
      let A_full : Matrix (Fin n) (Fin n) (ZMod 2) := Matrix.reindex eSum eSum A_blk
      let B_full : Matrix (Fin n) (Fin n) (ZMod 2) := Matrix.reindex eSum eSum B_blk
      refine ⟨A_full, B_full, ?_⟩
      have hpoly_re :
          binaryPencilPoly A_full B_full =
            Matrix.reindex eSum eSum
              (Matrix.fromBlocks (binaryPencilPoly A₀ B₀) 0 0 (binaryPencilPoly A' B')) := by
        ext i j
        rcases hsum : eSum.symm i with i₁ | i₂ <;> rcases hsumj : eSum.symm j with j₁ | j₂ <;>
          simp [A_full, B_full, A_blk, B_blk, binaryPencilPoly, Matrix.reindex_apply,
            hsum, hsumj, Matrix.fromBlocks]
      rw [hpoly_re, Matrix.det_reindex_self, Matrix.det_fromBlocks_zero₁₂,
          hdet₀, hdet', Finset.prod_insert hp₀_not]
  have hS_md : ∀ p ∈ S, p.Monic ∧ p.natDegree = m :=
    fun p hp => ⟨(hS_irr p hp).1, (hS_irr p hp).2.1⟩
  obtain ⟨A, B, hdet_eq⟩ := hbuild S H hS_md hmul_le
  have hS_dvd_self : ∀ p ∈ S, p.Monic ∧ p.natDegree = m ∧ Irreducible p ∧ p ∣ (∏ r ∈ S, r) :=
    fun p hp => ⟨(hS_irr p hp).1, (hS_irr p hp).2.1, (hS_irr p hp).2.2, Finset.dvd_prod_of_mem _ hp⟩
  rcases prod_monic_irreducibles_dvd_and_deg S hS_dvd_self with ⟨hprod_mon, hprod_deg, _⟩
  refine ⟨A, B, hdet_eq, ?_, ?_, ?_, ?_⟩
  · rw [hdet_eq]; exact hprod_mon.ne_zero
  · rw [hdet_eq]; exact hprod_deg
  · intro p hp
    rw [adjoinRoot_binaryPencil_det_eq_zero_iff_dvd, hdet_eq]
    exact Finset.dvd_prod_of_mem _ hp
  · intro q hq_irr hmq
    rw [Ne, adjoinRoot_binaryPencil_det_eq_zero_iff_dvd, hdet_eq]
    intro hq_dvd
    -- Since `q` is irreducible (hence prime in UFD `(ZMod 2)[X]`), `q ∣ ∏ p ∈ S, p` implies `∃ p ∈ S, q ∣ p`!
    have hq_prime : Prime q := UniqueFactorizationMonoid.irreducible_iff_prime.mp hq_irr
    obtain ⟨p, hp_mem, hqp⟩ := Prime.exists_mem_finset_dvd hq_prime hq_dvd
    have hp_mon : p.Monic := (hS_irr p hp_mem).1
    have hp_deg : p.natDegree = m := (hS_irr p hp_mem).2.1
    have hle := Polynomial.natDegree_le_of_dvd hqp hp_mon.ne_zero
    omega

/-! ### 5. Concrete `GF(2^8)` (`0x11D`) vs `GF(2^64)` (`0x1B`) Separation at $H \in \{32, 48\}$ -/

/-- **Concrete `GF(2^8)` (`0x11D`) vs `GF(2^64)` (`0x1B`) Separation at $H \in \{32, 48\}$.**
For both Wirehair V3 production heavy-core sizes $H \in \{32, 48\}$:
1. Both `rsBytePoly8` (`0x11D`, degree 8) and `wh3MainPoly64` (`0x1B`, degree 64) are irreducible;
2. Every rectangular $H \times f$ ($f \le H$) binary pencil with a nonzero $f \times f$ polynomial
   minor has full column rank over $\mathbb{F}_2[X]/(\mathrm{wh3MainPoly64}) \cong \mathbb{F}_{2^{64}}$;
3. There exists an explicit $H \times H$ full-$\mathbb{F}_2[X]$-rank binary pencil $(A, B)$
   ($\det(A + X B) = g_8(X) \neq 0$) that **collapses** (has zero determinant and nontrivial
   nullvector) over $\mathbb{F}_2[X]/(\mathrm{rsBytePoly8}) \cong \mathbb{F}_{2^8}$ while remaining
   **invertible** over $\mathbb{F}_2[X]/(\mathrm{wh3MainPoly64}) \cong \mathbb{F}_{2^{64}}$. -/
theorem gf256_0x11D_vs_gf2_64_0x1B_concrete_separation
    {H : ℕ} (hH : H ∈ ({32, 48} : Finset ℕ)) :
    (Irreducible rsBytePoly8 ∧ rsBytePoly8.natDegree = 8 ∧
     Irreducible wh3MainPoly64 ∧ wh3MainPoly64.natDegree = 64) ∧
    (∀ (f : ℕ), f ≤ H → ∀ (A B : Matrix (Fin H) (Fin f) (ZMod 2)),
      ((∀ v : Fin f → AdjoinRoot wh3MainPoly64,
          (binaryPencilEval (AdjoinRoot wh3MainPoly64) (AdjoinRoot.root wh3MainPoly64) A B).mulVec v = 0 →
            v = 0) ↔
        hasFullPolyColRank A B)) ∧
    (∃ A B : Matrix (Fin H) (Fin H) (ZMod 2),
      hasFullPolyColRank A B ∧
      (binaryPencilPoly A B).det = rsBytePoly8 ∧
      (binaryPencilEval (AdjoinRoot rsBytePoly8) (AdjoinRoot.root rsBytePoly8) A B).det = 0 ∧
      (binaryPencilEval (AdjoinRoot wh3MainPoly64) (AdjoinRoot.root wh3MainPoly64) A B).det ≠ 0) := by
  rcases rsBytePoly8_monic_deg_and_irreducible with ⟨hrs_mon, hrs_deg, hrs_irr⟩
  rcases wh3_all_eight_extension_polys_irreducible 8 (by decide) with ⟨h64_mon, h64_deg, h64_irr⟩
  have h64_deg' : wh3MainPoly64.natDegree = 64 := h64_deg
  have hH_bounds : 8 ≤ H ∧ H ≤ 48 := by
    simp only [Finset.mem_insert, Finset.mem_singleton] at hH
    rcases hH with rfl | rfl <;> omega
  refine ⟨⟨hrs_irr, hrs_deg, h64_irr, h64_deg'⟩, ?_, ?_⟩
  · intro f hf A B
    let _ : Fact (Irreducible wh3MainPoly64) := ⟨h64_irr⟩
    have hroot64 : Polynomial.aeval (AdjoinRoot.root wh3MainPoly64) wh3MainPoly64 = 0 := by
      rw [AdjoinRoot.aeval_eq, AdjoinRoot.mk_self]
    exact rectangular_binary_pencil_full_col_rank_iff_of_deg_gt A B h64_irr
      (AdjoinRoot.root wh3MainPoly64) hroot64 (by omega)
  · have hcard1 : ({rsBytePoly8} : Finset (Polynomial (ZMod 2))).card ≤ H / 8 := by
      rw [Finset.card_singleton]
      exact (Nat.le_div_iff_mul_le (by decide)).mpr (by omega)
    have hS1 : ∀ p ∈ ({rsBytePoly8} : Finset (Polynomial (ZMod 2))),
        p.Monic ∧ p.natDegree = 8 ∧ Irreducible p := by
      intro p hp
      rw [Finset.mem_singleton] at hp
      subst hp
      exact ⟨hrs_mon, hrs_deg, hrs_irr⟩
    obtain ⟨A, B, hdet_eq, hdet_ne, _, hbad, hgood⟩ :=
      binary_pencil_small_field_collapse_and_tight_moduli (H := H) (m := 8) (by decide)
        {rsBytePoly8} hS1 hcard1
    rw [Finset.prod_singleton] at hdet_eq
    have hfull : hasFullPolyColRank A B := by
      refine ⟨Function.Embedding.refl (Fin H), ?_⟩
      have hsub : (binaryPencilPoly A B).submatrix (Function.Embedding.refl (Fin H)) id =
          binaryPencilPoly A B := by ext i j; rfl
      rw [hsub]
      exact hdet_ne
    refine ⟨A, B, hfull, hdet_eq,
      hbad rsBytePoly8 (Finset.mem_singleton_self _),
      hgood wh3MainPoly64 h64_irr (by omega)⟩

/-! ### 6. Galois / Frobenius Orbit Invariance & Conjugate Nonsingularity -/

/-- **Frobenius-Orbit Invariance & Conjugate Nonsingularity for Binary Matrix Pencils.**
Because $A, B$ have entries in $\mathbb{F}_2$ ($a^{2^k} = a$), over any finite field extension
$L / \mathbb{F}_2$ and $\theta \in L$:
1. $\det(A + \theta^{2^k} B) = (\det(A + \theta B))^{2^k}$ for all $k \in \mathbb{N}$ (rank is
   invariant across the entire Frobenius conjugate orbit $\{\theta^{2^k}\}_{k \ge 0}$);
2. Whenever $\det(A + X B) \neq 0$ and the Frobenius orbit $\{\theta^{2^k} : k < m\}$ contains
   more than $f$ distinct elements (in particular, $m$ distinct conjugates with $f < m$),
   $\det(A + \theta^{2^k} B) \neq 0$ holds simultaneously for all $k \in \mathbb{N}$. -/
theorem frobenius_orbit_binary_pencil_invariance_and_nonsingularity
    {f : ℕ} {L : Type*} [Field L] [Fintype L] [DecidableEq L] [Algebra (ZMod 2) L]
    (θ : L) (A B : Matrix (Fin f) (Fin f) (ZMod 2)) :
    (∀ k : ℕ,
      (binaryPencilEval L (θ ^ (2 ^ k)) A B).det =
        ((binaryPencilEval L θ A B).det) ^ (2 ^ k) ∧
      ((binaryPencilEval L (θ ^ (2 ^ k)) A B).det = 0 ↔
        (binaryPencilEval L θ A B).det = 0)) ∧
    (∀ m : ℕ,
      (binaryPencilPoly A B).det ≠ 0 →
      f < ((Finset.range m).image (fun k : ℕ => θ ^ (2 ^ k))).card →
      ∀ k : ℕ, (binaryPencilEval L (θ ^ (2 ^ k)) A B).det ≠ 0) := by
  let P := (binaryPencilPoly A B).det
  have horb : ∀ k : ℕ,
      (binaryPencilEval L (θ ^ (2 ^ k)) A B).det =
        ((binaryPencilEval L θ A B).det) ^ (2 ^ k) := by
    intro k
    have h1 := aeval_det_binaryPencil A B (θ ^ (2 ^ k))
    have h2 := aeval_det_binaryPencil A B θ
    change Polynomial.aeval (θ ^ (2 ^ k)) P = (binaryPencilEval L (θ ^ (2 ^ k)) A B).det at h1
    change Polynomial.aeval θ P = (binaryPencilEval L θ A B).det at h2
    rw [← h1, ← h2, poly_eval_pow_two_pow P θ k]
  have hpart1 : ∀ k : ℕ,
      (binaryPencilEval L (θ ^ (2 ^ k)) A B).det =
        ((binaryPencilEval L θ A B).det) ^ (2 ^ k) ∧
      ((binaryPencilEval L (θ ^ (2 ^ k)) A B).det = 0 ↔
        (binaryPencilEval L θ A B).det = 0) := by
    intro k
    refine ⟨horb k, ?_⟩
    rw [horb k]
    exact pow_eq_zero_iff (by positivity : 2 ^ k ≠ 0)
  refine ⟨hpart1, ?_⟩
  intro m hdet hcard_gt k hzero_k
  have hzero0 : (binaryPencilEval L θ A B).det = 0 := (hpart1 k).2.mp hzero_k
  let Orb := (Finset.range m).image (fun j : ℕ => θ ^ (2 ^ j))
  let Roots := Finset.univ.filter (fun α : L => (binaryPencilEval L α A B).det = 0)
  have hsub : Orb ⊆ Roots := by
    intro α hα
    rw [Finset.mem_image] at hα
    rcases hα with ⟨j, _, rfl⟩
    rw [Finset.mem_filter]
    exact ⟨Finset.mem_univ _, (hpart1 j).2.mpr hzero0⟩
  have hle1 : Orb.card ≤ Roots.card := Finset.card_le_card hsub
  have hle2 : Roots.card ≤ f := (binary_pencil_schwartz_zippel_root_bound A B hdet).2.2
  dsimp [Orb] at hle1
  omega

end WirehairV3Bounds
