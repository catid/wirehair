module

public import WirehairV3Bounds.Defs
public import Mathlib.FieldTheory.Finite.Basic
public import Mathlib.GroupTheory.SpecificGroups.Cyclic
public import Mathlib.RingTheory.Polynomial.UniqueFactorization

@[expose] public section

open scoped BigOperators Polynomial

namespace WirehairV3Bounds

/-!
# General Rabin Irreducibility Criterion over $\mathbb{F}_2[X]$ & Certified Production Moduli

1. `rabin_irreducibility_criterion_f2`: Proves Rabin's (1980) irreducibility theorem for arbitrary
   monic polynomials $g \in \mathbb{F}_2[X]$ of degree $\delta \ge 1$.
2. `wh3_all_eight_extension_polys_irreducible` & `rsBytePoly8_monic_deg_and_irreducible`: Certifies
   Mathlib `Irreducible` for Wirehair V3's main 64-bit modulus (`0x1B`), all seven unpadded
   `S-TAIL` moduli ($\delta \in \{56, 72, 80, 88, 96, 104, 112\}$), and the byte-field Reed–Solomon
   modulus `0x11D` ($\delta = 8$) via kernel-checked Frobenius-squaring and Bézout quotient
   witnesses (`0` `native_decide`).
-/

private lemma two_pow_mul_sub_one_dvd (d q : ℕ) :
    (2 ^ d - 1) ∣ (2 ^ (d * q) - 1) := by
  induction q with
  | zero => simp
  | succ q ih =>
    have h1 : 1 ≤ 2 ^ d := Nat.one_le_two_pow
    have h2 : 1 ≤ 2 ^ (d * q) := Nat.one_le_two_pow
    have heq : 2 ^ (d * (q + 1)) = 2 ^ (d * q) * 2 ^ d := by
      rw [Nat.mul_add, Nat.mul_one, Nat.pow_add]
    have hsplit :
        2 ^ (d * (q + 1)) - 1 = (2 ^ (d * q) - 1) * 2 ^ d + (2 ^ d - 1) := by
      rw [heq]
      have hmul : (2 ^ (d * q) - 1) * 2 ^ d = 2 ^ (d * q) * 2 ^ d - 2 ^ d :=
        Nat.sub_one_mul (2 ^ (d * q)) (2 ^ d)
      have hge : 2 ^ d ≤ 2 ^ (d * q) * 2 ^ d := Nat.le_mul_of_pos_left _ h2
      omega
    rw [hsplit]
    exact dvd_add (dvd_mul_of_dvd_left ih _) dvd_rfl

private lemma dvd_of_two_pow_sub_one_dvd {d δ : ℕ} (hd : 1 ≤ d)
    (hdvd : (2 ^ d - 1) ∣ (2 ^ δ - 1)) : d ∣ δ := by
  have hd_pos : 0 < d := by omega
  have hdiv : δ = d * (δ / d) + δ % d := (Nat.div_add_mod δ d).symm
  have h1 : 1 ≤ 2 ^ (d * (δ / d)) := Nat.one_le_two_pow
  have h2 : 1 ≤ 2 ^ (δ % d) := Nat.one_le_two_pow
  have heq : 2 ^ δ = 2 ^ (d * (δ / d)) * 2 ^ (δ % d) := by
    conv_lhs => rw [hdiv]
    exact Nat.pow_add 2 _ _
  have hsplit :
      2 ^ δ - 1 = (2 ^ (d * (δ / d)) - 1) * 2 ^ (δ % d) + (2 ^ (δ % d) - 1) := by
    rw [heq]
    have hmul : (2 ^ (d * (δ / d)) - 1) * 2 ^ (δ % d) =
        2 ^ (d * (δ / d)) * 2 ^ (δ % d) - 2 ^ (δ % d) :=
      Nat.sub_one_mul _ _
    have hge : 2 ^ (δ % d) ≤ 2 ^ (d * (δ / d)) * 2 ^ (δ % d) :=
      Nat.le_mul_of_pos_left _ h1
    omega
  rw [hsplit] at hdvd
  have hleft : (2 ^ d - 1) ∣ (2 ^ (d * (δ / d)) - 1) * 2 ^ (δ % d) :=
    dvd_mul_of_dvd_left (two_pow_mul_sub_one_dvd d (δ / d)) _
  have hrem : (2 ^ d - 1) ∣ (2 ^ (δ % d) - 1) :=
    (Nat.dvd_add_right hleft).mp hdvd
  have hlt_mod : δ % d < d := Nat.mod_lt δ hd_pos
  have hpow_lt : 2 ^ (δ % d) - 1 < 2 ^ d - 1 := by
    have hstrict : 2 ^ (δ % d) < 2 ^ d :=
      (Nat.pow_lt_pow_iff_right (by decide : 1 < 2)).mpr hlt_mod
    omega
  have hzero : 2 ^ (δ % d) - 1 = 0 := Nat.eq_zero_of_dvd_of_lt hrem hpow_lt
  have hmod_zero : δ % d = 0 := by
    by_contra hne
    have hge : 1 ≤ δ % d := Nat.pos_of_ne_zero hne
    have hp : 2 ^ 1 ≤ 2 ^ (δ % d) := Nat.pow_le_pow_right (by decide) hge
    omega
  exact Nat.dvd_of_mod_eq_zero hmod_zero

lemma zmod2_sq_id (c : ZMod 2) : c ^ 2 = c := by
  fin_cases c <;> rfl

lemma char2_add_self_eq_zero {R : Type*} [CommRing R] [Algebra (ZMod 2) R] (x : R) :
    x + x = 0 := by
  have h2 : (algebraMap (ZMod 2) R) (1 + 1) = 0 := by
    have : (1 + 1 : ZMod 2) = 0 := rfl
    rw [this, map_zero]
  calc
    x + x = (1 + 1 : R) * x := by ring
    _ = (algebraMap (ZMod 2) R (1 + 1)) * x := by simp
    _ = 0 := by rw [h2, zero_mul]

lemma char2_sub_eq_add {R : Type*} [CommRing R] [Algebra (ZMod 2) R] (x y : R) :
    x - y = x + y := by
  have hy : -y = y := by
    calc
      -y = -y + (y + y) := by rw [char2_add_self_eq_zero, add_zero]
      _ = y := by ring
  rw [sub_eq_add_neg, hy]

lemma char2_add_sq {R : Type*} [CommRing R] [Algebra (ZMod 2) R] (x y : R) :
    (x + y) ^ 2 = x ^ 2 + y ^ 2 := by
  calc
    (x + y) ^ 2 = x ^ 2 + y ^ 2 + (x * y + x * y) := by ring
    _ = x ^ 2 + y ^ 2 + 0 := by rw [char2_add_self_eq_zero (x * y)]
    _ = x ^ 2 + y ^ 2 := add_zero _

lemma char2_pow_two_pow_add {R : Type*} [CommRing R] [Algebra (ZMod 2) R]
    (k : ℕ) (x y : R) :
    (x + y) ^ (2 ^ k) = x ^ (2 ^ k) + y ^ (2 ^ k) := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [Nat.pow_succ, pow_mul, ih, char2_add_sq, ← pow_mul, ← pow_mul]

lemma char2_pow_two_pow_algebraMap {R : Type*} [CommRing R] [Algebra (ZMod 2) R]
    (k : ℕ) (c : ZMod 2) :
    (algebraMap (ZMod 2) R c) ^ (2 ^ k) = algebraMap (ZMod 2) R c := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [Nat.pow_succ, pow_mul, ih, ← map_pow, zmod2_sq_id]

lemma poly_eval_pow_two_pow {R : Type*} [CommRing R] [Algebra (ZMod 2) R]
    (P : Polynomial (ZMod 2)) (α : R) (k : ℕ) :
    (Polynomial.aeval α P) ^ (2 ^ k) = Polynomial.aeval (α ^ (2 ^ k)) P := by
  induction P using Polynomial.induction_on' with
  | add p q ihp ihq =>
    rw [map_add, char2_pow_two_pow_add, ihp, ihq, map_add]
  | monomial n c =>
    simp only [Polynomial.aeval_monomial, mul_pow, char2_pow_two_pow_algebraMap]
    rw [← pow_mul, mul_comm n (2 ^ k), pow_mul]

private lemma iter_pow_card_self {L : Type*} [Field L] (α : L) {d : ℕ}
    (hcard : α ^ (2 ^ d) = α) (t : ℕ) :
    α ^ (2 ^ (d * t)) = α := by
  induction t with
  | zero => simp
  | succ t ih =>
    have hmul : 2 ^ (d * (t + 1)) = 2 ^ (d * t) * 2 ^ d := by
      rw [Nat.mul_add, Nat.mul_one, Nat.pow_add]
    rw [hmul, pow_mul, ih, hcard]

/-- **Rabin's Irreducibility Criterion over $\mathbb{F}_2[X]$ (Rabin 1980).**
A monic polynomial $g \in \mathbb{F}_2[X]$ of degree $\delta \ge 1$ is irreducible over
$\mathbb{F}_2$ whenever $g \mid (X^{2^\delta} + X)$ and $\gcd(g, X^{2^{\delta/q}} + X) = 1$ for
every prime divisor $q \mid \delta$. -/
theorem rabin_irreducibility_criterion_f2
    (g : Polynomial (ZMod 2)) (hg_monic : g.Monic) (hdeg : 1 ≤ g.natDegree)
    (hfrob : g ∣ (Polynomial.X ^ (2 ^ g.natDegree) + Polynomial.X))
    (hprimes : ∀ q : ℕ, Nat.Prime q → q ∣ g.natDegree →
      IsCoprime g (Polynomial.X ^ (2 ^ (g.natDegree / q)) + Polynomial.X)) :
    Irreducible g := by
  by_contra hnot_irr
  have hg_ne : g ≠ 0 := hg_monic.ne_zero
  have hg_nunit : ¬ IsUnit g := by
    intro hu
    have h0 := Polynomial.natDegree_eq_zero_of_isUnit hu
    omega
  obtain ⟨h, hh_irr, hh_dvd⟩ := WfDvdMonoid.exists_irreducible_factor hg_nunit hg_ne
  set δ := g.natDegree
  set d := h.natDegree
  have hd_pos : 1 ≤ d := by
    by_contra h0
    have hd0 : h.natDegree = 0 := by omega
    have hc0 : h.coeff 0 ≠ 0 := by
      intro hz
      apply hh_irr.ne_zero
      rw [Polynomial.eq_C_of_natDegree_eq_zero hd0, hz, map_zero]
    apply hh_irr.not_isUnit
    rw [Polynomial.eq_C_of_natDegree_eq_zero hd0]
    exact IsUnit.map Polynomial.C (IsUnit.mk0 _ hc0)
  have hd_le : d ≤ δ := Polynomial.natDegree_le_of_dvd hh_dvd hg_ne
  have hd_lt : d < δ := by
    by_contra hge
    have heq : d = δ := by omega
    rcases hh_dvd with ⟨c, hc_eq⟩
    have hh_ne : h ≠ 0 := hh_irr.ne_zero
    have hc_ne : c ≠ 0 := by
      intro hc0
      rw [hc0, mul_zero] at hc_eq
      exact hg_ne hc_eq
    have hdeg_sum : δ = d + c.natDegree := by
      dsimp [δ, d]
      rw [hc_eq, Polynomial.natDegree_mul hh_ne hc_ne]
    have hc_deg0 : c.natDegree = 0 := by omega
    have hc0_ne : c.coeff 0 ≠ 0 := by
      intro h0
      apply hc_ne
      rw [Polynomial.eq_C_of_natDegree_eq_zero hc_deg0, h0, map_zero]
    have hc_unit : IsUnit c := by
      rw [Polynomial.eq_C_of_natDegree_eq_zero hc_deg0]
      exact IsUnit.map Polynomial.C (IsUnit.mk0 _ hc0_ne)
    have hassoc : Associated h g := ⟨hc_unit.unit, hc_eq.symm⟩
    exact hnot_irr (hassoc.irreducible hh_irr)
  have _instFact : Fact (Irreducible h) := ⟨hh_irr⟩
  let pb := AdjoinRoot.powerBasis hh_irr.ne_zero
  let _instFin : Fintype (AdjoinRoot h) := Fintype.ofEquiv _ pb.basis.equivFun.symm.toEquiv
  have hcard_L : Fintype.card (AdjoinRoot h) = 2 ^ d := by
    have h1 := Fintype.card_congr pb.basis.equivFun.toEquiv
    rw [h1, Fintype.card_fun, ZMod.card, Fintype.card_fin, AdjoinRoot.powerBasis_dim]
  let α : AdjoinRoot h := AdjoinRoot.root h
  have hmk_eq_aeval : ∀ P : Polynomial (ZMod 2),
      AdjoinRoot.mk h P = Polynomial.aeval α P := by
    intro P
    induction P using Polynomial.induction_on' with
    | add p q ihp ihq => simp [ihp, ihq]
    | monomial n c =>
      rw [← Polynomial.C_mul_X_pow_eq_monomial, map_mul, map_pow,
          AdjoinRoot.mk_C, AdjoinRoot.mk_X, map_mul, map_pow,
          Polynomial.aeval_C, Polynomial.aeval_X]
      rfl
  have hα_frob : α ^ (2 ^ δ) = α := by
    have hdvd_h : h ∣ (Polynomial.X ^ (2 ^ δ) + Polynomial.X) := dvd_trans hh_dvd hfrob
    have hmk0 : AdjoinRoot.mk h (Polynomial.X ^ (2 ^ δ) + Polynomial.X) = 0 :=
      AdjoinRoot.mk_eq_zero.mpr hdvd_h
    rw [map_add, map_pow, AdjoinRoot.mk_X] at hmk0
    have hsub : α ^ (2 ^ δ) = α ^ (2 ^ δ) + (α + α) := by
      rw [char2_add_self_eq_zero, add_zero]
    rw [hsub, ← add_assoc, hmk0, zero_add]
  have hall_frob : ∀ z : AdjoinRoot h, z ^ (2 ^ δ) = z := by
    intro z
    induction z using AdjoinRoot.induction_on with
    | ih P =>
      rw [hmk_eq_aeval, poly_eval_pow_two_pow, hα_frob]
  obtain ⟨u, hu_ord⟩ := IsCyclic.exists_ofOrder_eq_natCard (α := (AdjoinRoot h)ˣ)
  have hcard_units : Nat.card (AdjoinRoot h)ˣ = 2 ^ d - 1 := by
    rw [Nat.card_eq_fintype_card, Fintype.card_units, hcard_L]
  have hu_pow : u ^ (2 ^ δ - 1) = 1 := by
    have hpos : 1 ≤ 2 ^ δ := Nat.one_le_two_pow
    have hu_val : ((u : AdjoinRoot h)) ^ (2 ^ δ) = (u : AdjoinRoot h) := hall_frob u
    have hsplit_u : ((u : AdjoinRoot h)) ^ (2 ^ δ - 1) * (u : AdjoinRoot h) =
        1 * (u : AdjoinRoot h) := by
      rw [one_mul, ← pow_succ, Nat.sub_add_cancel hpos, hu_val]
    have hval1 : ((u : AdjoinRoot h)) ^ (2 ^ δ - 1) = 1 :=
      mul_right_cancel₀ u.ne_zero hsplit_u
    exact Units.ext (by simpa using hval1)
  have hdvd_pow : (2 ^ d - 1) ∣ (2 ^ δ - 1) := by
    rw [← hcard_units, ← hu_ord]
    exact orderOf_dvd_iff_pow_eq_one.mpr hu_pow
  have hd_dvd_δ : d ∣ δ := dvd_of_two_pow_sub_one_dvd hd_pos hdvd_pow
  rcases hd_dvd_δ with ⟨m, hm_eq⟩
  have hm_gt1 : 1 < m := by
    by_contra hle
    have : m = 0 ∨ m = 1 := by omega
    rcases this with rfl | rfl <;> omega
  obtain ⟨q, hq_prime, hq_dvd_m⟩ := Nat.exists_prime_and_dvd (by omega : m ≠ 1)
  rcases hq_dvd_m with ⟨t, ht_eq⟩
  have hq_dvd_δ : q ∣ δ := ⟨d * t, by rw [hm_eq, ht_eq]; ring⟩
  have hdiv_eq : δ / q = d * t := by
    have hmul_eq : δ = (d * t) * q := by rw [hm_eq, ht_eq]; ring
    rw [hmul_eq, Nat.mul_div_cancel _ hq_prime.pos]
  have hα_card : α ^ (2 ^ d) = α := by
    rw [← hcard_L]
    exact FiniteField.pow_card α
  have hα_sub : α ^ (2 ^ (δ / q)) = α := by
    rw [hdiv_eq]
    exact iter_pow_card_self α hα_card t
  have hcop : IsCoprime g (Polynomial.X ^ (2 ^ (δ / q)) + Polynomial.X) :=
    hprimes q hq_prime hq_dvd_δ
  rcases hcop with ⟨u_p, v_p, huv⟩
  have hmk1 := congrArg (AdjoinRoot.mk h) huv
  have hmk_g : AdjoinRoot.mk h g = 0 := AdjoinRoot.mk_eq_zero.mpr hh_dvd
  have hmk_sub : AdjoinRoot.mk h (Polynomial.X ^ (2 ^ (δ / q)) + Polynomial.X) = 0 := by
    rw [map_add, map_pow, AdjoinRoot.mk_X, hα_sub, char2_add_self_eq_zero]
  rw [map_add, map_mul, map_mul, hmk_g, hmk_sub, mul_zero, mul_zero, add_zero, map_one] at hmk1
  exact zero_ne_one hmk1

/-! ### Pure-Kernel `BitVec 256` Carry-Less Bridge (`0` `native_decide`, Exposed under `module`) -/

private noncomputable def bvToPoly (w : ℕ) (m : BitVec 256) : Polynomial (ZMod 2) :=
  ∑ i ∈ Finset.range w, if m.getLsbD i then (Polynomial.X : Polynomial (ZMod 2)) ^ i else 0

private def bvClean (w : ℕ) (m : BitVec 256) : Prop :=
  ∀ j : ℕ, w ≤ j → m.getLsbD j = false

private def bvClmul : ℕ → BitVec 256 → BitVec 256 → BitVec 256
  | 0, _, _ => 0#256
  | i + 1, a, b => (bvClmul i a b) ^^^ (if a.getLsbD i then b <<< i else 0#256)

private def bvSquare : ℕ → BitVec 256 → BitVec 256
  | 0, _ => 0#256
  | i + 1, a => (bvSquare i a) ^^^ (if a.getLsbD i then 1#256 <<< (2 * i) else 0#256)

private lemma bvToPoly_zero (w : ℕ) : bvToPoly w 0#256 = 0 := by
  simp [bvToPoly]

private lemma bvToPoly_xor (w : ℕ) (a b : BitVec 256) :
    bvToPoly w (a ^^^ b) = bvToPoly w a + bvToPoly w b := by
  dsimp [bvToPoly]
  rw [← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [BitVec.getLsbD_xor]
  cases a.getLsbD i <;> cases b.getLsbD i <;> simp [char2_add_self_eq_zero]

private lemma bvToPoly_extend {w₁ w₂ : ℕ} {m : BitVec 256}
    (hm : bvClean w₁ m) (hle : w₁ ≤ w₂) :
    bvToPoly w₂ m = bvToPoly w₁ m := by
  dsimp [bvToPoly]
  symm
  refine Finset.sum_subset (Finset.range_mono hle) fun i _ hi1 => ?_
  rw [Finset.mem_range, not_lt] at hi1
  simp [hm i hi1]

private lemma bvClean_zero (w : ℕ) : bvClean w 0#256 := fun _ _ => by simp

private lemma bvClean_mono {w₁ w₂ : ℕ} {m : BitVec 256}
    (hm : bvClean w₁ m) (hle : w₁ ≤ w₂) : bvClean w₂ m :=
  fun j hj => hm j (le_trans hle hj)

private lemma bvClean_xor {w : ℕ} {a b : BitVec 256}
    (ha : bvClean w a) (hb : bvClean w b) : bvClean w (a ^^^ b) := by
  intro j hj
  rw [BitVec.getLsbD_xor, ha j hj, hb j hj]
  rfl

private lemma bvClean_of_ushiftRight {w : ℕ} {m : BitVec 256}
    (h : (m >>> w) == 0#256) : bvClean w m := by
  have hz : m >>> w = 0#256 := beq_iff_eq.mp h
  intro j hj
  by_cases hj256 : j < 256
  · have h1 : (m >>> w).getLsbD (j - w) = false := by rw [hz]; simp
    rw [BitVec.getLsbD_ushiftRight] at h1
    have hlt : j - w < 256 := by omega
    have hadd : w + (j - w) = j := by omega
    simpa [hlt, hadd] using h1
  · exact BitVec.getLsbD_of_ge m j (by omega)

private lemma getLsbD_one_shiftLeft (k i : ℕ) (hk : k < 256) :
    (1#256 <<< k).getLsbD i = decide (i = k) := by
  by_cases hi : i < 256
  · rw [BitVec.getLsbD_shiftLeft]
    by_cases hik : i < k
    · have hne : i ≠ k := by omega
      simp [hi, hik, hne]
    · rcases Nat.eq_zero_or_pos (i - k) with h0 | hpos
      · have hik_eq : i = k := by omega
        subst hik_eq
        simp [hi]
      · have hne : i ≠ k := by omega
        have hbit : (1#256).getLsbD (i - k) = false := by
          change (1 : ℕ).testBit (i - k) = false
          exact Nat.testBit_lt_two_pow ((Nat.pow_lt_pow_iff_right (by decide)).mpr hpos)
        simp [hi, hik, hne, hbit]
  · have hne : i ≠ k := by omega
    rw [BitVec.getLsbD_of_ge _ i (by omega)]
    simp [hne]

private lemma bvToPoly_one_shiftLeft (k w : ℕ) (hk : k < w) (hw : w ≤ 256) :
    bvToPoly w (1#256 <<< k) = Polynomial.X ^ k := by
  dsimp [bvToPoly]
  have hk256 : k < 256 := lt_of_lt_of_le hk hw
  simp_rw [getLsbD_one_shiftLeft k _ hk256]
  simp [Finset.mem_range.mpr hk]

private lemma bvClean_one_shiftLeft (k w : ℕ) (hk : k < w) (hw : w ≤ 256) :
    bvClean w (1#256 <<< k) := by
  intro j hj
  rw [getLsbD_one_shiftLeft k j (lt_of_lt_of_le hk hw)]
  have hne : j ≠ k := by omega
  simp [hne]

private lemma bvClean_shiftLeft {w k : ℕ} {b : BitVec 256} (hb : bvClean w b) :
    bvClean (k + w) (b <<< k) := by
  intro j hj
  by_cases hj256 : j < 256
  · rw [BitVec.getLsbD_shiftLeft]
    have hnot : ¬ (j < k) := by omega
    simp [hj256, hnot, hb (j - k) (by omega)]
  · exact BitVec.getLsbD_of_ge _ j (by omega)

private lemma bvToPoly_shiftLeft (w k : ℕ) (b : BitVec 256) (hw : k + w ≤ 256) :
    bvToPoly (k + w) (b <<< k) = Polynomial.X ^ k * bvToPoly w b := by
  dsimp [bvToPoly]
  rw [Finset.mul_sum, Finset.sum_range_add]
  have hlow : ∑ i ∈ Finset.range k,
      (if (b <<< k).getLsbD i then (Polynomial.X : Polynomial (ZMod 2)) ^ i else 0) = 0 := by
    refine Finset.sum_eq_zero fun i hi => ?_
    rw [Finset.mem_range] at hi
    have hi256 : i < 256 := by omega
    have hbit : (b <<< k).getLsbD i = false := by
      rw [BitVec.getLsbD_shiftLeft]
      simp [hi256, hi]
    simp [hbit]
  rw [hlow, zero_add]
  refine Finset.sum_congr rfl fun j hj => ?_
  rw [Finset.mem_range] at hj
  have hkj256 : k + j < 256 := by omega
  have hnot : ¬ (k + j < k) := by omega
  have hsub : k + j - k = j := by omega
  have hbit : (b <<< k).getLsbD (k + j) = b.getLsbD j := by
    rw [BitVec.getLsbD_shiftLeft]
    simp [hkj256, hnot, hsub]
  rw [hbit]
  cases b.getLsbD j
  · simp
  · simp [pow_add]

private lemma bvClmul_clean :
    ∀ (w₁ w₂ : ℕ) (a b : BitVec 256), bvClean w₂ b → bvClean (w₁ + w₂) (bvClmul w₁ a b)
  | 0, w₂, _, _, _ => by simpa [bvClmul] using bvClean_zero w₂
  | i + 1, w₂, a, b, hb => by
    dsimp [bvClmul]
    refine bvClean_xor (bvClean_mono (bvClmul_clean i w₂ a b hb) (by omega)) ?_
    split_ifs
    · exact bvClean_mono (bvClean_shiftLeft (k := i) hb) (by omega)
    · exact bvClean_zero _

private lemma bvSquare_clean :
    ∀ (w : ℕ) (a : BitVec 256), 2 * w ≤ 256 → bvClean (2 * w) (bvSquare w a)
  | 0, _, _ => bvClean_zero 0
  | i + 1, a, hw => by
    dsimp [bvSquare]
    refine bvClean_xor (bvClean_mono (bvSquare_clean i a (by omega)) (by omega)) ?_
    split_ifs
    · exact bvClean_one_shiftLeft (2 * i) (2 * (i + 1)) (by omega) hw
    · exact bvClean_zero _

private lemma bvToPoly_bvClmul (w₁ w₂ : ℕ) (a b : BitVec 256)
    (hb : bvClean w₂ b) (hw : w₁ + w₂ ≤ 256) :
    bvToPoly (w₁ + w₂) (bvClmul w₁ a b) = bvToPoly w₁ a * bvToPoly w₂ b := by
  induction w₁ with
  | zero => simp [bvClmul, bvToPoly]
  | succ i ih =>
    dsimp [bvClmul]
    rw [bvToPoly_xor]
    have hleft : bvToPoly (i + 1 + w₂) (bvClmul i a b) =
        bvToPoly i a * bvToPoly w₂ b := by
      rw [bvToPoly_extend (bvClmul_clean i w₂ a b hb) (by omega), ih (by omega)]
    have hright :
        bvToPoly (i + 1 + w₂) (if a.getLsbD i then b <<< i else 0#256) =
          (if a.getLsbD i then (Polynomial.X : Polynomial (ZMod 2)) ^ i else 0) *
            bvToPoly w₂ b := by
      split_ifs
      · rw [bvToPoly_extend (bvClean_shiftLeft (k := i) hb) (by omega),
            bvToPoly_shiftLeft w₂ i b (by omega)]
      · simp [bvToPoly_zero]
    rw [hleft, hright]
    dsimp [bvToPoly]
    rw [Finset.sum_range_succ, add_mul]

private lemma bvToPoly_bvSquare (w : ℕ) (a : BitVec 256) (hw : 2 * w ≤ 256) :
    bvToPoly (2 * w) (bvSquare w a) = (bvToPoly w a) ^ 2 := by
  induction w with
  | zero => simp [bvSquare, bvToPoly]
  | succ i ih =>
    dsimp [bvSquare]
    rw [bvToPoly_xor]
    have hleft : bvToPoly (2 * (i + 1)) (bvSquare i a) = (bvToPoly i a) ^ 2 := by
      rw [bvToPoly_extend (bvSquare_clean i a (by omega)) (by omega), ih (by omega)]
    have hright :
        bvToPoly (2 * (i + 1)) (if a.getLsbD i then 1#256 <<< (2 * i) else 0#256) =
          (if a.getLsbD i then (Polynomial.X : Polynomial (ZMod 2)) ^ i else 0) ^ 2 := by
      split_ifs
      · rw [bvToPoly_one_shiftLeft (2 * i) (2 * (i + 1)) (by omega) hw, ← pow_mul, mul_comm]
      · simp [bvToPoly_zero]
    rw [hleft, hright]
    have hsum : bvToPoly (i + 1) a =
        bvToPoly i a + (if a.getLsbD i then (Polynomial.X : Polynomial (ZMod 2)) ^ i else 0) := by
      dsimp [bvToPoly]
      exact Finset.sum_range_succ _ i
    rw [hsum, char2_add_sq]

private def bvDivModAux (deg : ℕ) (g : BitVec 256) : ℕ → BitVec 256 → BitVec 256 → BitVec 256 × BitVec 256
  | 0, q, r => (q, r)
  | k + 1, q, r =>
    if r.getLsbD (deg + k) then
      bvDivModAux deg g k (q ||| (1#256 <<< k)) (r ^^^ (g <<< k))
    else
      bvDivModAux deg g k q r

private def bvSqStep (deg : ℕ) (g s : BitVec 256) : Bool × BitVec 256 :=
  let sq := bvSquare deg s
  let (q, r) := bvDivModAux deg g deg 0#256 sq
  let ok := ((r >>> deg) == 0#256) && ((sq ^^^ r) == bvClmul deg q g)
  (ok, r)

private def bvFrobRun (deg : ℕ) (g : BitVec 256) : ℕ → BitVec 256 → Bool × BitVec 256
  | 0, s => (true, s)
  | k + 1, s =>
    let (ok1, s1) := bvSqStep deg g s
    if ok1 then bvFrobRun deg g k s1 else (false, 0#256)

private def checkBvBezout (deg : ℕ) (g sm u v : BitVec 256) : Bool :=
  ((u >>> deg) == 0#256) && ((v >>> deg) == 0#256) &&
    (((bvClmul deg u g) ^^^ (bvClmul deg v (sm ^^^ 2#256))) == 1#256)

private lemma bvSqStep_sound {deg : ℕ} {g s r : BitVec 256}
    (hdeg_ub : 2 * deg + 1 ≤ 256) (hg_cl : bvClean (deg + 1) g)
    (hstep : bvSqStep deg g s = (true, r)) :
    bvClean deg r ∧
    bvToPoly (deg + 1) g ∣ ((bvToPoly deg s) ^ 2 + bvToPoly deg r) := by
  dsimp [bvSqStep] at hstep
  set sq := bvSquare deg s
  set qr := bvDivModAux deg g deg 0#256 sq
  have hok : (((qr.2 >>> deg) == 0#256) &&
      ((sq ^^^ qr.2) == bvClmul deg qr.1 g)) = true := (Prod.mk.inj hstep).1
  have hr_eq : qr.2 = r := (Prod.mk.inj hstep).2
  rw [hr_eq] at hok
  rcases Bool.and_eq_true_iff.mp hok with ⟨hr_cl_b, heq_b⟩
  have hr_cl : bvClean deg r := bvClean_of_ushiftRight hr_cl_b
  have heq : (sq ^^^ r) = bvClmul deg qr.1 g := beq_iff_eq.mp heq_b
  refine ⟨hr_cl, bvToPoly deg qr.1, ?_⟩
  have h1 := congrArg (bvToPoly (2 * deg + 1)) heq
  rw [bvToPoly_xor] at h1
  have hsq_poly : bvToPoly (2 * deg + 1) sq = (bvToPoly deg s) ^ 2 := by
    rw [bvToPoly_extend (bvSquare_clean deg s (by omega)) (by omega),
        bvToPoly_bvSquare deg s (by omega)]
  have hr_poly : bvToPoly (2 * deg + 1) r = bvToPoly deg r :=
    bvToPoly_extend hr_cl (by omega)
  have hrhs_poly :
      bvToPoly (2 * deg + 1) (bvClmul deg qr.1 g) =
        bvToPoly (deg + 1) g * bvToPoly deg qr.1 := by
    rw [show 2 * deg + 1 = deg + (deg + 1) by omega,
        bvToPoly_bvClmul deg (deg + 1) qr.1 g hg_cl (by omega), mul_comm]
  rw [hsq_poly, hr_poly, hrhs_poly] at h1
  exact h1

private lemma bvFrobRun_sound {deg : ℕ} {g : BitVec 256}
    (hdeg_ub : 2 * deg + 1 ≤ 256) (hg_cl : bvClean (deg + 1) g) :
    ∀ (k : ℕ) (s r : BitVec 256), bvClean deg s →
      bvFrobRun deg g k s = (true, r) →
      bvClean deg r ∧
      bvToPoly (deg + 1) g ∣ ((bvToPoly deg s) ^ (2 ^ k) + bvToPoly deg r)
  | 0, s, r, hs_cl, hrun => by
    dsimp [bvFrobRun] at hrun
    have hsr : s = r := (Prod.mk.inj hrun).2
    subst hsr
    refine ⟨hs_cl, ?_⟩
    simp [char2_add_self_eq_zero]
  | k + 1, s, r, _, hrun => by
    dsimp [bvFrobRun] at hrun
    cases hstep : bvSqStep deg g s with
    | mk ok1 s1 =>
      rw [hstep] at hrun
      cases ok1 with
      | false => simp at hrun
      | true =>
        simp only [↓reduceIte] at hrun
        rcases bvSqStep_sound hdeg_ub hg_cl hstep with ⟨hs1_cl, hdvd1⟩
        rcases bvFrobRun_sound hdeg_ub hg_cl k s1 r hs1_cl hrun with ⟨hr_cl, hdvd2⟩
        refine ⟨hr_cl, ?_⟩
        have hdvd1_pow :
            bvToPoly (deg + 1) g ∣
              ((bvToPoly deg s) ^ 2 + bvToPoly deg s1) ^ (2 ^ k) := by
          clear hrun hs1_cl hr_cl hdvd2 hstep
          induction k with
          | zero => simpa using hdvd1
          | succ k ih =>
            rw [Nat.pow_succ, pow_mul]
            rcases ih with ⟨c, hc⟩
            exact ⟨bvToPoly (deg + 1) g * c ^ 2, by rw [hc]; ring⟩
        rw [char2_pow_two_pow_add, ← pow_mul, ← Nat.pow_succ'] at hdvd1_pow
        have hsum := dvd_add hdvd1_pow hdvd2
        have hcancel :
            ((bvToPoly deg s) ^ (2 ^ (k + 1)) + (bvToPoly deg s1) ^ (2 ^ k)) +
              ((bvToPoly deg s1) ^ (2 ^ k) + bvToPoly deg r) =
            (bvToPoly deg s) ^ (2 ^ (k + 1)) + bvToPoly deg r := by
          calc
            ((bvToPoly deg s) ^ (2 ^ (k + 1)) + (bvToPoly deg s1) ^ (2 ^ k)) +
                ((bvToPoly deg s1) ^ (2 ^ k) + bvToPoly deg r)
              = (bvToPoly deg s) ^ (2 ^ (k + 1)) + bvToPoly deg r +
                  ((bvToPoly deg s1) ^ (2 ^ k) + (bvToPoly deg s1) ^ (2 ^ k)) := by ring
            _ = (bvToPoly deg s) ^ (2 ^ (k + 1)) + bvToPoly deg r := by
                  rw [char2_add_self_eq_zero, add_zero]
        rwa [hcancel] at hsum

private lemma checkBvBezout_sound {deg m : ℕ} {g sm u v : BitVec 256}
    (hdeg2 : 2 ≤ deg) (hdeg_ub : 2 * deg + 1 ≤ 256)
    (hg_cl_b : (g >>> (deg + 1)) == 0#256)
    (hfrob_m : bvFrobRun deg g m 2#256 = (true, sm))
    (hbez : checkBvBezout deg g sm u v = true) :
    IsCoprime (bvToPoly (deg + 1) g) (Polynomial.X ^ (2 ^ m) + Polynomial.X) := by
  have hg_cl : bvClean (deg + 1) g := bvClean_of_ushiftRight hg_cl_b
  have h2_eq : (2#256 : BitVec 256) = 1#256 <<< 1 := rfl
  have h2_cl : bvClean deg 2#256 := by
    rw [h2_eq]; exact bvClean_one_shiftLeft 1 deg (by omega) (by omega)
  have hX : bvToPoly deg 2#256 = Polynomial.X := by
    rw [h2_eq]; simpa using bvToPoly_one_shiftLeft 1 deg (by omega) (by omega)
  rcases bvFrobRun_sound hdeg_ub hg_cl m 2#256 sm h2_cl hfrob_m with ⟨hsm_cl, hdvd_m⟩
  rw [hX] at hdvd_m
  dsimp [checkBvBezout] at hbez
  rcases Bool.and_eq_true_iff.mp hbez with ⟨_, heq_b⟩
  have heq : ((bvClmul deg u g) ^^^ (bvClmul deg v (sm ^^^ 2#256))) = 1#256 :=
    beq_iff_eq.mp heq_b
  have hsm2_cl : bvClean deg (sm ^^^ 2#256) := bvClean_xor hsm_cl h2_cl
  have h1 := congrArg (bvToPoly (2 * deg + 1)) heq
  have hone : bvToPoly (2 * deg + 1) 1#256 = 1 := by
    have h1_eq : (1#256 : BitVec 256) = 1#256 <<< 0 := rfl
    rw [h1_eq]; simpa using bvToPoly_one_shiftLeft 0 (2 * deg + 1) (by omega) hdeg_ub
  rw [bvToPoly_xor, hone] at h1
  have hl1 :
      bvToPoly (2 * deg + 1) (bvClmul deg u g) =
        bvToPoly deg u * bvToPoly (deg + 1) g := by
    rw [show 2 * deg + 1 = deg + (deg + 1) by omega]
    exact bvToPoly_bvClmul deg (deg + 1) u g hg_cl (by omega)
  have hl2 :
      bvToPoly (2 * deg + 1) (bvClmul deg v (sm ^^^ 2#256)) =
        bvToPoly deg v * (bvToPoly deg sm + Polynomial.X) := by
    rw [bvToPoly_extend (bvClmul_clean deg deg v _ hsm2_cl) (by omega),
        bvToPoly_bvClmul deg deg v (sm ^^^ 2#256) hsm2_cl (by omega),
        bvToPoly_xor, hX]
  rw [hl1, hl2] at h1
  rcases hdvd_m with ⟨c, hc⟩
  refine ⟨bvToPoly deg u + bvToPoly deg v * c, bvToPoly deg v, ?_⟩
  have hsub_sm :
      bvToPoly deg sm + Polynomial.X =
        (Polynomial.X ^ (2 ^ m) + Polynomial.X) + bvToPoly (deg + 1) g * c := by
    calc
      bvToPoly deg sm + Polynomial.X
        = bvToPoly deg sm + Polynomial.X +
            (Polynomial.X ^ (2 ^ m) + Polynomial.X ^ (2 ^ m)) := by
              rw [char2_add_self_eq_zero, add_zero]
      _ = (Polynomial.X ^ (2 ^ m) + Polynomial.X) +
            (Polynomial.X ^ (2 ^ m) + bvToPoly deg sm) := by ring
      _ = (Polynomial.X ^ (2 ^ m) + Polynomial.X) + bvToPoly (deg + 1) g * c := by rw [hc]
  calc
    (bvToPoly deg u + bvToPoly deg v * c) * bvToPoly (deg + 1) g +
        bvToPoly deg v * (Polynomial.X ^ (2 ^ m) + Polynomial.X)
      = bvToPoly deg u * bvToPoly (deg + 1) g +
          bvToPoly deg v *
            ((Polynomial.X ^ (2 ^ m) + Polynomial.X) + bvToPoly (deg + 1) g * c) := by ring
    _ = bvToPoly deg u * bvToPoly (deg + 1) g +
          bvToPoly deg v * (bvToPoly deg sm + Polynomial.X) := by rw [← hsub_sm]
    _ = 1 := h1

private lemma bvFrobFull_sound {deg : ℕ} {g : BitVec 256}
    (hdeg2 : 2 ≤ deg) (hdeg_ub : 2 * deg + 1 ≤ 256)
    (hg_cl_b : (g >>> (deg + 1)) == 0#256)
    (hfrob : bvFrobRun deg g deg 2#256 = (true, 2#256)) :
    bvToPoly (deg + 1) g ∣ (Polynomial.X ^ (2 ^ deg) + Polynomial.X) := by
  have hg_cl : bvClean (deg + 1) g := bvClean_of_ushiftRight hg_cl_b
  have h2_eq : (2#256 : BitVec 256) = 1#256 <<< 1 := rfl
  have h2_cl : bvClean deg 2#256 := by
    rw [h2_eq]; exact bvClean_one_shiftLeft 1 deg (by omega) (by omega)
  have hX : bvToPoly deg 2#256 = Polynomial.X := by
    rw [h2_eq]; simpa using bvToPoly_one_shiftLeft 1 deg (by omega) (by omega)
  rcases bvFrobRun_sound hdeg_ub hg_cl deg 2#256 2#256 h2_cl hfrob with ⟨_, hdvd⟩
  rwa [hX] at hdvd

private lemma monic_and_natDegree_of_add_lt {d : ℕ} {low : Polynomial (ZMod 2)}
    (hlow : low.natDegree < d) :
    (Polynomial.X ^ d + low).Monic ∧ (Polynomial.X ^ d + low).natDegree = d := by
  have hdegX : (Polynomial.X ^ d : Polynomial (ZMod 2)).natDegree = d :=
    Polynomial.natDegree_X_pow d
  have hmonX : (Polynomial.X ^ d : Polynomial (ZMod 2)).Monic :=
    Polynomial.monic_X_pow d
  have hdeg_eq : (Polynomial.X ^ d : Polynomial (ZMod 2)).degree = d :=
    Polynomial.degree_X_pow d
  have hlt : low.degree < (Polynomial.X ^ d : Polynomial (ZMod 2)).degree := by
    by_cases h0 : low = 0
    · subst h0
      rw [Polynomial.degree_zero, hdeg_eq]
      exact WithBot.bot_lt_coe d
    · rw [Polynomial.degree_eq_natDegree h0, hdeg_eq]
      exact WithBot.coe_lt_coe.mpr hlow
  exact ⟨Polynomial.Monic.add_of_left hmonX hlt,
    (Polynomial.natDegree_add_eq_left_of_degree_lt hlt).trans hdegX⟩

private lemma natDegree_sum_lt_of_terms {d : ℕ}
    (p q : Polynomial (ZMod 2)) (hp : p.natDegree < d) (hq : q.natDegree < d) :
    (p + q).natDegree < d :=
  lt_of_le_of_lt (Polynomial.natDegree_add_le p q) (max_lt hp hq)

private lemma prime_dvd_pow_two_mul_prime {q k p : ℕ}
    (hq : Nat.Prime q) (hp : Nat.Prime p) (hdvd : q ∣ 2 ^ k * p) :
    q = 2 ∨ q = p := by
  rcases hq.dvd_mul.mp hdvd with h2 | hp'
  · left
    have hq2 := hq.dvd_of_dvd_pow h2
    exact (Nat.dvd_prime Nat.prime_two).mp hq2 |>.resolve_left hq.ne_one
  · right
    exact (Nat.dvd_prime hp).mp hp' |>.resolve_left hq.ne_one

private lemma prime_dvd_pow_two {q k : ℕ}
    (hq : Nat.Prime q) (hdvd : q ∣ 2 ^ k) : q = 2 := by
  have hq2 := hq.dvd_of_dvd_pow hdvd
  exact (Nat.dvd_prime Nat.prime_two).mp hq2 |>.resolve_left hq.ne_one

private lemma prime_dvd_72 {q : ℕ} (hq : Nat.Prime q) (hdvd : q ∣ 72) :
    q = 2 ∨ q = 3 := by
  have h72 : 72 = 2 ^ 3 * 3 ^ 2 := by norm_num
  rw [h72] at hdvd
  rcases hq.dvd_mul.mp hdvd with h2 | h3
  · exact Or.inl (prime_dvd_pow_two hq h2)
  · right
    have hq3 := hq.dvd_of_dvd_pow h3
    exact (Nat.dvd_prime (by decide : Nat.Prime 3)).mp hq3 |>.resolve_left hq.ne_one

section CertEval
set_option maxRecDepth 40000
set_option maxHeartbeats 3200000

private lemma bv_mask_eq_poly_5 (w k4 k3 k2 k1 : ℕ) (hw : w ≤ 256)
    (h4 : k4 < w) (h3 : k3 < w) (h2 : k2 < w) (h1 : k1 < w) (h0 : 0 < w) :
    bvToPoly w (((((1#256 <<< k4) ^^^ (1#256 <<< k3)) ^^^ (1#256 <<< k2)) ^^^ (1#256 <<< k1)) ^^^ (1#256 <<< 0)) =
      Polynomial.X ^ k4 + Polynomial.X ^ k3 + Polynomial.X ^ k2 + Polynomial.X ^ k1 + 1 := by
  simp only [bvToPoly_xor,
    bvToPoly_one_shiftLeft k4 w h4 hw, bvToPoly_one_shiftLeft k3 w h3 hw,
    bvToPoly_one_shiftLeft k2 w h2 hw, bvToPoly_one_shiftLeft k1 w h1 hw,
    bvToPoly_one_shiftLeft 0 w h0 hw, pow_zero]

private lemma bv_mask_eq_poly_7 (w k6 k5 k4 k3 k2 k1 : ℕ) (hw : w ≤ 256)
    (h6 : k6 < w) (h5 : k5 < w) (h4 : k4 < w) (h3 : k3 < w) (h2 : k2 < w) (h1 : k1 < w) (h0 : 0 < w) :
    bvToPoly w
      (((((((1#256 <<< k6) ^^^ (1#256 <<< k5)) ^^^ (1#256 <<< k4)) ^^^ (1#256 <<< k3)) ^^^ (1#256 <<< k2)) ^^^ (1#256 <<< k1)) ^^^ (1#256 <<< 0)) =
      Polynomial.X ^ k6 + Polynomial.X ^ k5 + Polynomial.X ^ k4 +
        Polynomial.X ^ k3 + Polynomial.X ^ k2 + Polynomial.X ^ k1 + 1 := by
  simp only [bvToPoly_xor,
    bvToPoly_one_shiftLeft k6 w h6 hw, bvToPoly_one_shiftLeft k5 w h5 hw,
    bvToPoly_one_shiftLeft k4 w h4 hw, bvToPoly_one_shiftLeft k3 w h3 hw,
    bvToPoly_one_shiftLeft k2 w h2 hw, bvToPoly_one_shiftLeft k1 w h1 hw,
    bvToPoly_one_shiftLeft 0 w h0 hw, pow_zero]

private lemma low5_deg_lt {d a b c : ℕ} (ha : a < d) (hb : b < d) (hc : c < d) (h0 : 0 < d) :
    (Polynomial.X ^ a + Polynomial.X ^ b + Polynomial.X ^ c + (1 : Polynomial (ZMod 2))).natDegree < d := by
  refine natDegree_sum_lt_of_terms _ _ ?_ (by simpa using h0)
  refine natDegree_sum_lt_of_terms _ _ ?_ (by simpa [Polynomial.natDegree_X_pow] using hc)
  exact natDegree_sum_lt_of_terms _ _
    (by simpa [Polynomial.natDegree_X_pow] using ha)
    (by simpa [Polynomial.natDegree_X_pow] using hb)

private lemma low7_deg_lt {d a b c e f : ℕ}
    (ha : a < d) (hb : b < d) (hc : c < d) (he : e < d) (hf : f < d) (h0 : 0 < d) :
    (Polynomial.X ^ a + Polynomial.X ^ b + Polynomial.X ^ c +
      Polynomial.X ^ e + Polynomial.X ^ f + (1 : Polynomial (ZMod 2))).natDegree < d := by
  refine natDegree_sum_lt_of_terms _ _ ?_ (by simpa using h0)
  refine natDegree_sum_lt_of_terms _ _ ?_ (by simpa [Polynomial.natDegree_X_pow] using hf)
  refine natDegree_sum_lt_of_terms _ _ ?_ (by simpa [Polynomial.natDegree_X_pow] using he)
  refine natDegree_sum_lt_of_terms _ _ ?_ (by simpa [Polynomial.natDegree_X_pow] using hc)
  exact natDegree_sum_lt_of_terms _ _
    (by simpa [Polynomial.natDegree_X_pow] using ha)
    (by simpa [Polynomial.natDegree_X_pow] using hb)

/-- Standard byte-field Reed–Solomon polynomial $g_8(X) = X^8 + X^4 + X^3 + X^2 + 1$ (`0x11D`)
is monic of degree $8$ and irreducible over $\mathbb{F}_2$. -/
theorem rsBytePoly8_monic_deg_and_irreducible :
    rsBytePoly8.Monic ∧ rsBytePoly8.natDegree = 8 ∧ Irreducible rsBytePoly8 := by
  have hrewrite : rsBytePoly8 =
      Polynomial.X ^ 8 + (Polynomial.X ^ 4 + Polynomial.X ^ 3 + Polynomial.X ^ 2 + 1) := by
    simp only [rsBytePoly8]; ring
  have hmd : rsBytePoly8.Monic ∧ rsBytePoly8.natDegree = 8 := by
    rw [hrewrite]
    exact monic_and_natDegree_of_add_lt (low5_deg_lt (by decide) (by decide) (by decide) (by decide))
  refine ⟨hmd.1, hmd.2, ?_⟩
  let g : BitVec 256 := (1#256 <<< 8) ||| 0x1D#256
  have hpoly : bvToPoly 9 g = rsBytePoly8 := by
    have hg : g = (((((1#256 <<< 8) ^^^ (1#256 <<< 4)) ^^^ (1#256 <<< 3)) ^^^ (1#256 <<< 2)) ^^^ (1#256 <<< 0)) := by decide
    rw [hg, bv_mask_eq_poly_5 9 8 4 3 2 (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)]
    rfl
  apply rabin_irreducibility_criterion_f2 rsBytePoly8 hmd.1 (by omega)
  · rw [hmd.2, ← hpoly]
    exact bvFrobFull_sound (by decide) (by decide) (by decide) (by decide : bvFrobRun 8 g 8 2#256 = (true, 2#256))
  · intro q hq hdvd
    rw [hmd.2] at hdvd ⊢
    have hq2 : q = 2 := prime_dvd_pow_two (k := 3) hq hdvd
    subst hq2
    rw [show 8 / 2 = 4 by decide, ← hpoly]
    exact checkBvBezout_sound (by decide) (by decide) (by decide)
      (by decide : bvFrobRun 8 g 4 2#256 = (true, 0x4c#256))
      (by decide : checkBvBezout 8 g 0x4c#256 0x13#256 0x45#256 = true)

/-- **Kernel-Certified Irreducibility of All Eight Wirehair V3 Extension Moduli (`56..112` Bits).**
For every active Wirehair V3 lane width $t \in \{7, 8, 9, 10, 11, 12, 13, 14\}$ (combining the
main 8-byte $\mathbb{F}_{2^{64}}$ strip modulus `0x1B` at $t = 8$ with all seven unpadded `S-TAIL`
moduli `wh3_tail_low_poly(t)`), `wh3LanePoly t` is monic of exact degree $8 t$ and irreducible
over $\mathbb{F}_2$ (`0` `native_decide`). -/
theorem wh3_all_eight_extension_polys_irreducible :
    ∀ t ∈ wh3AllLaneWidths,
      (wh3LanePoly t).Monic ∧
      (wh3LanePoly t).natDegree = 8 * t ∧
      Irreducible (wh3LanePoly t) := by
  intro t ht
  simp only [wh3AllLaneWidths, Finset.mem_insert, Finset.mem_singleton] at ht
  rcases ht with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl
  · -- t = 7 (deg 56, 0x95)
    have hrw : wh3LanePoly 7 =
        Polynomial.X ^ 56 + (Polynomial.X ^ 7 + Polynomial.X ^ 4 + Polynomial.X ^ 2 + 1) := by
      simp only [wh3LanePoly]; ring
    have hmd : (wh3LanePoly 7).Monic ∧ (wh3LanePoly 7).natDegree = 56 := by
      rw [hrw]; exact monic_and_natDegree_of_add_lt (low5_deg_lt (by decide) (by decide) (by decide) (by decide))
    refine ⟨hmd.1, hmd.2, ?_⟩
    let g : BitVec 256 := (1#256 <<< 56) ||| 0x95#256
    have hpoly : bvToPoly 57 g = wh3LanePoly 7 := by
      have hg : g = (((((1#256 <<< 56) ^^^ (1#256 <<< 7)) ^^^ (1#256 <<< 4)) ^^^ (1#256 <<< 2)) ^^^ (1#256 <<< 0)) := by decide
      rw [hg, bv_mask_eq_poly_5 57 56 7 4 2 (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)]; rfl
    apply rabin_irreducibility_criterion_f2 _ hmd.1 (by omega)
    · rw [hmd.2, ← hpoly]
      exact bvFrobFull_sound (by decide) (by decide) (by decide) (by decide : bvFrobRun 56 g 56 2#256 = (true, 2#256))
    · intro q hq hdvd
      rw [hmd.2] at hdvd ⊢
      rcases prime_dvd_pow_two_mul_prime (k := 3) (p := 7) hq (by decide) hdvd with rfl | rfl
      · rw [show 56 / 2 = 28 by decide, ← hpoly]
        exact checkBvBezout_sound (by decide) (by decide) (by decide)
          (by decide : bvFrobRun 56 g 28 2#256 = (true, 0x14b0ca518b6392#256))
          (by decide : checkBvBezout 56 g 0x14b0ca518b6392#256 0x8c81f6bb4adc5#256 0xa07b82ac8b0c40#256 = true)
      · rw [show 56 / 7 = 8 by decide, ← hpoly]
        exact checkBvBezout_sound (by decide) (by decide) (by decide)
          (by decide : bvFrobRun 56 g 8 2#256 = (true, 0x1010100000950#256))
          (by decide : checkBvBezout 56 g 0x1010100000950#256 0x7748f2e30b99#256 0x773fba66d4ff86#256 = true)
  · -- t = 8 (deg 64, 0x1B)
    have hrw : wh3LanePoly 8 =
        Polynomial.X ^ 64 + (Polynomial.X ^ 4 + Polynomial.X ^ 3 + Polynomial.X ^ 1 + 1) := by
      simp only [wh3LanePoly]; ring
    have hmd : (wh3LanePoly 8).Monic ∧ (wh3LanePoly 8).natDegree = 64 := by
      rw [hrw]; exact monic_and_natDegree_of_add_lt (low5_deg_lt (by decide) (by decide) (by decide) (by decide))
    refine ⟨hmd.1, hmd.2, ?_⟩
    let g : BitVec 256 := (1#256 <<< 64) ||| 0x1B#256
    have hpoly : bvToPoly 65 g = wh3LanePoly 8 := by
      have hg : g = (((((1#256 <<< 64) ^^^ (1#256 <<< 4)) ^^^ (1#256 <<< 3)) ^^^ (1#256 <<< 1)) ^^^ (1#256 <<< 0)) := by decide
      rw [hg, bv_mask_eq_poly_5 65 64 4 3 1 (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)]
      simp [wh3LanePoly]
    apply rabin_irreducibility_criterion_f2 _ hmd.1 (by omega)
    · rw [hmd.2, ← hpoly]
      exact bvFrobFull_sound (by decide) (by decide) (by decide) (by decide : bvFrobRun 64 g 64 2#256 = (true, 2#256))
    · intro q hq hdvd
      rw [hmd.2] at hdvd ⊢
      have hq2 : q = 2 := prime_dvd_pow_two (k := 6) hq hdvd
      subst hq2
      rw [show 64 / 2 = 32 by decide, ← hpoly]
      exact checkBvBezout_sound (by decide) (by decide) (by decide)
        (by decide : bvFrobRun 64 g 32 2#256 = (true, 0x5c62236777028505#256))
        (by decide : checkBvBezout 64 g 0x5c62236777028505#256 0x12014269067698ac#256 0x53cad161bf5a89c7#256 = true)
  · -- t = 9 (deg 72, 0x5F)
    have hrw : wh3LanePoly 9 =
        Polynomial.X ^ 72 + (Polynomial.X ^ 6 + Polynomial.X ^ 4 + Polynomial.X ^ 3 +
          Polynomial.X ^ 2 + Polynomial.X ^ 1 + 1) := by
      simp only [wh3LanePoly]; ring
    have hmd : (wh3LanePoly 9).Monic ∧ (wh3LanePoly 9).natDegree = 72 := by
      rw [hrw]
      exact monic_and_natDegree_of_add_lt
        (low7_deg_lt (by decide) (by decide) (by decide) (by decide) (by decide) (by decide))
    refine ⟨hmd.1, hmd.2, ?_⟩
    let g : BitVec 256 := (1#256 <<< 72) ||| 0x5F#256
    have hpoly : bvToPoly 73 g = wh3LanePoly 9 := by
      have hg : g = (((((((1#256 <<< 72) ^^^ (1#256 <<< 6)) ^^^ (1#256 <<< 4)) ^^^ (1#256 <<< 3)) ^^^ (1#256 <<< 2)) ^^^ (1#256 <<< 1)) ^^^ (1#256 <<< 0)) := by decide
      rw [hg, bv_mask_eq_poly_7 73 72 6 4 3 2 1 (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)]
      simp [wh3LanePoly]
    apply rabin_irreducibility_criterion_f2 _ hmd.1 (by omega)
    · rw [hmd.2, ← hpoly]
      exact bvFrobFull_sound (by decide) (by decide) (by decide) (by decide : bvFrobRun 72 g 72 2#256 = (true, 2#256))
    · intro q hq hdvd
      rw [hmd.2] at hdvd ⊢
      rcases prime_dvd_72 hq hdvd with rfl | rfl
      · rw [show 72 / 2 = 36 by decide, ← hpoly]
        exact checkBvBezout_sound (by decide) (by decide) (by decide)
          (by decide : bvFrobRun 72 g 36 2#256 = (true, 0xa9b53e96526433a3ce#256))
          (by decide : checkBvBezout 72 g 0xa9b53e96526433a3ce#256 0x470971453d03d38af7#256 0xae97a45524555eeb81#256 = true)
      · rw [show 72 / 3 = 24 by decide, ← hpoly]
        exact checkBvBezout_sound (by decide) (by decide) (by decide)
          (by decide : bvFrobRun 72 g 24 2#256 = (true, 0xbd2406e3ec07f682c0#256))
          (by decide : checkBvBezout 72 g 0xbd2406e3ec07f682c0#256 0x5b450f81023d23cbe9#256 0x886f3da85df2484ba3#256 = true)
  · -- t = 10 (deg 80, 0xAF)
    have hrw : wh3LanePoly 10 =
        Polynomial.X ^ 80 + (Polynomial.X ^ 7 + Polynomial.X ^ 5 + Polynomial.X ^ 3 +
          Polynomial.X ^ 2 + Polynomial.X ^ 1 + 1) := by
      simp only [wh3LanePoly]; ring
    have hmd : (wh3LanePoly 10).Monic ∧ (wh3LanePoly 10).natDegree = 80 := by
      rw [hrw]
      exact monic_and_natDegree_of_add_lt
        (low7_deg_lt (by decide) (by decide) (by decide) (by decide) (by decide) (by decide))
    refine ⟨hmd.1, hmd.2, ?_⟩
    let g : BitVec 256 := (1#256 <<< 80) ||| 0xAF#256
    have hpoly : bvToPoly 81 g = wh3LanePoly 10 := by
      have hg : g = (((((((1#256 <<< 80) ^^^ (1#256 <<< 7)) ^^^ (1#256 <<< 5)) ^^^ (1#256 <<< 3)) ^^^ (1#256 <<< 2)) ^^^ (1#256 <<< 1)) ^^^ (1#256 <<< 0)) := by decide
      rw [hg, bv_mask_eq_poly_7 81 80 7 5 3 2 1 (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)]
      simp [wh3LanePoly]
    apply rabin_irreducibility_criterion_f2 _ hmd.1 (by omega)
    · rw [hmd.2, ← hpoly]
      exact bvFrobFull_sound (by decide) (by decide) (by decide) (by decide : bvFrobRun 80 g 80 2#256 = (true, 2#256))
    · intro q hq hdvd
      rw [hmd.2] at hdvd ⊢
      rcases prime_dvd_pow_two_mul_prime (k := 4) (p := 5) hq (by decide) hdvd with rfl | rfl
      · rw [show 80 / 2 = 40 by decide, ← hpoly]
        exact checkBvBezout_sound (by decide) (by decide) (by decide)
          (by decide : bvFrobRun 80 g 40 2#256 = (true, 0x9c53a62ec426e364b2f9#256))
          (by decide : checkBvBezout 80 g 0x9c53a62ec426e364b2f9#256 0xe79560941743f6705b1#256 0x1e28f6a3beb89c86557a#256 = true)
      · rw [show 80 / 5 = 16 by decide, ← hpoly]
        exact checkBvBezout_sound (by decide) (by decide) (by decide)
          (by decide : bvFrobRun 80 g 16 2#256 = (true, 0xea73012e46fbd9c54065#256))
          (by decide : checkBvBezout 80 g 0xea73012e46fbd9c54065#256 0x31f1801037ea56bd50b3#256 0x5f103ffbfe9e70825aa0#256 = true)
  · -- t = 11 (deg 88, 0x3F)
    have hrw : wh3LanePoly 11 =
        Polynomial.X ^ 88 + (Polynomial.X ^ 5 + Polynomial.X ^ 4 + Polynomial.X ^ 3 +
          Polynomial.X ^ 2 + Polynomial.X ^ 1 + 1) := by
      simp only [wh3LanePoly]; ring
    have hmd : (wh3LanePoly 11).Monic ∧ (wh3LanePoly 11).natDegree = 88 := by
      rw [hrw]
      exact monic_and_natDegree_of_add_lt
        (low7_deg_lt (by decide) (by decide) (by decide) (by decide) (by decide) (by decide))
    refine ⟨hmd.1, hmd.2, ?_⟩
    let g : BitVec 256 := (1#256 <<< 88) ||| 0x3F#256
    have hpoly : bvToPoly 89 g = wh3LanePoly 11 := by
      have hg : g = (((((((1#256 <<< 88) ^^^ (1#256 <<< 5)) ^^^ (1#256 <<< 4)) ^^^ (1#256 <<< 3)) ^^^ (1#256 <<< 2)) ^^^ (1#256 <<< 1)) ^^^ (1#256 <<< 0)) := by decide
      rw [hg, bv_mask_eq_poly_7 89 88 5 4 3 2 1 (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)]
      simp [wh3LanePoly]
    apply rabin_irreducibility_criterion_f2 _ hmd.1 (by omega)
    · rw [hmd.2, ← hpoly]
      exact bvFrobFull_sound (by decide) (by decide) (by decide) (by decide : bvFrobRun 88 g 88 2#256 = (true, 2#256))
    · intro q hq hdvd
      rw [hmd.2] at hdvd ⊢
      rcases prime_dvd_pow_two_mul_prime (k := 3) (p := 11) hq (by decide) hdvd with rfl | rfl
      · rw [show 88 / 2 = 44 by decide, ← hpoly]
        exact checkBvBezout_sound (by decide) (by decide) (by decide)
          (by decide : bvFrobRun 88 g 44 2#256 = (true, 0xe561326fd45f58eda48851#256))
          (by decide : checkBvBezout 88 g 0xe561326fd45f58eda48851#256 0x3ab1295878dc4fb7e15858#256 0x449009cf5fc45d292efcd7#256 = true)
      · rw [show 88 / 11 = 8 by decide, ← hpoly]
        exact checkBvBezout_sound (by decide) (by decide) (by decide)
          (by decide : bvFrobRun 88 g 8 2#256 = (true, 0x55000000000000000000c3#256))
          (by decide : checkBvBezout 88 g 0x55000000000000000000c3#256 0x6d06af8c0120e312b76d4#256 0x1d8c4d5696ccfa0f89248d#256 = true)
  · -- t = 12 (deg 96, 0x6F)
    have hrw : wh3LanePoly 12 =
        Polynomial.X ^ 96 + (Polynomial.X ^ 6 + Polynomial.X ^ 5 + Polynomial.X ^ 3 +
          Polynomial.X ^ 2 + Polynomial.X ^ 1 + 1) := by
      simp only [wh3LanePoly]; ring
    have hmd : (wh3LanePoly 12).Monic ∧ (wh3LanePoly 12).natDegree = 96 := by
      rw [hrw]
      exact monic_and_natDegree_of_add_lt
        (low7_deg_lt (by decide) (by decide) (by decide) (by decide) (by decide) (by decide))
    refine ⟨hmd.1, hmd.2, ?_⟩
    let g : BitVec 256 := (1#256 <<< 96) ||| 0x6F#256
    have hpoly : bvToPoly 97 g = wh3LanePoly 12 := by
      have hg : g = (((((((1#256 <<< 96) ^^^ (1#256 <<< 6)) ^^^ (1#256 <<< 5)) ^^^ (1#256 <<< 3)) ^^^ (1#256 <<< 2)) ^^^ (1#256 <<< 1)) ^^^ (1#256 <<< 0)) := by decide
      rw [hg, bv_mask_eq_poly_7 97 96 6 5 3 2 1 (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)]
      simp [wh3LanePoly]
    apply rabin_irreducibility_criterion_f2 _ hmd.1 (by omega)
    · rw [hmd.2, ← hpoly]
      exact bvFrobFull_sound (by decide) (by decide) (by decide) (by decide : bvFrobRun 96 g 96 2#256 = (true, 2#256))
    · intro q hq hdvd
      rw [hmd.2] at hdvd ⊢
      rcases prime_dvd_pow_two_mul_prime (k := 5) (p := 3) hq (by decide) hdvd with rfl | rfl
      · rw [show 96 / 2 = 48 by decide, ← hpoly]
        exact checkBvBezout_sound (by decide) (by decide) (by decide)
          (by decide : bvFrobRun 96 g 48 2#256 = (true, 0x462938b0e8046990567bf66b#256))
          (by decide : checkBvBezout 96 g 0x462938b0e8046990567bf66b#256 0xfcb0703c85fb04de3368ea1#256 0x3d0d644d6494cfc2ca3051be#256 = true)
      · rw [show 96 / 3 = 32 by decide, ← hpoly]
        exact checkBvBezout_sound (by decide) (by decide) (by decide)
          (by decide : bvFrobRun 96 g 32 2#256 = (true, 0x2e571d0d37896ac38a289daf#256))
          (by decide : checkBvBezout 96 g 0x2e571d0d37896ac38a289daf#256 0x18c0d4eeba92822c5a4fef16#256 0xef7ca3a93467d5996f1ff817#256 = true)
  · -- t = 13 (deg 104, 0x1B)
    have hrw : wh3LanePoly 13 =
        Polynomial.X ^ 104 + (Polynomial.X ^ 4 + Polynomial.X ^ 3 + Polynomial.X ^ 1 + 1) := by
      simp only [wh3LanePoly]; ring
    have hmd : (wh3LanePoly 13).Monic ∧ (wh3LanePoly 13).natDegree = 104 := by
      rw [hrw]; exact monic_and_natDegree_of_add_lt (low5_deg_lt (by decide) (by decide) (by decide) (by decide))
    refine ⟨hmd.1, hmd.2, ?_⟩
    let g : BitVec 256 := (1#256 <<< 104) ||| 0x1B#256
    have hpoly : bvToPoly 105 g = wh3LanePoly 13 := by
      have hg : g = (((((1#256 <<< 104) ^^^ (1#256 <<< 4)) ^^^ (1#256 <<< 3)) ^^^ (1#256 <<< 1)) ^^^ (1#256 <<< 0)) := by decide
      rw [hg, bv_mask_eq_poly_5 105 104 4 3 1 (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)]
      simp [wh3LanePoly]
    apply rabin_irreducibility_criterion_f2 _ hmd.1 (by omega)
    · rw [hmd.2, ← hpoly]
      exact bvFrobFull_sound (by decide) (by decide) (by decide) (by decide : bvFrobRun 104 g 104 2#256 = (true, 2#256))
    · intro q hq hdvd
      rw [hmd.2] at hdvd ⊢
      rcases prime_dvd_pow_two_mul_prime (k := 3) (p := 13) hq (by decide) hdvd with rfl | rfl
      · rw [show 104 / 2 = 52 by decide, ← hpoly]
        exact checkBvBezout_sound (by decide) (by decide) (by decide)
          (by decide : bvFrobRun 104 g 52 2#256 = (true, 0xa95516e09ae32c5cd66f6ac152#256))
          (by decide : checkBvBezout 104 g 0xa95516e09ae32c5cd66f6ac152#256 0x475d2fdf7665375e4f29051687#256 0xaef2a68f89e3c9c8fd569d648c#256 = true)
      · rw [show 104 / 13 = 8 by decide, ← hpoly]
        exact checkBvBezout_sound (by decide) (by decide) (by decide)
          (by decide : bvFrobRun 104 g 8 2#256 = (true, 0x145000000000000#256))
          (by decide : checkBvBezout 104 g 0x145000000000000#256 0x70e9c411cba8a3#256 0x6bdb94edeb26b37416d05d9b66#256 = true)
  · -- t = 14 (deg 112, 0x39)
    have hrw : wh3LanePoly 14 =
        Polynomial.X ^ 112 + (Polynomial.X ^ 5 + Polynomial.X ^ 4 + Polynomial.X ^ 3 + 1) := by
      simp only [wh3LanePoly]; ring
    have hmd : (wh3LanePoly 14).Monic ∧ (wh3LanePoly 14).natDegree = 112 := by
      rw [hrw]; exact monic_and_natDegree_of_add_lt (low5_deg_lt (by decide) (by decide) (by decide) (by decide))
    refine ⟨hmd.1, hmd.2, ?_⟩
    let g : BitVec 256 := (1#256 <<< 112) ||| 0x39#256
    have hpoly : bvToPoly 113 g = wh3LanePoly 14 := by
      have hg : g = (((((1#256 <<< 112) ^^^ (1#256 <<< 5)) ^^^ (1#256 <<< 4)) ^^^ (1#256 <<< 3)) ^^^ (1#256 <<< 0)) := by decide
      rw [hg, bv_mask_eq_poly_5 113 112 5 4 3 (by decide) (by decide) (by decide) (by decide) (by decide) (by decide)]
      rfl
    apply rabin_irreducibility_criterion_f2 _ hmd.1 (by omega)
    · rw [hmd.2, ← hpoly]
      exact bvFrobFull_sound (by decide) (by decide) (by decide) (by decide : bvFrobRun 112 g 112 2#256 = (true, 2#256))
    · intro q hq hdvd
      rw [hmd.2] at hdvd ⊢
      rcases prime_dvd_pow_two_mul_prime (k := 4) (p := 7) hq (by decide) hdvd with rfl | rfl
      · rw [show 112 / 2 = 56 by decide, ← hpoly]
        exact checkBvBezout_sound (by decide) (by decide) (by decide)
          (by decide : bvFrobRun 112 g 56 2#256 = (true, 0x417e74e98f95b4597e20e5c1e0e2#256))
          (by decide : checkBvBezout 112 g 0x417e74e98f95b4597e20e5c1e0e2#256 0xf91b7d7db78c77eef0aa3bb8d99#256 0x3e97188e62e8c628f75248a2a0a9#256 = true)
      · rw [show 112 / 7 = 16 by decide, ← hpoly]
        exact checkBvBezout_sound (by decide) (by decide) (by decide)
          (by decide : bvFrobRun 112 g 16 2#256 = (true, 0x39e4eb46f20a09a6aff75843bec6#256))
          (by decide : checkBvBezout 112 g 0x39e4eb46f20a09a6aff75843bec6#256 0x14be2a788f2b6e707a3703be90d9#256 0xedb4919babc1238b6380e205c3a8#256 = true)

end CertEval

end WirehairV3Bounds
