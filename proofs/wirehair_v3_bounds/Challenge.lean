module

public import Mathlib.Algebra.CharP.Basic
public import Mathlib.Algebra.Polynomial.AlgebraMap
public import Mathlib.Algebra.Polynomial.Eval.Defs
public import Mathlib.Data.Finset.Card
public import Mathlib.Data.Matrix.Basic
public import Mathlib.Data.ZMod.Basic
public import Mathlib.FieldTheory.Finite.GaloisField
public import Mathlib.FieldTheory.Minpoly.Field
public import Mathlib.LinearAlgebra.Matrix.Charpoly.Basic
public import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
public import Mathlib.RingTheory.AdjoinRoot

@[expose] public section

/-!
# Binary Matrix-Pencil Rank Separation, Cyclic Krylov Companion Chains, and Unpadded `S-TAIL` Fields

Trusted mathematical statement surface (`17` public definitions — `16` definitions and `1` abbreviation — and `18` theorems) for the algebraic
foundations of **Wirehair V3** (`catid/wirehair`):
1. **Pillar I — Binary Matrix Pencil Rank-Deficit Separation over $\mathbb{F}_{2^m}$ (`m = 64` vs `m = 8`)**:
   Regular-pencil ($\det(A + X B) \neq 0$) Schwartz–Zippel singular-evaluation bound
   $\le f / |L| \le H / 2^m$ and fixed-generator bad irreducible-modulus ceiling
   $\le \lfloor f / m \rfloor$ (collapsing to $0$ when $f < m$), rectangular $h \times f$
   minor-to-extension rank equivalence, small-field simultaneous collapse construction for up to
   $\lfloor H / m \rfloor$ available distinct monic degree-$m$ irreducibles, concrete `GF(2^8)`
   (`0x11D`) vs `GF(2^64)` (`0x1B`) separation at $H \in \{32, 48\}$, and Galois/Frobenius orbit
   invariance.
2. **Pillar II — One-Step Singular-$B'$ Involution Deflation & Cyclic Krylov Companion Chains**:
   One-step involutive binary singular-$B'$ deflation ($V^2 = I_f, E^2 = I_h$), companion pencil
   determinant $\det(C + \theta I_{L+1}) = p(\theta)$, algebraic 1-scalar-product Horner +
   backward-shift solver equivalence, minimal cyclic Krylov orbit companion representation
   ($p_v \mid \mathrm{minpoly}(T)$), $2(m_c - c)$ shift-count identity and block-triangular
   determinant factorization for supplied companion chains $U$ and $\mathrm{GL}_{m_c}(\mathbb{F}_2)$-similar
   cores $T$, and reverse-chain `earlier`-column back-substitution equivalence.
3. **Pillar III — Rabin Irreducibility Criterion & Unpadded `S-TAIL` Exact-Field Embeddings**:
   General Rabin (1980) irreducibility criterion over $\mathbb{F}_2[X]$, kernel-certified
   irreducibility of all eight Wirehair V3 production extension polynomials (`56..112` bits),
   supporting zero-padding byte partition $S = 8 \ell + t$ ($S \ge 7$), `S-TAIL` algebraic rank
   equivalence and Fermat companion invertibility, two-stage binary Schur-complement elimination
   with peeled heavy-row RHS (under full polynomial column rank `hasFullPolyColRank A_f B_f`, at
   most one solution — hence unique recovery for every consistent RHS — and when the reduced pencil
   is also square, $f = h$, every RHS admits exactly one solution), and a multi-pillar constructive
   non-vacuity witness bundle.
-/

open scoped BigOperators Matrix Polynomial

namespace WirehairV3Bounds

/-! ## Core Definitions -/

/-- Formal polynomial matrix pencil $A + X B \in \mathbb{F}_2[X]^{h \times f}$ associated with a
binary matrix pair $A, B \in \mathbb{F}_2^{h \times f}$. -/
noncomputable def binaryPencilPoly {h f : ℕ}
    (A B : Matrix (Fin h) (Fin f) (ZMod 2)) :
    Matrix (Fin h) (Fin f) (Polynomial (ZMod 2)) :=
  A.map Polynomial.C + (Polynomial.X : Polynomial (ZMod 2)) • B.map Polynomial.C

/-- Evaluated matrix pencil $A + \theta B \in L^{h \times f}$ in an $\mathbb{F}_2$-algebra $L$
at extension element $\theta \in L$. -/
def binaryPencilEval {h f : ℕ} (L : Type*) [CommRing L] [Algebra (ZMod 2) L]
    (θ : L) (A B : Matrix (Fin h) (Fin f) (ZMod 2)) :
    Matrix (Fin h) (Fin f) L :=
  A.map (algebraMap (ZMod 2) L) + θ • B.map (algebraMap (ZMod 2) L)

/-- Intrinsic $\mathbb{F}_2[X]$-full-column-rank predicate for a rectangular $h \times f$ binary
matrix pencil: existence of an $f$-row minor $\det((A + X B)_{r, \cdot}) \neq 0$ in
$\mathbb{F}_2[X]$. -/
def hasFullPolyColRank {h f : ℕ}
    (A B : Matrix (Fin h) (Fin f) (ZMod 2)) : Prop :=
  ∃ r : Fin f ↪ Fin h, ((binaryPencilPoly A B).submatrix r id).det ≠ 0

/-- Involutive binary column-operation matrix $V \in \mathbb{F}_2^{f \times f}$ replacing column
$q$ of $I_f$ by nullvector $v \in \ker(B)$ (`codec/v3/wh3_pencil_solver.cpp`, Theorem 3.1). -/
def deflationColMatrix {f : ℕ} (v : Fin f → ZMod 2) (q : Fin f) :
    Matrix (Fin f) (Fin f) (ZMod 2) :=
  fun i j => if j = q then v i else if i = j then 1 else 0

/-- Involutive binary row-operation matrix $E \in \mathbb{F}_2^{h \times h}$ adding pivot row $p$
to every row $r \neq p$ where $a_r \neq 0$ (`codec/v3/wh3_pencil_solver.cpp`, Theorem 3.1). -/
def deflationRowMatrix {h : ℕ} (a : Fin h → ZMod 2) (p : Fin h) :
    Matrix (Fin h) (Fin h) (ZMod 2) :=
  fun r s => (if r = s then 1 else 0) + (if r ≠ p ∧ s = p then a r else 0)

/-- Cyclic Krylov binary companion block $C \in \mathbb{F}_2^{(L+1) \times (L+1)}$ with unit
subdiagonal $C_{i+1, i} = 1$ and final column $C_{i, L} = c_i$ (Ch. 3, Sec. 3.4). -/
def companionMatrixF2 (L : ℕ) (c : Fin (L + 1) → ZMod 2) :
    Matrix (Fin (L + 1)) (Fin (L + 1)) (ZMod 2) :=
  fun i j =>
    (if j.1 = L then c i else 0) + (if j.1 + 1 = i.1 then 1 else 0)

/-- Monic Krylov companion polynomial $p(X) = X^{L+1} + \sum_{j=0}^{L} c_j X^j \in \mathbb{F}_2[X]$
associated with `companionMatrixF2 L c`. -/
noncomputable def companionPolyF2 (L : ℕ) (c : Fin (L + 1) → ZMod 2) :
    Polynomial (ZMod 2) :=
  Polynomial.X ^ (L + 1) + ∑ j : Fin (L + 1), Polynomial.C (c j) * Polynomial.X ^ j.1

/-- Wirehair V3's $L$-shift Horner fold $t_0 = \sum_{j=0}^{L} \theta^j y_j$
(`codec/v3/wh3_pencil_solver.cpp:4195-4198`). -/
def krylovHornerFold {R : Type*} [CommRing R] (θ : R) :
    ∀ {n : ℕ}, (Fin (n + 1) → R) → R
  | 0, y => y 0
  | _ + 1, y => y 0 + θ * krylovHornerFold θ (fun j => y j.succ)

/-- Wirehair V3's $L$-shift backward companion recurrence
$x_L = x_{\mathrm{top}}$, $x_j = \theta x_{j+1} + c_{j+1} x_{\mathrm{top}} + y_{j+1}$
(`codec/v3/wh3_pencil_solver.cpp:4208-4217`). -/
def krylovBackwardSolve {R : Type*} [CommRing R] [Algebra (ZMod 2) R] (θ : R) :
    ∀ {n : ℕ}, (Fin (n + 1) → ZMod 2) → (Fin (n + 1) → R) → R → (Fin (n + 1) → R)
  | 0, _, _, xTop => fun _ => xTop
  | n + 1, c, y, xTop =>
    let tail := krylovBackwardSolve θ (n := n) (fun j => c j.succ) (fun j => y j.succ) xTop
    Fin.cons (θ * tail 0 + algebraMap (ZMod 2) R (c 1) * xTop + y 1) tail

/-- Multi-chain upper block-triangular Krylov companion matrix on
$\Sigma_{i : \mathrm{Fin}\,c} \mathrm{Fin}(d_i + 1)$ (`codec/v3/wh3_pencil_solver.cpp:4177-4218`):
diagonal block $i$ is `companionMatrixF2 (d i) (coeff i)`, while off-diagonal block $(i_1, i_2)$
($i_1 < i_2$) is nonzero exclusively in the final column $j_2 = d_{i_2}$ (`earlier i₁ i₂`). -/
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

/-- Unpadded `S-TAIL` remainder byte width $t \in \{0, 7, 9, 10, 11, 12, 13, 14\}$ for packet
length $S$ (`docs/math/04-unpadded-tail-and-parallel.md`, Sec. 4.1). -/
def wh3TailBytes (S : ℕ) : ℕ :=
  if S % 8 = 0 then 0
  else if S % 8 = 7 then 7
  else 8 + (S % 8)

/-- Number of aligned 8-byte $\mathbb{F}_{2^{64}}$ main lanes $\ell$ in packet length $S$
(`docs/math/04-unpadded-tail-and-parallel.md`, Sec. 4.1). -/
def wh3MainLanes (S : ℕ) : ℕ :=
  if S % 8 = 0 ∨ S % 8 = 7 then S / 8
  else S / 8 - 1

/-- The seven nonzero `S-TAIL` byte widths $\{7, 9, 10, 11, 12, 13, 14\}$. -/
def wh3ValidTailWidths : Finset ℕ := {7, 9, 10, 11, 12, 13, 14}

/-- All eight active Wirehair V3 lane widths $\{7, 8, 9, 10, 11, 12, 13, 14\}$. -/
def wh3AllLaneWidths : Finset ℕ := {7, 8, 9, 10, 11, 12, 13, 14}

/-- Production irreducible binary extension-field polynomials $g_{8t}(X) \in \mathbb{F}_2[X]$ for
lane width $t \in \{7, 8, 9, 10, 11, 12, 13, 14\}$ (`wh3_internal.hpp:246-256`, `kGf64Poly = 0x1B`). -/
noncomputable def wh3LanePoly : ℕ → Polynomial (ZMod 2)
  | 7  => Polynomial.X ^ 56  + Polynomial.X ^ 7 + Polynomial.X ^ 4 + Polynomial.X ^ 2 + 1
  | 8  => Polynomial.X ^ 64  + Polynomial.X ^ 4 + Polynomial.X ^ 3 + Polynomial.X + 1
  | 9  => Polynomial.X ^ 72  + Polynomial.X ^ 6 + Polynomial.X ^ 4 + Polynomial.X ^ 3 +
            Polynomial.X ^ 2 + Polynomial.X + 1
  | 10 => Polynomial.X ^ 80  + Polynomial.X ^ 7 + Polynomial.X ^ 5 + Polynomial.X ^ 3 +
            Polynomial.X ^ 2 + Polynomial.X + 1
  | 11 => Polynomial.X ^ 88  + Polynomial.X ^ 5 + Polynomial.X ^ 4 + Polynomial.X ^ 3 +
            Polynomial.X ^ 2 + Polynomial.X + 1
  | 12 => Polynomial.X ^ 96  + Polynomial.X ^ 6 + Polynomial.X ^ 5 + Polynomial.X ^ 3 +
            Polynomial.X ^ 2 + Polynomial.X + 1
  | 13 => Polynomial.X ^ 104 + Polynomial.X ^ 4 + Polynomial.X ^ 3 + Polynomial.X + 1
  | 14 => Polynomial.X ^ 112 + Polynomial.X ^ 5 + Polynomial.X ^ 4 + Polynomial.X ^ 3 + 1
  | _  => Polynomial.X ^ 64  + Polynomial.X ^ 4 + Polynomial.X ^ 3 + Polynomial.X + 1

/-- Main 64-bit strip extension modulus $g_{64}(X) = X^{64} + X^4 + X^3 + X + 1$ (`0x1B`). -/
noncomputable abbrev wh3MainPoly64 : Polynomial (ZMod 2) := wh3LanePoly 8

/-- Standard byte-field Reed–Solomon modulus $g_8(X) = X^8 + X^4 + X^3 + X^2 + 1$ (`0x11D`). -/
noncomputable def rsBytePoly8 : Polynomial (ZMod 2) :=
  Polynomial.X ^ 8 + Polynomial.X ^ 4 + Polynomial.X ^ 3 + Polynomial.X ^ 2 + 1

/-! ## Pillar I: Binary Matrix-Pencil Rank-Deficit Separation (`m = 64` vs `m = 8`) -/

/-- **Theorem 1 (`binary_pencil_schwartz_zippel_root_bound`).**
For any square $f \times f$ binary pencil $A, B \in \mathbb{F}_2^{f \times f}$ with
$\det(A + X B) \neq 0 \in \mathbb{F}_2[X]$ and any finite field extension $L / \mathbb{F}_2$,
$\deg \det(A + X B) \le f$ and at most $\deg \det(A + X B) \le f$ evaluation points $\alpha \in L$
can make $A + \alpha B$ singular (singular fraction $\le f / |L| \le H / 2^m$). -/
theorem binary_pencil_schwartz_zippel_root_bound
    {f : ℕ} {L : Type*} [Field L] [Fintype L] [DecidableEq L] [Algebra (ZMod 2) L]
    (A B : Matrix (Fin f) (Fin f) (ZMod 2))
    (hdet : (binaryPencilPoly A B).det ≠ 0) :
    (binaryPencilPoly A B).det.natDegree ≤ f ∧
    (Finset.univ.filter (fun α : L => (binaryPencilEval L α A B).det = 0)).card ≤
      (binaryPencilPoly A B).det.natDegree ∧
    (Finset.univ.filter (fun α : L => (binaryPencilEval L α A B).det = 0)).card ≤ f := by sorry

/-- **Theorem 2 (`binary_pencil_bad_irreducible_moduli_bound`).**
For any square $f \times f$ binary pencil $A, B \in \mathbb{F}_2^{f \times f}$ with
$\det(A + X B) \neq 0 \in \mathbb{F}_2[X]$ and any extension degree $m \ge 1$, $A + \theta_p B$
is singular in $\mathbb{F}_2[X]/(p)$ iff $p \mid \det(A + X B)$, and any finite set $S$ of monic
irreducible degree-$m$ polynomials making $A + \theta_p B$ singular satisfies
$m \cdot |S| \le \deg \det(A + X B)$ and $|S| \le \lfloor f / m \rfloor$ ($S = \emptyset$ when
$f < m$). -/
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
    (f < m → S = ∅) := by sorry

/-- **Theorem 3 (`rectangular_binary_pencil_full_col_rank_iff_of_deg_gt`).**
For any rectangular $h \times f$ binary pencil $A, B \in \mathbb{F}_2^{h \times f}$ and any field
extension $L / \mathbb{F}_2$ containing a root $\theta$ of an irreducible polynomial
$p \in \mathbb{F}_2[X]$ with $\deg p > f$, $A + \theta B$ has trivial kernel over $L$ iff $A + X B$
has a nonzero $f \times f$ minor in $\mathbb{F}_2[X]$. -/
theorem rectangular_binary_pencil_full_col_rank_iff_of_deg_gt
    {h f : ℕ} {L : Type*} [Field L] [Algebra (ZMod 2) L]
    (A B : Matrix (Fin h) (Fin f) (ZMod 2))
    {p : Polynomial (ZMod 2)} (hp : Irreducible p)
    (θ : L) (hθ : Polynomial.aeval θ p = 0)
    (hdeg : f < p.natDegree) :
    (∀ v : Fin f → L, (binaryPencilEval L θ A B).mulVec v = 0 → v = 0) ↔
      hasFullPolyColRank A B := by sorry

/-- **Theorem 4 (`binary_pencil_small_field_collapse_and_tight_moduli`).**
For every $1 \le m$, every core height $H$, and every finite set $S$ of monic irreducible
degree-$m$ polynomials with $|S| \le \lfloor H / m \rfloor$, there exists an explicit $H \times H$
binary pencil $(A, B)$ with $\det(A + X B) = \prod_{p \in S} p \neq 0$ that simultaneously
collapses over $\mathbb{F}_2[X]/(p)$ for every $p \in S$ while remaining invertible over
$\mathbb{F}_2[X]/(q)$ for every irreducible $q$ with $\deg q > m$. -/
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
        (binaryPencilEval (AdjoinRoot q) (AdjoinRoot.root q) A B).det ≠ 0) := by sorry

/-- **Theorem 5 (`gf256_0x11D_vs_gf2_64_0x1B_concrete_separation`).**
At both production heavy-core sizes $H \in \{32, 48\}$, `rsBytePoly8` (`0x11D`, degree 8) and
`wh3MainPoly64` (`0x1B`, degree 64) are irreducible; every $H \times f$ ($f \le H$) binary pencil
has full column rank over $\mathbb{F}_{2^{64}}$ iff it has a nonzero polynomial minor; and there
exists an explicit $H \times H$ full-$\mathbb{F}_2[X]$-rank binary pencil that collapses over
`GF(2^8)` (`0x11D`) while remaining invertible over `GF(2^64)` (`0x1B`). -/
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
      (binaryPencilEval (AdjoinRoot wh3MainPoly64) (AdjoinRoot.root wh3MainPoly64) A B).det ≠ 0) := by sorry

/-- **Theorem 6 (`frobenius_orbit_binary_pencil_invariance_and_nonsingularity`).**
Over any finite field extension $L / \mathbb{F}_2$ and $\theta \in L$,
$\det(A + \theta^{2^k} B) = (\det(A + \theta B))^{2^k}$ for all $k \in \mathbb{N}$, and whenever
$\det(A + X B) \neq 0$ and the Frobenius orbit $\{\theta^{2^k} : k < m\}$ has cardinality $> f$,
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
      ∀ k : ℕ, (binaryPencilEval L (θ ^ (2 ^ k)) A B).det ≠ 0) := by sorry

/-! ## Pillar II: One-Step Singular-$B'$ Deflation & Cyclic Krylov Companion Chains -/

/-- **Theorem 7 (`singular_B_binary_deflation_step`, Ch. 3 Theorem 3.1).**
For $A, B \in \mathbb{F}_2^{h \times f}$ and $v \in \ker(B)$ with $v_q = 1$: if $A v = 0$, $v$
is a universal nonzero nullvector of $A + \theta B$; if $(A v)_p = 1$, involutions
$V = \mathrm{deflationColMatrix}(v, q)$ and $E = \mathrm{deflationRowMatrix}(A v, p)$ satisfy
$V^2 = I_f$, $E^2 = I_h$, annihilate column $q$ of $E B V$, map column $q$ of $E A V$ to $e_p$,
and bijectively decouple $(A + \theta B) x = y$ into an $(h - 1) \times (f - 1)$ sub-pencil plus
row-$p$ back-substitution. -/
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
          w q = y' p + ∑ j ∈ Finset.univ.erase q, P' p j * w j))) := by sorry

/-- **Theorem 8 (`companion_pencil_det_eq_aeval`).**
The companion polynomial $p(X) = \mathrm{companionPolyF2}(L, c)$ is monic of degree $L + 1$,
satisfies $\det(C + X I_{L+1}) = p(X)$ in $\mathbb{F}_2[X]$, and satisfies
$\det(C + \theta I_{L+1}) = p(\theta)$ over any characteristic-2 algebra $R$. -/
theorem companion_pencil_det_eq_aeval
    {R : Type*} [CommRing R] [Algebra (ZMod 2) R]
    (θ : R) (L : ℕ) (c : Fin (L + 1) → ZMod 2) :
    (companionPolyF2 L c).Monic ∧
    (companionPolyF2 L c).natDegree = L + 1 ∧
    (binaryPencilPoly (companionMatrixF2 L c) 1).det = companionPolyF2 L c ∧
    (binaryPencilEval R θ (companionMatrixF2 L c) 1).det =
      Polynomial.aeval θ (companionPolyF2 L c) := by sorry

/-- **Theorem 9 (`companion_horner_one_mul_solve_iff`, Ch. 3 Theorem 3.2(2)).**
Over any characteristic-2 algebra $R$ and $\theta \in R$, $(C + \theta I_{L+1}) x = y$ holds iff
$p(\theta) x_L = \mathrm{krylovHornerFold}(\theta, y)$ and
$x = \mathrm{krylovBackwardSolve}(\theta, c, y, x_L)$; when $p(\theta) \cdot p_{\mathrm{inv}} = 1$,
the unique solution uses exactly 1 scalar product by $p_{\mathrm{inv}}$ and $2 L$ shifts. -/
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
          x = krylovBackwardSolve θ c y (krylovHornerFold θ y * p_inv)) := by sorry

/-- **Theorem 10 (`cyclic_krylov_orbit_minimal_companion`).**
For any $T \in \mathbb{F}_2^{m \times m}$ and $v \in \mathbb{F}_2^m \setminus \{0\}$, there exist
$L$ and unique $c : \mathrm{Fin}(L + 1) \to \mathbb{F}_2$ such that
$L + 1 \le \deg \mathrm{minpoly}_{\mathbb{F}_2}(T) \le m$, $(v, T v, \dots, T^L v)$ is linearly
independent, $T$ acts on this Krylov basis identically as `companionMatrixF2 L c`, and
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
      companionPolyF2 L c ∣ T.charpoly := by sorry

/-- **Theorem 11 (`upper_companion_chain_decomposition_bounds_and_det`).**
A $c$-chain upper block-triangular companion decomposition of total core dimension
$m_c = \sum_i (d_i + 1)$ satisfies $c \le m_c$, core shift budget $2 \sum_i d_i + 2 c = 2 m_c$,
$1 \le \deg p_i \le m_c$, and exact determinant factorization
$\det(U + \theta I) = \det(T + \theta I_{m_c}) = \prod_{i=0}^{c-1} p_i(\theta)$ for any
binary core $T$ given to be $\mathrm{GL}_{m_c}(\mathbb{F}_2)$-similar to $U$ (Ch. 3 §3.4). -/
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
        ∏ i : Fin c, Polynomial.aeval θ (companionPolyF2 (d i) (coeff i))) := by sorry

/-- **Theorem 12 (`multi_chain_reverse_backsubstitution_equivalence`).**
When $p_i(\theta) p_{\mathrm{inv}, i} = 1$ for each chain $0 \le i < c$, the coupled system
$(\mathrm{upperCompanionChainMatrix}(d, \mathrm{coeff}, \mathrm{earlier}) + \theta I) x = y$ has
a unique global solution over $R$, characterized by reverse-chain 1-multiply companion solves
with `earlier` final-column XOR updates (`wh3_pencil_solver.cpp:4177-4218`). -/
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
      U.map (algebraMap (ZMod 2) R) +
        θ • (1 : Matrix (Σ i : Fin c, Fin (d i + 1)) (Σ i : Fin c, Fin (d i + 1)) R)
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
    (∃! x : (Σ i : Fin c, Fin (d i + 1)) → R, M.mulVec x = y) := by sorry

/-! ## Pillar III: Rabin Irreducibility & Unpadded `S-TAIL` Exact-Field Embeddings -/

/-- **Theorem 13 (`rabin_irreducibility_criterion_f2`, Rabin 1980).**
A monic polynomial $g \in \mathbb{F}_2[X]$ of degree $\delta \ge 1$ is irreducible over
$\mathbb{F}_2$ whenever $g \mid (X^{2^\delta} + X)$ and $\gcd(g, X^{2^{\delta/q}} + X) = 1$ for
every prime divisor $q \mid \delta$. -/
theorem rabin_irreducibility_criterion_f2
    (g : Polynomial (ZMod 2)) (hg_monic : g.Monic) (hdeg : 1 ≤ g.natDegree)
    (hfrob : g ∣ (Polynomial.X ^ (2 ^ g.natDegree) + Polynomial.X))
    (hprimes : ∀ q : ℕ, Nat.Prime q → q ∣ g.natDegree →
      IsCoprime g (Polynomial.X ^ (2 ^ (g.natDegree / q)) + Polynomial.X)) :
    Irreducible g := by sorry

/-- **Theorem 14 (`wh3_all_eight_extension_polys_irreducible`).**
For every active Wirehair V3 lane width $t \in \{7, 8, 9, 10, 11, 12, 13, 14\}$ (`56..112` bits),
`wh3LanePoly t` is monic of exact degree $8 t$ and irreducible over $\mathbb{F}_2$. -/
theorem wh3_all_eight_extension_polys_irreducible :
    ∀ t ∈ wh3AllLaneWidths,
      (wh3LanePoly t).Monic ∧
      (wh3LanePoly t).natDegree = 8 * t ∧
      Irreducible (wh3LanePoly t) := by sorry

/-- **Theorem 15 (`unpadded_tail_partition_complete_and_bounded`).**
Every packet size $S \ge 7$ partitions without wire padding as $S = 8 \ell + t$ with
$t \in \{0\} \cup \{7, 9, 10, 11, 12, 13, 14\}$ and $48 < 56 \le 8 t \le 112$ whenever $t \neq 0$. -/
theorem unpadded_tail_partition_complete_and_bounded
    {S : ℕ} (hS : 7 ≤ S) :
    S = 8 * wh3MainLanes S + wh3TailBytes S ∧
    (wh3TailBytes S = 0 ∨ wh3TailBytes S ∈ wh3ValidTailWidths) ∧
    (wh3TailBytes S ≠ 0 →
      56 ≤ 8 * wh3TailBytes S ∧ 8 * wh3TailBytes S ≤ 112 ∧ 48 < 8 * wh3TailBytes S) := by sorry

/-- **Theorem 16 (`s_tail_krylov_schedule_invariance_and_rank_equivalence`, Ch. 4 Theorem 4.1).**
For every $f \le h \le 48$, rectangular binary pencil $A, B \in \mathbb{F}_2^{h \times f}$, and
tail width $t \in \{7, 9, 10, 11, 12, 13, 14\}$: tail-lane full column rank is equivalent to
main-lane $\mathbb{F}_{2^{64}}$ full column rank; every monic degree-$\le h$ companion polynomial
is invertible in $\mathbb{F}_2[X]/(g_{8t})$ with Fermat inverse $p(\theta_t)^{2^{8t}-2}$; and
$|\mathbb{F}_2[X]/(g_{8t})| = 2^{8t}$ with at most $f \le h$ singular evaluation points for any
square $f \times f$ binary pencil satisfying $\det(A_{\mathrm{sq}} + X B_{\mathrm{sq}}) \neq 0$. -/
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
          S_roots.card ≤ f ∧ S_roots.card ≤ h) := by sorry

/-- **Theorem 17 (`two_stage_schur_pencil_unique_recovery_iff`, Ch. 2 §2.5).**
Across every active Wirehair V3 lane width $t \in \{7..14\}$ ($f \le h \le 48$) and peeled-symbol
heavy-row RHS vector $z_{\mathrm{peel}} \in L_t^h$, eliminating $D_{\mathrm{piv}} = w + U_p D_{\mathrm{free}}$
reduces $(A_{\mathrm{piv}} + \theta_t B_{\mathrm{piv}}) D_{\mathrm{piv}} +
(A_{\mathrm{free}} + \theta_t B_{\mathrm{free}}) D_{\mathrm{free}} = z_{\mathrm{peel}}$ identically to
$(A_f + \theta_t B_f) D_{\mathrm{free}} = z_{\mathrm{peel}} + (A_{\mathrm{piv}} + \theta_t B_{\mathrm{piv}}) w$
with $A_f = A_{\mathrm{free}} + A_{\mathrm{piv}} U_p$ and $B_f = B_{\mathrm{free}} + B_{\mathrm{piv}} U_p$;
`hasFullPolyColRank A_f B_f` guarantees solution uniqueness (at most one solution, hence unique
recovery for consistent systems) and guarantees unconditional existence-and-uniqueness (`∃!`) when
$f = h$. -/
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
          (binaryPencilEval L_t θ_t A_free B_free).mulVec p.2 = z_peel) := by sorry

/-- **Theorem 18 (`nonvacuous_wirehair_v3_end_to_end_witness`).**
Multi-pillar constructive non-vacuity witness bundle exhibiting: (1) unpadded decompositions across
MTU sizes $S \in [1407, 1414]$, (2) an $H = 48$ full-$\mathbb{F}_2[X]$-rank binary pencil collapsing
over `GF(2^8)` (`0x11D`) while surviving across all eight Wirehair V3 lane fields, (3) a $2 \times 2$
singular-$B'$ binary deflation step with **both involutions non-identity** ($V \neq I_2$,
$E \neq I_2$), and (4) a coupled 2-chain Krylov companion system with nonzero `earlier` coupling
uniquely solved over $\mathbb{F}_{2^{64}}$. -/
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
          (AdjoinRoot.root wh3MainPoly64) • 1).mulVec x = y) := by sorry

end WirehairV3Bounds
