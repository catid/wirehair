module

public import Mathlib.Algebra.CharP.Basic
public import Mathlib.Algebra.Polynomial.AlgebraMap
public import Mathlib.Algebra.Polynomial.Eval.Defs
public import Mathlib.Data.Finset.Card
public import Mathlib.Data.Matrix.Basic
public import Mathlib.Data.ZMod.Basic
public import Mathlib.FieldTheory.Finite.GaloisField
public import Mathlib.FieldTheory.Minpoly.Field
public import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
public import Mathlib.RingTheory.AdjoinRoot

@[expose] public section

open scoped BigOperators Matrix Polynomial

namespace WirehairV3Bounds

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
(`codec/v3/wh3_pencil_solver.cpp:4188-4191`). -/
def krylovHornerFold {R : Type*} [CommRing R] (θ : R) :
    ∀ {n : ℕ}, (Fin (n + 1) → R) → R
  | 0, y => y 0
  | _ + 1, y => y 0 + θ * krylovHornerFold θ (fun j => y j.succ)

/-- Wirehair V3's $L$-shift backward companion recurrence
$x_L = x_{\mathrm{top}}$, $x_j = \theta x_{j+1} + c_{j+1} x_{\mathrm{top}} + y_{j+1}$
(`codec/v3/wh3_pencil_solver.cpp:4201-4210`). -/
def krylovBackwardSolve {R : Type*} [CommRing R] [Algebra (ZMod 2) R] (θ : R) :
    ∀ {n : ℕ}, (Fin (n + 1) → ZMod 2) → (Fin (n + 1) → R) → R → (Fin (n + 1) → R)
  | 0, _, _, xTop => fun _ => xTop
  | n + 1, c, y, xTop =>
    let tail := krylovBackwardSolve θ (n := n) (fun j => c j.succ) (fun j => y j.succ) xTop
    Fin.cons (θ * tail 0 + algebraMap (ZMod 2) R (c 1) * xTop + y 1) tail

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

/-- All eight active Wirehair V3 lane widths $\{7, 8, 9, 10, 11, 12, 13, 14\}$ (combining the
main 8-byte $\mathbb{F}_{2^{64}}$ strip lane $t = 8$ with the seven unpadded `S-TAIL` widths). -/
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

end WirehairV3Bounds
