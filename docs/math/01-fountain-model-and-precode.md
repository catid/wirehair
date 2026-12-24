# Chapter 1: Fountain Model, SipHash Support & Pure-Binary Precode

> **Navigation:** [Quick Overview](../../math.md) | [Chapter Index](../../math_details.md) | [Next: Ch. 2](02-peeling-m4ri-and-panels.md)

---

## 1.1 Rateless Erasure Coding & the Three-Layer Linear System

A rateless (fountain) erasure code transforms a message $`M`$ of $`B_{\mathrm{msg}}`$ bytes, partitioned into $`K = \lceil B_{\mathrm{msg}} / S \rceil`$ source blocks ($`2 \le K \le 262{,}144`$, nominal packet length $`7 \le S \le 67{,}108{,}864`$ bytes), into an on-demand stream of encoded packets indexed by 32-bit identifiers $`i \in [0, 2^{32})`$:

- **Systematic packets ($`0 \le i \lt K`$):** Equal to the original source blocks $`M_0, \dots, M_{K - 1}`$. Final systematic packet $`K - 1`$ has exact wire length $`S_{\mathrm{final}} = B_{\mathrm{msg}} - (K - 1) S \in [1, S]`$ and is zero-extended internally to $`S`$ bytes inside algebraic equations ([Ch. 4](04-unpadded-tail-and-parallel.md)).
- **Repair packets ($`K \le i \lt 2^{32}`$):** Always exact length $`S`$ bytes. Any set of $`M_{\mathrm{rx}} \ge K`$ distinct packets (subject to configured extra-repair slot capacity $`0 \le \mathrm{max\_extra\_repairs} \le 1{,}024`$, where `0` selects the default `16` and values above `1,024` return `WirehairV3_InvalidSize`) can be presented to the decoder in arbitrary order; recovery succeeds whenever the resulting system has full column rank $`N`$ within the configured peel-core budget $`u \le u_{\mathrm{cap}}`$.

Following the precoded fountain paradigm of Raptor codes ([Shokrollahi, 2006](#ref-shokrollahi2006); [RFC 6330](#ref-rfc6330)), Wirehair V3 introduces an $`N`$-symbol intermediate vector $`D = (D_0, \dots, D_{N-1})^\top`$ of length

```math
N = K + S_{\mathrm{LDPC}} + h, \qquad h \in \{32, 48\},
```

split into $`a = N - p`$ **active columns** $`[0, a)`$ and $`p \in [20, 320]`$ **permanent-inactive hub columns** $`[a, N)`$. Encoding solves the systematic instance (packet IDs $`0, \dots, K - 1`$) for $`D`$, after which emitting any repair packet $`i \ge K`$ combines $`w \in \{5, 6\}`$ elements of $`D`$ using $`w - 1 \in \{4, 5\}`$ vector XORs:

```math
Y_i = \bigoplus_{j \in \mathrm{supp}(i)} D_j.
```

Decoding solves the identical algebraic structure with the $`M_{\mathrm{rx}} \ge K`$ received packet IDs:

```math
\underbrace{\begin{pmatrix} G_{\mathrm{rx}} \\ H_{\mathrm{LDPC}} \\ A_{\mathrm{heavy}} \oplus \theta B_{\mathrm{heavy}} \end{pmatrix}}_{M_{\mathrm{sys}} \in \mathbb{F}_{2^{64}}^{(M_{\mathrm{rx}} + S_{\mathrm{LDPC}} + h) \times N}} D = \begin{pmatrix} Y_{\mathrm{rx}} \\ 0 \\ 0 \end{pmatrix},
```

where $`G_{\mathrm{rx}} \in \mathbb{F}_2^{M_{\mathrm{rx}} \times N}`$, $`H_{\mathrm{LDPC}} \in \mathbb{F}_2^{S_{\mathrm{LDPC}} \times N}`$, and $`A_{\mathrm{heavy}}, B_{\mathrm{heavy}} \in \mathbb{F}_2^{h \times N}`$ are **pure binary matrices**, and only the final $`h`$ rows introduce the extension generator $`\theta = X \bmod (X^{64} + X^4 + X^3 + X + 1)`$ (`0x1B`).

---

## 1.2 Domain-Separated SipHash-2-4 Key Schedule

Under the certified `"WHV3K002"` profile (`0x574856334B303032`, retiring `"WHV3K001"`), all graph edges derive deterministically from $`(\mathrm{profile\_id}, \mathrm{seed}, K)`$ alone ($`K = \lceil B_{\mathrm{msg}} / S \rceil`$) via a bijective per-$`K`$ XOR seed-offset involution $`c(K) = \mathrm{wh3\_default\_seed\_offset}(K)`$ packed into 128-bit SipHash-2-4 ([Aumasson & Bernstein, 2012](#ref-siphash)):

```math
m_0 = \mathrm{profile\_id}, \qquad
m_1 = \big(\mathrm{seed} \oplus c(K)\big) \mid \big(K \cdot 2^{32}\big),
```

a two-level key derivation evaluates 64-bit-word SipHash-2-4 on eight fixed 64-bit big-endian-ASCII integer constants (passed directly as `uint64_t` words, not byte-swapped ASCII strings):

1. **Master key:** $`(k_{\mathrm{m0}}, k_{\mathrm{m1}})`$ evaluated at `0x5748334D53545230` (`"WH3MSTR0"`) and `0x5748334D53545231` (`"WH3MSTR1"`) under key $`(m_0, m_1)`$.
2. **Three 128-bit subkeys** evaluated under key $`(k_{\mathrm{m0}}, k_{\mathrm{m1}})`$:
   - $`(k_{\mathrm{sup},0}, k_{\mathrm{sup},1})`$ at `0x5748335355504B30` / `...31` (`"WH3SUPK0/1"`) — packet supports $`G_{\mathrm{rx}}`$;
   - $`(k_{\mathrm{chk},0}, k_{\mathrm{chk},1})`$ at `0x57483343484B4B30` / `...31` (`"WH3CHKK0/1"`) — binary LDPC precode $`H_{\mathrm{LDPC}}`$;
   - $`(k_{\mathrm{tag},0}, k_{\mathrm{tag},1})`$ at `0x5748335441474B30` / `...31` (`"WH3TAGK0/1"`) — heavy-pencil buckets and tags.

Because $`(m_0, m_1)`$ maps $`(\mathrm{profile\_id}, \mathrm{seed}, K)`$ bijectively into $`\{0, 1\}^{128}`$ without mixing $`B_{\mathrm{msg}}`$ or $`S`$, one `PROT_READ`-immutable `WirehairV3EncoderPlan` compiled for $`(K, \mathrm{seed})`$ can encode arbitrary message and block sizes satisfying $`\lceil B_{\mathrm{msg}} / S \rceil = K`$, while encoder and decoder generate bit-identical graphs across all CPU architectures, ISA backends, and thread counts. (Callers carry `profile_id`, `message_bytes`, `block_bytes`, `seed`, and packet payloads inside an authenticated or integrity-checked transport frame.)

For default `seed == 0`, the compact `980 B` `.rodata` table $`c(K) = \mathrm{wh3\_default\_seed\_offset}(K)`$ (`486 / 262,143` non-zero offsets, $`c(K) \le 7`$) exhaustively certifies 100% deterministic `0`-overhead solvability at consecutive prefix repairs (`[K .. K + L - 1]`) across all $`K \in [2, 262{,}144]`$: full MDS across all $`2^K - 1`$ loss subsets on $`2 \le K \le 27`$, exact $`0..8`$ through $`0..3`$-loss on $`28 \le K \le 1{,}024`$ and $`2{,}049 \le K \le 8{,}192`$ (`C8` on $`28\text{..}38`$, `C7` on $`39\text{..}46`$, `C6` on $`47\text{..}64`$, `C5` on $`65\text{..}128`$ and $`257\text{..}512`$, `C4` on $`129\text{..}256`$, `C3` on $`513\text{..}1{,}024`$ and $`2{,}049\text{..}8{,}192`$), and exact $`0..2`$-loss (`C2`) across $`1{,}025 \le K \le 2{,}048`$ and $`8{,}193 \le K \le 262{,}144`$, while `seed ^ c(K)` preserves full 32-bit seed entropy without aliasing.

---

## 1.3 Constant-Weight Three-Class Packet Support Distribution

For any packet identifier $`i \in [0, 2^{32})`$, Wirehair V3 draws a sparse support $`\mathrm{supp}(i) \subset [0, N)`$ of total weight $`w \in \{5, 6\}`$, split into $`d_a`$ distinct active columns in $`[0, a)`$ and $`d_p`$ distinct hub columns in $`[a, N)`$:

**Step 1 — Fixed attempt-0 degree class.** Evaluate $`\mathrm{lo}_0 = \mathrm{SipHash}_{k_{\mathrm{sup}}}(i)`$ and extract the 5-bit selector $`\mathrm{sel} = \mathrm{lo}_0 \mathbin{\&} 31 \in \{0, \dots, 31\}`$. Regime thresholds $`0 \lt t_0 \lt t_1 \le 32`$ select one of three classes:

```math
(d_a, d_p) = \begin{cases} (d_{0, a},\; d_{0, p}) & \text{if } \mathrm{sel} \lt t_0, \\ (d_{1, a},\; d_{1, p}) & \text{if } t_0 \le \mathrm{sel} \lt t_1, \\ (d_{2, a},\; 0) & \text{if } \mathrm{sel} \ge t_1. \end{cases}
```

For **$`K \le 1{,}024`$**, every class has weight $`w = d_a + d_p = 6`$ (`draw_w = 20` bits per draw, packing $`5 + 6 \times 20 = 125 \le 128`$ bits into two 64-bit words); for **$`K \ge 1{,}025`$**, every class has weight $`w = d_a + d_p = 5`$ (`draw_w = 24` bits per draw, packing $`5 + 5 \times 24 = 125 \le 128`$ bits across $`N \le 288{,}816 \ll 2^{24}`$).

**Step 2 — Lemire + Floyd without-replacement sampling (bounded to 16 attempts).** For retry $`r = 0, \dots, 15`$, the 128-bit pair $`(\mathrm{lo}_r, \mathrm{hi}_r)`$ at counter tags $`i \mid (r \cdot 2^{33})`$ and $`i \mid (r \cdot 2^{33}) \mid 2^{32}`$ supplies `draw_w`-bit integers $`x_t`$ extracted at bit offset $`5 + t \cdot \mathrm{draw\_w}`$ across the concatenated 128-bit word (skipping the low 5 selector bits on every retry, with cross-word boundary extraction when $`5 + t \cdot \mathrm{draw\_w} \lt 64 \lt 5 + (t + 1) \cdot \mathrm{draw\_w}`$). Within each segment (population $`M \in \{a, p\}`$, take count $`c \in \{d_a, d_p\}`$), Floyd's algorithm ([Bentley & Floyd, 1987](#ref-floyd1987)) iterates $`j = M - c, \dots, M - 1`$, forming $`P_t = x_t (j + 1)`$:
   - If $`(P_t \bmod 2^{\mathrm{draw\_w}}) \lt (2^{\mathrm{draw\_w}} \bmod (j + 1))`$, the attempt rejects and increments $`r`$ (keeping attempt-0 class $`\mathrm{sel}`$ fixed). If all 16 attempts reject, sampling fails cleanly (surfacing as `WirehairV3_BadSeed`).
   - Otherwise $`\mathrm{pos} = \mathrm{base} + \lfloor P_t / 2^{\mathrm{draw\_w}} \rfloor`$ is uniform on $`[\mathrm{base}, \mathrm{base} + j]`$; if $`\mathrm{pos}`$ is already in the segment set, Floyd inserts $`\mathrm{base} + j`$.

**Proposition 1.1 (Conditional Uniformity & Bounded-Retry Class Probabilities).** *Under an ideal-PRF model for SipHash-2-4, conditioned on degree class $`C = c`$ and acceptance within the 16-attempt cap (single-attempt acceptance probability $`1 - \rho_c \ge 0.9140`$ across all production bands, so $`\rho_c^{16} \lt 10^{-17}`$), every $`c`$-subset occurs with exact probability $`1 / \binom{M}{c}`$. Fixed attempt-0 selection yields initial class weights $`\pi_0 = t_0 / 32`$, $`\pi_1 = (t_1 - t_0) / 32`$, $`\pi_2 = (32 - t_1) / 32`$, and bounded-retry conditional class probabilities $`\mathbb{P}[C = c \mid \mathrm{accept}] = \pi_c (1 - \rho_c^{16}) / \sum_j \pi_j (1 - \rho_j^{16})`$, agreeing with $`\pi_c`$ to $`\lt 10^{-16}`$.*

*Proof.* On $`[0, 2^b)`$ with $`R = j + 1 \le 2^b`$, discarding residues $`P_t \bmod 2^b \lt 2^b \bmod R`$ leaves exactly $`\lfloor 2^b / R \rfloor`$ preimages for every quotient $`q \in [0, R - 1]`$ ([Lemire, 2019](#ref-lemire2019)). Inducting on $`c`$ establishes Floyd's uniform subset distribution $`1 / \binom{M}{c}`$ on each accepted attempt. Since retries preserve attempt-0 class $`c`$ and fail with probability $`\rho_c^{16}`$, Bayes' rule gives the exact conditional weight formula. $`\blacksquare`$

---

## 1.4 Sparse Binary LDPC Precode $`H_{\mathrm{LDPC}}`$

Each of the $`N`$ columns enters $`c_0`$ or $`c_0 + 1`$ distinct rows of $`H_{\mathrm{LDPC}} \in \mathbb{F}_2^{S_{\mathrm{LDPC}} \times N}`$, generated deterministically from one SipHash-2-4 counter stream (`chk_k0, chk_k1`) in two linear CSR passes (degree histogram + scatter; parallelized bit-identically across up to `8` workers when $`N \ge 16{,}384`$):

- **Tiny blocks ($`K \le 63`$):** Column weight $`c_0`$ or $`c_0 + 1`$ with $`c_0 = 9`$ ($`K \le 32`$), $`c_0 = 7`$ ($`33 \le K \le 48`$), or $`c_0 = 6`$ ($`49 \le K \le 63`$), drawn via branchless 2-word Lehmer unranking (bit 63 of word 1 — `w1 >> 63` — selecting weight $`c_0`$ vs $`c_0 + 1`$).
- **Small blocks ($`64 \le K \le 128`$):** Column weight $`5`$ or $`6`$ (mean $`5.5`$), drawn via branchless 1-word Lehmer unranking (`6x10b + 1b`, bit 63 selecting weight `5` vs `6`).
- **Small-mid blocks ($`129 \le K \le 256`$):** Column weight $`4`$ or $`5`$ (mean $`4.5`$), drawn via branchless 1-word Lehmer unranking (`5x12b + 1b`).
- **Medium and large blocks ($`K \ge 257`$):** Column weight $`2`$ or $`3`$:
  - For $`769 \le K \le 2{,}048`$, packed bit-fields of width `20/21/21` bits plus the top 2 bits select $`25\%`$ weight-3 / $`75\%`$ weight-2 (mean $`2.25`$).
  - Elsewhere ($`257 \le K \le 768`$ and $`K \ge 2{,}049`$), packed `21/21/21`-bit fields plus bit 63 select $`50\%`$ weight-3 / $`50\%`$ weight-2 (mean $`2.50`$), giving $`\mathrm{nnz}(H_{\mathrm{LDPC}}) \approx 2.25 N\text{–}2.50 N`$.

---

## 1.5 Three-Bucket Heavy Matrix-Pencil Construction

The parameter `tag_m` counts buckets per axis. The independent pencil height `h` sets `h2_blk = 2*h/8` to 8 or 12.

To keep the $`h \in \{32, 48\}`$ heavy check rows $`(A_{\mathrm{heavy}} \oplus \theta B_{\mathrm{heavy}}) D = 0`$ linear-time in $`N`$, Wirehair V3 picks per-axis bucket count $`m \in [21, 87]`$ satisfying **$`N \lt m^3`$** across every band (`3m <= 261` buckets) and draws $`2h`$-bit bucket tag pairs $`(a_b, b_b) \in \mathbb{F}_2^h \times \mathbb{F}_2^h`$ from the `tag_k0, tag_k1` stream (packed into one 64-bit word `a = w0 & h_mask`, `b = (w0 >> h) & h_mask` for $`h = 32`$, or two 64-bit words holding `48b` of $`a_b`$ + `16b|32b` of $`b_b`$ for $`h = 48`$):

- **Tiny graphs ($`N \le 200`$):** Draws uniform triples $`(x_j, y_j, z_j) \in \{0, \dots, m - 1\}^3`$ without replacement — using a `1,160 B` (`145`-word) L1 stack membership bitmap for $`K \le 128`$ ($`N \le 192, m = 21, m^3 = 9{,}261 \le 9{,}280`$) and a `512`-entry open-addressed scratch hash table for $`K = 129\text{..}132`$ ($`N = 197\text{..}200, m = 29, m^3 = 24{,}389`$), preserving identical rejection draw order.
- **Medium & large graphs ($`N \gt 200`$):** Drives a full-period base-$`m`$ affine odometer $`\mathrm{state}_j = (\mathrm{state}_0 + j \cdot \Delta) \bmod m^3`$ with $`\Delta = d_x m^2 + d_y m + d_z`$, $`\gcd(d_z, m) = 1`$, extracts base-$`m`$ digits $`(u_0, v_0, w_0)`$, and applies a **Generalized Feistel modular-shear bijection** using three Fisher–Yates S-boxes $`\pi_0, \pi_1, \pi_2`$ on $`\{0, \dots, m - 1\}`$:

```math
\begin{aligned}
u_1 &= (u_0 + \pi_0(v_0) + \pi_1(w_0)) \bmod m, \\
v_1 &= (v_0 + \pi_2(w_0) + \pi_0(u_1)) \bmod m, \\
w_1 &= (w_0 + \pi_1(u_1) + \pi_2(v_1)) \bmod m.
\end{aligned}
```

For $`N \gt 8{,}192`$, these **3 rounds** output $`(x_j, y_j, z_j) = (u_1, v_1, w_1)`$; for $`200 \lt N \le 8{,}192`$, **2 additional rounds** $`u_2 = (u_1 + \pi_2(v_1) + \pi_0(w_1)) \bmod m`$, $`v_2 = (v_1 + \pi_1(w_1) + \pi_2(u_2)) \bmod m`$ output $`(u_2, v_2, w_1)`$ (5 rounds total).

**Proposition 1.2 (Collision-Free Bucket Triples & $`O(N)`$ Heavy Scatter).** *Across all three paths and every production band ($`N \lt m^3`$), the mapping $`j \mapsto (x_j, y_j, z_j) \in \{0, \dots, m - 1\}^3`$ is strictly injective on $`[0, N)`$ (distinct bucket triples per column; the subsequent random binary tag projection $`R_A, R_B`$ is not rejection-filtered). Writing $`A_{\mathrm{heavy}} = R_A S_{\mathrm{bkt}}`$ and $`B_{\mathrm{heavy}} = R_B S_{\mathrm{bkt}}`$ where $`S_{\mathrm{bkt}} \in \mathbb{F}_2^{3m \times N}`$ places 3 ones per column at $`x_j, m + y_j, 2m + z_j`$, evaluating heavy projections on the standard scatter path costs $`3 P_0`$ peeled bucket updates into a padded scratch buffer of at most $`264 \times 64\,\text{B} = 16.5\,\text{KiB}`$ (`16,704 B` logical, padded to 8-row blocks), followed by one $`2h \times 3m`$ binary panel projection.*

*Proof.* For $`N \le 200`$, explicit duplicate rejection enforces injectivity. For $`N \gt 200`$, $`\gcd(d_z, m) = 1 \implies \gcd(\Delta, m^3) = 1`$, so $`j \mapsto (u_0, v_0, w_0)`$ visits $`N \lt m^3`$ pairwise distinct triples. Each Generalized Feistel round modifies one coordinate by a function of the other two modulo $`m`$, hence is manifestly invertible via modular subtraction; composing 3 or 5 bijections preserves strict injectivity while diffusing all three coordinates on every odometer step. $`\blacksquare`$

---

## 1.6 Verified 11-Band Parameter Schedule (`K = 2 .. 262,144`)

Wirehair V3 uses **`Pc16`** (16-bit internal indices, $`2 \le K \le 58{,}368`$, max $`N = 64{,}368`$, guaranteeing $`K + \mathrm{max\_extra\_repairs} + S_{\mathrm{LDPC}} \le 65{,}344 \le 65{,}533`$ across the entire admitted extra-repair range $`0 \le \mathrm{max\_extra\_repairs} \le 1{,}024`$ (`0` selects default `16`; values above `1,024` return `WirehairV3_InvalidSize`)) and **`Pc32`** (32-bit internal indices, $`58{,}369 \le K \le 262{,}144`$, max $`N = 288{,}816`$). The index selector also checks `n > 65533` and `K + extra + s > 65533` before using 16-bit indices. Below is the exact executable schedule across all $`262{,}143`$ values of $`K`$ ($`A_b(x)`$ rounds $`x`$ up to a multiple of $`b`$):

| $`K`$ Range | $`h`$ | $`S_{\mathrm{LDPC}}`$ (Exact Formula) | Hub $`p`$ (Exact Formula) | $`m`$ | Wt / Bits | Classes ($`0 / 1 / 2`$) | $`t_0, t_1`$ (`/32`) |
| :--- | :---: | :--- | :--- | :---: | :---: | :---: | :---: |
| $`2\text{..}16`$ | $`32`$ | $`26\text{..}38`$ ($`26 + 2(K-2)`$ if $`\le 8`$, else $`38`$) | $`20`$ ($`\le 8`$), $`24`$ ($`\gt 8`$) | $`21`$ | $`6 / 20`$ | $`4+2 / 5+1 / 6+0`$ | $`16, 29`$ ($`\le 8`$), $`13, 27`$ |
| $`17\text{..}63`$ | $`32`$ | $`38\text{..}32`$ ($`38`$ if $`\le 57`$, else $`95 - K`$) | $`24`$ | $`21`$ | $`6 / 20`$ | $`4+2 / 5+1 / 6+0`$ | $`10, 24`$ |
| $`64\text{..}128`$ | $`32`$ | $`32`$ | $`24`$ ($`\le 68`$), $`28`$ ($`\le 96`$), $`32`$ ($`\gt 96`$) | $`21`$ | $`6 / 20`$ | $`4+2 / 5+1 / 6+0`$ | $`9, 23`$ |
| $`129\text{..}256`$ | $`32`$ | $`36`$ ($`\le 192`$), $`40`$ ($`\gt 192`$) | $`48`$ | $`29`$ | $`6 / 20`$ | $`2+4 / 3+3 / 6+0`$ | $`13, 23`$ |
| $`257\text{..}512`$ | $`48`$ | $`36\text{..}48`$ ($`A_4(36 + \lfloor 12(K-256)/256 \rfloor)`$) | $`60\text{..}88`$ ($`A_4(60 + \lfloor 28(K-256)/256 \rfloor)`$) | $`31`$ | $`6 / 20`$ | $`2+4 / 3+3 / 6+0`$ | $`16, 24`$ |
| $`513\text{..}1{,}024`$ | $`32`$ | $`64\text{..}72`$ ($`64`$ at $`513`$, $`A_4(64 + \lfloor 8(K-512)/512 \rfloor)`$) | $`80\text{..}88`$ ($`A_4(80 + \lfloor 8(K-512)/512 \rfloor)`$) | $`31`$ | $`6 / 20`$ | $`2+4 / 3+3 / 6+0`$ | $`16, 22`$ |
| $`1{,}025\text{..}2{,}048`$ | $`32`$ | $`72\text{..}168`$ ($`A_4(72 + \lfloor 96(K-1024)/1024 \rfloor)`$) | $`128\text{..}176`$ ($`A_4(128 + \lfloor 48(K-1024)/1024 \rfloor)`$) | $`31`$ | $`5 / 24`$ | $`2+3 / 3+2 / 5+0`$ | $`14, 21`$ |
| $`2{,}049\text{..}4{,}096`$ | $`48`$ | $`200\text{..}392`$ ($`A_8(\lceil 96K/1024 \rceil) + 8\mathbf{1}_{K \gt 3840}`$) | $`184\text{..}224`$ ($`A_8(180 + \lfloor 44(K-2048)/2048 \rfloor)`$) | $`47`$ | $`5 / 24`$ | $`2+3 / 3+2 / 5+0`$ | $`17, 22`$ |
| $`4{,}097\text{..}16{,}384`$ | $`48`$ | $`408\text{..}1{,}664`$ ($`A_8(408 + \lfloor 1256(K-4096)/12288 \rfloor)`$) | $`192\text{..}256`$ ($`A_8(192 + \lfloor 64(K-4096)/12288 \rfloor)`$) | $`47/55`$ ($`K \ge 6{,}145`$) | $`5 / 24`$ | $`2+3 / 3+2 / 5+0`$ | $`17, 22`$ |
| $`16{,}385\text{..}58{,}368`$ | $`48`$ | $`1{,}696\text{..}5{,}952`$ ($`A_{32}(\lceil 104K/1024 \rceil)`$) | $`256`$ | $`80/87`$ ($`K \ge 32{,}769`$) | $`5 / 24`$ | $`2+3 / 3+2 / 5+0`$ | $`17, 22`$ |
| $`58{,}369\text{..}262{,}144`$ | $`48`$ | $`5{,}952\text{..}26{,}624`$ ($`A_{64}(\lceil 104K/1024 \rceil)`$) | $`256`$ ($`\le 131072`$), $`320`$ ($`\gt 131072`$) | $`87`$ | $`5 / 24`$ | $`2+3 / 3+2 / 5+0`$ | $`17, 22`$ |

### Exact-$`K`$ Rank Conditions

When $`M_{\mathrm{rx}} = K`$ distinct packets arrive, the binary block $`[G_{\mathrm{rx}};\; H_{\mathrm{LDPC}}]`$ has $`K + S_{\mathrm{LDPC}} = N - h`$ rows and $`N`$ columns, so its nullity satisfies $`f \ge h`$. If binary rank drops by $`\Delta \ge 1`$, then $`f = h + \Delta \gt h`$ triggers the rank guard (`WirehairV3_NeedMore`) and recovery requires at least $`\Delta`$ additional independent packets. (At tiny $`K`$, birthday collisions over the finite support universe can occur for specific deterministic ID pairs; e.g., at $`K = 2`$ with $`a = 40, p = 20`$, exactly $`\binom{40}{4}\binom{20}{2} + \binom{40}{5}\binom{20}{1} + \binom{40}{6} = 34{,}362{,}640`$ distinct weight-6 supports exist across $`2^{32}`$ IDs.) Conversely, whenever $`f \le h`$, the rectangular $`h \times f`$ binary pencil $`A_f \oplus \theta B_f`$ has full column rank over $`\mathbb{F}_{2^{64}}`$ if and only if it has a nonzero $`f \times f`$ maximal minor in $`\mathbb{F}_2[X]`$, because any nonzero minor has degree $`\le f \le 48 \lt 64`$ and therefore cannot vanish at $`\theta`$ (Pillar I Theorem 3, `rectangular_binary_pencil_full_col_rank_iff_of_deg_gt`, in [`proofs/wirehair_v3_bounds/README.md`](../../proofs/wirehair_v3_bounds/README.md); see also [Ch. 3](03-binary-pencil-and-krylov.md)).

### What the four-term estimate counts

Suppose $`n_{\mathrm{rep}}`$ of the $`K`$ received packets are repairs. For class $`c`$, let $`w_c`$ be its initial selection probability and $`\Omega_c = \binom{a}{d_{a,c}}\binom{p}{d_{p,c}}`$ its support count. The collision term in [`compute_exact_p_lb`](../../test/Wh3Test.cpp) counts both repair–repair and systematic–repair pairs.

```math
P_{\mathrm{pair}} =
\left[\binom{n_{\mathrm{rep}}}{2} + n_{\mathrm{rep}}(K-n_{\mathrm{rep}})\right]
\sum_{c=0}^{2} \frac{w_c^2}{\Omega_c}.
```

At $`K=2`$, one repair alongside one systematic packet gives the same single pair as two repairs. The model also adds the expected number of empty LDPC rows $`S_{\mathrm{LDPC}}(1-\bar c/S_{\mathrm{LDPC}})^N`$, the random-pencil estimate $`(h-1.61)2^{-h}`$, and a scatter term $`\min(1,2^{h-r_{\mathrm{model}}})`$.

The three axis sums of $`S_{\mathrm{bkt}}`$ all equal the all-ones vector. This gives two row dependencies, so the raw rank is at most $`\min(N,3m-2)`$. Distinct triples do not guarantee equality. The test uses the more conservative model ceiling $`r_{\mathrm{model}}=\min(N-1,3m-2)`$. At $`K=2`$, $`N=60`$, $`m=21`$ and $`h=32`$, the model uses **rank $`\le 59`$**, giving $`2^{-27}`$. The actual scatter rank depends on the seed.

Across all $`262{,}143`$ block counts the estimate peaks at $`7.809\times10^{-7}`$ at $`K=192`$ for both the 99% and 100% loss sweeps (rounded). This heuristic omits higher-order sparse dependencies and peel-core exhaustion. The separate Monte Carlo campaign observed 33 exact-$`K`$ misses in 150 million trials. Encoder initialization with `seed = 0` succeeded for all block counts.

---

## Primary References for Chapter 1

- <a id="ref-luby2002"></a>M. Luby, "LT Codes," *Proc. 43rd Annual IEEE Symposium on Foundations of Computer Science (FOCS 2002)*, pp. 271–280, 2002.
- <a id="ref-shokrollahi2006"></a>A. Shokrollahi, "Raptor Codes," *IEEE Transactions on Information Theory*, 52(6):2551–2567, 2006.
- <a id="ref-rfc6330"></a>M. Luby, A. Shokrollahi, M. Watson, T. Stockhammer, and L. Minder, "RaptorQ Forward Error Correction Scheme for Object Delivery," IETF RFC 6330, 2011.
- <a id="ref-floyd1987"></a>J. Bentley and R. Floyd, "Programming Pearls: A Sample of Brilliance," *Communications of the ACM*, 30(9):754–757, 1987.
- <a id="ref-lemire2019"></a>D. Lemire, "Fast Random Integer Generation in an Interval," *ACM Transactions on Modeling and Computer Simulation*, 29(1):3:1–3:12, 2019.
- <a id="ref-siphash"></a>J.-P. Aumasson and D. J. Bernstein, "SipHash: A Fast Short-Input PRF," *INDOCRYPT 2012*, LNCS 7668, pp. 489–508, 2012.
