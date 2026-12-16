# Chapter 3 — `WIREHAIR_3.0` Descriptor, $`S\text{-TAIL}`$ Unpadded Framing & Zero-Copy Receive FSM

[Back to `math_details.md`](../../math_details.md) | [Prev: Chapter 2 (`R1-Flat` & `R2-Ring` Precode)](02-r1-flat-and-r2-ring-precode.md)

---

## 3.1 Canonical 32-Byte `"WHV3"` Wire Descriptor

Every Wirehair V3 session is parameterized completely by a 32-byte little-endian `WirehairV3Descriptor` (`WIREHAIR_V3_DESCRIPTOR_BYTES == 32`):

| Byte Offset | Width | Field | Validated Contract |
| :--- | :--- | :--- | :--- |
| `0 .. 3` | `4 B` | `magic[4]` | Exact ASCII `"WHV3"` (`0x57, 0x48, 0x56, 0x33`) |
| `4 .. 7` | `uint32_t` LE | `encoding_version` | `WIREHAIR_V3_ENCODING_VERSION == 1` |
| `8 .. 15` | `uint64_t` LE | `profile_id` | `WIREHAIR_V3_PROFILE_STANDARD_2026_12` (`0x5748563332303236ULL`, `"WHV32026"`) |
| `16 .. 23` | `uint64_t` LE | `message_bytes` ($`M`$) | $`M \gt 0`$ and $`2 \le \lceil M / S \rceil \le 4{,}194{,}304`$ |
| `24 .. 27` | `uint32_t` LE | `block_bytes` ($`S`$) | $`7 \le S \le 67{,}108{,}864`$ (`64 MiB`) |
| `28 .. 31` | `uint32_t` LE | `seed` | Arbitrary 32-bit session seed (feeds deterministic `Wh3SplitMix64`) |

Derived block parameters are exact and overflow-checked:

```math
K = \left\lceil \frac{M}{S} \right\rceil = \left\lfloor \frac{M - 1}{S} \right\rfloor + 1,
\qquad
S_{\mathrm{final}} = M - (K - 1) S \in \{1, \dots, S\}.
```

Packet wire lengths contain **zero header or padding bytes**:
- Systematic packets $`0 \le \mathrm{id} \lt K - 1`$: exact length $`S`$.
- Final systematic packet $`\mathrm{id} = K - 1`$: exact length $`S_{\mathrm{final}}`$.
- All repair packets $`K \le \mathrm{id} \lt 2^{32}`$: exact length $`S`$.

---

## 3.2 Complete 9-Field Unpadded $`S\text{-TAIL}`$ Specification ($`S \ge 7\text{ B}`$)

Many erasure codecs require $`S`$ to be a multiple of $`4`$, $`8`$, or $`64`$ bytes (or silently pad wire repairs). Wirehair V3 supports **every integer block size $`S \ge 7`$** with zero wire inflation by splitting $`S`$ into full bulk lanes plus at most one wide finite-field tail lane $`t`$ whose bit width $`8t`$ strictly exceeds the regime's algebraic rank requirement:

- **In `R0-Cauchy` (`r0_split_bytes`):** Requires $`8t \gt 32`$ when $`S \bmod 4 \neq 0`$. Since $`S \ge 7`$, setting $`t = 4 + (S \bmod 4) \in \{5, 6, 7\}`$ leaves $`S_{\mathrm{tower}} = S - t \ge 0`$ divisible by $`4`$ (`0` tail when $`4 \mid S`$).
- **In `R1-Flat` & `R2-Ring` (`wh3_split_sparse_lanes`):** Requires $`8t \gt h = 52`$ when $`S \bmod 8 \neq 0`$.
  - If $`S \bmod 8 = 0`$: $`\ell = S / 8`$ full `uint64_t` $`\mathbb{F}_{2^{64}}`$ lanes and $`t = 0`$.
  - If $`S \bmod 8 = 7`$: $`\ell = \lfloor S / 8 \rfloor`$ full $`\mathbb{F}_{2^{64}}`$ lanes ($`\ell = 0`$ when $`S = 7`$) and $`t = 7`$ ($`56 \gt 52`$ bits).
  - If $`S \bmod 8 = r \in \{1, \dots, 6\}`$ (so $`S \ge 9`$): $`\ell = \lfloor S / 8 \rfloor - 1 \ge 0`$ full $`\mathbb{F}_{2^{64}}`$ lanes and $`t = 8 + r \in \{9, 10, 11, 12, 13, 14\}`$ ($`72 .. 112 \gt 52`$ bits).

All `9` tail widths evaluate deterministically inside the two-word portable `Wh3U128 { uint64_t lo, hi; }` register type (`codec/v3/wh3_internal.hpp`, `0` `__int128` requirement) modulo irreducible binary polynomials $`x^{8t} + p_{\mathrm{low}}(x)`$:

| Tail Bytes $`t`$ | Field Degree $`8t`$ | Regimes Using $`t`$ | Low Polynomial Hex | Irreducible Modulus $`p_{8t}(x) \in \mathbb{F}_2[x]`$ |
| ---: | ---: | :--- | :--- | :--- |
| `5 B` | `40 bits` | `R0` ($`S \equiv 1 \pmod 4`$) | `0x039` | $`x^{40} + x^5 + x^4 + x^3 + 1`$ |
| `6 B` | `48 bits` | `R0` ($`S \equiv 2 \pmod 4`$) | `0x02D` | $`x^{48} + x^5 + x^3 + x^2 + 1`$ |
| `7 B` | `56 bits` | `R0` ($`S \equiv 3 \pmod 4`$), `R1/R2` ($`S \equiv 7 \pmod 8`$) | `0x095` | $`x^{56} + x^7 + x^4 + x^2 + 1`$ |
| `9 B` | `72 bits` | `R1/R2` ($`S \equiv 1 \pmod 8`$) | `0x05F` | $`x^{72} + x^6 + x^4 + x^3 + x^2 + x + 1`$ |
| `10 B` | `80 bits` | `R1/R2` ($`S \equiv 2 \pmod 8`$) | `0x0AF` | $`x^{80} + x^7 + x^5 + x^3 + x^2 + x + 1`$ |
| `11 B` | `88 bits` | `R1/R2` ($`S \equiv 3 \pmod 8`$) | `0x03F` | $`x^{88} + x^5 + x^4 + x^3 + x^2 + x + 1`$ |
| `12 B` | `96 bits` | `R1/R2` ($`S \equiv 4 \pmod 8`$) | `0x06F` | $`x^{96} + x^6 + x^5 + x^3 + x^2 + x + 1`$ |
| `13 B` | `104 bits` | `R1/R2` ($`S \equiv 5 \pmod 8`$) | `0x01B` | $`x^{104} + x^4 + x^3 + x + 1`$ |
| `14 B` | `112 bits` | `R1/R2` ($`S \equiv 6 \pmod 8`$) | `0x039` | $`x^{112} + x^5 + x^4 + x^3 + 1`$ |

---

## 3.3 Transactional Zero-Copy Receive FSM & Pigeonhole `+0 B` Slot Backup

When `WirehairV3DecoderOptions::external_output_buf` is supplied (`K * S` bytes), the decoder manages a pool of $`K + E`$ packet slots ($`E = \mathrm{max\_extra\_repairs} \in [1, 1024]`$, default `16`):
- Slots $`[0, K)`$ point directly into `external_output_buf[s * S]`.
- Slots $`[K, K + E)`$ point into `extra_blocks[(s - K) * S]` inside the arena.

Each slot $`s \in [0, K + E)`$ carries a 2-bit state `slot_state_2b` (`codec/v3/wh3_c_api.cpp`):
- **`0` (Free):** Available for `wirehair_v3_decoder_reserve_slot()`.
- **`1` (Reserved):** Checked out to caller NIC/DMA (`reserve_slot` prefers free extra slots $`\ge K`$ first, falling back to free $`\lt K`$ slots so async rings up to depth $`K + E`$ never stall).
- **`2` (Committed Home / Repair):** Holds systematic block $`s`$ in its home slot $`s \lt K`$, or a committed repair packet in any slot $`\in [0, K + E)`$.
- **`3` (Displaced Systematic):** Holds a committed systematic block $`\mathrm{pid} \lt K`$ temporarily parked in slot $`s \neq \mathrm{pid}`$ because its home slot $`\mathrm{pid}`$ was in state `1` (Reserved by another in-flight DMA descriptor) when $`\mathrm{pid}`$ was committed.

### Global Non-Collision Invariant
Whenever `commit_slot(slot, pid, len)` commits a systematic packet $`\mathrm{pid} \lt K`$ from `slot != pid`:
- If `state(pid) == 0` (Free), the payload copies into home slot `pid` and `slot` returns to state `0`.
- If `state(pid) in {2, 3}` (either a repair or an earlier displaced systematic was parked at `pid`), `commit_slot` swaps their payloads in $`O(1)`$ via `slot_rx_pos[pid]`, leaving `pid` at home (`state(pid) = 2`) and the swapped occupant in `slot`.
- Only when `state(pid) == 1` (Reserved) does `pid` park at `slot` with `state(slot) = 3` (`++displaced_count`).

Consequently, **no displaced systematic (`state == 3`) ever occupies a slot $`d \lt K`$ whose own systematic packet has arrived (`sys_received_bits[d] == 0` always for $`d \lt K`$ with `state(d) == 3`)**.

### Theorem 3.1 (Pigeonhole `+0 B` Slot-Backup Guarantee)
Suppose `wirehair_v3_decoder_try_decode()` is invoked with $`C \ge K`$ committed unique packets while an arbitrary subset of slots remains pre-reserved in state `1` by asynchronous caller DMA:
- Let $`S_{\mathrm{disp\_home}} = \{s \lt K : \mathrm{state}(s) = 1 \land \mathrm{sys\_received\_bits}[s] = 1\}`$ be the home slots of all currently displaced systematic packets ($`\lvert S_{\mathrm{disp}} \rvert = \lvert S_{\mathrm{disp\_home}} \rvert`$).
- Let $`S_{\mathrm{miss}} = \{s \lt K : \mathrm{state}(s) = 1 \land \mathrm{sys\_received\_bits}[s] = 0\}`$ be all pre-reserved **missing** systematic slots holding uncommitted caller bytes $`U_s`$.
- Let $`R_{\ge K} = \lvert \{s \in [K, K + E) : \mathrm{state}(s) = 1\} \rvert`$ be the pre-reserved extra slots, and $`F`$ be total free (`state == 0`) slots.

**Claim:** *Every displaced systematic parked below $`K`$ ($`D_{\lt K} \subseteq S_{\mathrm{disp}}`$) can be evacuated into $`[K, K + E)`$ before solving (`Step A`), and every uncommitted DMA buffer $`U_s`$ ($`s \in S_{\mathrm{miss}}`$) can be swap-preserved into a distinct extra slot in $`[K, K + E)`$ (`Step B`) using `extra_pkt_ids[0..E-1]`, with **zero additional arena or stack allocations**.*

**Proof:** Every slot in the $`(K + E)`$-slot pool belongs to exactly one of the disjoint sets: the $`C`$ committed packet slots (`state in {2, 3}`), the $`\lvert S_{\mathrm{disp\_home}} \rvert + \lvert S_{\mathrm{miss}} \rvert + R_{\ge K}`$ reserved slots (`state == 1`), or the $`F`$ free slots (`state == 0`):

```math
C + \lvert S_{\mathrm{disp\_home}} \rvert + \lvert S_{\mathrm{miss}} \rvert + R_{\ge K} + F = K + E.
```

Partitioning $`S_{\mathrm{disp}} = D_{\lt K} \sqcup D_{\ge K}`$ (so $`\lvert D_{\lt K} \rvert + \lvert D_{\ge K} \rvert = \lvert S_{\mathrm{disp\_home}} \rvert`$) and rearranging with $`C - K \ge 0`$ and $`F \ge 0`$ gives the exact count of non-reserved, non-$`D_{\ge K}`$ extra slots in $`[K, K + E)`$ (`state in {0, 2}`):

```math
(E - R_{\ge K}) - \lvert D_{\ge K} \rvert
= (C - K) + \lvert D_{<K} \rvert + \lvert S_{\mathrm{miss}} \rvert + F
\ge \lvert D_{<K} \rvert + \lvert S_{\mathrm{miss}} \rvert. \qquad \blacksquare
```

Thus:
1. **`Step A` (Pre-Solve Evacuation):** All $`\lvert D_{\lt K} \rvert`$ displaced systematics below $`K`$ evacuate into `state in {0, 2}` extra slots (swapping with any parked repair in $`O(1)`$), so reconstructing missing systematic slots $`d \lt K`$ never overwrites a displaced systematic block.
2. **`Step B` (Uncommitted DMA Preservation):** All $`\lvert S_{\mathrm{miss}} \rvert`$ pre-reserved missing slots swap their uncommitted caller bytes $`U_s`$ with distinct remaining `state in {0, 2}` extra slots $`K + e`$ (recording `extra_pkt_ids[e] = s`). If `decoder_solve` returns `NeedMore` or `BadSeed`, the swaps roll back losslessly; once `decoder_solve` succeeds (`Step C`), swapping back restores $`U_s`$ untouched into `output_blocks[s]` while keeping the authoritative reconstructed block in `extra_blocks[e]`.
3. **Post-Decode In-Place & Duplicate Settlement:** `recover()` and `recover_block()` overlay `extra_blocks[e]` unconditionally (including in-place `recover(dec, external_output_buf, ...)`), while subsequent `commit_slot` calls on any still-reserved `state == 1` slot validate duplicates against the authoritative block in `extra_blocks[e]` and copy the authoritative plaintext home once the caller releases or commits that DMA descriptor.

---

## 3.4 Side-by-Side `WIREHAIR_2.0` (`0x14D`) ABI & Symbol Isolation

Wirehair V3 (`codec/v3/*`) is compiled as isolated C++20 `-fno-exceptions -fno-rtti -fno-lto` translation units exporting strictly `20` C99 functions under ELF symbol version `WIREHAIR_3.0`, alongside the existing `53` C functions under `WIREHAIR_2.0` (`73` total exports in [`abi/wirehair.map`](../../abi/wirehair.map)):
- Legacy `WIREHAIR_2.0` retains its frozen `0x14D` field tables (`gf256.cpp`), C++11 headers, and wire format ([`V2_WIRE_PROFILE.md`](../../V2_WIRE_PROFILE.md)) with **zero shared mutable state** and **zero cross-calls** between V2 and V3.
- Every V3 object file is verified by [`scripts/audit_isa.py`](../../scripts/audit_isa.py) to contain `0` baseline SIMD leaks (`popcnt`, `tzcnt`, `lzcnt`, SSE3+, AVX, GFNI), `0` `%zmm` or ARM64 `Q`-register stack spills across inner loops, `0` unconjugated `0x11B` GFNI ops, and `0` `.init_array` or `__cxa_guard_acquire` symbols.
