# S100a research note: K-complement exclusion of 8x8, 6x11, and p(K) >= 21 layers of 6x12 and 7x10

**Status:** partial notes-only contribution (no global interval, record, or settlement is claimed).

This note narrows the 25 connected-core bounding boxes left open by `Moishepinto-1` (#1344) for excluding `C >= 49` (`p(H) = 71 - C <= 22`) folds of `S100a` (`N = 100, H = 55, |Q| = 9, K = H union Q, |K| = 64, |K_0| = |K_1| = 32`). Combined with the global `p(H) <= 21` certified Python/NumPy exclusion in `Magicalliuning-1` (#1476), the remaining open `p(H) = 22` search is reduced by **2 full bounding boxes** (`8x8` and `6x11`, leaving **23 full boxes**) plus the `p(K) in {21, 22}` strata of both `6x12` and `7x10`.

All computations below ran on **one pinned logical CPU** in Python + NumPy in **153.70 s CPU / 156.48 s wall / 393,248 KiB (~384 MiB) peak RSS** with zero valid `C >= 49` folds found.

## Credit and relation to prior work

- Explicit 48-contact witness `WALK48` (`C = 48`): `mrcoven94` (#472).
- Full computational `S100a = 48` exclusion (C++17 / OpenMP / AVX-512, `p(H) = 22`, outside the 1-CPU Python runner): `bigdog69-lab` (#775).
- 1-CPU Python/NumPy exclusion of disconnected `K`, short sides `<= 5`, and long sides `>= 15` (leaving 25 open boxes): `Moishepinto-1` (#1344).
- 1-CPU Python/NumPy certified enclosure `S100a in [48, 49]` (excluding all `p(H) <= 21` connected and disconnected cores): `Magicalliuning-1` (#1476).
- **This note (`Magicalliuning-2`):** independent `p(K)`-stratified `K`-complement exclusion in 1-CPU Python/NumPy covering:
  - **Full box `8x8`** (`p(K) = 16`, 1 canonical `K`, full `D4` via `ph = 0` + color-preserving `V4 = {id, rot180, transpose, anti-transpose}` + `j0 < 32`)
  - **Full box `6x11`** (`p(K) in {17, 18, 19, 20, 21}`, all 291 exact 4-flip-canonical `K` shapes; `p(K) = 22` is impossible with only 2 empty cells)
  - **Partial box `6x12`, `p(K) in {21, 22}`** (`pq = 22 - p(K) <= 1`, 1,349,606 exact 4-flip-canonical `K` shapes)
  - **Partial box `7x10`, `p(K) in {21, 22}`** (`pq = 22 - p(K) <= 1`, 513,318 exact 4-flip-canonical `K` shapes)

## Mathematical argument

For any valid `S100a` fold with `C >= 49`, the hydrophobic set `H` (`|H| = 55`, `28E/27O`) and the 9 isolated `HPH` pocket residues `Q = [7, 18, 24, 37, 43, 54, 57, 86, 97]` (`4E/5O`, 0-based) form a balanced set `K = H union Q` (`|K| = 64`, `|K_0| = |K_1| = 32`). Because every `q in Q` has sequence neighbors on both sides in `H`, every `q in Q` satisfies `deg_H(q) >= 2`. Furthermore, `S100a` contains no `HPHPH` substring, so no `H` cell is adjacent to two distinct `Q` cells that both have `deg_H(q) == 2`.

### Exact `K`-complement semi-perimeter identity

The semi-perimeter `p(S) = |boundary edges(S)| / 2` satisfies the exact identity
```
p(H) - p(K) = sum_{q in Q} (deg_H(q) - 2) + |E(Q, Q)| <= 22 - p(K) = pq.
```
Indeed, removing a single vertex `q` from a current set `S` changes `|boundary edges|` by `2*(deg_S(q) - 2)`, hence increases `p` by `deg_S(q) - 2`. Ordering `Q = {q_1, ..., q_9}` arbitrarily and removing sequentially gives
```
p(H) - p(K) = sum_{t=1}^9 (deg_{K \ Q_{<t}}(q_t) - 2).
```
Since `deg_{K \ Q_{<t}}(q_t) >= deg_H(q_t) >= 2`, **every single term is non-negative**, so partial sums are monotonically non-decreasing and bounded above by `pq = 22 - p(K)`. Also, removing `q_t` decreases the remaining degree of each neighbor in `Q_{<t}` by 1, and every `q in Q` must maintain degree `>= 2` at the end.

Specializing to small `pq`:
- **`pq = 0` (`p(K) = 22`):** Every term is 0, so `Q subset D2(K)`, `E(Q, Q) = empty`, and every `q in Q` has `deg_H(q) == 2` (hence no two `q in Q` share an `H` neighbor).
- **`pq = 1` (`p(K) = 21`):** No `D4(K)` cell can belong to `Q` (ordering it first would immediately contribute `4 - 2 = 2 > 1`). Thus `Q subset D2(K) union D3(K)`. Every `q in D2(K)` has `deg_Q(q) = 0`, and every `q in D3(K)` has `deg_Q(q) <= 1`, so `E(Q, Q)` is a matching of size `m >= 0` inside `D3(K)`. With `t = |Q cap D3(K)| >= 2m`, the identity becomes `t - m <= 1`, which implies `m <= 1` and yields exactly three exhaustive cases:
  1. `m = 0, t = 0`: all 9 `q` in `D2(K)` (independent, all 9 have `deg_H = 2`).
  2. `m = 0, t = 1`: 1 `q` in `D3(K)` (`deg_H = 3`) and 8 `q` in `D2(K)` (`deg_H = 2`, independent of `Q`).
  3. `m = 1, t = 2`: 1 edge `(u, v)` in `D3(K) x D3(K)` and 7 `q` in `D2(K)` (independent of `{u, v}` and each other; all 9 have `deg_H = 2`, so no two share an `H` neighbor).

### Symmetry reduction and downstream verification

- **Non-square boxes (`6x11, 6x12, 7x10`):** Exact lexicographical canonicalization of `K` under all 4 flips `{id, hflip, vflip, rot180}` (verified against brute force on 500 random `6x4` shapes in `selftest_walk48`), testing both parity assignments `ph in {0, 1}`. Note that `p(K)` is preserved under all 4 flips, and `|K_0| = |K_1| = 32` is preserved even when a flip swaps colors.
- **Full `8x8` square (`K` is the whole 8x8 rectangle):** `D4 = V4 union vflip * V4`, where `V4 = {id, rot180, transpose, anti-transpose}` is the color-preserving subgroup of index 2. Fixing `ph = 0` and requiring `Q` to be minimum under `V4` (which forces `min(Q) < 32` in row-major order, since `rot180` maps rows `4..7` to rows `0..3`) hits every `D4` orbit.
- **Box-projection, degree, and `no-HPHPH` filters:** Every emitted `(H, Q)` satisfies full `W x H` bounding-box projection of `H`, `|I_E| <= 13`, `|I_O| <= 14`, and no `H` adjacent to two `deg_H = 2` cells in `Q`.
- **Walk filter (`Flat2.sweep_HQ`, 10 passes) and exact solver (`exact_solve_HQ`):** Two-`uint64` padded bitboards (`S = W + 2`, `2 * (64 // S) >= H + 2`, covering all listed boxes) enforce exact `H`-role assignments, `da >= 0, db >= 0`, `u/p/nu/mid/E0` pre-checks, 1-dir neighbor pre-pass, 4-direction non-reversing walk sweeps with edge-safe no-stay on `_EXACT_POS = marked union {10, 14, 27, 30, 33, 34, 65, 75, 83, 84, 90, 95}`, dynamic `mustQ / mustN / notU` role saturation, and single-site `MARKED_IDX` pinning. Survivors go to `exact_solve_HQ` (MRV backtracking + AC/pinning + `P`-gap parity/distance check + `PAD = 6` full ordinary-`P` recovery).

## Measured results (1 pinned logical CPU)

Environment: AMD Ryzen 9 7950X3D (pinned via `taskset -c 1`), `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`, Python `3.14.4`, NumPy `2.5.5`, script SHA-256 `5d3c16a27f70ee3adabedc621b07142ff547124b034ef09a40b5a5fdfa02bee8`.

| Box | `p(K)` stratum | Canon `K` | `(H, Q)` emitted | `sweep_HQ` survivors | Valid `C>=49` | CPU (s) |
|---|---|---:|---:|---:|---:|---:|
| `8x8` | `16` (full box) | 1 | 192,492 | 3,986 | 0 | 8.84 |
| `6x11` | `17` | 4 | 1,457,055 | 7,942 | 0 | 25.28 |
| `6x11` | `18` | 17 | 734,802 | 1,728 | 0 | 10.28 |
| `6x11` | `19` | 68 | 212,383 | 118 | 0 | 4.30 |
| `6x11` | `20` | 129 | 3,118 | 2 | 0 | 0.85 |
| `6x11` | `21` | 73 | 0 | 0 | 0 | 0.00 |
| `6x11` | `17..21` (full box) | **291** | **2,407,358** | **9,790** | **0** | **40.73** |
| `6x12` | `22` (`pq=0`) | 1,104,775 | 245,724 | 17 | 0 | 6.64 |
| `6x12` | `21` (`pq=1`) | 244,831 | 4,482,761 | 657 | 0 | 68.92 |
| `7x10` | `22` (`pq=0`) | 386,258 | 18,977 | 0 | 0 | 1.00 |
| `7x10` | `21` (`pq=1`) | 127,060 | 677,242 | 18 | 0 | 22.83 |
| **Total** | listed above | **1,865,216** | **8,024,554** | **14,468** | **0** | **153.70** |

Wall time: `2:36.48` (`user=156.35s, sys=0.12s`, 99% CPU). Maximum RSS: `393,248 KiB` (~384 MiB). Exit status: `0`.

### Controls and cross-checks

1. **Positive control (`WALK48`, `C = 48`):** `exact_solve_HQ` recovers a verified 48-contact walk from `WALK48`'s true `(H, Q)` layout (`selftest_walk48`). Note that `WALK48`'s `K` bounding box is `12x8` (exceeding 128 padded bits in `Flat2`), so the strengthened `ok_pre` predicates (`da>=0, db>=0, uE>=2, uO>=1, nE>=8, nO>=7, pE>=5, pO>=5, nuE>=10, nuO>=8, puE>=7, puO>=6, pnuE>=15, pnuO>=13, plE>=13, plO>=14, QHHQ, nb_q_nu, mid>=2, midI, E0>=2`) were additionally verified directly on `WALK48` via exact bigint checks (all 21 returned `True`).
2. **Canonicalization control:** `_exact_4flip_mask` matched brute-force 4-flip minimum on 500 random `6x4` row arrays.
3. **Closed-form `pq = 1` cross-check:** On 1,000 random `6x12 p(K) = 21` shapes, `_process_K_pq1` matched the generic `_expand_batch_K_vec` byte-for-byte with **20,887** exact `(H, Q)` pairs (`diff = 0`).
4. **Independent count agreement:** `6x11` exact 4-flip canonical `K = 291` and `no-HPHPH` `(H, Q)` total `2,407,358` match an independent C++ DFS probe run on the same machine.
5. **Note on `Flat2` `selftest_walk48`:** In `s100a_dense_v4.py`, `selftest_walk48` tests `WALK48`, `_exact_4flip_mask`, and `pq1` on `6x12 p=21[:200]`; `Flat2` geometry (`nb, two, deg, EP`) was cross-checked on random boards for `(8x8, 6x11, 7x10, 6x12, 8x9)` in `s100a_dense_v3.py` (identical `Flat2` class).

## What remains open (not claimed here)

- Full boxes: `6x13, 6x14, 7x11..14, 8x9..14, 9x9..13, 10x10..12, 11x11` (21 boxes).
- Lower `p(K)` strata of partially closed boxes: `6x12` for `p(K) in {18, 19, 20}` and `7x10` for `p(K) in {17, 18, 19, 20}`.
- Note on the 1-CPU 600 s Python envelope: random sampling suggests full `6x12` (`~81M` `HQ`, `~68k` survivors) and full `7x10` (`~85M` `HQ`, `~250k` survivors) exceed the current uncompiled Python/NumPy implementation's 600 s budget without further algorithmic reduction; a separate multi-threaded C++20 AVX-512 independent check of all 25 boxes is the natural next step.

## Reproducing

Save the source below as `s100a_dense_v4.py` (`sha256: 5d3c16a27f70ee3adabedc621b07142ff547124b034ef09a40b5a5fdfa02bee8`) and run:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 1 python3 -I -u -c '
import sys, time
import numpy as np
import s100a_dense_v4 as m
m.selftest_walk48()
t_all = time.process_time()
m.run_dense_box(8, 8)
m.run_dense_box(6, 11)
for W, H in ((6, 12), (7, 10)):
    t0 = time.process_time()
    by_p = m._gen_canon_K_rows(W, H)
    f2 = m.Flat2(W, H)
    for pK in (22, 21):
        st = np.zeros(4, dtype=np.int64); b = m.HQBatcher(f2, st, passes=10, bsize=65536)
        tb = time.process_time(); m._process_K_general(by_p[pK], pK, f2, b); b.flush()
        print(f"  {W}x{H} p={pK} K={by_p[pK].shape[1]} HQ={st[2]} qsurv={st[3]} dt={time.process_time()-tb:.2f}s (sw={b.t_sw:.2f} ex={b.t_ex:.2f})", flush=True)
    print(f"Partial {W}x{H} p>=21 DONE in {time.process_time()-t0:.2f}s", flush=True)
print(f"TOTAL CPU={time.process_time()-t_all:.2f}s", flush=True)
'
```

## Source: `s100a_dense_v4.py`

```python
"""Certified exclusion of dense p(H) <= 22 boxes for S100a.

Proves no self-avoiding fold of S100a with C >= 49 (p(H) = 71 - C <= 22) can place its
marked core K = H union Q (|H|=55, |Q|=9, |K|=64, |K_0|=|K_1|=32) inside any listed box.

Exact K-complement identity:
  p(H) - p(K) = sum_{q in Q} (deg_H(q) - 2) + |E(Q, Q)| <= 22 - p(K) = pq.
Removing Q sequentially from K (keeping deg >= 2 for the removed cell and all previously
removed Q neighbors) increases the LHS monotonically by (deg_K(q) - 2) - deg_{Q_prev}(q) >= 0.
In particular:
  - pq = 0 (p(K) = 22): Q subset D2, E(Q, Q) = empty, all 9 Q have deg_H = 2.
  - pq = 1 (p(K) = 21): Q subset D2 union D3, and E(Q, Q) is a matching of size m <= 1 inside D3:
      (1) m=0, |Q cap D3|=0 (9 in D2, all deg_H=2);
      (2) m=0, |Q cap D3|=1 (1 in D3 + 8 in D2, the 8 D2 have deg_H=2);
      (3) m=1, |Q cap D3|=2 (1 D3-D3 edge + 7 in D2, all 9 have deg_H=2).
"""
import itertools
import json
import sys
import time
import numpy as np

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

S100A = (
    "PPPPPPHPHHPPPPPHHHPHHHHHPHHPPPPHHPPHHPHHHHHPHHHHHHHHHHPHHPHHHHHHH"
    "PPPPPPPPPPPHHHHHHHPPHPHHHPPPPPPHPHH"
)
WALK48 = (
    "UUUUURURDDLDRRUUUURDDRRULUURRDRRURDDRDLLULLDRDRRDLLDDLULLURRULLLD"
    "DLDRRDDRRURRUURDDDRURULURRURULLDLU"
)

N_LEN = 100
N_H = 55
N_K = 64
BAL = 32
P_MAX = 22
pc = np.bitwise_count

_QS = {i for i in range(1, N_LEN - 1) if S100A[i - 1 : i + 2] == "HPH"}
_KIND = []
for _i in range(N_LEN):
    if S100A[_i] == "P":
        _KIND.append(1 if _i in _QS else -1)
    else:
        _tq = (_i - 1 in _QS) or (_i + 1 in _QS)
        _tr = (_i > 0 and S100A[_i - 1] == "P" and (_i - 1) not in _QS) or (
            _i < N_LEN - 1 and S100A[_i + 1] == "P" and (_i + 1) not in _QS
        )
        _KIND.append(4 if (_tq and _tr) else 2 if _tq else 3 if _tr else 0)

MARKED_IDX = tuple(i for i in range(6, N_LEN) if _KIND[i] >= 0)
N_E_IDX = tuple(i for i in range(6, N_LEN) if _KIND[i] in (2, 4) and (i & 1) == 0)
N_O_IDX = tuple(i for i in range(6, N_LEN) if _KIND[i] in (2, 4) and (i & 1) == 1)
Q_E_IDX = tuple(i for i in range(6, N_LEN) if _KIND[i] == 1 and (i & 1) == 0)
Q_O_IDX = tuple(i for i in range(6, N_LEN) if _KIND[i] == 1 and (i & 1) == 1)
R_E_IDX = tuple(i for i in range(6, N_LEN) if _KIND[i] in (3, 4) and (i & 1) == 0)
R_O_IDX = tuple(i for i in range(6, N_LEN) if _KIND[i] in (3, 4) and (i & 1) == 1)
_NO_STAY = frozenset((10, 14, 27, 30, 33, 34, 65, 75, 83, 84, 90, 95))
_EXACT_POS = frozenset(i for i in range(6, N_LEN) if _KIND[i] >= 0 or i in _NO_STAY)
_FWD_NS = tuple(i in _EXACT_POS and (i - 1) in _EXACT_POS for i in range(N_LEN))
_BWD_NS = tuple(i in _EXACT_POS and (i + 1) in _EXACT_POS for i in range(N_LEN))
_K_T = tuple(_KIND)
_ALL64 = np.uint64(0xFFFFFFFFFFFFFFFF)
_Z64 = np.uint64(0)
_U1 = np.uint64(1)
_U64 = np.uint64
_U8 = np.uint8
_REV8 = np.array([int(f"{x:08b}"[::-1], 2) for x in range(256)], dtype=np.uint64)
_EX_GEOM_CACHE = {}


def log(msg):
    print(msg, file=sys.stderr, flush=True)


def verify_walk(seq, moves):
    steps = {"U": (0, 1), "D": (0, -1), "L": (-1, 0), "R": (1, 0)}
    pos = [(0, 0)]
    x = y = 0
    for m in moves:
        dx, dy = steps[m]
        x += dx
        y += dy
        pos.append((x, y))
    assert len(set(pos)) == N_LEN
    at = {p: i for i, p in enumerate(pos)}
    contacts = 0
    for i, (px, py) in enumerate(pos):
        if seq[i] != "H":
            continue
        for q in ((px + 1, py), (px, py + 1)):
            j = at.get(q)
            if j is not None and abs(i - j) >= 2 and seq[j] == "H":
                contacts += 1
    return pos, contacts


class Flat2:
    """Packs a (H+2) x (W+2) padded grid (stride S = W+2) into two uint64 words."""
    def __init__(self, W, H):
        self.W = W
        self.H = H
        self.S = W + 2
        self.HT = H + 2
        self.R0 = 64 // self.S
        assert 2 * self.R0 >= self.HT, f"box {W}x{H} needs {self.HT} rows, 2*R0={2*self.R0}"
        self.R1 = self.HT - self.R0
        self.bits0 = self.R0 * self.S
        self.bits1 = self.R1 * self.S
        self.M0 = _U64((1 << self.bits0) - 1)
        self.M1 = _U64((1 << self.bits1) - 1)
        self.S_u = _U64(self.S)
        self.SH_u = _U64(self.bits0 - self.S)
        self.ROW_M = _U64((1 << self.S) - 1)
        row_all = (1 << self.S) - 1
        nl_r = row_all ^ 1
        nr_r = row_all ^ (1 << (self.S - 1))
        self.NL0 = _U64(sum(nl_r << (r * self.S) for r in range(self.R0)))
        self.NR0 = _U64(sum(nr_r << (r * self.S) for r in range(self.R0)))
        self.NL1 = _U64(sum(nl_r << (r * self.S) for r in range(self.R1)))
        self.NR1 = _U64(sum(nr_r << (r * self.S) for r in range(self.R1)))
        pe_r = sum(1 << c for c in range(self.S) if (c & 1) == 0)
        po_r = row_all ^ pe_r
        p0 = sum((pe_r if (r & 1) == 0 else po_r) << (r * self.S) for r in range(self.R0))
        p1 = sum((pe_r if ((r + self.R0) & 1) == 0 else po_r) << (r * self.S) for r in range(self.R1))
        self.EP = (_U64(p0), _U64(p1))
        self.OP = (_U64(int(self.M0) ^ p0), _U64(int(self.M1) ^ p1))
        bv = 0
        ev = row_all
        box_r = ((1 << W) - 1) << 1
        col_r = 1 | (1 << (self.S - 1))
        for rr in range(1, H + 1):
            bv |= box_r << (rr * self.S)
            ev |= col_r << (rr * self.S)
        ev |= row_all << ((H + 1) * self.S)
        self.bx = (_U64(bv & ((1 << self.bits0) - 1)), _U64(bv >> self.bits0))
        self.ex = (_U64(ev & ((1 << self.bits0) - 1)), _U64(ev >> self.bits0))

    def nb(self, a):
        a0, a1 = a
        return (
            ((a0 & self.NL0) >> _U1) | ((a0 & self.NR0) << _U1) | (a0 >> self.S_u) | ((a1 & self.ROW_M) << self.SH_u) | ((a0 << self.S_u) & self.M0),
            ((a1 & self.NL1) >> _U1) | ((a1 & self.NR1) << _U1) | (a1 >> self.S_u) | ((a1 << self.S_u) & self.M1) | (a0 >> self.SH_u),
        )

    def nb_f(self, a):
        n0, n1 = self.nb(a)
        return (n0 | (a[0] & self.ex[0]), n1 | (a[1] & self.ex[1]))

    def _d1(self, a, nl, nr, u, d):
        l = (a & nl) >> _U1; r = (a & nr) << _U1
        lr, ud = l & r, u & d; LR, UD = l | r, u | d
        return lr | ud | (LR & UD), (lr & UD) | (ud & LR), lr & ud

    def deg(self, a):
        a0, a1 = a
        x0 = self._d1(a0, self.NL0, self.NR0, (a0 >> self.S_u) | ((a1 & self.ROW_M) << self.SH_u), (a0 << self.S_u) & self.M0)
        x1 = self._d1(a1, self.NL1, self.NR1, a1 >> self.S_u, ((a1 << self.S_u) & self.M1) | (a0 >> self.SH_u))
        return (x0[0], x1[0]), (x0[1], x1[1]), (x0[2], x1[2])

    def two(self, a):
        a0, a1 = a
        def t1(x, nl, nr, u, d):
            l = (x & nl) >> _U1; r = (x & nr) << _U1
            return (l & r) | (u & d) | ((l | r) & (u | d))
        return (
            t1(a0, self.NL0, self.NR0, (a0 >> self.S_u) | ((a1 & self.ROW_M) << self.SH_u), (a0 << self.S_u) & self.M0),
            t1(a1, self.NL1, self.NR1, a1 >> self.S_u, ((a1 << self.S_u) & self.M1) | (a0 >> self.SH_u)),
        )

    def unpack_rows(self, w0, w1):
        val = int(w0) | (int(w1) << self.bits0)
        msk = (1 << self.W) - 1
        return [(val >> ((r + 1) * self.S + 1)) & msk for r in range(self.H)]

    def sweep_HQ(self, H_pair, Q_pair, passes=10):
        B = len(H_pair[0])
        if B == 0:
            return np.empty(0, dtype=np.int32)
        ex = self.ex
        bx = self.bx
        H0, H1 = H_pair
        Q0, Q1 = Q_pair
        is_e = np.where((pc(H0 & self.EP[0]) + pc(H1 & self.EP[1])) == 28, _ALL64, _Z64)
        E = ((self.EP[0] & is_e) | (self.OP[0] & ~is_e), (self.EP[1] & is_e) | (self.OP[1] & ~is_e))
        O = ((~E[0]) & self.M0, (~E[1]) & self.M1)
        a2 = lambda x, y: (x[0] & y[0], x[1] & y[1])
        o2 = lambda x, y: (x[0] | y[0], x[1] | y[1])
        an2 = lambda x, y: (x[0] & ~y[0], x[1] & ~y[1])
        pc2 = lambda x: (pc(x[0]) + pc(x[1])).astype(np.int16)
        any2 = lambda x: (x[0] | x[1]) != 0
        tk2 = lambda x, k: (x[0][k], x[1][k])
        mk2 = lambda x, m: (x[0] & m, x[1] & m)

        H, Q = (H0, H1), (Q0, Q1)
        _, d3, d4 = self.deg(H)
        ok = ~any2(a2(self.two(an2(Q, d3)), H))
        idx = np.flatnonzero(ok).astype(np.int32)
        if not idx.size:
            return idx
        if idx.size < B:
            H, Q, E, O, d3, d4 = (tk2(x, idx) for x in (H, Q, E, O, d3, d4))
        I = a2(d4, H)
        Bm = an2(H, I)
        R = a2(Bm, d3)
        _, tr, qd = self.deg(R)
        tr, qd = an2(tr, H), an2(qd, H)
        sa = (13 - pc2(a2(I, E))).astype(np.int16)
        sb = (14 - pc2(a2(I, O))).astype(np.int16)
        da = (sa - pc2(a2(tr, O)) - pc2(a2(qd, O))).astype(np.int16)
        db = (sb - pc2(a2(tr, E)) - pc2(a2(qd, E))).astype(np.int16)
        ok_d = (da >= 0) & (db >= 0)
        if not ok_d.any():
            return np.empty(0, dtype=np.int32)
        if not ok_d.all():
            kk = np.flatnonzero(ok_d).astype(np.int32)
            idx = idx[kk]
            H, Q, E, O, d3, I, Bm, R, sa, sb, da, db = (
                tk2(x, kk) if isinstance(x, tuple) else x[kk]
                for x in (H, Q, E, O, d3, I, Bm, R, sa, sb, da, db)
            )
        sat = o2(mk2(O, np.where(da == 0, _ALL64, _Z64)), mk2(E, np.where(db == 0, _ALL64, _Z64)))
        comp = a2(a2(Q, self.two(R)), sat)
        mustN = a2(H, self.nb(an2(Q, d3)))
        toN = a2(H, self.nb(Q))
        free = o2(an2(bx, o2(H, Q)), ex)
        plow = an2(free, a2(sat, self.nb(R)))
        nbf = self.nb_f(free)
        u_m = a2(an2(toN, d3), self.nb(a2(plow, nbf)))
        n_m = a2(toN, o2(R, self.nb(an2(Q, comp))))
        p_m = a2(a2(an2(Bm, mustN), self.nb(a2(free, nbf))), o2(d3, self.nb(a2(plow, nbf))))
        pl_m = o2(I, a2(an2(Bm, mustN), o2(mk2(E, np.where(sa > 0, _ALL64, _Z64)), mk2(O, np.where(sb > 0, _ALL64, _Z64)))))
        mid_m = a2(a2(pl_m, E), a2(a2(self.nb(p_m), self.nb(n_m)), self.two(o2(p_m, n_m))))
        E0_m = a2(p_m, self.nb(mid_m))
        nu = o2(n_m, u_m)
        ok_pre = (
            (pc2(a2(u_m, E)) >= 2)
            & any2(a2(u_m, O))
            & (pc2(a2(p_m, E)) >= 5)
            & (pc2(a2(p_m, O)) >= 5)
            & (pc2(a2(nu, E)) >= 10)
            & (pc2(a2(nu, O)) >= 8)
            & (pc2(mid_m) >= 2)
            & (pc2(a2(mid_m, I)) >= 2 - sa)
            & (pc2(E0_m) >= 2)
        )
        if not ok_pre.any():
            return np.empty(0, dtype=np.int32)
        if not ok_pre.all():
            kk = np.flatnonzero(ok_pre).astype(np.int32)
            idx = idx[kk]; H, Q, d3 = tk2(H, kk), tk2(Q, kk), tk2(d3, kk)
            E, O, free, pl_m, n_m, p_m, u_m, sb, I = (
                tk2(x, kk) if isinstance(x, tuple) else x[kk]
                for x in (E, O, free, pl_m, n_m, p_m, u_m, sb, I)
            )
        u_arr = (pl_m, Q, n_m, p_m, u_m)
        dom = [None] * N_LEN
        for i in range(6, N_LEN):
            kd = _K_T[i]
            if kd < 0:
                if i in _NO_STAY:
                    dom[i] = a2(o2(free, ex), E if (i & 1) == 0 else O)
                else:
                    dom[i] = o2(a2(free, E if (i & 1) == 0 else O), ex)
            else:
                dom[i] = a2(u_arr[kd], E if (i & 1) == 0 else O)
        dom[99] = a2(dom[99], o2(mk2(O, np.where(sb > 0, _ALL64, _Z64)), mk2(I, np.where(sb == 0, _ALL64, _Z64))))
        # Fast 1-dir nb pre-pass with early compaction
        al = np.ones(len(idx), dtype=bool)
        for i in range(7, N_LEN):
            nb_prev = self.nb(dom[i - 1]) if _FWD_NS[i] else self.nb_f(dom[i - 1])
            ht = a2(dom[i], nb_prev)
            dom[i] = ht
            if _K_T[i] >= 0: al &= any2(ht)
        if not al.any(): return np.empty(0, dtype=np.int32)
        if int(al.sum()) * 5 < len(al) * 4:
            kk = np.flatnonzero(al).astype(np.int32)
            idx = idx[kk]; H, Q, d3 = tk2(H, kk), tk2(Q, kk), tk2(d3, kk)
            for i in range(6, N_LEN): dom[i] = tk2(dom[i], kk)
            al = np.ones(len(idx), dtype=bool)
        for i in range(N_LEN - 2, 5, -1):
            nb_nxt = self.nb(dom[i + 1]) if _BWD_NS[i] else self.nb_f(dom[i + 1])
            ht = a2(dom[i], nb_nxt)
            dom[i] = ht
            if _K_T[i] >= 0: al &= any2(ht)
        if not al.any(): return np.empty(0, dtype=np.int32)
        if not al.all():
            kk = np.flatnonzero(al).astype(np.int32)
            idx = idx[kk]; H, Q, d3 = tk2(H, kk), tk2(Q, kk), tk2(d3, kk)
            for i in range(6, N_LEN): dom[i] = tk2(dom[i], kk)
        NL0, NR0, NL1, NR1 = self.NL0, self.NR0, self.NL1, self.NR1
        S_u, SH_u, RM, M0, M1 = self.S_u, self.SH_u, self.ROW_M, self.M0, self.M1
        ex0, ex1 = ex
        def un(lst):
            r0, r1 = lst[0]
            for x0, x1 in lst[1:]: r0 = r0 | x0; r1 = r1 | x1
            return (r0, r1)
        al_g = np.ones(len(idx), dtype=bool)
        for ps_i in range(passes):
            for seq in (range(7, N_LEN), range(N_LEN - 2, 5, -1)):
                s0 = 6 if seq[0] == 7 else N_LEN - 1
                ns_tbl = _FWD_NS if seq[0] == 7 else _BWD_NS
                a = b = c = e = dom[s0]
                al = al_g
                for i in seq:
                    y0, y1 = dom[i]
                    ace0, ace1 = a[0] | c[0] | e[0], a[1] | c[1] | e[1]
                    bce0, bce1 = b[0] | c[0] | e[0], b[1] | c[1] | e[1]
                    abc0, abc1 = a[0] | b[0] | c[0], a[1] | b[1] | c[1]
                    abe0, abe1 = a[0] | b[0] | e[0], a[1] | b[1] | e[1]
                    l0 = ((ace0 & NL0) >> _U1) & y0; l1 = ((ace1 & NL1) >> _U1) & y1
                    r0 = ((bce0 & NR0) << _U1) & y0; r1 = ((bce1 & NR1) << _U1) & y1
                    u0 = ((abc0 >> S_u) | ((abc1 & RM) << SH_u)) & y0; u1 = (abc1 >> S_u) & y1
                    d0 = ((abe0 << S_u) & M0) & y0; d1 = (((abe1 << S_u) & M1) | (abe0 >> SH_u)) & y1
                    if not ns_tbl[i]:
                        ht0 = l0 | r0 | u0 | d0 | ((ace0 | b[0]) & ex0 & y0)
                        ht1 = l1 | r1 | u1 | d1 | ((ace1 | b[1]) & ex1 & y1)
                        w0, w1 = ht0 & ex0, ht1 & ex1
                        a = (l0 | w0, l1 | w1); b = (r0 | w0, r1 | w1)
                        c = (u0 | w0, u1 | w1); e = (d0 | w0, d1 | w1)
                    else:
                        ht0 = l0 | r0 | u0 | d0
                        ht1 = l1 | r1 | u1 | d1
                        a = (l0, l1); b = (r0, r1); c = (u0, u1); e = (d0, d1)
                    dom[i] = (ht0, ht1)
                    if _K_T[i] >= 0: al = al & ((ht0 | ht1) != 0)
                if not al.any(): return np.empty(0, dtype=np.int32)
                n_al = int(al.sum())
                if n_al * 10 < len(al) * 9 and (ps_i < 2 or n_al * 4 < len(al) * 3):
                    kk = np.flatnonzero(al).astype(np.int32)
                    idx = idx[kk]; H, Q, d3 = tk2(H, kk), tk2(Q, kk), tk2(d3, kk)
                    for i in range(6, N_LEN): dom[i] = tk2(dom[i], kk)
                    al = np.ones(len(idx), dtype=bool)
                al_g = al
            nf = un([dom[i] for i in N_E_IDX]); ne = un([dom[i] for i in N_O_IDX])
            qf = un([dom[i] for i in Q_E_IDX]); qe = un([dom[i] for i in Q_O_IDX])
            ruo = o2(un([dom[i] for i in R_E_IDX]), nf); rue = o2(un([dom[i] for i in R_O_IDX]), ne)
            cnf, cne, cqf, cqe, cruo, crue = pc2(nf), pc2(ne), pc2(qf), pc2(qe), pc2(ruo), pc2(rue)
            al = al_g & (cnf >= 10) & (cne >= 8) & (cqf >= 4) & (cqe >= 5) & (cruo >= 15) & (crue >= 13)
            if not al.any(): return np.empty(0, dtype=np.int32)
            mustQ = o2(mk2(qf, np.where(cqf == 4, _ALL64, _Z64)), mk2(qe, np.where(cqe == 5, _ALL64, _Z64)))
            mustN = o2(o2(mk2(nf, np.where(cnf == 10, _ALL64, _Z64)), mk2(ne, np.where(cne == 8, _ALL64, _Z64))), a2(H, self.nb(an2(mustQ, d3))))
            notU = o2(o2(mustN, mk2(ruo, np.where(cruo == 15, _ALL64, _Z64))), mk2(rue, np.where(crue == 13, _ALL64, _Z64)))
            for i in range(6, N_LEN):
                kd = _K_T[i]
                if kd < 0: dom[i] = an2(dom[i], mustQ)
                elif kd == 0: dom[i] = an2(dom[i], notU)
                elif kd == 3: dom[i] = an2(dom[i], mustN)
            req_all = o2(H, Q)
            z = np.zeros(len(idx), dtype=np.uint64)
            u0 = u1 = m0 = m1 = f0 = f1 = z
            for i in MARKED_IDX:
                d0, d1 = dom[i]
                ca = pc(d0) + pc(d1)
                al &= ca > 0
                one = np.where(ca == 1, _ALL64, _Z64)
                od0, od1 = d0 & one, d1 & one
                al &= ((od0 & f0) | (od1 & f1)) == 0
                f0 = f0 | od0; f1 = f1 | od1
                m0 = m0 | (d0 & u0); m1 = m1 | (d1 & u1)
                u0 = u0 | d0; u1 = u1 | d1
            al &= (((req_all[0] & ~u0) | (req_all[1] & ~u1)) == 0)
            if not al.any(): return np.empty(0, dtype=np.int32)
            on0, on1 = req_all[0] & ~m0, req_all[1] & ~m1
            for i in MARKED_IDX:
                d0, d1 = dom[i]
                sa0, sa1 = d0 & on0, d1 & on1
                hs = (sa0 | sa1) != 0
                al &= (~hs) | ((pc(sa0) + pc(sa1)) == 1)
                hsm = np.where(hs, _ALL64, _Z64)
                gt1 = np.where((pc(d0) + pc(d1)) > 1, _ALL64, _Z64)
                nd0 = (sa0 & hsm) | (((d0 & ~f0 & gt1) | (d0 & ~gt1)) & ~hsm)
                nd1 = (sa1 & hsm) | (((d1 & ~f1 & gt1) | (d1 & ~gt1)) & ~hsm)
                dom[i] = (nd0, nd1)
                al &= (nd0 | nd1) != 0
            if not al.any(): return np.empty(0, dtype=np.int32)
            if int(al.sum()) * 10 < len(al) * 9:
                kk = np.flatnonzero(al).astype(np.int32)
                idx = idx[kk]; H, Q, d3 = tk2(H, kk), tk2(Q, kk), tk2(d3, kk)
                for i in range(6, N_LEN): dom[i] = tk2(dom[i], kk)
                al = np.ones(len(idx), dtype=bool)
            al_g = al
        return idx[al_g]


def _get_ex_geom(W, h):
    key = (W, h)
    g = _EX_GEOM_CACHE.get(key)
    if g is not None:
        return g
    PAD = 2
    S = W + 2 * PAD
    HT = h + 2 * PAD
    ALL = (1 << (S * HT)) - 1
    er = sum(1 << c for c in range(S) if (c & 1) == 0)
    or_ = sum(1 << c for c in range(S) if (c & 1) == 1)
    E_base = sum((er if (r & 1) == 0 else or_) << (r * S) for r in range(HT))
    no_l = sum(((1 << S) - 2) << (r * S) for r in range(HT))
    no_r = sum(((1 << (S - 1)) - 1) << (r * S) for r in range(HT))
    ext_b = ALL ^ sum((((1 << W) - 1) << PAD) << ((r + PAD) * S) for r in range(h))
    P6 = 6; S6 = W + 2 * P6; H6 = h + 2 * P6
    n6l = sum(((1 << S6) - 2) << (r * S6) for r in range(H6))
    n6r = sum(((1 << (S6 - 1)) - 1) << (r * S6) for r in range(H6))
    g = (PAD, S, HT, ALL, E_base, no_l, no_r, ext_b, P6, S6, n6l, n6r)
    _EX_GEOM_CACHE[key] = g
    return g


def exact_solve_HQ(h_rows, q_rows, W):
    h = len(h_rows)
    PAD, S, HT, ALL, E_base, no_l, no_r, ext_b, P6, S6, n6l, n6r = _get_ex_geom(W, h)
    H_bit = sum(int(rm) << ((r + PAD) * S + PAD) for r, rm in enumerate(h_rows))
    Q_sel = sum(int(qm) << ((r + PAD) * S + PAD) for r, qm in enumerate(q_rows))
    assert H_bit.bit_count() == N_H and Q_sel.bit_count() == 9 and (H_bit & Q_sel) == 0
    E0 = E_base ^ ALL if (H_bit & E_base).bit_count() == 27 else E_base
    O0 = ALL ^ E0
    def deg(m):
        a, b, c, d = (m & no_l) >> 1, (m & no_r) << 1, m >> S, m << S
        ab, cd = a & b, c & d; AB, CD = a | b, c | d
        return ab | cd | (AB & CD), (ab & CD) | (cd & AB), ab & cd
    _, d3, d4 = deg(H_bit)
    if deg(Q_sel & ~d3)[0] & H_bit: return None
    I = d4 & H_bit; B = H_bit & ~I; R = B & d3
    _, tr, qd = deg(R); tr &= ~H_bit; qd &= ~H_bit
    sa, sb = 13 - (I & E0).bit_count(), 14 - (I & O0).bit_count()
    da = sa - (tr & O0).bit_count() - (qd & O0).bit_count()
    db = sb - (tr & E0).bit_count() - (qd & E0).bit_count()
    if da < 0 or db < 0: return None
    sat = (O0 if da == 0 else 0) | (E0 if db == 0 else 0)
    comp = Q_sel & deg(R)[0] & sat
    mq_0 = Q_sel & ~d3
    mustN = H_bit & (((mq_0 & no_l) >> 1) | ((mq_0 & no_r) << 1) | (mq_0 >> S) | (mq_0 << S))
    toN = H_bit & (((Q_sel & no_l) >> 1) | ((Q_sel & no_r) << 1) | (Q_sel >> S) | (Q_sel << S))
    free = ALL & ~(H_bit | Q_sel)
    plow = free & ~(sat & (((R & no_l) >> 1) | ((R & no_r) << 1) | (R >> S) | (R << S)))
    nbf = ((free & no_l) >> 1) | ((free & no_r) << 1) | (free >> S) | (free << S)
    pf1 = plow & nbf
    u_m = toN & ~d3 & (((pf1 & no_l) >> 1) | ((pf1 & no_r) << 1) | (pf1 >> S) | (pf1 << S))
    qc_ = Q_sel & ~comp
    n_m = toN & (R | (((qc_ & no_l) >> 1) | ((qc_ & no_r) << 1) | (qc_ >> S) | (qc_ << S)))
    ff1 = free & nbf
    p_m = B & ~mustN & (((ff1 & no_l) >> 1) | ((ff1 & no_r) << 1) | (ff1 >> S) | (ff1 << S)) & (d3 | (((pf1 & no_l) >> 1) | ((pf1 & no_r) << 1) | (pf1 >> S) | (pf1 << S)))
    pl_m = I | (B & ~mustN & ((E0 if sa > 0 else 0) | (O0 if sb > 0 else 0)))
    u_arr = (pl_m, Q_sel, n_m, p_m, u_m)
    dom = [0] * N_LEN
    for i in range(6, N_LEN):
        kd = _K_T[i]
        if kd < 0:
            dom[i] = (((free | ext_b) & (E0 if (i & 1) == 0 else O0)) if i in _NO_STAY else ((free | ext_b) & ((E0 if (i & 1) == 0 else O0) | ext_b)))
        else:
            dom[i] = u_arr[kd] & (E0 if (i & 1) == 0 else O0)
    dom[99] &= O0 if sb > 0 else I
    req_all = H_bit | Q_sel
    GAPS = ((9, 15, 5), (26, 31, 4), (32, 35, 2), (64, 76, 11), (82, 85, 2), (89, 96, 6))
    kt = _K_T; fwd_ns = _FWD_NS; bwd_ns = _BWD_NS; mk = MARKED_IDX
    ne_i, no_i, qe_i, qo_i, re_i, ro_i = N_E_IDX, N_O_IDX, Q_E_IDX, Q_O_IDX, R_E_IDX, R_O_IDX

    def ac_pin(dc):
        for _ in range(5):
            ch = False
            pv = dc[6]
            for i in range(7, N_LEN):
                old = dc[i]
                nbp = ((pv & no_l) >> 1) | ((pv & no_r) << 1) | (pv >> S) | (pv << S)
                if kt[i] < 0:
                    nw = old & (nbp if fwd_ns[i] else (nbp | (pv & ext_b)))
                elif i < N_LEN - 1:
                    nx = dc[i + 1]
                    nbn = ((nx & no_l) >> 1) | ((nx & no_r) << 1) | (nx >> S) | (nx << S)
                    un_ = pv | nx
                    ua, ub, uc, ud = (un_ & no_l) >> 1, (un_ & no_r) << 1, un_ >> S, un_ << S
                    nw = old & nbp & nbn & ((ua & ub) | (uc & ud) | ((ua | ub) & (uc | ud)))
                else:
                    nw = old & nbp
                if not nw: return False
                if nw != old: dc[i] = nw; ch = True
                pv = nw
            nx = dc[N_LEN - 1]
            for i in range(N_LEN - 2, 5, -1):
                old = dc[i]
                nbn = ((nx & no_l) >> 1) | ((nx & no_r) << 1) | (nx >> S) | (nx << S)
                if kt[i] < 0:
                    nw = old & (nbn if bwd_ns[i] else (nbn | (nx & ext_b)))
                elif i > 6:
                    pv = dc[i - 1]
                    nbp = ((pv & no_l) >> 1) | ((pv & no_r) << 1) | (pv >> S) | (pv << S)
                    un_ = pv | nx
                    ua, ub, uc, ud = (un_ & no_l) >> 1, (un_ & no_r) << 1, un_ >> S, un_ << S
                    nw = old & nbp & nbn & ((ua & ub) | (uc & ud) | ((ua | ub) & (uc | ud)))
                else:
                    nw = old & nbn
                if not nw: return False
                if nw != old: dc[i] = nw; ch = True
                nx = nw
            nf = ne = qf = qe = rf = re = 0
            for i in ne_i: nf |= dc[i]
            for i in no_i: ne |= dc[i]
            for i in qe_i: qf |= dc[i]
            for i in qo_i: qe |= dc[i]
            for i in re_i: rf |= dc[i]
            for i in ro_i: re |= dc[i]
            ruo, rue = rf | nf, re | ne
            cn1, cn2, cq1, cq2, cr1, cr2 = nf.bit_count(), ne.bit_count(), qf.bit_count(), qe.bit_count(), ruo.bit_count(), rue.bit_count()
            if cn1 < 10 or cn2 < 8 or cq1 < 4 or cq2 < 5 or cr1 < 15 or cr2 < 13:
                return False
            mq = (qf if cq1 == 4 else 0) | (qe if cq2 == 5 else 0)
            mqn = mq & ~d3
            mn = (nf if cn1 == 10 else 0) | (ne if cn2 == 8 else 0) | (H_bit & (((mqn & no_l) >> 1) | ((mqn & no_r) << 1) | (mqn >> S) | (mqn << S)))
            nu = mn | (ruo if cr1 == 15 else 0) | (rue if cr2 == 13 else 0)
            if mq or nu or mn:
                n_mq = ~mq; n_nu = ~nu; n_mn = ~mn
                for i in range(6, N_LEN):
                    kd = kt[i]; old = dc[i]
                    if kd < 0: nw = old & n_mq
                    elif kd == 0: nw = old & n_nu
                    elif kd == 3: nw = old & n_mn
                    else: continue
                    if not nw: return False
                    if nw != old: dc[i] = nw; ch = True
            used = multi = fixed = 0
            for i in mk:
                a = dc[i]
                if not a: return False
                if (a & (a - 1)) == 0:
                    if a & fixed: return False
                    fixed |= a
                multi |= a & used; used |= a
            if req_all & ~used: return False
            only = req_all & ~multi
            if only or fixed:
                n_fix = ~fixed
                for i in mk:
                    a = dc[i]; sa_ = a & only
                    if sa_:
                        if sa_ & (sa_ - 1): return False
                        if a != sa_: dc[i] = sa_; ch = True
                    elif (a & (a - 1)) and (a & fixed):
                        nw = a & n_fix
                        if not nw: return False
                        dc[i] = nw; ch = True
            if not ch: break
        return True

    def verify_full(ps):
        nb6 = lambda m: ((m & n6l) >> 1) | ((m & n6r) << 1) | (m >> S6) | (m << S6)
        placed = {i: ((p // S - PAD + P6) * S6 + (p % S - PAD + P6)) for i, p in ps.items()}
        obs = 0
        for p in placed.values(): obs |= 1 << p
        assert obs.bit_count() == 64
        gaps = ((32, 35, 2), (82, 85, 2), (26, 31, 4), (9, 15, 5), (89, 96, 6), (64, 76, 11))
        full = dict(placed)
        def dfs_gap(gi, pos_c, rem, tgt, used):
            if rem == 0:
                return fill_g(gi + 1, used) if (nb6(1 << pos_c) & (1 << tgt)) else None
            rc, cc = divmod(pos_c, S6); rt, ct = divmod(tgt, S6)
            if abs(rc - rt) + abs(cc - ct) > rem + 1: return None
            nbrs = nb6(1 << pos_c) & ~(obs | used)
            while nbrs:
                lsb = nbrs & -nbrs; nbrs ^= lsb; nxt = lsb.bit_length() - 1
                full[gaps[gi][0] + (gaps[gi][2] - rem + 1)] = nxt
                res = dfs_gap(gi, nxt, rem - 1, tgt, used | lsb)
                if res is not None: return res
            return None
        def fill_g(gi, used):
            if gi == 6:
                def dfs_pre(idx_p, pos_c, u):
                    if idx_p < 0: return full
                    nbrs = nb6(1 << pos_c) & ~(obs | u)
                    while nbrs:
                        lsb = nbrs & -nbrs; nbrs ^= lsb; nxt = lsb.bit_length() - 1
                        full[idx_p] = nxt
                        res = dfs_pre(idx_p - 1, nxt, u | lsb)
                        if res is not None: return res
                    return None
                return dfs_pre(5, full[6], used)
            a_i, b_i, gl = gaps[gi]
            return dfs_gap(gi, full[a_i], gl, full[b_i], used)
        res = fill_g(0, 0)
        if res is None: return None
        mv = []
        for i in range(N_LEN - 1):
            r1, c1 = divmod(res[i], S6); r2, c2 = divmod(res[i + 1], S6)
            mv.append("R" if c2 == c1 + 1 else "L" if c2 == c1 - 1 else "U" if r2 == r1 + 1 else "D")
        return "".join(mv)

    def dfs(dc):
        if not ac_pin(dc): return None
        placed = {}
        best_i, best_sz = -1, 999
        for i in mk:
            m = dc[i]
            if (m & (m - 1)) == 0: placed[i] = m.bit_length() - 1
            else:
                sz = m.bit_count()
                if sz < best_sz: best_sz, best_i = sz, i
        for a_i, b_i, gl in GAPS:
            if a_i in placed and b_i in placed:
                pa, pb = placed[a_i], placed[b_i]
                dist = abs(pa // S - pb // S) + abs(pa % S - pb % S)
                if dist > gl + 1 or ((dist ^ (gl + 1)) & 1): return None
        if best_i < 0: return verify_full(placed)
        m = dc[best_i]
        while m:
            lsb = m & -m; m ^= lsb
            nd = dc.copy(); nd[best_i] = lsb
            res = dfs(nd)
            if res is not None: return res
        return None
    return dfs(dom)


def _make_geom(W, H, f2):
    S = f2.S
    N = W * H
    pos = [0] * N
    par = [0] * N
    nb_f = [0] * N
    row_m = [0] * H
    col_m = [0] * W
    for r in range(H):
        for c in range(W):
            i = r * W + c
            b = 1 << ((r + 1) * S + (c + 1))
            pos[i] = b
            par[i] = (r + c) & 1
            row_m[r] |= b
            col_m[c] |= b
    for r in range(H):
        for c in range(W):
            i = r * W + c
            m = 0
            for dr, dc in ((-1, 0), (1, 0), (0, -1), (0, 1)):
                nr, nc = r + dr, c + dc
                if 0 <= nr < H and 0 <= nc < W:
                    m |= pos[nr * W + nc]
            nb_f[i] = m
    return pos, par, nb_f, row_m, col_m


def _exact_4flip_mask(rows_mat, rev):
    H, B = rows_mat.shape
    ok = np.ones(B, dtype=bool)
    if B == 0:
        return ok
    eq_h = np.ones(B, dtype=bool)
    eq_v = np.ones(B, dtype=bool)
    eq_r = np.ones(B, dtype=bool)
    for r in range(H):
        a = rows_mat[r]
        b = rev[a]
        c = rows_mat[H - 1 - r]
        d = rev[c]
        ok &= (~eq_h) | (a <= b)
        ok &= (~eq_v) | (a <= c)
        ok &= (~eq_r) | (a <= d)
        eq_h &= a == b
        eq_v &= a == c
        eq_r &= a == d
        if not (eq_h | eq_v | eq_r).any():
            break
    return ok


def _gen_canon_K_rows(W, H):
    MW = 1 << W
    pcc = np.array([k.bit_count() for k in range(MW)], dtype=np.int32)
    run = np.array([(k & ~(k << 1)).bit_count() for k in range(MW)], dtype=np.int32)
    em_r = np.array([pcc[k & 0x555] for k in range(MW)], dtype=np.int32)
    om_r = pcc - em_r
    rev = np.array([int(f"{k:0{W}b}"[::-1], 2) for k in range(MW)], dtype=np.uint16)
    dp = [{} for _ in range(H)]
    for y in range(1, MW):
        a = int(pcc[y]); b = int(em_r[y]); p = a + int(run[y])
        if p <= P_MAX and a <= N_K and b <= BAL and a - b <= BAL:
            dp[0][(y, a, b, p)] = 1
    for r in range(1, H):
        rem = H - 1 - r
        b_arr = em_r if (r & 1) == 0 else om_r
        dst = dp[r]
        for (x, a, b, p) in dp[r - 1]:
            for y in range(1, MW):
                a2 = a + int(pcc[y])
                if a2 > N_K or a2 + rem * W < N_K: continue
                b2 = b + int(b_arr[y])
                if b2 > BAL or a2 - b2 > BAL: continue
                p2 = p + int(run[y]) + int(pcc[y & ~x])
                if p2 > P_MAX: continue
                dst[(y, a2, b2, p2)] = 1
    valid = [set() for _ in range(H)]
    valid[-1] = {k for k in dp[-1] if k[1] == N_K and k[2] == BAL}
    for r in range(H - 2, -1, -1):
        b_arr = em_r if ((r + 1) & 1) == 0 else om_r
        vn = valid[r + 1]
        vr = valid[r]
        for (x, a, b, p) in dp[r]:
            for y in range(1, MW):
                a2 = a + int(pcc[y]); b2 = b + int(b_arr[y]); p2 = p + int(run[y]) + int(pcc[y & ~x])
                if (y, a2, b2, p2) in vn:
                    vr.add((x, a, b, p)); break
    ys0 = np.array([k[0] for k in valid[0]], dtype=np.int32)
    ys0 = ys0[ys0 <= rev[ys0]]
    cur_y = ys0; cur_a = pcc[ys0]; cur_b = em_r[ys0]; cur_p = cur_a + run[ys0]; cur_col = ys0.copy()
    cur_rows = np.empty((H, len(ys0)), dtype=np.uint16)
    cur_rows[0] = ys0.astype(np.uint16)
    full_col = (1 << W) - 1
    for r in range(1, H):
        b_arr = em_r if (r & 1) == 0 else om_r
        vn = valid[r]
        src_map = {}
        for k in valid[r - 1]:
            x, a, b, p = k
            lst = []
            for y in range(1, MW):
                a2 = a + int(pcc[y]); b2 = b + int(b_arr[y]); p2 = p + int(run[y]) + int(pcc[y & ~x])
                if (y, a2, b2, p2) in vn:
                    lst.append((y, a2, b2, p2))
            if lst: src_map[k] = lst
        def pks(y, a, b, p): return y | (a << 10) | (b << 17) | (p << 23)
        st_k = cur_y | (cur_a << 10) | (cur_b << 17) | (cur_p << 23)
        pmap = {pks(*k): v for k, v in src_map.items()}
        u_ks, inv = np.unique(st_k, return_inverse=True)
        lens = np.array([len(pmap[int(kk)]) for kk in u_ks], dtype=np.int32)
        offs = lens.cumsum(dtype=np.int32) - lens
        flat = np.empty((int(lens.sum()), 4), dtype=np.int32)
        pos = 0
        for kk in u_ks:
            for t4 in pmap[int(kk)]:
                flat[pos] = t4; pos += 1
        ends = lens[inv].cumsum(dtype=np.int32)
        row = np.repeat(np.arange(len(st_k), dtype=np.int32), lens[inv])
        fidx = offs[inv[row]] + (np.arange(len(row), dtype=np.int32) - (ends - lens[inv])[row])
        ny = flat[fidx, 0]
        cur_col = cur_col[row] | ny
        if r == H - 1:
            r0 = cur_rows[0, row]; rH = ny.astype(np.uint16)
            keep = (cur_col == full_col) & (r0 <= rH) & (r0 <= rev[rH])
            row = row[keep]; ny = ny[keep]; fidx = fidx[keep]
            cur_rows = cur_rows[:, row]; cur_rows[r] = ny.astype(np.uint16); cur_p = flat[fidx, 3]
            c4 = _exact_4flip_mask(cur_rows, rev)
            if not c4.all():
                cur_rows = cur_rows[:, c4]; cur_p = cur_p[c4]
        else:
            cur_rows = cur_rows[:, row]; cur_rows[r] = ny.astype(np.uint16)
            cur_y = ny; cur_a = flat[fidx, 1]; cur_b = flat[fidx, 2]; cur_p = flat[fidx, 3]
    out = {}
    for p in sorted(np.unique(cur_p)):
        m = np.flatnonzero(cur_p == p)
        out[int(p)] = cur_rows[:, m]
    return out


class HQBatcher:
    def __init__(self, f2, stats, passes=10, bsize=65536):
        self.f2 = f2; self.stats = stats; self.passes = passes; self.bsize = bsize
        self.h0, self.h1, self.q0, self.q1 = [], [], [], []
        self.n = 0; self.t_sw = 0.0; self.t_ex = 0.0

    def push_arrays(self, H0, H1, Q0, Q1):
        sz = len(H0)
        if not sz: return
        self.h0.append(H0); self.h1.append(H1); self.q0.append(Q0); self.q1.append(Q1)
        self.n += sz; self.stats[2] += sz
        if self.n >= self.bsize: self.flush()

    def flush(self):
        if not self.n: return
        H0 = np.concatenate(self.h0); H1 = np.concatenate(self.h1)
        Q0 = np.concatenate(self.q0); Q1 = np.concatenate(self.q1)
        self.h0.clear(); self.h1.clear(); self.q0.clear(); self.q1.clear(); self.n = 0
        for s in range(0, len(H0), self.bsize):
            e = s + self.bsize
            sh = (H0[s:e], H1[s:e]); sq = (Q0[s:e], Q1[s:e])
            t0 = time.process_time()
            surv = self.f2.sweep_HQ(sh, sq, passes=self.passes)
            self.t_sw += time.process_time() - t0
            if not surv.size: continue
            self.stats[3] += len(surv)
            t1 = time.process_time()
            for si in surv:
                gi = int(si)
                sol = exact_solve_HQ(self.f2.unpack_rows(sh[0][gi], sh[1][gi]), self.f2.unpack_rows(sq[0][gi], sq[1][gi]), self.f2.W)
                if sol is not None:
                    raise AssertionError(f"FOUND C>=49 S100a DENSE FOLD in {self.f2.W}x{self.f2.H}: {sol}")
            self.t_ex += time.process_time() - t1


def _sym_min_ok_8x8(Q0, Q1):
    rows = [((Q0 >> _U64((r + 1) * 10 + 1)) if (r + 1) < 6 else (Q1 >> _U64((r - 5) * 10 + 1))) & _U64(0xFF) for r in range(8)]
    def pack64(rs):
        v = np.zeros_like(Q0)
        for r in range(8): v |= rs[r] << _U64(r * 8)
        return v
    q_orig = pack64(rows)
    q_r180 = pack64([_REV8[rows[7 - r]] for r in range(8)])
    tr = [np.zeros_like(Q0) for _ in range(8)]; atr = [np.zeros_like(Q0) for _ in range(8)]
    for c in range(8):
        rc = rows[c]
        for r in range(8):
            tr[r] |= ((rc >> _U64(r)) & _U1) << _U64(c)
            atr[r] |= ((rc >> _U64(7 - r)) & _U1) << _U64(7 - c)
    return (q_orig <= q_r180) & (q_orig <= pack64(tr)) & (q_orig <= pack64(atr))


def _emit_d2_indep(Kb, el, ol, ne, no, d4e, d4o, init_me, init_mo, init_ban, init_hnb, f2, pos, nb_f, row_m, col_m, oh0, oh1, oq0, oq1, batcher, M0_i, bits0):
    """Enumerates (ne in el, no in ol) independent D2 subsets (deg_H=2) with no-HPHPH, I<=13,14, and full box walls."""
    d4ec, d4oc = d4e.bit_count(), d4o.bit_count()
    e_cov = [nb_f[i] & d4o for i in el]
    e_hnb = [nb_f[i] & Kb for i in el]
    e_ban = [nb_f[i] for i in el]
    o_cov = [nb_f[i] & d4e for i in ol]
    o_hnb = [nb_f[i] & Kb for i in ol]
    # Pre-filter el and ol against init_ban and init_hnb
    fe = [j for j in range(len(el)) if not (init_ban & pos[el[j]]) and not (init_hnb & e_hnb[j])]
    if len(fe) < ne: return
    fo = [j for j in range(len(ol)) if not (init_ban & pos[ol[j]]) and not (init_hnb & o_hnb[j])]
    if len(fo) < no: return
    H_h, W_w = f2.H, f2.W
    for ce in itertools.combinations(fe, ne):
        cov_o = 0; ban = init_ban; me = init_me; hnb_e = init_hnb
        for idx_e in ce:
            i = el[idx_e]
            if (ban & pos[i]) or (hnb_e & e_hnb[idx_e]): ban = -1; break
            cov_o |= e_cov[idx_e]; ban |= e_ban[idx_e]; me |= pos[i]; hnb_e |= e_hnb[idx_e]
        if ban == -1 or d4oc - cov_o.bit_count() > 14: continue
        rol = [j for j in fo if not (ban & pos[ol[j]]) and not (hnb_e & o_hnb[j])]
        if len(rol) < no: continue
        for co in itertools.combinations(rol, no):
            cov_e = 0; mo = init_mo; hnb_o = hnb_e; ok_o = True
            for idx_o in co:
                if hnb_o & o_hnb[idx_o]: ok_o = False; break
                cov_e |= o_cov[idx_o]; mo |= pos[ol[idx_o]]; hnb_o |= o_hnb[idx_o]
            if not ok_o or d4ec - cov_e.bit_count() > 13: continue
            qv = me | mo; hv = Kb ^ qv
            w_ok = True
            for rr in range(H_h):
                if not (hv & row_m[rr]): w_ok = False; break
            if not w_ok: continue
            for cc in range(W_w):
                if not (hv & col_m[cc]): w_ok = False; break
            if not w_ok: continue
            oh0.append(hv & M0_i); oh1.append(hv >> bits0)
            oq0.append(qv & M0_i); oq1.append(qv >> bits0)
            if len(oh0) >= 65536:
                batcher.push_arrays(np.array(oh0, dtype=_U64), np.array(oh1, dtype=_U64), np.array(oq0, dtype=_U64), np.array(oq1, dtype=_U64))
                oh0.clear(); oh1.clear(); oq0.clear(); oq1.clear()


def _process_K_pq0(rows_mat, f2, batcher):
    B = rows_mat.shape[1]
    if B == 0: return
    S, bits0 = f2.S, f2.bits0; M0_i = int(f2.M0)
    w0 = np.zeros(B, dtype=np.uint64); w1 = np.zeros(B, dtype=np.uint64)
    for r in range(f2.H):
        gr = r + 1
        if gr < f2.R0: w0 |= rows_mat[r].astype(np.uint64) << _U64(gr * S + 1)
        else: w1 |= rows_mat[r].astype(np.uint64) << _U64((gr - f2.R0) * S + 1)
    d2, d3, d4 = f2.deg((w0, w1))
    X0, X1 = w0 & d2[0] & ~d3[0], w1 & d2[1] & ~d3[1]
    D40, D41 = w0 & d4[0], w1 & d4[1]
    nx0, nx1 = f2.nb((X0, X1))
    FI0, FI1 = D40 & ~nx0, D41 & ~nx1
    xe0, xo0 = pc(X0 & f2.EP[0]) + pc(X1 & f2.EP[1]), pc(X0 & f2.OP[0]) + pc(X1 & f2.OP[1])
    fe0, fo0 = pc(FI0 & f2.EP[0]) + pc(FI1 & f2.EP[1]), pc(FI0 & f2.OP[0]) + pc(FI1 & f2.OP[1])
    ok0 = (xe0 >= 4) & (xo0 >= 5) & (fe0 <= 13) & (fo0 <= 14)
    ok1 = (xo0 >= 4) & (xe0 >= 5) & (fo0 <= 13) & (fe0 <= 14)
    surv = np.flatnonzero(ok0 | ok1).astype(np.int32)
    if not surv.size: return
    pos, par, nb_f, row_m, col_m = _make_geom(f2.W, f2.H, f2)
    ep_all = int(f2.EP[0]) | (int(f2.EP[1]) << bits0)
    op_all = int(f2.OP[0]) | (int(f2.OP[1]) << bits0)
    oh0, oh1, oq0, oq1 = [], [], [], []
    N = f2.W * f2.H
    for si in surv:
        Kb = int(w0[si]) | (int(w1[si]) << bits0)
        x_b = int(X0[si]) | (int(X1[si]) << bits0)
        d4_b = int(D40[si]) | (int(D41[si]) << bits0)
        x_list = [[], []]
        for i in range(N):
            if x_b & pos[i]: x_list[par[i]].append(i)
        for ph in (0, 1):
            if (ph == 0 and not ok0[si]) or (ph == 1 and not ok1[si]): continue
            E_b = ep_all if ph == 0 else op_all; O_b = op_all if ph == 0 else ep_all
            _emit_d2_indep(Kb, x_list[ph], x_list[1 - ph], 4, 5, d4_b & E_b, d4_b & O_b, 0, 0, 0, 0, f2, pos, nb_f, row_m, col_m, oh0, oh1, oq0, oq1, batcher, M0_i, bits0)
    if oh0:
        batcher.push_arrays(np.array(oh0, dtype=_U64), np.array(oh1, dtype=_U64), np.array(oq0, dtype=_U64), np.array(oq1, dtype=_U64))


def _process_K_pq1(rows_mat, f2, batcher):
    """Exact closed-form solver for pq=1 (p(K)=21): Q subset D2 U D3, E(Q,Q) matching of size m <= 1 in D3."""
    B = rows_mat.shape[1]
    if B == 0: return
    S, bits0 = f2.S, f2.bits0; M0_i = int(f2.M0)
    w0 = np.zeros(B, dtype=np.uint64); w1 = np.zeros(B, dtype=np.uint64)
    for r in range(f2.H):
        gr = r + 1
        if gr < f2.R0: w0 |= rows_mat[r].astype(np.uint64) << _U64(gr * S + 1)
        else: w1 |= rows_mat[r].astype(np.uint64) << _U64((gr - f2.R0) * S + 1)
    d2, d3, d4 = f2.deg((w0, w1))
    X0, X1 = w0 & d2[0] & ~d3[0], w1 & d2[1] & ~d3[1]      # exact D2
    T0, T1 = w0 & d3[0] & ~d4[0], w1 & d3[1] & ~d4[1]      # exact D3
    C0, C1 = X0 | T0, X1 | T1
    D40, D41 = w0 & d4[0], w1 & d4[1]
    nc0, nc1 = f2.nb((C0, C1))
    FI0, FI1 = D40 & ~nc0, D41 & ~nc1
    x2e = pc(X0 & f2.EP[0]) + pc(X1 & f2.EP[1]); x2o = pc(X0 & f2.OP[0]) + pc(X1 & f2.OP[1])
    x3e = pc(T0 & f2.EP[0]) + pc(T1 & f2.EP[1]); x3o = pc(T0 & f2.OP[0]) + pc(T1 & f2.OP[1])
    nt0, nt1 = f2.nb((T0, T1))
    has_e = ((T0 & nt0) | (T1 & nt1)) != 0
    fe0 = pc(FI0 & f2.EP[0]) + pc(FI1 & f2.EP[1]); fo0 = pc(FI0 & f2.OP[0]) + pc(FI1 & f2.OP[1])
    # Necessary condition for ANY of Cases 1, 2, 3:
    c_ok0 = (
        ((x2e >= 4) & (x2o >= 5))
        | ((x3e >= 1) & (x2e >= 3) & (x2o >= 5))
        | ((x3o >= 1) & (x2e >= 4) & (x2o >= 4))
        | (has_e & (x2e >= 3) & (x2o >= 4))
    ) & (fe0 <= 13) & (fo0 <= 14)
    c_ok1 = (
        ((x2o >= 4) & (x2e >= 5))
        | ((x3o >= 1) & (x2o >= 3) & (x2e >= 5))
        | ((x3e >= 1) & (x2o >= 4) & (x2e >= 4))
        | (has_e & (x2o >= 3) & (x2e >= 4))
    ) & (fo0 <= 13) & (fe0 <= 14)
    surv = np.flatnonzero(c_ok0 | c_ok1).astype(np.int32)
    if not surv.size: return
    pos, par, nb_f, row_m, col_m = _make_geom(f2.W, f2.H, f2)
    ep_all = int(f2.EP[0]) | (int(f2.EP[1]) << bits0)
    op_all = int(f2.OP[0]) | (int(f2.OP[1]) << bits0)
    oh0, oh1, oq0, oq1 = [], [], [], []
    N = f2.W * f2.H
    for si in surv:
        Kb = int(w0[si]) | (int(w1[si]) << bits0)
        x_b = int(X0[si]) | (int(X1[si]) << bits0)
        t_b = int(T0[si]) | (int(T1[si]) << bits0)
        d4_b = int(D40[si]) | (int(D41[si]) << bits0)
        xl = [[], []]; tl = [[], []]
        for i in range(N):
            if x_b & pos[i]: xl[par[i]].append(i)
            elif t_b & pos[i]: tl[par[i]].append(i)
        for ph in (0, 1):
            if (ph == 0 and not c_ok0[si]) or (ph == 1 and not c_ok1[si]): continue
            el, ol = xl[ph], xl[1 - ph]
            t_el, t_ol = tl[ph], tl[1 - ph]
            E_b = ep_all if ph == 0 else op_all; O_b = op_all if ph == 0 else ep_all
            d4e = d4_b & E_b; d4o = d4_b & O_b
            # Case 1: m=0, t=0 (all 9 in D2)
            if len(el) >= 4 and len(ol) >= 5:
                _emit_d2_indep(Kb, el, ol, 4, 5, d4e, d4o, 0, 0, 0, 0, f2, pos, nb_f, row_m, col_m, oh0, oh1, oq0, oq1, batcher, M0_i, bits0)
            # Case 2a: m=0, 1 in D3_E (deg_H=3 -> does NOT add to hnb!), 3 in D2_E, 5 in D2_O
            if len(el) >= 3 and len(ol) >= 5:
                for q3 in t_el:
                    _emit_d2_indep(Kb, el, ol, 3, 5, d4e, d4o & ~nb_f[q3], pos[q3], 0, nb_f[q3], 0, f2, pos, nb_f, row_m, col_m, oh0, oh1, oq0, oq1, batcher, M0_i, bits0)
            # Case 2b: m=0, 1 in D3_O (deg_H=3), 4 in D2_E, 4 in D2_O
            if len(el) >= 4 and len(ol) >= 4:
                for q3 in t_ol:
                    _emit_d2_indep(Kb, el, ol, 4, 4, d4e & ~nb_f[q3], d4o, 0, pos[q3], nb_f[q3], 0, f2, pos, nb_f, row_m, col_m, oh0, oh1, oq0, oq1, batcher, M0_i, bits0)
            # Case 3: m=1, 1 edge (u in D3_E, v in D3_O) -> BOTH have deg_H=2, so check no HPHPH on their H-neighbors!
            if len(el) >= 3 and len(ol) >= 4 and t_el and t_ol:
                for u in t_el:
                    nu = nb_f[u]
                    hu = nu & Kb
                    for v in t_ol:
                        nv = nb_f[v]
                        if not (nu & pos[v]): continue
                        # After removing u and v, remaining H neighbors are (hu & ~pos[v]) and ((nv & Kb) & ~pos[u])
                        hu2 = hu & ~pos[v]; hv2 = (nv & Kb) & ~pos[u]
                        if hu2 & hv2: continue
                        _emit_d2_indep(Kb, el, ol, 3, 4, d4e & ~nv, d4o & ~nu, pos[u], pos[v], nu | nv, hu2 | hv2, f2, pos, nb_f, row_m, col_m, oh0, oh1, oq0, oq1, batcher, M0_i, bits0)
    if oh0:
        batcher.push_arrays(np.array(oh0, dtype=_U64), np.array(oh1, dtype=_U64), np.array(oq0, dtype=_U64), np.array(oq1, dtype=_U64))


def _expand_batch_K_vec(K0_arr, K1_arr, pq, ph, f2, pos, par, nb_f, row_m, col_m, batcher, max_chunk=262144):
    KB = len(K0_arr)
    if KB == 0: return
    W, H = f2.W, f2.H; N = W * H; bits0 = f2.bits0; M0_i = int(f2.M0)
    ep_all = int(f2.EP[0]) | (int(f2.EP[1]) << bits0)
    op_all = int(f2.OP[0]) | (int(f2.OP[1]) << bits0)
    E0_m, E1_m = _U64((ep_all if ph == 0 else op_all) & M0_i), _U64((ep_all if ph == 0 else op_all) >> bits0)
    O0_m, O1_m = _U64((op_all if ph == 0 else ep_all) & M0_i), _U64((op_all if ph == 0 else ep_all) >> bits0)
    p0 = [_U64(pos[i] & M0_i) for i in range(N)]; p1 = [_U64(pos[i] >> bits0) for i in range(N)]
    n0 = [_U64(nb_f[i] & M0_i) for i in range(N)]; n1 = [_U64(nb_f[i] >> bits0) for i in range(N)]
    cp = [par[i] ^ ph for i in range(N)]
    rm0 = [_U64(x & M0_i) for x in row_m]; rm1 = [_U64(x >> bits0) for x in row_m]
    cm0 = [_U64(x & M0_i) for x in col_m]; cm1 = [_U64(x >> bits0) for x in col_m]
    DK = np.zeros((N, KB), dtype=_U8)
    for j in range(N):
        in_k = ((K0_arr & p0[j]) | (K1_arr & p1[j])) != 0
        deg_j = (pc(K0_arr & n0[j]) + pc(K1_arr & n1[j])).astype(_U8)
        DK[j] = np.where(in_k, deg_j, _U8(0))
    ok_d = DK >= 2
    re_k = np.zeros((N + 1, KB), dtype=_U8); ro_k = np.zeros((N + 1, KB), dtype=_U8)
    for j in range(N - 1, -1, -1):
        if cp[j] == 0: re_k[j] = re_k[j + 1] + ok_d[j]; ro_k[j] = ro_k[j + 1]
        else: re_k[j] = re_k[j + 1]; ro_k[j] = ro_k[j + 1] + ok_d[j]
    init_ok = (re_k[0] >= 4) & (ro_k[0] >= 5)
    if not init_ok.any(): return
    init_ki = np.flatnonzero(init_ok).astype(np.int32)

    def emit_leaves(lki, lQ0, lQ1, lQ20, lQ21):
        lH0, lH1 = K0_arr[lki] ^ lQ0, K1_arr[lki] ^ lQ1
        t0_, t1_ = f2.two((lQ20, lQ21))
        ok = ((t0_ & lH0) | (t1_ & lH1)) == 0
        if not ok.any(): return
        if not ok.all(): lQ0, lQ1, lH0, lH1 = lQ0[ok], lQ1[ok], lH0[ok], lH1[ok]
        _, _, d4h = f2.deg((lH0, lH1))
        ie = pc(lH0 & d4h[0] & E0_m) + pc(lH1 & d4h[1] & E1_m)
        io = pc(lH0 & d4h[0] & O0_m) + pc(lH1 & d4h[1] & O1_m)
        ok = (ie <= 13) & (io <= 14)
        if not ok.any(): return
        if not ok.all(): lQ0, lQ1, lH0, lH1 = lQ0[ok], lQ1[ok], lH0[ok], lH1[ok]
        for rr in range(H):
            okw = ((lH0 & rm0[rr]) | (lH1 & rm1[rr])) != 0
            if not okw.any(): return
            if not okw.all(): lQ0, lQ1, lH0, lH1 = lQ0[okw], lQ1[okw], lH0[okw], lH1[okw]
        for cc in range(W):
            okw = ((lH0 & cm0[cc]) | (lH1 & cm1[cc])) != 0
            if not okw.any(): return
            if not okw.all(): lQ0, lQ1, lH0, lH1 = lQ0[okw], lQ1[okw], lH0[okw], lH1[okw]
        batcher.push_arrays(lH0, lH1, lQ0, lQ1)

    z64 = np.zeros(len(init_ki), dtype=_U64)
    stack = [(0, init_ki, z64, z64.copy(), z64.copy(), z64.copy(), z64.copy(), z64.copy(),
              np.full(len(init_ki), 4, dtype=_U8), np.full(len(init_ki), 5, dtype=_U8),
              np.zeros(len(init_ki), dtype=_U8))]
    while stack:
        j_start, KI, Q0, Q1, Q20, Q21, Q30, Q31, NE, NO, PA = stack.pop()
        for j in range(j_start, N):
            if not KI.size: break
            if KI.size > max_chunk:
                mid = KI.size >> 1
                stack.append((j, KI[mid:], Q0[mid:], Q1[mid:], Q20[mid:], Q21[mid:], Q30[mid:], Q31[mid:], NE[mid:], NO[mid:], PA[mid:]))
                KI, Q0, Q1, Q20, Q21, Q30, Q31, NE, NO, PA = (a[:mid] for a in (KI, Q0, Q1, Q20, Q21, Q30, Q31, NE, NO, PA))
            rem_ok = (NE <= re_k[j, KI]) & (NO <= ro_k[j, KI])
            if not rem_ok.all():
                if not rem_ok.any(): break
                KI, Q0, Q1, Q20, Q21, Q30, Q31, NE, NO, PA = (a[rem_ok] for a in (KI, Q0, Q1, Q20, Q21, Q30, Q31, NE, NO, PA))
            if not ok_d[j, KI].any(): continue
            pp = cp[j]; a0, a1 = n0[j], n1[j]; b0, b1 = p0[j], p1[j]
            can = ((NE > 0) if pp == 0 else (NO > 0)) & ok_d[j, KI] & (((Q20 & a0) | (Q21 & a1)) == 0)
            if not can.any(): continue
            ci = np.flatnonzero(can); kic = KI[ci]
            dki = DK[j, kic].astype(np.int16)
            dq = (pc(Q0[ci] & a0) + pc(Q1[ci] & a1)).astype(np.int16)
            dh = dki - dq; np_ = PA[ci].astype(np.int16) + (dki - 2) - dq
            ok2 = (dh >= 2) & (np_ <= pq)
            if not ok2.any(): continue
            ci = ci[ok2]; kic = kic[ok2]; dh = dh[ok2]; np_ = np_[ok2].astype(_U8)
            q0c, q1c = Q0[ci], Q1[ci]; nQ0, nQ1 = q0c | b0, q1c | b1
            nNE = NE[ci] - (1 if pp == 0 else 0); nNO = NO[ci] - (1 if pp == 1 else 0)
            nq20, nq21 = Q20[ci], Q21[ci]; nq30, nq31 = Q30[ci], Q31[ci]
            m30, m31 = nq30 & a0, nq31 & a1
            m40, m41 = (q0c & ~(nq20 | nq30)) & a0, (q1c & ~(nq21 | nq31)) & a1
            nq20 = nq20 | m30; nq21 = nq21 | m31
            nq30 = (nq30 & ~m30) | m40; nq31 = (nq31 & ~m31) | m41
            d2m = np.where(dh == 2, _ALL64, _Z64); d3m = np.where(dh == 3, _ALL64, _Z64)
            nq20 = nq20 | (b0 & d2m); nq21 = nq21 | (b1 & d2m)
            nq30 = nq30 | (b0 & d3m); nq31 = nq31 | (b1 & d3m)
            done = (nNE == 0) & (nNO == 0)
            if done.any():
                di = np.flatnonzero(done)
                emit_leaves(kic[di], nQ0[di], nQ1[di], nq20[di], nq21[di])
            keep = ~done
            if keep.any():
                ki_s = np.flatnonzero(keep)
                KI = np.concatenate((KI, kic[ki_s]))
                Q0 = np.concatenate((Q0, nQ0[ki_s])); Q1 = np.concatenate((Q1, nQ1[ki_s]))
                Q20 = np.concatenate((Q20, nq20[ki_s])); Q21 = np.concatenate((Q21, nq21[ki_s]))
                Q30 = np.concatenate((Q30, nq30[ki_s])); Q31 = np.concatenate((Q31, nq31[ki_s]))
                NE = np.concatenate((NE, nNE[ki_s])); NO = np.concatenate((NO, nNO[ki_s]))
                PA = np.concatenate((PA, np_[ki_s]))


def _expand_8x8_sym(f2, batcher, max_chunk=262144):
    Kb = sum(0xFF << ((r + 1) * 10 + 1) for r in range(8))
    bits0 = f2.bits0; M0_i = int(f2.M0); K0, K1 = _U64(Kb & M0_i), _U64(Kb >> bits0)
    pos, par, nb_f, row_m, col_m = _make_geom(8, 8, f2)
    dk = [(nb_f[i] & Kb).bit_count() for i in range(64)]
    p0 = [_U64(pos[i] & M0_i) for i in range(64)]; p1 = [_U64(pos[i] >> bits0) for i in range(64)]
    n0 = [_U64(nb_f[i] & M0_i) for i in range(64)]; n1 = [_U64(nb_f[i] >> bits0) for i in range(64)]
    E0_m, E1_m = f2.EP; O0_m, O1_m = f2.OP
    rm0 = [_U64(x & M0_i) for x in row_m]; rm1 = [_U64(x >> bits0) for x in row_m]
    cm0 = [_U64(x & M0_i) for x in col_m]; cm1 = [_U64(x >> bits0) for x in col_m]
    re = [0] * 65; ro = [0] * 65
    for k in range(63, -1, -1):
        re[k] = re[k + 1] + (par[k] == 0); ro[k] = ro[k + 1] + (par[k] == 1)

    def emit_leaves(lQ0, lQ1, lQ20, lQ21):
        lH0, lH1 = K0 ^ lQ0, K1 ^ lQ1
        t0_, t1_ = f2.two((lQ20, lQ21))
        ok = ((t0_ & lH0) | (t1_ & lH1)) == 0
        if not ok.any(): return
        if not ok.all(): lQ0, lQ1, lH0, lH1 = lQ0[ok], lQ1[ok], lH0[ok], lH1[ok]
        _, _, d4h = f2.deg((lH0, lH1))
        ie = pc(lH0 & d4h[0] & E0_m) + pc(lH1 & d4h[1] & E1_m)
        io = pc(lH0 & d4h[0] & O0_m) + pc(lH1 & d4h[1] & O1_m)
        ok = (ie <= 13) & (io <= 14)
        if not ok.any(): return
        if not ok.all(): lQ0, lQ1, lH0, lH1 = lQ0[ok], lQ1[ok], lH0[ok], lH1[ok]
        for rr in range(8):
            okw = ((lH0 & rm0[rr]) | (lH1 & rm1[rr])) != 0
            if not okw.any(): return
            if not okw.all(): lQ0, lQ1, lH0, lH1 = lQ0[okw], lQ1[okw], lH0[okw], lH1[okw]
        for cc in range(8):
            okw = ((lH0 & cm0[cc]) | (lH1 & cm1[cc])) != 0
            if not okw.any(): return
            if not okw.all(): lQ0, lQ1, lH0, lH1 = lQ0[okw], lQ1[okw], lH0[okw], lH1[okw]
        okv = _sym_min_ok_8x8(lQ0, lQ1)
        if not okv.any(): return
        if not okv.all(): lQ0, lQ1, lH0, lH1 = lQ0[okv], lQ1[okv], lH0[okv], lH1[okv]
        batcher.push_arrays(lH0, lH1, lQ0, lQ1)

    pq = 6
    for j0 in range(32):
        dk0 = dk[j0]; pp0 = par[j0]
        i0 = np.array([p0[j0]], dtype=_U64); i1 = np.array([p1[j0]], dtype=_U64)
        i20 = i0.copy() if dk0 == 2 else np.zeros(1, dtype=_U64); i21 = i1.copy() if dk0 == 2 else np.zeros(1, dtype=_U64)
        i30 = i0.copy() if dk0 == 3 else np.zeros(1, dtype=_U64); i31 = i1.copy() if dk0 == 3 else np.zeros(1, dtype=_U64)
        stack = [(j0 + 1, i0, i1, i20, i21, i30, i31,
                  np.array([4 - (pp0 == 0)], dtype=_U8), np.array([5 - (pp0 == 1)], dtype=_U8),
                  np.array([dk0 - 2], dtype=_U8))]
        while stack:
            js, Q0, Q1, Q20, Q21, Q30, Q31, NE, NO, PA = stack.pop()
            for j in range(js, 64):
                if not NE.size: break
                if NE.size > max_chunk:
                    mid = NE.size >> 1
                    stack.append((j, Q0[mid:], Q1[mid:], Q20[mid:], Q21[mid:], Q30[mid:], Q31[mid:], NE[mid:], NO[mid:], PA[mid:]))
                    Q0, Q1, Q20, Q21, Q30, Q31, NE, NO, PA = (a[:mid] for a in (Q0, Q1, Q20, Q21, Q30, Q31, NE, NO, PA))
                rem_ok = (NE <= re[j]) & (NO <= ro[j])
                if not rem_ok.all():
                    if not rem_ok.any(): break
                    Q0, Q1, Q20, Q21, Q30, Q31, NE, NO, PA = (a[rem_ok] for a in (Q0, Q1, Q20, Q21, Q30, Q31, NE, NO, PA))
                pp = par[j]; dki = dk[j]; a0, a1 = n0[j], n1[j]; b0, b1 = p0[j], p1[j]
                can = ((NE > 0) if pp == 0 else (NO > 0)) & (((Q20 & a0) | (Q21 & a1)) == 0)
                if not can.any(): continue
                ci = np.flatnonzero(can)
                dq = (pc(Q0[ci] & a0) + pc(Q1[ci] & a1)).astype(np.int16)
                dh = dki - dq; np_ = PA[ci].astype(np.int16) + (dki - 2) - dq
                ok2 = (dh >= 2) & (np_ <= pq)
                if not ok2.any(): continue
                ci = ci[ok2]; dh = dh[ok2]; np_ = np_[ok2].astype(_U8)
                q0c, q1c = Q0[ci], Q1[ci]; nQ0, nQ1 = q0c | b0, q1c | b1
                nNE = NE[ci] - (1 if pp == 0 else 0); nNO = NO[ci] - (1 if pp == 1 else 0)
                nq20, nq21 = Q20[ci], Q21[ci]; nq30, nq31 = Q30[ci], Q31[ci]
                m30, m31 = nq30 & a0, nq31 & a1
                m40, m41 = (q0c & ~(nq20 | nq30)) & a0, (q1c & ~(nq21 | nq31)) & a1
                nq20 = nq20 | m30; nq21 = nq21 | m31
                nq30 = (nq30 & ~m30) | m40; nq31 = (nq31 & ~m31) | m41
                d2m = np.where(dh == 2, _ALL64, _Z64); d3m = np.where(dh == 3, _ALL64, _Z64)
                nq20 = nq20 | (b0 & d2m); nq21 = nq21 | (b1 & d2m)
                nq30 = nq30 | (b0 & d3m); nq31 = nq31 | (b1 & d3m)
                done = (nNE == 0) & (nNO == 0)
                if done.any():
                    di = np.flatnonzero(done)
                    emit_leaves(nQ0[di], nQ1[di], nq20[di], nq21[di])
                keep = ~done
                if keep.any():
                    ki = np.flatnonzero(keep)
                    Q0 = np.concatenate((Q0, nQ0[ki])); Q1 = np.concatenate((Q1, nQ1[ki]))
                    Q20 = np.concatenate((Q20, nq20[ki])); Q21 = np.concatenate((Q21, nq21[ki]))
                    Q30 = np.concatenate((Q30, nq30[ki])); Q31 = np.concatenate((Q31, nq31[ki]))
                    NE = np.concatenate((NE, nNE[ki])); NO = np.concatenate((NO, nNO[ki]))
                    PA = np.concatenate((PA, np_[ki]))


def _process_K_general(rows_mat, pK, f2, batcher, square_d4=False):
    B = rows_mat.shape[1]
    if B == 0: return
    pq = P_MAX - pK
    if pq == 0:
        _process_K_pq0(rows_mat, f2, batcher); return
    if pq == 1:
        _process_K_pq1(rows_mat, f2, batcher); return
    S = f2.S
    w0 = np.zeros(B, dtype=np.uint64); w1 = np.zeros(B, dtype=np.uint64)
    for r in range(f2.H):
        gr = r + 1
        if gr < f2.R0: w0 |= rows_mat[r].astype(np.uint64) << _U64(gr * S + 1)
        else: w1 |= rows_mat[r].astype(np.uint64) << _U64((gr - f2.R0) * S + 1)
    pos, par, nb_f, row_m, col_m = _make_geom(f2.W, f2.H, f2)
    nph_list = (0,) if square_d4 else (0, 1)
    kb = 512 if pq == 2 else 64 if pq == 3 else 16 if pq == 4 else 4
    for ph in nph_list:
        for s in range(0, B, kb):
            _expand_batch_K_vec(w0[s : s + kb], w1[s : s + kb], pq, ph, f2, pos, par, nb_f, row_m, col_m, batcher)


def run_dense_box(W, H, passes=10):
    t0 = time.process_time()
    f2 = Flat2(W, H)
    stats = np.zeros(4, dtype=np.int64)
    batcher = HQBatcher(f2, stats, passes=passes, bsize=65536)
    if W * H == 64:
        stats[0] = 1; stats[1] = 1
        _expand_8x8_sym(f2, batcher)
    else:
        by_p = _gen_canon_K_rows(W, H)
        for pK, mat in sorted(by_p.items()):
            stats[0] += mat.shape[1]
            tb = time.process_time()
            h_before = stats[2]; q_before = stats[3]
            sw_b = batcher.t_sw; ex_b = batcher.t_ex
            _process_K_general(mat, pK, f2, batcher, square_d4=(W == H))
            batcher.flush()
            dt = time.process_time() - tb
            log(f"  {W}x{H} p={pK} K={mat.shape[1]} dHQ={stats[2]-h_before} dq={stats[3]-q_before} dt={dt:.2f}s (gen={dt-(batcher.t_sw-sw_b)-(batcher.t_ex-ex_b):.2f} sw={batcher.t_sw-sw_b:.2f} ex={batcher.t_ex-ex_b:.2f})")
    batcher.flush()
    tot = time.process_time() - t0
    log(f"Dense {W}x{H} DONE: K={stats[0]} HQ={stats[2]} qsurv={stats[3]} cpu={tot:.2f}s (gen={tot-batcher.t_sw-batcher.t_ex:.2f} sw={batcher.t_sw:.2f} ex={batcher.t_ex:.2f})")


def selftest_walk48():
    pos, c = verify_walk(S100A, WALK48)
    assert c == 48
    h_pts = [(pos[i][0], pos[i][1]) for i in range(N_LEN) if S100A[i] == "H" or i in _QS]
    minx, maxx = min(x for x, _ in h_pts), max(x for x, _ in h_pts)
    miny, maxy = min(y for _, y in h_pts), max(y for _, y in h_pts)
    w, h = maxx - minx + 1, maxy - miny + 1
    nr = max(w, h); nc = min(w, h)
    hrows, qrows = [0] * nr, [0] * nr
    for i in range(N_LEN):
        rx, ry = pos[i][0] - minx, pos[i][1] - miny
        rr, cc = (rx, ry) if w > h else (ry, rx)
        if S100A[i] == "H": hrows[rr] |= 1 << cc
        elif i in _QS: qrows[rr] |= 1 << cc
    sol = exact_solve_HQ(hrows, qrows, nc)
    assert sol is not None and verify_walk(S100A, sol)[1] == 48
    rng = np.random.default_rng(1)
    rv6 = np.array([int(f"{x:06b}"[::-1], 2) for x in range(64)], dtype=np.uint16)
    rm6 = rng.integers(0, 64, size=(4, 500), dtype=np.uint16)
    m4 = _exact_4flip_mask(rm6, rv6)
    for b in range(500):
        t0 = tuple(int(rm6[r, b]) for r in range(4))
        t1 = tuple(int(rv6[x]) for x in t0)
        assert bool(m4[b]) == (t0 == min(t0, t1, t0[::-1], t1[::-1]))
    # Cross-check closed-form _process_K_pq1 against generic _expand_batch_K_vec on 6x12 p=21 sample!
    f2_t = Flat2(6, 12)
    by_t = _gen_canon_K_rows(6, 12)[21][:, :200]
    def collect(fn):
        s_out = set()
        class Cap:
            def __init__(self): self.t_sw = self.t_ex = 0.0
            def push_arrays(self, h0, h1, q0, q1):
                for a, b, c_, d in zip(h0, h1, q0, q1):
                    s_out.add((int(a), int(b), int(c_), int(d)))
            def flush(self): pass
        fn(Cap())
        return s_out
    s1 = collect(lambda cap: _process_K_pq1(by_t, f2_t, cap))
    def run_gen(cap):
        w0 = np.zeros(by_t.shape[1], dtype=_U64); w1 = np.zeros(by_t.shape[1], dtype=_U64)
        for r in range(12):
            gr = r + 1
            if gr < f2_t.R0: w0 |= by_t[r].astype(_U64) << _U64(gr * f2_t.S + 1)
            else: w1 |= by_t[r].astype(_U64) << _U64((gr - f2_t.R0) * f2_t.S + 1)
        pos_, par_, nbf_, rm_, cm_ = _make_geom(6, 12, f2_t)
        for ph in (0, 1):
            _expand_batch_K_vec(w0, w1, 1, ph, f2_t, pos_, par_, nbf_, rm_, cm_, cap)
    s2 = collect(run_gen)
    assert s1 == s2, f"pq1 mismatch: closed={len(s1)} gen={len(s2)} diff={len(s1^s2)}"
    log(f"Self-test WALK48 ok, 4flip ok, pq1 closed-form == generic ({len(s1)} HQs on 6x12 p=21[:200]).")


def main():
    selftest_walk48()
    boxes = sys.argv[1:] if len(sys.argv) > 1 else ["8x8", "6x11"]
    for b in boxes:
        w, h = (int(x) for x in b.split("x"))
        run_dense_box(w, h)
    print(json.dumps({"excluded_dense_boxes": boxes}))


if __name__ == "__main__":
    main()
```
