# 4,074,831,872 constant-GC DNA codewords at (20, 3, 10)

$$
4{,}074{,}831{,}872 \le A_4^{\mathrm{GC}}(20, 3, 10) \le 8{,}066{,}766{,}155.
$$

This submission certifies an explicit ordinary constant-GC DNA code of length $n = 20$, constant GC weight $w = 10$ (every word has exactly $10$ letters in $\{\mathrm{C}, \mathrm{G}\}$ and $10$ letters in $\{\mathrm{A}, \mathrm{T}\}$), and exact minimum Hamming distance $d = 3$, paired with an exact pure-integer association-scheme PSD + occupancy upper bound on $A_4^{\mathrm{GC}}(20, 3, 10)$. Both bounds are certified from scratch using pure Python 3.12 standard-library exact integer arithmetic (zero floating-point operations, zero `/` divisions, rejecting `-O`/`-OO`). The exact maximum $A_4^{\mathrm{GC}}(20, 3, 10)$ remains open.

## Benchmarks and improvements

This cell (`GC(20, 3, 10)`, primary table) had `0` open pull requests on `lefttosolve-bio/left-to-solve-biology` and `0` entries in `owhs/DNA_GC_codes_2026` (`codes.json`).

| Benchmark for $A_4^{\mathrm{GC}}(20, 3, 10)$ | Previous bound | Our certified bound | Change |
| --- | ---: | ---: | ---: |
| Gaborit–King (2010), Table 1 (`3027042304 c`, ordinary GC) | 3,027,042,304 | **4,074,831,872** | **+1,047,789,568 (+34.6143%)** |
| Doubled Gaborit–King (2010) Table 2 / Aboluion–Smith–Perkins (2012) Table 8 / Limbachiya–Rao–Gupta (2016) Table XII RC ($2 \times 756{,}760{,}576$) | 1,513,521,152 | **4,074,831,872** | **+2,561,310,720 (+169.2286%)** |
| Raw Delsarte LP upper bound on $S(20, 10), d = 3$ ($\lfloor 8{,}072{,}112{,}810.67 \rfloor$) | 8,072,112,810 | **8,066,766,155** | **−5,346,655 (−0.0662%)** |

## Lower-bound construction: 4-color mod-5 coset packing with exact 6-bit conflict-block MIS

Encode each DNA letter by two bit-planes `(g_i, t_i)` with `LETTERS = "ATCG"`, where `g_i = 1` iff the letter is in $\{\mathrm{C}, \mathrm{G}\}$ and `t_i = 1` iff the letter is in $\{\mathrm{T}, \mathrm{G}\}$. Fix a 5-bit binary parity-check vector `B` of $20$ pairwise distinct nonzero elements of $\mathbb{F}_2^5 \setminus \{0\}$ (`1..31`), so the linear code $\{t \in \mathbb{F}_2^{20} : \bigoplus_{i=0}^{19} t_i B_i = 0\}$ has minimum Hamming distance $3$ and partitions $\mathbb{F}_2^{20}$ into $32$ disjoint cosets of exact size $2^{15} = 32{,}768$.

Extending our 4-color mod-5 coset-packing framework from `#1115` (`mrcoven94-166`) and `#1113` (`mrcoven94-165`), we pair the 2-dimensional offset subgroup `H_OFF = (0, 8, 16, 24)` (`DROPPED_RES = 4`) with linear GC-mask syndrome map `A` and mod-5 weights `WT`:

- `A     = (4, 29, 29, 6, 1, 24, 29, 4, 17, 24, 1, 18, 30, 17, 18, 18, 24, 15, 4, 24)`
- `B     = (31, 4, 27, 9, 19, 3, 6, 11, 7, 14, 26, 15, 12, 21, 29, 22, 5, 20, 28, 23)`
- `WT    = (2, 1, 3, 4, 4, 1, 4, 1, 4, 3, 3, 2, 1, 3, 3, 0, 0, 0, 4, 2)`
- `H_OFF = (0, 8, 16, 24)`

For length $n = 20$, every zero-conflict mod-5 arrangement over the 8 cosets of $H = \{0, 8, 16, 24\}$ hits a structural obstruction on $K_8$ (requiring 20 distinct nonzero $B_i$ with no repeated residue per coset). Our construction resolves this cleanly by concentrating **all** conflicts across the `1,520` ordered transitions `(i, j, r_1)` (`r_1, r_2 \in \{0, 1, 2, 3\}`) onto just **4 undirected `r = 0 <-> r = 3` transitions** supported on two disjoint 3-coordinate blocks inside `S6 = (1, 4, 10, 2, 3, 12)`:
- Block 1 (`{1, 4, 10}`): `(1 -> 4, r = 0 -> 3)`, `(4 -> 1, r = 3 -> 0)`, `(1 -> 10, r = 3 -> 0)`, `(10 -> 1, r = 0 -> 3)`.
- Block 2 (`{2, 3, 12}`): `(2 -> 12, r = 0 -> 3)`, `(12 -> 2, r = 3 -> 0)`, `(3 -> 12, r = 3 -> 0)`, `(12 -> 3, r = 0 -> 3)`.

Every other ordered transition—including **all** transitions touching `r = 1` or `r = 2` and **all** transitions touching any of the 14 coordinates outside `S6`—has zero collisions. Consequently, the full `r = 0 <-> r = 3` conflict graph factors completely into tiny bipartite components parameterized solely by `(k6, r_rest)`, where `k6` is the popcount of `g` on `S6` and `r_rest` is the mod-5 weight sum of `g` on the 14 coordinates outside `S6`. Removing the exact minimum vertex cover `DROP6[(k6, r_rest)]` (`40` 6-bit patterns across `16` pairs `(k6, r_rest)`) yields the exact global maximum independent set on the conflict graph:
- Kept residue counts across all $\binom{20}{10} = 184{,}756$ weight-10 GC masks: `[29234, 36950, 36950, 21220, 0]`, retaining **`124,354`** GC masks (`67.30715%`, strictly exceeding the `123,332` two-thirds barrier of 3-color packings).
- Assigning within-class coset syndrome
  $$
  s(g) = \left(\bigoplus_{i : g_i = 1} A_i\right) \oplus H_{\mathrm{OFF}}[r(g)] \in \mathbb{F}_2^5
  $$
  to each kept GC mask yields
  $$
  |C| = 124{,}354 \times 32{,}768 = 4{,}074{,}831{,}872
  $$
  distinct length-20 DNA codewords of constant GC weight $10$.

Minimum distance $d = 3$ is verified exhaustively in `run.py`:
1. Same GC mask ($g = g'$): every coset of `B` has minimum Hamming distance $3$ (all $2^{20} = 1{,}048{,}576$ vectors $t$ checked, all $20$ weight-1 and $190$ weight-2 XOR sums nonzero, uniform coset size $32{,}768$, explicit distance-3 pair `("GGCCCCCCCCAAAAAAAAAA", "CCGCCCCCCCAAAAAAAAAA")` via `B[0] ^ B[1] ^ B[2] == 31 ^ 4 ^ 27 == 0`).
2. Adjacent GC masks ($d_H(g, g') = 2$, differing at $\{i, j\}$): all `1,520` ordered `(i, j, r_1)` transitions are checked algebraically (confirming only the `8` directed `r = 0 <-> r = 3` transitions in `S6` can collide), `DROP6` is verified conflict-free on every `(k6, r_rest)` 6-bit fiber, and every one of the `124,354` kept masks is directly checked against all `8` bad transitions so $s(g) \oplus s(g') \notin \{0, B_i, B_j, B_i \oplus B_j\}$ for every kept pair at $d_H(g, g') = 2$, forcing $t$ and $t'$ to differ outside $\{i, j\}$ and giving $d_H((g, t), (g', t')) \ge 3$.
3. Distant GC masks ($d_H(g, g') \ge 4$): the GC indicator positions alone differ in at least $4 > 3$ coordinates.

### Decoding sample codewords

```python
A = (4, 29, 29, 6, 1, 24, 29, 4, 17, 24, 1, 18, 30, 17, 18, 18, 24, 15, 4, 24)
B = (31, 4, 27, 9, 19, 3, 6, 11, 7, 14, 26, 15, 12, 21, 29, 22, 5, 20, 28, 23)
WT = (2, 1, 3, 4, 4, 1, 4, 1, 4, 3, 3, 2, 1, 3, 3, 0, 0, 0, 4, 2)
H_OFF = (0, 8, 16, 24)
LETTERS = "ATCG"

def decode(g, t):
    return "".join(LETTERS[(((g >> i) & 1) << 1) | ((t >> i) & 1)] for i in range(20))

def syn_t(t):
    s = 0
    for i in range(20):
        if (t >> i) & 1:
            s ^= B[i]
    return s

g = (1 << 10) - 1  # first weight-10 GC mask (residue 2, never dropped)
r = sum(WT[i] for i in range(20) if (g >> i) & 1) % 5
assert r == 2
syn = 0
for i in range(20):
    if (g >> i) & 1:
        syn ^= A[i]
syn ^= H_OFF[r]
assert (B[0] ^ B[1] ^ B[2]) == 0
t0 = next(t for t in range(1 << 20) if syn_t(t) == syn)
t1 = t0 ^ (1 << 0) ^ (1 << 1) ^ (1 << 2)
w0, w1 = decode(g, t0), decode(g, t1)
assert w0 == "GGCCCCCCCCAAAAAAAAAA" and w1 == "CCGCCCCCCCAAAAAAAAAA"
assert sum(c in "GC" for c in w0) == 10 and sum(a != b for a, b in zip(w0, w1)) == 3
print(w0, w1)
```

## Upper-bound proof: exact integer PSD + occupancy dual on $S(20, 10)$

The constant-GC association scheme $S(20, 10)$ has $506$ relations $(r, j, t)$ ($r$ GC-to-AT swaps, $j$ GC mismatches among the $10 - r$ shared GC positions, $t$ AT mismatches among the $10 - r$ shared AT positions, Hamming distance $2r + j + t$), of which $499$ satisfy $2r + j + t \ge 3$.

Using the GC/AT exchange symmetry $w = n - w = 10$, we combine `268` strictly positive integer weights on the symmetrized orthogonal positive-semidefinite (PSD) zonal kernels $K_{(a, b, \ell)}(r, j, t) + K_{(a, b, \ell)}(r, t, j)$ (where $K_{(a, b, \ell)}(r, j, t) = \mathrm{Kraw}_{10-r, a}(j)\,\mathrm{Kraw}_{10-r, b}(t)\,\mathrm{Contrast}_{a, b, \ell}(r)$) with `3` strictly positive integer weights on exact occupancy-collision kernels (global optimum across all deduplicated occupancy cells):
- `DUAL_CELLS[(8, 3, 0, 7)] = 686,595,814,410,787,021,864` (fixing 8 GC letters, 3 AT letters, and 7 AT positions)
- `DUAL_CELLS[(8, 4, 1, 0)] = 1,939,463,458,027,061,192,003` (fixing 8 GC letters, 4 AT letters, and 1 GC position)
- `DUAL_CELLS[(9, 4, 0, 6)] = 7,373,940,727,562,151,786,132` (fixing 9 GC letters, 4 AT letters, and 6 AT positions)

Scaling by `UB_LCM = 13,168,189,440,000` makes every normalized kernel coefficient an exact positive integer. For any ordinary constant-GC code $C \subset S(20, 10)$ of size $m = 8{,}066{,}766{,}156$ and minimum distance $\ge 3$:
- Diagonal score: $\mathrm{score}(0, 0, 0) = 5{,}240{,}296{,}986{,}267{,}596{,}797{,}602{,}924{,}150{,}620{,}160{,}000$.
- Maximum over all `499` active triples ($2r + j + t \ge 3$): $\max \mathrm{score}(r, j, t) = 237{,}027{,}409{,}920{,}000$.
- Upper cap: $\mathrm{cap} = m\,\mathrm{score}(0, 0, 0) + m(m - 1)\max \mathrm{score} = 42{,}272{,}250{,}376{,}227{,}670{,}623{,}736{,}378{,}194{,}983{,}868{,}913{,}090{,}560{,}000$.
- Integer occupancy floor: $\mathrm{floor} = 2\sum_{u} c_u\,\mathrm{collisions}(u, m) = 42{,}272{,}250{,}376{,}258{,}453{,}684{,}715{,}685{,}600{,}575{,}680{,}432{,}373{,}760{,}000$.
- Strict contradiction margin: $\mathrm{floor} - \mathrm{cap} = +30{,}783{,}060{,}979{,}307{,}405{,}591{,}811{,}519{,}283{,}200{,}000 > 0$.

By heredity (any code of size $\ge m$ contains an $m$-word subcode of minimum distance $\ge 3$), this excludes all $m \ge 8{,}066{,}766{,}156$ and certifies $A_4^{\mathrm{GC}}(20, 3, 10) \le 8{,}066{,}766{,}155$ (`-5,346,655` below the raw Delsarte LP bound `8,072,112,810`).

## Verification and reproducibility

Verified in the official offline sandbox container (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py:ro`):

```bash
timeout -k 5 600 python -I -W error run.py
```

- **Standalone Docker runtime**: `0.451 s` inner Python wall (outer `docker run` wall `0.743 s` and `0.727 s` across two independent runs).
- **Peak Linux RSS**: `20,988 KiB` (`20.50 MiB`, via in-container `resource.getrusage`).
- **Determinism & output**: `801 B` stdout (`0 B` stderr), byte-identical across both Docker runs and local Python 3.12 (`sha256 = 72f0dbea8970d667acfc8e995e8094f3a6dcfd5d7bdb4b049d24384a7bbf8b1f`), final line identical to `claim.json` (`{"interval": ["4074831872", "8066766155"]}`).
- **Optimization guard & AST purity**: `-O` and `-OO` both exit `1` with `0 B` stdout / `0 B` stderr (both locally and in Docker); static AST check confirms `0` float/complex constants, `0` `ast.Div` (`/`) nodes, and stdlib imports strictly `{functools, json, math}`.
- **Independent audits**:
  - Zero-assumption C++20 exhaustive witness audit independently verified all `1,048,576` low masks (`32` exact cosets of `32,768`; `ker(B)` minimum weight `3`, `38` weight-3 codewords), all `184,756` weight-10 GC masks (`124,354` kept = `4,074,831,872` words), **all `12,435,400` ordered `d_H(g, g') = 2` neighbors** (`100` neighbors per kept mask, `8,253,360` kept-to-kept pairs) with **zero violations**, and `500,000` concrete decoded `{A,C,G,T}` pairs (all GC weight `10`, all `d >= 3`, `min_d = 3`, `17` cross-mask `d = 3` pairs observed).
  - Independent Python `Fraction` upper-bound audit re-derived all `499` active scores and exact Jensen occupancy bounds from scratch without `UB_LCM` scaling (`lower_lhs - upper_rhs > 0` exact at `M_EXCL = 8,066,766,156`), plus direct `96 x 96` Gram matrix eigenvalue verification on $S(4, 2)$ confirming PSD for all `(a, b, ell)` kernels.

## Builds-on and credits

- **Builds-on**: `#1115` (`mrcoven94-166`, certifying $318{,}865{,}408 \le A_4^{\mathrm{GC}}(18, 3, 9) \le 573{,}243{,}013$).
- **Prior repository submissions**: `#1113` (`mrcoven94-165`), `#1094` (`mrcoven94-164`), `#1068` (`mrcoven94-163`), `#1051`, `#1032`, `#1015`, `#997`, `#984`, `#979`, `#956`, `#949`, `#656` (`mrcoven94-20`), `#646` (`mrcoven94-16`), `#640` (`mrcoven94-15`), `#636` (`mrcoven94-14`), `#630` (`mrcoven94-13`), `#625` (`mrcoven94-12`), `#619` (`mrcoven94-11`), `#614` (`mrcoven94-10`), `#609` (`mrcoven94-9`), `#598` (`mrcoven94-8`), `#595` (`mrcoven94-7`), `#583` (`mrcoven94-6`), `#581` (`mrcoven94-5`), `#579` (`mrcoven94-4`), `#567` (`mrcoven94-3`), `#552` (`marko-vasic-1`), `#475` (`mrcoven94-2`), and `#421` (`mrcoven94-1`).
- **Literature & tables**:
  - P. Gaborit and O. D. King, *Linear constructions for DNA codes*, Theoretical Computer Science 334 (2005), 99–113; and O. D. King's updated constant-GC DNA code tables (June 23, 2010), Table 1 (`3,027,042,304 c` at `(20, 3, 10)`) and Table 2 (`756,760,576 c` at RC `(20, 3, 10)`).
  - R. Montemanni and D. H. Smith (2008, 2009); D. H. Smith, N. Aboluion, R. Montemanni, and S. Perkins, *Linear and nonlinear constructions of DNA codes with Hamming distance $d$ and constant GC-content*, Discrete Mathematics 311 (2011), 1207–1219 (SAMP 2011).
  - N. Aboluion, D. H. Smith, and S. Perkins, *Linear and nonlinear constructions of DNA codes with Hamming distance $d$, constant GC-content and a reverse-complement constraint*, Discrete Mathematics 312 (2012), 1062–1075 (ASP 2012, Table 8; numerical comparison via Mikhail Levit's transcription: `756,760,576` for RC `(20, 3)`).
  - D. Limbachiya, B. Rao, and M. K. Gupta, *The Art of DNA Strings: Sixteen Years of DNA Coding Theory*, arXiv:1607.00266 (2016), Table XII (`756,760,576` for RC `(20, 3)`).
  - `owhs/DNA_GC_codes_2026` (`codes.json`).
