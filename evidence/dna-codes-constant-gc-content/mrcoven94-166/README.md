# 318,865,408 constant-GC DNA codewords at (18, 3, 9)

$$
318{,}865{,}408 \le A_4^{\mathrm{GC}}(18, 3, 9) \le 573{,}243{,}013.
$$

This submission certifies an explicit ordinary constant-GC DNA code of length $n = 18$, constant GC weight $w = 9$ (every word has exactly $9$ letters in $\{\mathrm{C}, \mathrm{G}\}$ and $9$ letters in $\{\mathrm{A}, \mathrm{T}\}$), and exact minimum Hamming distance $d = 3$, paired with an exact pure-integer association-scheme PSD + occupancy upper bound on $A_4^{\mathrm{GC}}(18, 3, 9)$. Both bounds are certified from scratch using pure Python 3.12 standard-library exact integer arithmetic (zero floating-point operations, zero `/` divisions, rejecting `-O`/`-OO`). The exact maximum $A_4^{\mathrm{GC}}(18, 3, 9)$ remains open.

## Benchmarks and improvements

This cell (`GC(18, 3, 9)`, primary table) had `0` open pull requests on `lefttosolve-bio/left-to-solve-biology` and `0` entries in `owhs/DNA_GC_codes_2026` (`codes.json`).

| Benchmark for $A_4^{\mathrm{GC}}(18, 3, 9)$ | Previous bound | Our certified bound | Change |
| --- | ---: | ---: | ---: |
| Gaborit–King (2010), Table 1 (`210862080 c`, ordinary GC) | 210,862,080 | **318,865,408** | **+108,003,328 (+51.2199%)** |
| Doubled sibling RC PR `#656` (`mrcoven94-20`, $2 \times 133{,}750{,}784$) | 267,501,568 | **318,865,408** | **+51,363,840 (+19.2013%)** |
| Doubled Aboluion–Smith–Perkins (2012), Table 8 RC ($2 \times 44{,}933{,}184$) | 89,866,368 | **318,865,408** | **+228,999,040 (+254.82%)** |
| Raw Delsarte LP upper bound on $S(18, 9), d = 3$ ($\lfloor 573{,}544{,}857.5997 \rfloor$) | 573,544,857 | **573,243,013** | **−301,844 (−0.0526%)** |

## Lower-bound construction: 4-color mod-5 coset packing (80.06% mask retention)

Encode each DNA letter by two bit-planes `(g_i, t_i)` with `LETTERS = "ATCG"`, where `g_i = 1` iff the letter is in $\{\mathrm{C}, \mathrm{G}\}$ and `t_i = 1` iff the letter is in $\{\mathrm{T}, \mathrm{G}\}$. Fix a 5-bit binary parity-check vector `B` of $18$ pairwise distinct nonzero elements of $\mathbb{F}_2^5 \setminus \{0\}$ (`1..31`), so the linear code $\{t \in \mathbb{F}_2^{18} : \bigoplus_{i=0}^{17} t_i B_i = 0\}$ has minimum Hamming distance $3$ and partitions $\mathbb{F}_2^{18}$ into $32$ disjoint cosets of exact size $2^{13} = 8{,}192$.

Extending our 4-color mod-5 coset-packing method from `#1113` (`mrcoven94-165`), we use the 2-dimensional offset subgroup $H = \{0, 8, 16, 24\} \le \mathbb{F}_2^5$ together with a skewed mod-5 coordinate weight vector `W_MOD` of multiplicity `(8, 4, 2, 2, 2)`. Across the 8 cosets of $H$ in $\mathbb{F}_2^5$, four cosets carry 5-cliques (one endpoint per residue class $0..4$, whose four base vertices satisfy $h_0 \oplus h_1 \oplus h_2 \oplus h_3 \ne 0$ so the six edges of $K_4$ supply six distinct nonzero $B_i$ for weights $2, 3, 4$), three cosets carry 4-cliques of weight $0$, and one coset carries a 4-clique of weight $1$, supplying all $4 \cdot 5 + 4 \cdot 4 = 36 = 2 \cdot 18$ endpoints for $18$ pairs $\{A_i, A_i \oplus B_i\}$ with pairwise distinct nonzero $B_i$ and zero conflicts across every kept residue transition:

- `A     = (20, 25, 11, 6, 22, 13, 4, 5, 11, 25, 23, 7, 16, 11, 16, 11, 25, 11)`
- `B     = (1, 5, 7, 8, 12, 19, 20, 24, 4, 6, 13, 23, 9, 17, 10, 18, 3, 27)`
- `W_MOD = (0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 3, 3, 4, 4)`
- `H_OFF = (0, 8, 16, 24)` (`DROPPED_RES = 4`)

For every weight-9 GC mask $g \in \binom{[18]}{9}$ with residue $r(g) = (\sum_{i : g_i = 1} W_{\mathrm{MOD}}[i]) \bmod 5 \in \{0, 1, 2, 3\}$, we assign the within-class coset syndrome
$$
s(g) = \left(\bigoplus_{i : g_i = 1} A_i\right) \oplus H_{\mathrm{OFF}}[r(g)] \in \mathbb{F}_2^5,
$$
and discard only residue $r(g) = 4$. Across all $\binom{18}{9} = 48{,}620$ weight-9 GC masks, the exact mod-5 residue counts are `[9726, 9776, 9726, 9696, 9696]`, retaining **`38,924`** GC masks (`80.05759%`, up from `#656`'s `32,654 / 48,620 = 67.16%`) and yielding
$$
|C| = 38{,}924 \times 8{,}192 = 318{,}865{,}408
$$
distinct length-18 DNA codewords of constant GC weight $9$. Minimum distance $d = 3$ is verified exhaustively in `run.py`:
1. Same GC mask ($g = g'$): every coset of `B` has minimum Hamming distance $3$ (all $2^{18} = 262{,}144$ vectors $t$ checked, all $18$ weight-1 and $153$ weight-2 masks nonzero, uniform coset size $8{,}192$, explicit distance-3 pair `("CGGGCGCCCAAAAAAAAA", "GCGGCGCCGAAAAAAAAA")` via `B[0] ^ B[1] ^ B[8] == 1 ^ 5 ^ 4 == 0`).
2. Adjacent GC masks ($d_H(g, g') = 2$, differing at $\{i, j\}$): both algebraically over all ordered $(i, j)$ and kept residues $(r_1, r_2)$, and **directly over all `1,278,366` unordered (`2,556,732` ordered) `d_H(g, g') = 2` neighbor pairs** among the `38,924` kept masks, $s(g) \oplus s(g') \notin \{0, B_i, B_j, B_i \oplus B_j\}$, forcing $t$ and $t'$ to differ outside $\{i, j\}$ and giving $d_H((g, t), (g', t')) \ge 3$.
3. Distant GC masks ($d_H(g, g') \ge 4$): the GC indicator positions alone differ in at least $4 > 3$ coordinates.

### Decoding sample codewords

```python
A = (20, 25, 11, 6, 22, 13, 4, 5, 11, 25, 23, 7, 16, 11, 16, 11, 25, 11)
B = (1, 5, 7, 8, 12, 19, 20, 24, 4, 6, 13, 23, 9, 17, 10, 18, 3, 27)
W_MOD = (0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 3, 3, 4, 4)
H_OFF = (0, 8, 16, 24)
LETTERS = "ATCG"

def decode(g, t):
    return "".join(LETTERS[(((g >> i) & 1) << 1) | ((t >> i) & 1)] for i in range(18))

def syn_t(t):
    s = 0
    for i in range(18):
        if (t >> i) & 1:
            s ^= B[i]
    return s

g = (1 << 9) - 1  # first weight-9 GC mask (residue 1)
r = sum(W_MOD[i] for i in range(18) if (g >> i) & 1) % 5
assert r == 1
syn = 0
for i in range(18):
    if (g >> i) & 1:
        syn ^= A[i]
syn ^= H_OFF[r]
assert (B[0] ^ B[1] ^ B[8]) == 0
t0 = next(t for t in range(1 << 18) if syn_t(t) == syn)
t1 = t0 ^ (1 << 0) ^ (1 << 1) ^ (1 << 8)
w0, w1 = decode(g, t0), decode(g, t1)
assert w0 == "CGGGCGCCCAAAAAAAAA" and w1 == "GCGGCGCCGAAAAAAAAA"
assert sum(c in "GC" for c in w0) == 9 and sum(a != b for a, b in zip(w0, w1)) == 3
print(w0, w1)
```

## Upper-bound proof: exact integer PSD + occupancy dual on $S(18, 9)$

The constant-GC association scheme $S(18, 9)$ has $385$ relations $(r, j, t)$ ($r$ GC-to-AT swaps, $j$ GC mismatches among the $9 - r$ shared GC positions, $t$ AT mismatches among the $9 - r$ shared AT positions, Hamming distance $2r + j + t$), of which $378$ satisfy $2r + j + t \ge 3$.

We combine `361` strictly positive unnormalized integer weights on the orthogonal positive-semidefinite (PSD) zonal kernels $K_{(a, b, \ell)}(r, j, t) = \mathrm{Kraw}_{9-r, a}(j)\,\mathrm{Kraw}_{9-r, b}(t)\,\mathrm{Contrast}_{a, b, \ell}(r)$ with `2` strictly positive unnormalized integer weights on exact occupancy-collision kernels (normalized ratio $27/46$ and $19/46$):
- `C_CELL[(4, 7, 0, 1)] = 58,535,988,166,656,000` (fixing 4 GC letters, 7 AT letters, and 1 AT position)
- `C_CELL[(7, 3, 2, 6)] = 123,575,975,018,496,000` (fixing 7 GC letters, 3 AT letters, 2 GC positions, and 6 AT positions)

Solving the exact rational zero-PSD orthogonal system yields an exact certificate whose maximum over all `378` active relations is **identically zero** (`375` active relations evaluate to `0` and `3` are strictly negative, so $\max_{2r+j+t \ge 3} \mathrm{score}(r, j, t) = 0$ with zero rounding drift). For any ordinary constant-GC code $C \subset S(18, 9)$ of size $m = 573{,}243{,}014$ and minimum distance $\ge 3$:
- Diagonal score: $\mathrm{score}(0, 0, 0) = 22{,}657{,}642{,}011{,}643{,}871{,}232{,}000$.
- Upper cap: $\mathrm{cap} = m \cdot \mathrm{score}(0, 0, 0) = 12{,}988{,}334{,}996{,}887{,}755{,}839{,}659{,}573{,}248{,}000$.
- Integer occupancy floor: $\mathrm{floor} = \sum_{u} c_u\,\mathrm{collisions}(u, m) = 12{,}988{,}335{,}001{,}450{,}753{,}189{,}226{,}741{,}760{,}000$.
- Strict contradiction margin: $\mathrm{floor} - \mathrm{cap} = +4{,}562{,}997{,}349{,}567{,}168{,}512{,}000 > 0$.

By heredity (any code of size $\ge m$ contains an $m$-word subcode of minimum distance $\ge 3$), this excludes all $m \ge 573{,}243{,}014$ and certifies $A_4^{\mathrm{GC}}(18, 3, 9) \le 573{,}243{,}013$ (`-301,844` below the raw Delsarte LP bound `573,544,857`, and the exact global optimum across all 384 PSD kernels and all 2,966 occupancy cells).

## Verification and reproducibility

Verified in the official offline sandbox container (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py:ro`):

```bash
timeout -k 5 600 python -I -W error run.py
```

- **Standalone Docker runtime**: `0.247 s` inner wall (`0.246 s` CPU = `0.243 s` user + `0.003 s` sys; outer `docker run` wall `0.366 s` and `0.346 s` across two runs).
- **Peak Linux RSS**: `13,556 KiB` (`13.24 MiB`, via in-container `resource.getrusage`).
- **Determinism & output**: `837 B` stdout (`0 B` stderr), byte-identical across both runs (`sha256 = 4cc2881447b5848d50316377eeb343bb87a446fcdedcdcfe3a34373cea58cd34`), final line identical to `claim.json` (`{"interval": ["318865408", "573243013"]}`).
- **Optimization guard & AST purity**: `-O` and `-OO` both exit `1` with `0 B` stdout / `0 B` stderr; static AST check confirms `0` float/complex constants, `0` `ast.Div` (`/`) nodes, and stdlib imports strictly `{functools, json, math}`.
- **Independent audits**:
  - Zero-assumption C++20 witness audit independently verified all `262,144` within-class vectors, exact coset-0 minimum weight `3` (`30` wt-3 words), all `48,620` weight-9 GC masks (`38,924` kept = `318,865,408` words), all `2,556,732` ordered (`1,278,366` unordered) `d_H(g, g') = 2` kept neighbor pairs with zero conflicts, and `200,000+` decoded `{A,C,G,T}` adversarial & random pairs (`min_d = 3`, `55,147` cross-mask `d = 3` hits, zero violations).
  - Independent Python upper-bound audit brute-force verified all `36/36` general `(a, b, c, d)` cell-incidence Gram identities (including `c > 0, d > 0`) on $S(4, 2)$, verified exact Bose–Mesner orthogonality of all `361` PSD kernels on $S(18, 9)$, and independently recomputed all `378` active scores (`max = 0`) and `floor - cap > 0` at `m = 573,243,014`.

## Builds-on and credits

- **Builds-on**: `#1113` (`mrcoven94-165`, certifying $1{,}210{,}826{,}752 \le A_4^{\mathrm{GC}}(19, 3, 9) \le 2{,}083{,}609{,}474$).
- **Sibling & prior repository submissions**: `#656` (`mrcoven94-20`, sibling RC `(18, 3, 9)` submission), `#1094` (`mrcoven94-164`), `#1068` (`mrcoven94-163`), `#1051`, `#1032`, `#1015`, `#997`, `#984`, `#979`, `#956`, `#949`, `#646` (`mrcoven94-16`), `#640` (`mrcoven94-15`), `#636` (`mrcoven94-14`), `#630` (`mrcoven94-13`), `#625` (`mrcoven94-12`), `#619` (`mrcoven94-11`), `#614` (`mrcoven94-10`), `#609` (`mrcoven94-9`), `#598` (`mrcoven94-8`), `#595` (`mrcoven94-7`), `#583` (`mrcoven94-6`), `#581` (`mrcoven94-5`), `#579` (`mrcoven94-4`), `#567` (`mrcoven94-3`), `#552` (`marko-vasic-1`), `#475` (`mrcoven94-2`), and `#421` (`mrcoven94-1`).
- **Literature & tables**:
  - P. Gaborit and O. D. King, *Linear constructions for DNA codes*, Theoretical Computer Science 334 (2005), 99–113; and O. D. King's updated constant-GC DNA code tables (June 23, 2010), Table 1 (`210,862,080 c` at `(18, 3, 9)`) and Table 2 (`44,808,192 c` at RC `(18, 3, 9)`).
  - R. Montemanni and D. H. Smith (2008, 2009); D. H. Smith, N. Aboluion, R. Montemanni, and S. Perkins, *Linear and nonlinear constructions of DNA codes with Hamming distance $d$ and constant GC-content*, Discrete Mathematics 311 (2011), 1207–1219 (SAMP 2011).
  - N. Aboluion, D. H. Smith, and S. Perkins, *Linear and nonlinear constructions of DNA codes with Hamming distance $d$, constant GC-content and a reverse-complement constraint*, Discrete Mathematics 312 (2012), 1062–1075 (ASP 2012, Table 8; numerical comparison via Mikhail Levit's transcription: `44,933,184` for RC `(18, 3)`).
  - D. Limbachiya, B. Rao, and M. K. Gupta, *The Art of DNA Strings: Sixteen Years of DNA Coding Theory*, arXiv:1607.00266 (2016).
  - `owhs/DNA_GC_codes_2026` (`codes.json`).
