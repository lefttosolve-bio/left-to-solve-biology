# 1,210,826,752 constant-GC DNA codewords at (19, 3, 9)

$$
1{,}210{,}826{,}752 \le A_4^{\mathrm{GC}}(19, 3, 9) \le 2{,}083{,}609{,}474.
$$

This submission certifies an explicit ordinary constant-GC DNA code of length $n = 19$, constant GC weight $w = 9$ (every word has exactly $9$ letters in $\{\mathrm{C}, \mathrm{G}\}$ and $10$ letters in $\{\mathrm{A}, \mathrm{T}\}$), and exact minimum Hamming distance $d = 3$, paired with an exact pure-integer association-scheme PSD + occupancy upper bound on $A_4^{\mathrm{GC}}(19, 3, 9)$. Both bounds are certified from scratch using pure Python 3.12 standard-library exact integer arithmetic (zero floating-point operations, zero `/` divisions, rejecting `-O`/`-OO`). The exact maximum $A_4^{\mathrm{GC}}(19, 3, 9)$ remains open.

## Benchmarks and improvements

This cell (`GC(19, 3, 9)`, primary table) had `0` open pull requests on `lefttosolve-bio/left-to-solve-biology` and `0` entries in `owhs/DNA_GC_codes_2026` (`codes.json`).

| Benchmark for $A_4^{\mathrm{GC}}(19, 3, 9)$ | Previous bound | Our certified bound | Change |
| --- | ---: | ---: | ---: |
| Gaborit–King (2010), Table 1 (`756760576 c`, ordinary GC) | 756,760,576 | **1,210,826,752** | **+454,066,176 (+60.0013%)** |
| Doubled sibling RC PR `#625` (`mrcoven94-12`, $2 \times 506{,}107{,}008$) | 1,012,214,016 | **1,210,826,752** | **+198,612,736 (+19.6216%)** |
| Doubled Aboluion–Smith–Perkins (2012), Table 8 RC ($2 \times 47{,}102{,}080$) | 94,204,160 | **1,210,826,752** | **+1,116,622,592 (+1,185.32%)** |
| Raw Delsarte LP upper bound on $S(19, 9), d = 3$ ($\lfloor 2{,}084{,}055{,}138.9061 \rfloor$) | 2,084,055,138 | **2,083,609,474** | **−445,664 (−0.0214%)** |
| Sibling PR `#625` ordinary-GC exclusion ($m = 2{,}083{,}609{,}476 \implies \le 2{,}083{,}609{,}475$) | 2,083,609,475 | **2,083,609,474** | **−1 (tightest PSD+occ bound)** |

## Lower-bound construction: 4-color mod-5 coset packing (80.00% mask retention)

Encode each DNA letter by two bit-planes `(g_i, t_i)` with `LETTERS = "ATCG"`, where `g_i = 1` iff the letter is in $\{\mathrm{C}, \mathrm{G}\}$ and `t_i = 1` iff the letter is in $\{\mathrm{T}, \mathrm{G}\}$. Fix a 5-bit binary parity-check vector `B` of $19$ pairwise distinct nonzero elements of $\mathbb{F}_2^5 \setminus \{0\}$ (`1..31`), so the linear code $\{t \in \mathbb{F}_2^{19} : \bigoplus_{i=0}^{18} t_i B_i = 0\}$ has minimum Hamming distance $3$ and partitions $\mathbb{F}_2^{19}$ into $32$ disjoint cosets of exact size $2^{14} = 16{,}384$.

Previous $d = 3$ RC constructions (`#625`, `#636`, `#656`) used a 2-color (`|H| = 2`, mod-3) nonlinear offset on GC masks, keeping $2/3 \approx 66.7\%$ of weight-$w$ GC masks. By lifting the offset subgroup to a 2-dimensional **4-color** subspace $H = \{0, 8, 16, 24\} \le \mathbb{F}_2^5$ paired with a **mod-5** coordinate weight vector `W_MOD` of multiplicity `(7, 3, 3, 3, 3)`, we assign each weight-9 GC mask $g \in \binom{[19]}{9}$ with residue
$$
r(g) = \left(\sum_{i : g_i = 1} W_{\mathrm{MOD}}[i]\right) \bmod 5 \in \{0, 1, 2, 3\}
$$
the within-class coset syndrome
$$
s(g) = \left(\bigoplus_{i : g_i = 1} A_i\right) \oplus H_{\mathrm{OFF}}[r(g)] \in \mathbb{F}_2^5, \qquad H_{\mathrm{OFF}} = (0, 8, 16, 24),
$$
and discard only residue $r(g) = 4$. In the 8 cosets of $H$ in $\mathbb{F}_2^5$, six cosets carry 5-cliques (one endpoint per residue class $0, 1, 2, 3, 4$) and two cosets carry 4-cliques of weight $0$, supplying all $6 \cdot 5 + 2 \cdot 4 = 38 = 2 \cdot 19$ endpoints for $19$ pairs $\{A_i, A_i \oplus B_i\}$ with pairwise distinct nonzero $B_i$ and zero conflicts across every kept residue transition:

- `A     = (29, 9, 23, 2, 6, 0, 7, 9, 0, 2, 0, 19, 9, 28, 0, 2, 2, 19, 0)`
- `B     = (3, 7, 8, 13, 21, 22, 27, 26, 29, 30, 2, 15, 20, 1, 9, 17, 11, 14, 28)`
- `W_MOD = (0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 2, 2, 2, 3, 3, 3, 4, 4, 4)`
- `H_OFF = (0, 8, 16, 24)` (`DROPPED_RES = 4`)

Across all $\binom{19}{9} = 92{,}378$ weight-9 GC masks, the exact mod-5 residue distribution is `[18478, 18475, 18475, 18475, 18475]` (the $+3$ excess at residue $0$ is an exact cyclotomic identity from $[x^9](1+x^5)^3(1+x)^4 = 3$). Retaining residues `{0, 1, 2, 3}` keeps exactly **`73,903`** GC masks (`80.00065%`), yielding
$$
|C| = 73{,}903 \times 16{,}384 = 1{,}210{,}826{,}752
$$
distinct length-19 DNA codewords of constant GC weight $9$. Distance $\ge 3$ follows exhaustively from three disjoint cases verified directly in `run.py`:
1. Same GC mask ($g = g'$): every coset of `B` has minimum Hamming distance $3$ (verified across all $2^{19} = 524{,}288$ vectors $t$, all $19$ weight-1 and $171$ weight-2 masks nonzero, uniform coset size $16{,}384$, and an explicit distance-3 pair `("GGGCGCCCCAAAAAAAAAA", "CGCCGCCCCAAAAAAATAA")`).
2. Adjacent GC masks ($d_H(g, g') = 2$, differing at $\{i, j\}$): both algebraically over all ordered $(i, j)$ and kept residues $(r_1, r_2)$, and **directly over all `2,654,691` unordered `d_H(g, g') = 2` neighbor pairs** among the `73,903` kept masks, $s(g) \oplus s(g') \notin \{0, B_i, B_j, B_i \oplus B_j\}$, forcing $t$ and $t'$ to differ on at least one coordinate outside $\{i, j\}$, hence $d_H((g, t), (g', t')) \ge 2 + 1 = 3$.
3. Distant GC masks ($d_H(g, g') \ge 4$): the GC indicator positions alone differ in at least $4 > 3$ coordinates.

### Decoding sample codewords

```python
A = (29, 9, 23, 2, 6, 0, 7, 9, 0, 2, 0, 19, 9, 28, 0, 2, 2, 19, 0)
B = (3, 7, 8, 13, 21, 22, 27, 26, 29, 30, 2, 15, 20, 1, 9, 17, 11, 14, 28)
W_MOD = (0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 2, 2, 2, 3, 3, 3, 4, 4, 4)
H_OFF = (0, 8, 16, 24)
LETTERS = "ATCG"

def decode(g, t):
    return "".join(LETTERS[(((g >> i) & 1) << 1) | ((t >> i) & 1)] for i in range(19))

g = (1 << 9) - 1  # first weight-9 GC mask (residue 2)
r = sum(W_MOD[i] for i in range(19) if (g >> i) & 1) % 5
assert r == 2
syn = 0
for i in range(19):
    if (g >> i) & 1:
        syn ^= A[i]
syn ^= H_OFF[r]
def syn_t(t):
    s = 0
    for i in range(19):
        if (t >> i) & 1:
            s ^= B[i]
    return s

# Find first t in coset `syn`, plus a distance-3 mate (B[0] ^ B[2] ^ B[16] == 0)
assert (B[0] ^ B[2] ^ B[16]) == 0
t0 = next(t for t in range(1 << 19) if syn_t(t) == syn)
t1 = t0 ^ (1 << 0) ^ (1 << 2) ^ (1 << 16)
w0, w1 = decode(g, t0), decode(g, t1)
assert w0 == "GGGCGCCCCAAAAAAAAAA" and w1 == "CGCCGCCCCAAAAAAATAA"
assert sum(c in "GC" for c in w0) == 9 and sum(a != b for a, b in zip(w0, w1)) == 3
print(w0, w1)
```

## Upper-bound proof: exact integer PSD + occupancy dual on $S(19, 9)$

The constant-GC Johnson–Hamming association scheme $S(19, 9)$ has $440$ relations $(r, j, t)$ ($r$ GC-to-AT swaps, $j$ GC mismatches among the $9 - r$ shared GC positions, $t$ AT mismatches among the $10 - r$ shared AT positions, Hamming distance $2r + j + t$), of which $433$ satisfy $2r + j + t \ge 3$.

We combine `417` strictly positive unnormalized integer weights on the orthogonal positive-semidefinite (PSD) zonal kernels $K_{(a, b, \ell)}(r, j, t) = \mathrm{Kraw}_{9-r, a}(j)\,\mathrm{Kraw}_{10-r, b}(t)\,\mathrm{Contrast}_{a, b, \ell}(r)$ with `2` strictly positive unnormalized integer weights on exact occupancy-collision kernels:
- `C_CELL[(8, 5, 0, 0)] = 22,633,915,424,440,320,000` (fixing 8 GC letters and 5 AT letters)
- `C_CELL[(8, 0, 0, 0)] = 295,021,380,359,946,240,000` (fixing 8 GC letters)

Solving the exact rational zero-PSD orthogonal system yields an exact certificate whose maximum over all `433` active relations is **identically zero** (`428` active relations evaluate to `0` and `5` are strictly negative, so $\max_{2r+j+t \ge 3} \mathrm{score}(r, j, t) = 0$ with zero rounding drift). For any ordinary constant-GC code $C \subset S(19, 9)$ of size $m = 2{,}083{,}609{,}475$ and minimum distance $\ge 3$:
- Diagonal score: $\mathrm{score}(0, 0, 0) = 3{,}422{,}143{,}115{,}684{,}581{,}736{,}448{,}000$.
- Upper cap: $\mathrm{cap} = m \cdot \mathrm{score}(0, 0, 0) = 7{,}130{,}409{,}820{,}646{,}415{,}617{,}475{,}005{,}644{,}800{,}000$.
- Integer occupancy floor: $\mathrm{floor} = \sum_{u} c_u\,\mathrm{collisions}(u, m) = 7{,}130{,}409{,}823{,}169{,}274{,}561{,}546{,}399{,}252{,}480{,}000$.
- Strict contradiction margin: $\mathrm{floor} - \mathrm{cap} = +2{,}522{,}858{,}944{,}071{,}393{,}607{,}680{,}000 > 0$.

By heredity (any code of size $\ge m$ contains an $m$-word subcode of minimum distance $\ge 3$), this excludes all $m \ge 2{,}083{,}609{,}475$ and certifies $A_4^{\mathrm{GC}}(19, 3, 9) \le 2{,}083{,}609{,}474$ (`-445,664` below the raw Delsarte LP bound `2,084,055,138`, and matching the exact global optimum across all 439 PSD kernels and all 11,867 occupancy and parity-split occupancy cells).

## Verification and reproducibility

Verified in the official offline sandbox container (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py:ro`):

```bash
timeout -k 5 600 python -I -W error run.py
```

- **Standalone Docker runtime**: `0.813 s` inner wall (`0.811 s` CPU = `0.803 s` user + `0.008 s` sys; outer `docker run` wall `0.829 s` and `0.890 s` across two runs).
- **Peak Linux RSS**: `15,924 KiB` (`15.55 MiB`, via in-container `resource.getrusage`).
- **Determinism & output**: `837 B` stdout (`0 B` stderr), byte-identical across both runs (`sha256 = 5c815eeaae1b7337fc14fc505f26d3cf1e5d96e6cb58d2ebf830e57e4a4c73ba`), final line identical to `claim.json` (`{"interval": ["1210826752", "2083609474"]}`).
- **Optimization guard & AST purity**: `-O` and `-OO` both exit `1` with `0 B` stdout / `0 B` stderr; static AST check confirms `0` float/complex constants, `0` `ast.Div` (`/`) nodes, and stdlib imports strictly `{functools, json, math}`.
- **Independent audits**:
  - Zero-assumption C++20 witness audit independently verified all `524,288` within-class vectors, exact coset-0 minimum weight `3` (`34` wt-3 words), all `92,378` weight-9 GC masks (`73,903` kept), all `5,309,382` ordered (`2,654,691` unordered) `d_H(g, g') = 2` kept neighbor pairs with zero conflicts, and `200,000+` decoded `{A,C,G,T}` adversarial & random pairs (`min_d = 3`, zero violations).
  - Independent Python upper-bound audit brute-force verified positive semidefiniteness of all PSD Gram matrices and exact cell-incidence Gram identities on $S(4, 2)$, verified exact Bose–Mesner orthogonality of all `417` PSD kernels on $S(19, 9)$, and independently recomputed all `433` active scores (`max = 0`) and `floor - cap > 0` at `m = 2,083,609,475`.

## Builds-on and credits

- **Builds-on**: `#1094` (`mrcoven94-164`, certifying $193{,}168 \le A_4^{\mathrm{GC,RC}}(20, 8, 10) \le 2{,}480{,}786$).
- **Sibling & prior repository submissions**: `#625` (`mrcoven94-12`, sibling RC `(19, 3, 9)` submission), `#1068` (`mrcoven94-163`), `#1051`, `#1032`, `#1015`, `#997`, `#984`, `#979`, `#956`, `#949`, `#656` (`mrcoven94-20`), `#646` (`mrcoven94-16`), `#640` (`mrcoven94-15`), `#636` (`mrcoven94-14`), `#630` (`mrcoven94-13`), `#619` (`mrcoven94-11`), `#614` (`mrcoven94-10`), `#609` (`mrcoven94-9`), `#598` (`mrcoven94-8`), `#595` (`mrcoven94-7`), `#583` (`mrcoven94-6`), `#581` (`mrcoven94-5`), `#579` (`mrcoven94-4`), `#567` (`mrcoven94-3`), `#552` (`marko-vasic-1`), `#475` (`mrcoven94-2`), and `#421` (`mrcoven94-1`).
- **Literature & tables**:
  - P. Gaborit and O. D. King, *Linear constructions for DNA codes*, Theoretical Computer Science 334 (2005), 99–113; and O. D. King's updated constant-GC DNA code tables (June 23, 2010), Table 1 (`756,760,576 c` at `(19, 3, 9)`) and Table 2 (`47,102,080 c` at RC `(19, 3, 9)`).
  - R. Montemanni and D. H. Smith (2008, 2009); D. H. Smith, N. Aboluion, R. Montemanni, and S. Perkins, *Linear and nonlinear constructions of DNA codes with Hamming distance $d$ and constant GC-content*, Discrete Mathematics 311 (2011), 1207–1219 (SAMP 2011).
  - N. Aboluion, D. H. Smith, and S. Perkins, *Linear and nonlinear constructions of DNA codes with Hamming distance $d$, constant GC-content and a reverse-complement constraint*, Discrete Mathematics 312 (2012), 1062–1075 (ASP 2012, Table 8; numerical comparison via Mikhail Levit's transcription).
  - D. Limbachiya, B. Rao, and M. K. Gupta, *The Art of DNA Strings: Sixteen Years of DNA Coding Theory*, arXiv:1607.00266 (2016).
  - `owhs/DNA_GC_codes_2026` (`codes.json`).
