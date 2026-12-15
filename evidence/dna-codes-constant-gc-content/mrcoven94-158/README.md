# 79 reverse-complement constant-GC DNA pairs at $(13, 8, 6)$

$$
\boxed{79 \le A_4^{\mathrm{GC,RC}}(13, 8, 6) \le 383}
$$

This submission improves a **single completely untouched reverse-complement table cell**—constant-GC reverse-complement DNA codes $A_4^{\mathrm{GC,RC}}(13, 8, 6)$ of length $n = 13$, minimum Hamming distance $d = 8$, and constant GC content $w = 6$ ($\lfloor n / 2 \rfloor$)—under the standard reverse-complement (RC) closure convention where a code of size $K$ consists of $K$ canonical representatives $C$ whose full closure $C \cup \mathrm{rc}(C)$ contains $2K$ distinct DNA words satisfying $d_H(x, y) \ge 8$ for all distinct $x, y \in C \cup \mathrm{rc}(C)$ (including $d_H(x, \mathrm{rc}(x)) \ge 8$ for every $x \in C$).

The explicit lower-bound witness contains **$79$ sorted canonical 13-letter DNA representatives** ($158$ distinct words in $C \cup \mathrm{rc}(C)$) over $\{\mathrm{A}, \mathrm{C}, \mathrm{G}, \mathrm{T}\}$, each with exact GC weight $6$, zero self-RC fixed points, minimum self-RC distance $9$ across all $79$ pairs (`9: 55`, `13: 24`), exact center-position balance `{'A': 52, 'C': 27, 'G': 27, 'T': 52}`, and minimum pairwise Hamming distance $8$ across all $\binom{158}{2} = 12{,}403$ unordered pairs in $C \cup \mathrm{rc}(C)$. It is **100% ambient-maximal** across all $7{,}028{,}736$ RC pairs ($14{,}057{,}472$ words) in $S(13, 6)$, achieving a **$+17.91\%$ breakthrough** (`+12` RC pairs) over the October 2026 `owhs/DNA_GC_codes_2026` record (`67`) and a **$+27.42\%$ breakthrough** (`+17` RC pairs) over Gaborit–King (2010), Aboluion–Smith–Perkins (2012), and Limbachiya–Rao–Gupta (2016) (`62`), with **zero open PRs on reverse-complement $A_4^{\mathrm{GC,RC}}(13, 8, 6)$**:

| Benchmark for $A_4^{\mathrm{GC,RC}}(13, 8, 6)$ | Baseline | Added | Increase |
| --- | ---: | ---: | ---: |
| [Gaborit–King (2010), second table](https://rambutan.umassmed.edu/king/dnacodes.html) (`62 v`) | 62 | +17 | +27.4194% |
| [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021) | 62 | +17 | +27.4194% |
| [Limbachiya–Rao–Gupta (2016), Table XII](https://arxiv.org/pdf/1607.00266) | 62 | +17 | +27.4194% |
| [`owhs/DNA_GC_codes_2026` (`GCRC_n13_d8`, Oct 2026)](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json) | 67 | +12 | +17.9104% |

The upper bound **$A_4^{\mathrm{GC,RC}}(13, 8, 6) \le 383$** is certified by a **pure-integer, completely elementary occupancy-convexity + three-step constant-GC Johnson recursion + disjoint-union RC halving proof**, cutting **$-39$ RC pairs** (`-78` ordinary words) strictly below the raw $S(13, 6)$ Delsarte LP ceiling ($\lfloor 845.983 / 2 \rfloor = 422$) and matching sibling `#455`'s ordinary ceiling $\lfloor 767 / 2 \rfloor = 383$. The exact value of $A_4^{\mathrm{GC,RC}}(13, 8, 6)$ remains open.

---

## Scope, uniqueness, and cell selection

All $165$ open pull requests in `lefttosolve-bio/left-to-solve-biology` for `dna-codes-constant-gc-content` through `#956` (plus our staged Round 23 submission on $A_4^{\mathrm{GC,RC}}(12, 9, 6)$) were audited live via GraphQL across every PR's `README.md`. While sibling PR `#455 (brightburrow-1)` covers ordinary constant-GC $A_4^{\mathrm{GC}}(13, 8, 6)$ (`[183, 767]`, without reverse-complement), **zero open PRs** claim reverse-complement $A_4^{\mathrm{GC,RC}}(13, 8, 6)$.

---

## Lower-bound construction: Parity-locked $K = 8$ additive core + exact-clique $S(13, 6)$ LNS

### 1. Algebraic seed core: 76 RC pairs (`152` words) in a single parity-locked coset
Identify $\mathbb{F}_2^8$ with `0..255`, let $T : \mathbb{F}_2^8 \to \mathbb{F}_2^8$ swap bit pairs $(0, 1)$, $(2, 3)$, $(4, 5)$ while fixing bits $6, 7$, and set $e_{\mathrm{rc}} = 2^7 = 128 \in \mathrm{Fix}(T) \setminus \mathrm{Im}(T + I)$ so $\sigma(u) = T(u) \oplus e_{\mathrm{rc}}$ is a fixed-point-free involution on $\mathbb{F}_2^8$. Encoding $(g, t) \in \mathbb{F}_2^2$ via `00 -> A, 01 -> T, 10 -> C, 11 -> G`, the $256$-word $\mathbb{F}_2$-additive quaternary core defined by
```text
G_VEC = (21, 20, 253, 220, 56, 210, 15, 225, 52, 236, 254, 40, 42)
T_VEC = (92, 95, 222, 86, 208, 156, 207, 172, 224, 105, 237, 111, 108)
```
satisfies three exact invariants verified inside `run.py`:
1. **Mirror-pair $T$-equivariance**: $G_{12 - m} = T(G_m)$ and $T_{12 - m} = T(T_m)$ for $m \in \{0, \dots, 5\}$, with center columns $G_6 = 15 \in \mathrm{Fix}(T)$ ($\langle G_6, e_{\mathrm{rc}}\rangle_2 = 0$) and $T_6 = 207 \in \mathrm{Fix}(T)$ ($\langle T_6, e_{\mathrm{rc}}\rangle_2 = 1$).
2. **Exact center parity lock**: $G_6 = \bigoplus_{m=0}^{5}(G_m \oplus T(G_m)) = 15$, forcing **all $256$ words** of the self-RC coset `(Sg0 = 6097, Sp0 = 6656)` to carry strictly **even** GC weight with exact histogram `2: 12, 4: 16, 6: 152, 8: 48, 10: 28`—putting **$152 / 256 = 59.375\%$** (`76` canonical RC pairs) on $w = 6$ in a single coset (already $+13.43\%$ over `owhs = 67` and $+22.58\%$ over GK/ASP/LRG `62`, with zero ambient survivors in $S(13, 6)$).
3. **Minimum distance $d_{\min}(C_0) = 8$**: Exact quaternary weight enumerator $A_0 = 1, A_8 = 67, A_9 = 38, A_{10} = 84, A_{11} = 20, A_{12} = 40, A_{13} = 6$.

### 2. Full-universe exact-clique LNS climb ($76 \to 79$ RC pairs) and 100% ambient maximality
Starting from the $76$-pair parity-locked core, exact-clique large-neighborhood search over the full $S(13, 6)$ universe climbed monotonically $76 \to 77 \to 78 \to 79$ RC pairs (`158` distinct words, retaining $36$ canonical pairs from the algebraic core). An independent zero-assumption C++20 scan across all $\binom{13}{6} 2^{13} = 14{,}057{,}472$ words ($7{,}028{,}736$ distinct RC pairs, zero self-RC fixed points at odd $n = 13$) confirmed **zero** surviving compatible RC pairs remain anywhere in $S(13, 6)$ (`100%` ambient-maximal).

### 3. Exact pairwise and self-RC distance histograms
Certified exhaustively by **direct character-by-character comparison** across all $\binom{158}{2} = 12{,}403$ unordered pairs in $C \cup \mathrm{rc}(C)$, all $79$ self-RC pairs $(w, \mathrm{rc}(w))$, and all $\binom{79}{2} = 3{,}081$ rep–rep and rep–$\mathrm{rc}(\text{other})$ pairs (both inside `run.py` and independently in C++20):

| Hamming distance $d$ | Self-RC pairs $(w, \mathrm{rc}(w))$ | Rep–rep pairs $\binom{79}{2}$ | Rep–$\mathrm{rc}(\text{other})$ pairs | All pairs in $C \cup \mathrm{rc}(C)$ |
| ---: | ---: | ---: | ---: | ---: |
| 0–7 | 0 | 0 | 0 | 0 |
| 8 | 0 | 902 | 755 | 3,314 |
| 9 | 55 | 558 | 451 | 2,073 |
| 10 | 0 | 891 | 906 | 3,594 |
| 11 | 0 | 288 | 341 | 1,258 |
| 12 | 0 | 386 | 537 | 1,846 |
| 13 | 24 | 56 | 91 | 318 |
| **Total** | **79** | **3,081** | **3,081** | **12,403** |

Canonical SHA-256 digests (`"\n".join(sorted_words) + "\n"`, independently matched by `shasum -a 256`):
- $79$ sorted canonical representatives: `4a0959e62b0cc151cd75dbe1e5eb30a306557632ff9cae765aec103eb12ad4f6`
- $158$ sorted words of $C \cup \mathrm{rc}(C)$: `5d5d178b64a9a55aba41171bbc1ff87e3d0b5161d0a0ca9d83ed4e44f1aeb300`

---

## Upper-bound proof: $A_4^{\mathrm{GC,RC}}(13, 8, 6) \le 383$

1. **Base exact-letter occupancy discrete convexity on $S(10, 4)$ at $d = 8$ ($A_4^{\mathrm{GC}}(10, 8, 4) \le 12$)**:
   Suppose $B \subseteq S(10, 4)$ has size $m = 13$ and $d_{\min} \ge 8$. Every ordered distinct pair $(x, y)$ in $B$ has $2r + j + t \ge 8$ (verified across all $26$ admissible $(r, j, t)$ states out of $85$ total states of $S(10, 4)$) and agrees in at most $U = 10 - 8 = 2$ coordinates, while diagonal pairs agree in $S_0 = 10$ coordinates. Hence
   $$
   \sum_{x, y \in B} \bigl(10 - d_H(x, y)\bigr) \le 13 \cdot 10 + 13 \cdot 12 \cdot 2 = 442.
   $$
   Conversely, across all $10$ coordinates, the $13 \cdot 4 = 52 = 20 \cdot 2 + 12$ GC symbols fall into $20$ coordinate-letter buckets (`C`, `G`), forcing $\sum_{i=0}^{9}(c_{i,\mathrm{C}}^2 + c_{i,\mathrm{G}}^2) \ge 8 \cdot 2^2 + 12 \cdot 3^2 = 140$, and the $13 \cdot 6 = 78 = 20 \cdot 3 + 18$ AT symbols fall into $20$ coordinate-letter buckets (`A`, `T`), forcing $\sum_{i=0}^{9}(c_{i,\mathrm{A}}^2 + c_{i,\mathrm{T}}^2) \ge 2 \cdot 3^2 + 18 \cdot 4^2 = 306$. Adding both gives
   $$
   \sum_{x, y \in B} \bigl(10 - d_H(x, y)\bigr) \ge 140 + 306 = 446 > 442,
   $$
   a strict contradiction of gap $+4$. Hence $A_4^{\mathrm{GC}}(10, 8, 4) \le 12$.

2. **Three-step exact integer constant-GC Johnson recursion ($A_4^{\mathrm{GC}}(13, 8, 6) \le 767$)**:
   - **Step 1 ($S(10, 4) \to S(11, 4)$, AT-puncturing)**: Each word in $S(11, 4)$ has $7$ AT letters distributed across $2 \cdot 11 = 22$ coordinate-AT slots, each defining an $S(10, 4)$ code of size $\le 12$: $7m \le 22 \cdot 12 = 264 \implies A_4^{\mathrm{GC}}(11, 8, 4) \le \lfloor 264 / 7 \rfloor = 37$.
   - **Step 2 ($S(11, 4) \to S(12, 5)$, GC-puncturing)**: Each word in $S(12, 5)$ has $5$ GC letters across $2 \cdot 12 = 24$ coordinate-GC slots: $5m \le 24 \cdot 37 = 888 \implies A_4^{\mathrm{GC}}(12, 8, 5) \le \lfloor 888 / 5 \rfloor = 177$.
   - **Step 3 ($S(12, 5) \to S(13, 6)$, GC-puncturing)**: Each word in $S(13, 6)$ has $6$ GC letters across $2 \cdot 13 = 26$ coordinate-GC slots: $6m \le 26 \cdot 177 = 4{,}602 \implies A_4^{\mathrm{GC}}(13, 8, 6) \le \lfloor 4{,}602 / 6 \rfloor = 767$.

3. **Disjoint-union RC halving**: Any reverse-complement code $C$ of $K$ pairs at $(13, 8, 6)$ satisfies $d_H(x, \mathrm{rc}(x)) \ge 8 > 0$, so $C$ and $\mathrm{rc}(C)$ are disjoint and $C \cup \mathrm{rc}(C)$ is a valid ordinary $S(13, 6)$ code of size $2K$ at $d \ge 8$. Hence $2K \le 767 \implies K \le \lfloor 767 / 2 \rfloor = 383$, cutting $-39$ RC pairs strictly below raw $S(13, 6)$ Delsarte LP ($\lfloor 845.983 / 2 \rfloor = 422$).

---

## Reproduction and independent verification

Run `python -I run.py > result.txt` with Python 3.12 (stdlib only: `hashlib`, `json`, `math`; zero floats, zero floating-point division `/`, zero `ctypes`, zero warnings under `-W error`, and rejects `-O`/`-OO`). Line 1 is a single-line JSON certificate containing all $79$ sorted canonical 13-char ASCII DNA representatives verbatim under `lower_bound_certificate.words`, plus the verified $76$-pair parity-locked seed core, distance histograms, SHA-256 digests, and the complete upper-bound proof. Line 2 matches `claim.json` byte-for-byte:

```json
{"interval": ["79", "383"]}
```

### Independent verification snippet
```python
import hashlib, json

with open("result.txt", encoding="ascii") as f:
    lines = f.read().splitlines()
assert len(lines) == 2 and lines[1] == '{"interval": ["79", "383"]}'
rep = json.loads(lines[0])
reps = rep["lower_bound_certificate"]["words"]
assert len(reps) == 79 and reps == sorted(reps)

comp = str.maketrans("ACGT", "TGCA")
rc = lambda s: s.translate(comp)[::-1]
full = sorted(set(reps) | {rc(w) for w in reps})
assert len(full) == 158
assert all(len(w) == 13 and set(w) <= set("ACGT") and sum(c in "CG" for c in w) == 6 for w in full)
assert all(w < rc(w) and sum(a != b for a, b in zip(w, rc(w))) >= 9 for w in reps)
assert min(sum(a != b for a, b in zip(full[i], full[j])) for i in range(158) for j in range(i + 1, 158)) == 8
assert hashlib.sha256(("\n".join(reps) + "\n").encode()).hexdigest() == "4a0959e62b0cc151cd75dbe1e5eb30a306557632ff9cae765aec103eb12ad4f6"
assert hashlib.sha256(("\n".join(full) + "\n").encode()).hexdigest() == "5d5d178b64a9a55aba41171bbc1ff87e3d0b5161d0a0ca9d83ed4e44f1aeb300"

min_sq = lambda tot, b: (lambda q, e: (b - e) * q * q + e * (q + 1) * (q + 1))(*divmod(tot, b))
assert min_sq(13 * 4, 20) + min_sq(13 * 6, 20) == 446 > 442 == 13 * 10 + 13 * 12 * 2
assert ((((2 * 11 * 12) // 7) * 24 // 5) * 26 // 6) // 2 == 383
print("Verified 79 <= A_4^{GC,RC}(13, 8, 6) <= 383")
```

### Sandboxed offline Docker & independent audit metrics
Verified in the official offline one-CPU container `lts-biology-run:ba0c7bb96b07` (`--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting only `run.py:ro`, `timeout -k 5 600 python -I -W error run.py`):
- **Wall time**: `2.259 s` (Run 1) and `1.509 s` (Run 2); in-container Python runtime `0.4360 s` (`<= 10 s`).
- **Peak RSS**: `16,256 KiB` (`15.88 MiB`, `<= 120 MiB`), measured inside the container via `resource.getrusage(resource.RUSAGE_SELF)`.
- **Determinism & output size**: `3,215` bytes stdout (`< 950,000 B`), `0` bytes stderr, byte-identical across runs, final line identical to `claim.json`.
- **Assertion / optimization guard**: both `-O` and `-OO` exit `1` with `0` bytes stdout and `0` bytes stderr.
- **Independent external audits**: zero-assumption C++20 witness + `7,028,736`-pair (`14,057,472`-word) full-$S(13, 6)$ ambient maximality audit (`0` survivors), external `shasum -a 256` digest match, static Python AST audit (`0` floats, `0` `ast.Div`, only `{hashlib, json, math}`), explicit $S(10, 4)$ word-pair state construction (`85` states, `26` admissible) + ball-placement convexity & 3-step Johnson audit, programmatic README cross-check, and verbatim README snippet execution under `-I -W error`.

---

## Credits and prior work

This work builds on the benchmark tables and algebraic/combinatorial methodology of Gaborit & King (*Linear constructions for DNA codes*, Theor. Comput. Sci. 334, 2005; online table updated 2010), Montemanni & Smith (2008/2009), Smith, Aboluion, Montemanni & Perkins (Discrete Math. 311, 2011), Aboluion, Smith & Perkins (Discrete Math. 312, 2012), Limbachiya, Rao & Gupta (arXiv:1607.00266, 2016), and [`owhs/DNA_GC_codes_2026`](https://github.com/owhs/DNA_GC_codes_2026). Within `lefttosolve-bio/left-to-solve-biology`, it complements sibling ordinary constant-GC PR `#455 (brightburrow-1, A_4^{GC}(13, 8, 6) = [183, 767])` and length-$13$ PRs `#756` / `#716`, as well as our prior `dna-codes-constant-gc-content` submissions (`A_4^{GC,RC}(12, 9, 6)` staged, `#956 (mrcoven94-156)`, `#949 (mrcoven94-155)`, `#943 (mrcoven94-154)`, `#936 (mrcoven94-153)`, `#916 (mrcoven94-152)`, `#900 (mrcoven94-151)`, `#894 (mrcoven94-150)`, `#646 (mrcoven94-16)` through `#567 (mrcoven94-3)`, `#552 (marko-vasic-1)`, `#475 (mrcoven94-2)`, and `#421 (mrcoven94-1)`).
