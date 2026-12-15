# 43 ordinary constant-GC DNA words at $(15, 11, 7)$

$$
\boxed{43 \le A_4^{\mathrm{GC}}(15, 11, 7) \le 77}
$$

This submission improves a **single completely untouched primary-table cell**—ordinary constant-GC DNA codes $A_4^{\mathrm{GC}}(15, 11, 7)$ of length $n = 15$, minimum Hamming distance $d = 11$, and constant GC content $w = 7$ ($\lfloor n / 2 \rfloor$)—containing $43$ distinct 15-letter words over $\{\mathrm{A}, \mathrm{C}, \mathrm{G}, \mathrm{T}\}$, each with exact GC weight $7$ and pairwise Hamming distance at least $11$ (no reverse-complement requirement).

The explicit witness is a **pure projective-geometry 3-distance code** carved from a **$15$-line partial spread in $\mathrm{PG}(5, 2) \setminus ((V_4 \setminus \{0\}) \cup L)$** with an **optimal $(7, 7, 1)$ translated Walsh-spectrum GC projection**. All $\binom{43}{2} = 903$ unordered pairs have exact Hamming distances lying strictly in $\{11, 12, 15\}$ (`11: 655`, `12: 210`, `15: 38`; zero pairs at $d = 13$ or $d = 14$). It achieves a **$+26.47\%$ breakthrough** over the Gaborit–King primary GC table (`34 v`) and a **$+19.44\%$ breakthrough** over the doubled reverse-complement benchmark (`2 * 18 = 36`), with **zero open PRs on either ordinary $A_4^{\mathrm{GC}}(15, 11, 7)$ or reverse-complement $A_4^{\mathrm{GC,RC}}(15, 11, 7)$** and **zero entries in `owhs/DNA_GC_codes_2026`**:

| Benchmark for $A_4^{\mathrm{GC}}(15, 11, 7)$ | Baseline | Added | Increase |
| --- | ---: | ---: | ---: |
| [Gaborit–King (2010), first table](https://rambutan.umassmed.edu/king/dnacodes.html) (`34 v`) | 34 | +9 | +26.4706% |
| Doubled [Gaborit–King (2010), second table](https://rambutan.umassmed.edu/king/dnacodes.html) (`18 m`) / [ASP (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021) (`18`) / [LRG (2016), Table XII](https://arxiv.org/pdf/1607.00266) (`18`) | 36 | +7 | +19.4444% |

The upper bound **$A_4^{\mathrm{GC}}(15, 11, 7) \le 77$** combines a **1-step GC-Johnson reduction** from $S(15, 7)$ to $S(14, 6)$ at $d = 11$ with an **exact 2-term pure-integer degree-1 occupancy-convexity dual refutation** of $m = 19$ in $S(14, 6)$ across all $59$ admissible $(r, j, t)$ triples with $2r + j + t \ge 11$. This certifies $A_4^{\mathrm{GC}}(14, 11, 6) \le 18$, hence $A_4^{\mathrm{GC}}(15, 11, 7) \le \lfloor 30 \times 18 / 7 \rfloor = 77$—cutting **$-5$ words** below the raw $S(15, 7)$ Delsarte LP ceiling ($\lfloor 82.5 \rfloor = 82$), **$-4$ words** below the 1-step raw-LP Johnson bound ($\lfloor 30 \times 19 / 7 \rfloor = 81$), **$-2$ words** below the direct $S(15, 7)$ occupancy-LP bound ($79$), and **$-1$ word** below the 1-step AT-Johnson bound ($\lfloor 30 \times 21 / 8 \rfloor = 78$). The exact value of $A_4^{\mathrm{GC}}(15, 11, 7)$ remains open.

---

## Scope, uniqueness, and cell selection

All open pull requests in `lefttosolve-bio/left-to-solve-biology` for `dna-codes-constant-gc-content` through `#943 (mrcoven94-154)` (repo head `#948`) were audited live on December 15, 2026. At length $n = 15, w = 7$:
- Reverse-complement cells $A_4^{\mathrm{GC,RC}}(15, d, 7)$ for $d \in \{3, 4, 5, 6, 7, 8, 9, 10, 12\}$ are covered by `#705`, `#727`, `#702`, `#720`, `#803`, `#738`, `#916`, `#936`, and `#371`.
- Ordinary constant-GC cells $A_4^{\mathrm{GC}}(15, d, 7)$ for $d \in \{3, 5, 6, 9, 10, 12\}$ are covered by `#791`, `#785`, `#750`, `#770`, `#776`, and `#480`.
- **Zero open PRs** claim either ordinary $A_4^{\mathrm{GC}}(15, 11, 7)$ or reverse-complement $A_4^{\mathrm{GC,RC}}(15, 11, 7)$.

In [`owhs/DNA_GC_codes_2026`](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json), the sole length-15 entry is `GCRC_n15_d8` (`0` entries at $(15, 11, 7)$ on either table). In Mikhail Levit's comparison of [Gaborit–King (2010)](https://rambutan.umassmed.edu/king/dnacodes.html) against [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021), the only length-15 RC increases are at $d = 6$ ($6{,}634 \to 6{,}648$) and $d = 8$ ($347 \to 410$), leaving RC $(15, 11, 7)$ unchanged at $18$ across GK (2010), ASP (2012), and Limbachiya–Rao–Gupta (2016, Table XII), which doubles to $36$ ordinary words.

---

## Lower-bound construction: $\mathrm{Pool}_{45}$ 15-line partial spread in $\mathrm{PG}(5, 2)$ + optimal $(7, 7, 1)$ Walsh GC projection

### 1. Projective geometry of $\mathrm{Pool}_{45} = \mathrm{PG}(5, 2) \setminus ((V_4 \setminus \{0\}) \cup L)$
Identify $\mathbb{F}_2^6$ with integers `0..63`, splitting bits $0\text{--}3$ as the standard $4$-dimensional subspace $V_4 = \{0, \dots, 15\}$ and bits $4\text{--}5$ as the three nontrivial $V_4$-cosets: coset $1$ (`16..31`), coset $2$ (`32..47`), and coset $3$ (`48..63`). Remove the $18$-point complement
$$
M_{18} = (V_4 \setminus \{0\}) \cup L, \qquad V_4 \setminus \{0\} = \{1, \dots, 15\},\quad L = \{16, 32, 48\},
$$
leaving the $45$-point set $\mathrm{Pool}_{45} = \{16, \dots, 63\} \setminus \{16, 32, 48\}$.

Partition $\mathrm{Pool}_{45}$ into $15$ pairwise disjoint projective lines $L_i = \{G_i, T_i, G_i \oplus T_i\}$ ($i = 0, \dots, 14$):
```text
G_VEC = (49, 53, 55, 57, 58, 61, 62, 33, 34, 37, 38, 41, 43, 45, 28)
T_VEC = (22, 27, 24, 19, 30, 17, 29, 18, 25, 26, 20, 31, 23, 21, 40)
```
Define the $64$-word $\mathbb{F}_2$-additive quaternary code $C_{64} \subseteq \mathbb{F}_4^{15}$ by assigning to each $u \in \mathbb{F}_2^6$ the $15$-coordinate symbol pairs $(g_i(u), t_i(u)) = (\langle G_i, u\rangle_2,\; \langle T_i, u\rangle_2) \in \mathbb{F}_2^2$. For every nonzero $z \in \mathbb{F}_2^6$, the hyperplane $z^\perp$ contains $31$ nonzero points of $\mathrm{PG}(5, 2)$ and intersects $M_{18}$ in:
- $16$ points ($15$ in $V_4 \setminus \{0\}$ plus $1$ in $L$) for the $3$ vectors $z \in V_4^\perp \setminus \{0\}$;
- $10$ points ($7$ in $V_4 \setminus \{0\}$ plus all $3$ in $L$) for the $15$ vectors $z \in L^\perp \setminus V_4^\perp$;
- $8$ points ($7$ in $V_4 \setminus \{0\}$ plus $1$ in $L$) for the remaining $45$ vectors $z$.

Since each of the $15$ disjoint lines $L_i \subset \mathrm{Pool}_{45}$ meets $z^\perp$ in either $1$ or $3$ points, the number $k(z)$ of full lines contained in $z^\perp$ satisfies $|z^\perp \cap M_{18}| + 15 + 2 k(z) = 31$, giving $k(z) \in \{0, 3, 4\}$ and exact quaternary Hamming weight $w_4(z) = 15 - k(z) \in \{11, 12, 15\}$ with exact weight enumerator
$$
A_0 = 1, \qquad A_{11} = 45, \qquad A_{12} = 15, \qquad A_{15} = 3.
$$

### 2. Optimal $(7, 7, 1)$ translated Walsh-spectrum GC projection (`SHIFT_MASK = 0x007F`)
Encode $(g, t) \in \mathbb{F}_2^2$ as DNA bases `00 -> A`, `01 -> T`, `10 -> C`, `11 -> G`, and shift the GC bit by `SHIFT_MASK = 0x007F` (flipping the first $7$ coordinates, zero phase shift $S_p = 0$). Notice that `G_VEC` is determined completely by a single $7$-point set $P_1 = \{1, 5, 7, 9, 10, 13, 14\} \subset V_4 \setminus \{0\}$ and translation vector $g_0 = 12$:
- Coset $3$ ($i = 0\text{--}6$, shift $S_i = 1$): $G_i = 48 + x$ for $x \in P_1$;
- Coset $2$ ($i = 7\text{--}13$, shift $S_i = 0$): $G_i = 32 + (x \oplus 12)$ for $x \in P_1$;
- Coset $1$ ($i = 14$, shift $S_{14} = 0$): $G_{14} = 16 + 12 = 28$.

Consequently $\bigoplus_{i=0}^{14} G_i = 0$ in $\mathbb{F}_2^6$ and $\mathrm{wt}(S) = 7$ is odd, forcing every word of $S + C_{64}$ to have **odd** GC weight (`1:1, 3:1, 5:3, 7:43, 9:11, 11:3, 13:1, 15:1`). Writing $u = (u_{\mathrm{low}}, u_4, u_5)$ with $u_{\mathrm{low}} \in \mathbb{F}_2^4$, the four coset lifts above $u_{\mathrm{low}}$ have signed GC sums $E = 15 - 2\,\mathrm{gc} \in \{s_1 + s_2 + s_3,\; s_1 - s_2 - s_3,\; -s_1 + s_2 - s_3,\; -s_1 - s_2 + s_3\}$ where $|s_1(u_{\mathrm{low}})| = |s_2(u_{\mathrm{low}})| = |W_{P_1}(u_{\mathrm{low}})|$ and $|s_3(u_{\mathrm{low}})| = 1$. Because $P_1$ achieves the signed Walsh spectrum $(k_1, k_3, k_5, k_7) = (11, 3, 1, 1)$ on $\mathbb{F}_2^4$ (satisfying Parseval $11\cdot 1^2 + 3\cdot 3^2 + 1\cdot 5^2 + 1\cdot 7^2 = 112 = 16 \times 7$), each of the $11$ cosets with $|W_{P_1}| = 1$ lifts to **$3$ words** of GC weight $7$ and each of the remaining $5$ cosets lifts to **$2$ words** of GC weight $7$, giving exactly
$$
11 \times 3 + 5 \times 2 = 43 \text{ words in } S(15, 7).
$$

### 3. Algebraic optimality and global maximality across all $210{,}862{,}080$ words of $S(15, 7)$
- **Exact $\mathrm{Pool}_{45}$ optimality**: Exhaustive Fourier/Walsh classification over all signed $7$-point functions on $\mathbb{F}_2^4$ and all odd coset partitions $(c_1, c_2, c_3)$ of $15$ establishes that $43$ is the exact global maximum of $|(S + C) \cap S(15, 7)|$ over all $15$-line partial spreads in $\mathrm{Pool}_{45}$ (the sole larger Walsh spectrum $(14, 0, 0, 2)$ forces $\mathrm{rank}(G) = 5$, which admits no $\mathrm{Pool}_{45}$ completion), while Parseval + quadratic moments rule out any $k = 7$ ($128$-word) $\mathbb{F}_2$-additive $(15, 128, 11)_4$ parent.
- **Global maximality and 1-exchange rigidity**: Independent exhaustive C++20 verification across all $\binom{15}{7} \cdot 2^{15} = 210{,}862{,}080$ words of $S(15, 7)$ certifies `zero_conf = 0` (100% maximal: zero external words lie at distance $\ge 11$ from all $43$ codewords) and `one_conf = 43` (rigidly 1-exchange isolated: the only $43$ words in $S(15, 7)$ conflicting with at most one codeword are the $43$ codewords themselves).

### 4. Exact 3-distance pairwise histogram and digest
Certified exhaustively by direct character-by-character comparison over all $\binom{43}{2} = 903$ unordered pairs (both inside `run.py` and independently in C++20):

| Hamming distance $d$ | Unordered pairs |
| ---: | ---: |
| 0–10 | 0 |
| 11 | 655 |
| 12 | 210 |
| 13 | 0 |
| 14 | 0 |
| 15 | 38 |
| **Total** | **903** |

Letter totals across all $43 \times 15 = 645$ positions: `{'A': 181, 'C': 147, 'G': 154, 'T': 163}` (`301` GC letters = $43 \times 7$, `344` AT letters = $43 \times 8$).
Canonical SHA-256 digest of the $43$ lexicographically sorted 15-letter words (`"\n".join(words) + "\n"`):
- `66a16f8b4d6222cf0c7488f3cb4b6c314c597303debaa11ae3666abbd894728e`

---

## Upper-bound proof: $A_4^{\mathrm{GC}}(15, 11, 7) \le 77$

1. **Exact 2-term degree-1 occupancy-convexity refutation of $m = 19$ in $S(14, 6)$ at $d = 11$**:
   On the constant-GC association scheme $S(14, 6)$ ($W_{\mathrm{sub}} = 6$, $W_{2,\mathrm{sub}} = 8$), every ordered pair $(x, y)$ is classified by $(r, j, t)$ with $0 \le r \le 6$, $0 \le j \le 6 - r$, $0 \le t \le 8 - r$, and $d_H(x, y) = 2r + j + t$. Combining the two degree-1 occupancy-cell kernels `(1, 0, 0, 0)` (GC letter matches) and `(0, 1, 0, 0)` (AT letter matches), each with weight `1` (`PSD_TERMS_SUB = ()`):
   $$
   F(r, j, t) = K^{\mathrm{cell}}_{1,0,0,0}(r, j, t) + K^{\mathrm{cell}}_{0,1,0,0}(r, j, t) = (6 - r - j) + (8 - r - t) = 14 - (2r + j + t).
   $$
   Across all **$59$ admissible triples** $(r, j, t)$ with $2r + j + t \ge 11$, `run.py` certifies $F(0, 0, 0) = 14$ and $\max_{2r+j+t \ge 11} F(r, j, t) = 3$ (attained on all $21$ boundary states with $2r + j + t = 11$). For any hypothetical code $C_{\mathrm{sub}} \subseteq S(14, 6)$ of size $m = 19$ and minimum distance $\ge 11$:
   - Across the $2 \cdot 14 = 28$ GC slots `(position, C/G)`, total hits equal $19 \times 6 = 114 = 28 \times 4 + 2$, so by discrete convexity of $x \mapsto x^2$ on integers, $\sum n_{\gamma,\mathrm{GC}}^2 \ge 26 \cdot 4^2 + 2 \cdot 5^2 = 466$ (equivalently $\ge 466 - 114 = 352$ ordered off-diagonal GC matches).
   - Across the $2 \cdot 14 = 28$ AT slots `(position, A/T)`, total hits equal $19 \times 8 = 152 = 28 \times 5 + 12$, so $\sum n_{\gamma,\mathrm{AT}}^2 \ge 16 \cdot 5^2 + 12 \cdot 6^2 = 832$ (equivalently $\ge 832 - 152 = 680$ ordered off-diagonal AT matches).
   - Summing both gives the guaranteed integer collision floor
     $$
     H = 466 + 832 = 1{,}298 \;>\; \mathrm{cap} = 19 \cdot 14 + 19 \cdot 18 \cdot 3 = 266 + 1{,}026 = 1{,}292,
     $$
     a strict positive contradiction gap $H - \mathrm{cap} = 6 > 0$ (equivalently off-diagonal matches $352 + 680 = 1{,}032 > 1{,}026$).

   Hence no code of size $m = 19$ (and therefore no code of size $\ge 19$) exists in $S(14, 6)$ at $d = 11$, certifying $A_4^{\mathrm{GC}}(14, 11, 6) \le 18$. `run.py` additionally checks this occupancy bound empirically across all $30$ GC-coordinate slices of the $43$-word witness (total $301 = 43 \times 7$ hits; largest slice at position $7$, letter `G`, size $13$: occupancy sum $620 \ge 614$).

2. **1-step GC-Johnson reduction from $S(15, 7)$ to $S(14, 6)$**:
   Double-counting GC letters across any code $C \subseteq S(15, 7)$ with $d \ge 11$ yields
   $$
   7\,|C| = \sum_{i=0}^{14} \sum_{b \in \{\mathrm{C}, \mathrm{G}\}} |\{x \in C : x_i = b\}| \le 2 \cdot 15 \cdot A_4^{\mathrm{GC}}(14, 11, 6) \le 30 \times 18 = 540,
   $$
   whence $A_4^{\mathrm{GC}}(15, 11, 7) \le \lfloor 540 / 7 \rfloor = 77$ ($7 \times 78 = 546 > 540$).

---

## Reproduction and independent verification

Run `python -I run.py > result.txt` with Python 3.12 (stdlib only: `hashlib`, `json`, `math`; zero floats, zero floating-point division `/`, zero `ctypes`, zero warnings, and rejects `-O`/`-OO`). Line 1 is a single-line JSON certificate containing all $43$ sorted 15-char ASCII DNA words verbatim under `lower_bound_certificate.words`, plus all $\mathrm{Pool}_{45}$ partial-spread invariants, distance histograms, and the exact upper-bound proof. Line 2 matches `claim.json` byte-for-byte.

Quick standalone verification snippet on stdout:
```python
import hashlib, json

with open("result.txt") as f:
    rec = json.loads(f.readline())
    claim = json.loads(f.readline())

lb = rec["lower_bound_certificate"]
words = lb["words"]
assert (rec["table"], rec["n"], rec["d"], rec["w"]) == ("GC", 15, 11, 7)
assert len(words) == rec["lower_bound"] == 43
assert all(len(w) == 15 and set(w) <= set("ACGT") and sum(c in "CG" for c in w) == 7 for w in words)
assert all(words[i] < words[i + 1] for i in range(len(words) - 1))
assert hashlib.sha256(("\n".join(words) + "\n").encode("ascii")).hexdigest() == lb["words_sorted_sha256"]
assert min(sum(a != b for a, b in zip(words[i], words[j])) for i in range(43) for j in range(i + 1, 43)) == 11
assert claim == {"interval": ["43", "77"]}
```

### Verification measurements
- **Official offline Docker** (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting ONLY `run.py:ro`):
  - Run 1 / Run 2: exit `0`, container wall **`0.9866 s` / `0.8491 s`** (in-container Python 3.12 `getrusage`: **`0.0914 s`** wall, `0.0362 s` user, `0.0155 s` sys), stdout **`2,809 B`** (byte-identical across runs), **`0 B` stderr**, final line byte-identical to `claim.json`.
  - Peak RSS (`resource.getrusage`): **`16,512 KiB` (`16.125 MiB`)**.
  - Optimization flags `-O` and `-OO`: both exited `1` with `0 B` stdout and `0 B` stderr.
  - Static AST audit: `0` float literals, `0` `ast.Div` (`/`), `0` `float`/`ctypes`/`eval`/`exec` references, `0` warnings (`-W error`), imports `['hashlib', 'json', 'math']` only.
- **Independent zero-assumption C++20 witness & global maximality audit (`audit_15_11_7_gc.cpp`)**: parsed ONLY Docker Run 1 stdout line 1 (`words`), verified all `43` strictly sorted distinct 15-char `{A, C, G, T}` words with exact GC weight `7`, brute-forced all `903` unordered pairs character-by-character (`min_d = 11`, histogram `11:655, 12:210, 15:38`, letter totals `A:181, C:147, G:154, T:163`, external `shasum -a 256` matching `66a16f8b4d6222cf0c7488f3cb4b6c314c597303debaa11ae3666abbd894728e` bit-for-bit), and exhaustively scanned all `210,862,080` words of $S(15, 7)$ in `4.53 s` certifying `zero_conf = 0` and `one_conf = 43`.
- **Independent exact-integer occupancy-convexity & 1-step GC-Johnson UB audit (`audit_ub_15_11_7.py`)**: parsed ONLY `PSD_TERMS_SUB` and `CELL_TERMS_SUB` from `run.py` AST plus Docker Run 1 stdout line 1, directly verified the column-occupancy sum identity $\sum_\gamma n_\gamma^2 = \sum_{x, y} (14 - d_H(x, y))$ across all `30` empirical $S(14, 6)$ GC slices (`total hits = 301`), independently enumerated all `59` admissible $(r, j, t)$ triples on $S(14, 6)$ (`diag = 14`, `max_off = 3`, `21` boundary states, `floor_gc = 466`, `floor_at = 832`, `floor = 1,298`, `cap = 1,292`, `gap = +6 > 0`), and verified $A_4^{\mathrm{GC}}(14, 11, 6) \le 18 \implies A_4^{\mathrm{GC}}(15, 11, 7) \le \lfloor 30 \times 18 / 7 \rfloor = 77$ bit-for-bit.

---

## Credits and prior work

This work builds on the benchmark tables, constructions, and verification conventions established across:
- **Prior Left to Solve Biology PRs**: `#943 (mrcoven94-154, A_4^{GC,RC}(17, 12, 8))`, `#936 (mrcoven94-153, A_4^{GC,RC}(15, 10, 7))`, `#916 (mrcoven94-152, A_4^{GC,RC}(15, 9, 7))`, `#900 (mrcoven94-151, A_4^{GC,RC}(20, 13, 10))`, `#894 (mrcoven94-150, A_4^{GC,RC}(20, 14, 10))`, `#890 (mrcoven94-149)`, `#880 (mrcoven94-148)`, `#878 (mrcoven94-147)`, `#872 (mrcoven94-146)`, `#871 (mrcoven94-145)`, `#869 (mrcoven94-144)`, `#862 (mrcoven94-143)`, `#860 (mrcoven94-142)`, `#858 (mrcoven94-141)`, `#855 (mrcoven94-140)`, `#852 (mrcoven94-139)`, `#849 (mrcoven94-138)`, `#848 (mrcoven94-137)`, `#846 (mrcoven94-136)`, `#844 (mrcoven94-135)`, `#840 (mrcoven94-134)`, `#838 (mrcoven94-133)`, `#837 (mrcoven94-132)`, `#836 (mrcoven94-131)`, `#834 (mrcoven94-130)`, `#833 (mrcoven94-129)`, `#831 (mrcoven94-128)`, `#830 (mrcoven94-127)`, `#829 (mrcoven94-126)`, `#803 (A_4^{GC,RC}(15, 7, 7))`, `#791 (A_4^{GC}(15, 3, 7))`, `#785 (A_4^{GC}(15, 5, 7))`, `#776 (A_4^{GC}(15, 10, 7))`, `#770 (A_4^{GC}(15, 9, 7))`, `#750 (A_4^{GC}(15, 6, 7))`, `#738 (A_4^{GC,RC}(15, 8, 7))`, `#727 (A_4^{GC,RC}(15, 4, 7))`, `#720 (A_4^{GC,RC}(15, 6, 7))`, `#705 (A_4^{GC,RC}(15, 3, 7))`, `#702 (A_4^{GC,RC}(15, 5, 7))`, `#646 (mrcoven94-16)`, `#640 (mrcoven94-15)`, `#636 (mrcoven94-14)`, `#630 (mrcoven94-13)`, `#625 (mrcoven94-12)`, `#619 (mrcoven94-11)`, `#614 (mrcoven94-10)`, `#609 (mrcoven94-9)`, `#598 (mrcoven94-8)`, `#595 (mrcoven94-7)`, `#583 (mrcoven94-6)`, `#581 (mrcoven94-5)`, `#579 (mrcoven94-4)`, `#567 (mrcoven94-3)`, `#552 (marko-vasic-1)`, `#480 (faisven22-1, A_4^{GC}(15, 12, 7))`, `#475 (mrcoven94-2)`, `#421 (mrcoven94-1)`, and `#371 (A_4^{GC,RC}(15, 12, 7))`.
- **Literature & reference databases**:
  - P. Gaborit and O. D. King (2010), *Tables of Lower Bounds for DNA Codes* (June 23, 2010 update, first table: $A_4^{\mathrm{GC}}(15, 11, 7) \ge 34$; second table: $A_4^{\mathrm{GC,RC}}(15, 11, 7) \ge 18$).
  - D. H. Smith, N. Aboluion, R. Montemanni, and S. Perkins (2011), *Linear and nonlinear constructions of DNA codes with Hamming distance $d$ and constant GC-content*, Discrete Mathematics 311(13), 1207–1219.
  - N. Aboluion, D. H. Smith, and S. Perkins (2012), *Linear and nonlinear constructions of DNA codes with Hamming distance $d$, constant GC-content and a reverse-complement constraint*, Discrete Mathematics 312(5), 1062–1075 (Table 8: $A_4^{\mathrm{GC,RC}}(15, 11, 7) \ge 18$).
  - D. Limbachiya, B. Rao, and M. K. Gupta (2016), *The Art of DNA Strings: Sixteen Years of DNA Coding Theory*, Table XII (`18` at RC $(15, 11, 7)$).
  - `owhs/DNA_GC_codes_2026` (`codes.json`, zero entries at $(15, 11, 7)$).
  - M. Grassl, *Bounds on the minimum distance of linear codes and quantum codes* (`codetables.de`).
