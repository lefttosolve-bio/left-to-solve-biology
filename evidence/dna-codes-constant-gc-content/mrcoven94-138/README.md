# 2,136 ordinary constant-GC DNA words at $(20, 11, 10)$

$$
\boxed{2{,}136 \le A_4^{\mathrm{GC}}(20, 11, 10) \le 47{,}852}
$$

This submission improves a **single primary-table cell**—ordinary constant-GC
DNA codes $A_4^{\mathrm{GC}}(20, 11, 10)$ of length $n = 20$, minimum Hamming
distance $d = 11$, and constant GC content $w = 10$ (50% GC)—without a
reverse-complement exclusion constraint.

The explicit witness contains **$2{,}136$ distinct 20-letter DNA strings** over
$\{\mathrm{A}, \mathrm{C}, \mathrm{G}, \mathrm{T}\}$, each with exactly ten
$\mathrm{C}/\mathrm{G}$ letters and minimum pairwise Hamming distance $11$
across all $\binom{2{,}136}{2} = 2{,}280{,}180$ unordered pairs (attained by
$116{,}064$ pairs). It simultaneously improves every published benchmark and
the doubled open reverse-complement record:

| Benchmark for $A_4^{\mathrm{GC}}(20, 11, 10)$ | Baseline | Added | Increase |
| --- | ---: | ---: | ---: |
| [Gaborit–King (2010), first table](https://rambutan.umassmed.edu/king/dnacodes.html) (`2112 x`, incorporating [SAMP 2011](https://doi.org/10.1016/j.disc.2010.03.005)) | 2,112 | +24 | +1.1364% |
| Doubled [Aboluion–Smith–Perkins (2012), Table 8/9](https://doi.org/10.1016/j.disc.2011.11.021) & [Limbachiya–Rao–Gupta (2016), Table XIII](https://arxiv.org/pdf/1607.00266) ($2 \times 766$) | 1,532 | +604 | +39.4256% |
| Doubled open RC PR `#729 (mrcoven94-52)` ($2 \times 1{,}062$) | 2,124 | +12 | +0.5650% |

The upper bound **$A_4^{\mathrm{GC}}(20, 11, 10) \le 47{,}852$** is proved by
exact pure-integer association-scheme PSD + occupancy refutation of $m = 11{,}964$
on $S(19, 9)$ at $d = 11$ ($A_4^{\mathrm{GC}}(19, 11, 9) \le 11{,}963$), lifted
via the exact 1-step GC Johnson partition inequality
$A_4^{\mathrm{GC}}(20, 11, 10) \le 4 \cdot A_4^{\mathrm{GC}}(19, 11, 9) \le 47{,}852$.
This cuts **$-119$ words** below the raw $S(20, 10)$ Delsarte LP bound
($\lfloor 47{,}971.0349 \rfloor = 47{,}971$), **$-6$ words** below the direct
$S(20, 10)$ PSD + occupancy bound ($47{,}858$), and **$-7$ words** below
$2 \times 23{,}929 + 1 = 47{,}859$ from `#729`. The exact value of
$A_4^{\mathrm{GC}}(20, 11, 10)$ remains open.

---

## Scope, uniqueness, and cell selection

Among the six untouched ordinary constant-GC cells at length $n = 20, w = 10$
($d \in \{5, 6, 7, 10, 11, 12\}$; noting that $d = 8$ is `#829`, $d = 9$ is
`#758`, $d = 13$ is `#799`, $d = 14$ is `#766`, and $d = 15$ is `#774`), we
screened each cell against both published tables and $2 \times$ the open RC PRs:

- **$d = 5$** (GK `94,595,072`, `2 × #650 = 57,279,488`): screened shortened
  constacyclic $[21, 15, 5]_4$, `#650`'s dual, and additive parity-check search;
  no code exceeded `94,595,072`.
- **$d = 6$** (GK `23,688,192`, `2 × #792 = 23,688,192`): exact $[20, 13, 6]_4$
  ceiling already reached by `2 × #792`.
- **$d = 7$** (GK `1,478,048`, `2 × #677 = 1,478,048`): screened shortened
  constacyclic $[21, 12, 7]_4$ (attained $U = \{0, 9, 11, 20\} \to 1{,}478{,}048$),
  all 16 $\mathbb{Z}_{20}$-circulant codes (all `1,478,048`), and all $2^{21}$
  symmetric two-block $\mathbb{Z}_{10}$-circulants (zero $|E| \ge 4$ hits).
- **$d = 10$** (GK `5,882`, `2 × #701 = 12,152`): exhaustive exact 64-bit FWHT
  across all 111 $\mathrm{PSL}(2, 29)$-orbits of $J(x) = 2/x$, all 143 orbits of
  $x \mapsto -x$, all 15 $\mathbb{Z}_5$-orbits, and 600 random shortenings of
  $\mathrm{QR}(29)$ $B_1(10)$ hit exact maximum `12,152` (exact tie with
  `2 × #701`).
- **$d = 12$** (GK `520`, `2 × #740 = 764`): exhaustive $x \mapsto -x$,
  $J(x) = 2/x$, kernel-forced pair-kill, and dual-walk scans on $\mathrm{QR}(29)$
  $[20, 5, 12]_4$ hit `764` (exact tie with `2 × #740`).
- **$d = 11$** (GK `2,112`, `2 × ASP = 1,532`, `2 × #729 = 2,124`): **strict
  breakthrough of `2,136` words** via the $x \mapsto -x$-invariant shortening
  $E = \{1, 3, 4, 5\}$ of $\mathrm{QR}(29)$, simultaneously beating GK/SAMP
  (`+1.1364%`), doubled ASP (`+39.4256%`), and doubled `#729` (`+0.5650%`),
  while admitting a verbatim uncompressed JSON word list (`50,693 B << 950,000 B`)
  and full zero-assumption pairwise verification in `0.32 s`.

All 39 entries of [`owhs/DNA_GC_codes_2026`](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
have length $n \le 16$. All open pull requests in
`lefttosolve-bio/left-to-solve-biology` through `#848 (mrcoven94-137)` were
checked on December 15, 2026; zero open PRs claim ordinary
$A_4^{\mathrm{GC}}(20, 11, 10)$.

---

## Lower-bound construction: `QR(29)` shortening $E = \{1, 3, 4, 5\}$ and rank-11 GC projection

### 1. Parent $[20, 6, 11]_4$ quaternary linear code
Over $\mathrm{GF}(4) = \{0, 1, \omega, \omega^2\}$ ($\omega^2 + \omega + 1 = 0$,
encoded as $\{0, 1, 2, 3\}$), `run.py` constructs from first principles the
Hermitian self-dual extended quaternary quadratic residue code
$\mathrm{QR}(29)$ of parameters $[30, 15, 12]_4$ (indexed by
$\mathbb{F}_{29} \cup \{\infty\}$, with $\infty$ at index $29$), explicitly
verifying all $\mathrm{GF}(4)$ axioms, rank $15$, and Hermitian self-duality
$G G^\dagger = 0$.

Shortening at the $x \mapsto -x \pmod{29}$ invariant 9-set
$$
S_9 = \{0, \pm 1, \pm 3, \pm 4, \pm 5\} \pmod{29} = \{0, 1, 3, 4, 5, 24, 25, 26, 28\}
$$
and puncturing $\infty$ (index $29$) produces a $[20, 6, 11]_4$ linear code $C$
of size $4^6 = 4{,}096$ on the 20 remaining coordinates, displayed in mirrored
palindromic order
$$
K_{\mathrm{disp}} = (2, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 27)
$$
so that coordinate negation $x \mapsto -x \pmod{29}$ corresponds to literal
string reversal. `run.py` enumerates all $4{,}096$ codewords of $C$ and verifies
directly that $\min_{c \in C \setminus \{0\}} \mathrm{wt}_4(c) = 11$.

### 2. Rank-11 binary GC projection, 9-dimensional dual $U_9$, and 28 self-complementary fixed points
Packing each codeword $c \in C$ in raw paired order
$(2,6,7,8,9,10,11,12,13,14 \mid 27,23,22,21,20,19,18,17,16,15)$ into two 20-bit
masks $(p, q)$ where $c_j = 2 p_j + q_j \in \{0, 1, 2, 3\}$, we apply the
bijective coordinatewise DNA map (`ALPHABET = "ATCG"`, symbol index $2 g_j + t_j$):
$$
g = (p \mathbin{\&} U) \oplus (q \mathbin{\&} V) \oplus S, \qquad
t = (q \mathbin{\&} U) \oplus (p \mathbin{\&} \neg U) \oplus \mathtt{0x003ff},
$$
with $U = 679 \cdot 1025$, $V = 376 \cdot 1025$, and $S = \mathtt{0x00401}$.
Since $(U \mid V) = 2^{20} - 1$, every coordinate map $\mathrm{GF}(4) \to \{\mathrm{A},\mathrm{T},\mathrm{C},\mathrm{G}\}$
is a bijection preserving Hamming distances identically.

Crucially, the binary GC map $c \mapsto (p \mathbin{\&} U) \oplus (q \mathbin{\&} V)$
on $C$ has **rank $11$** (not $12$): its kernel has size $2$, containing a
nonzero weight-$12$ codeword $c_0 \in C$. Consequently:
- Its orthogonal complement $U_9 = g(C)^\perp \subseteq \mathbb{F}_2^{20}$ has
  dimension **$9$** ($|U_9| = 512$), containing $\mathbf{1}^{20}$ and purely even
  weights:
  $$
  (0:1,\; 4:5,\; 6:32,\; 8:122,\; 10:192,\; 12:122,\; 14:32,\; 16:5,\; 20:1).
  $$
- By exact binary Poisson/Krawtchouk summation,
  $$
  |C \cap S(20, 10)| = \frac{4096}{2^{20}} \sum_{u \in U_9} (-1)^{\langle u, S \rangle} K_{10}^{(20)}(|u|)
  = \frac{546{,}816}{256} = 2{,}136,
  $$
  comprising **$1{,}068$ distinct weight-10 GC masks**, each populated with
  **multiplicity $2$** ($1{,}068 \times 2 = 2{,}136$).
- **Why RC PR `#729` could not attain $1{,}068$ from $E = \{1, 3, 4, 5\}$:**
  The $2{,}136$-word set is closed under Watson–Crick reverse complementation,
  with exact self-RC distance distribution
  $(0:28,\; 12:604,\; 16:1{,}136,\; 20:368)$.
  Because **$28$ words are self-complementary fixed points**
  ($d(x, \mathrm{rc}(x)) = 0$), an RC code formed from this slice loses all $28$
  fixed points and retains only $(2{,}136 - 28)/2 = 1{,}054 < 1{,}062$
  representatives. Dropping the RC restriction in the primary table preserves all
  $28$ fixed points, yielding $2{,}136$ ordinary constant-GC words (`+12` over
  $2 \times 1{,}062 = 2{,}124$).

### 3. Exact pairwise distance histogram
Certified directly on all $2{,}136$ emitted literal 20-character ASCII DNA
strings across all $\binom{2{,}136}{2} = 2{,}280{,}180$ unordered pairs (both in
`run.py` via bit-parallel 5-bit adder planes and independently in C++20
character-by-character):

| Hamming distance $d$ | Unordered pairs |
| ---: | ---: |
| 0–10 | 0 |
| 11 | 116,064 |
| 12 | 123,996 |
| 13 | 308,064 |
| 14 | 238,648 |
| 15 | 624,176 |
| 16 | 290,016 |
| 17 | 404,256 |
| 18 | 99,240 |
| 19 | 68,224 |
| 20 | 7,496 |
| **Total** | **2,280,180** |

The canonical SHA-256 digest of the concatenated sorted 20-char ASCII DNA
strings (`"".join(words)`) is
`c0243fe622cf074db177f0f9915c8541cf6867aaacd7332bac982749525fcdb6`.

---

## Upper-bound proof: $A_4^{\mathrm{GC}}(20, 11, 10) \le 47{,}852$

### Step 1: Pure-integer PSD + occupancy refutation of $m = 11{,}964$ on $S(19, 9)$ at $d = 11$
On the constant-GC space $S(19, 9)$ ($n' = 19, w' = 9, n' - w' = 10$), any
ordered pair $(x, y)$ is classified by the triple $(r, j, t)$ where $r$ counts
positions switching from GC to AT (equally, AT to GC), $j$ counts mismatches on
the $u = 9 - r$ shared GC positions, and $t$ counts mismatches on the
$v = 10 - r$ shared AT positions, so $d(x, y) = 2r + j + t$.

For any finite code $C' \subseteq S(19, 9)$ of size $m$ and minimum distance
$d \ge 11$:
1. **Association-scheme PSD kernels**: For every $(a, b, \ell) \neq (0, 0, 0)$
   with $0 \le a \le 9$, $0 \le b \le 10$, $0 \le \ell \le \min(9 - a, 10 - b)$,
   the zonal kernel
   $$
   K^{\mathrm{PSD}}_{a,b,\ell}(r, j, t) =
   \mathbf{1}_{a \le u,\; b \le v}\;
   K_a^{(u)}(j)\, K_b^{(v)}(t)\,
   \sum_{i=0}^{\ell} (-1)^i \binom{\ell}{i} (u - a)_{\ell - i}\, (v - b)_{\ell - i}\, (r)_i^2
   $$
   is positive semidefinite over $S(19, 9)$, so
   $\sum_{x, y \in C'} K^{\mathrm{PSD}}_{a,b,\ell}(x, y) \ge 0$.
2. **Occupancy-cell Jensen convexity**: For any cell signature $(a, b, c, d)$
   counting $a$ matched GC positions (fixing exact letters), $b$ matched AT
   positions (fixing exact letters), $c$ additional shared GC positions, and $d$
   additional shared AT positions, the ordered-pair collision count
   $$
   K^{\mathrm{cell}}_{a,b,c,d}(r, j, t) =
   \mathbf{1}_{a \le u,\; b \le v}
   \binom{u - j}{a}\binom{v - t}{b}\binom{u - a}{c}\binom{v - b}{d}
   $$
   sums over all $x, y \in C'$ to $\sum_{\gamma} n_\gamma^2$, where the total
   number of cells is
   $N_{\mathrm{cell}} = \binom{19}{a}\binom{19-a}{b}\binom{19-a-b}{c}\binom{19-a-b-c}{d} 2^{a+b}$
   and total incidences are
   $I = m \binom{9}{a}\binom{10}{b}\binom{9-a}{c}\binom{10-b}{d}$.
   Writing $I = q N_{\mathrm{cell}} + e$ ($0 \le e < N_{\mathrm{cell}}$),
   discrete convexity gives the exact integer lower bound
   $$
   \sum_{x, y \in C'} K^{\mathrm{cell}}_{a,b,c,d}(x, y)
   \ge H_{a,b,c,d}(m) = (N_{\mathrm{cell}} - e) q^2 + e (q + 1)^2.
   $$

Combining **57 positive integer PSD weights** (`PSD_19`) and **3 positive
integer occupancy cell weights** (`CELLS_19`: `(0,5,0,0)`, `(1,4,0,0)`,
`(4,1,0,0)`), `run.py` evaluates $F(r, j, t)$ in pure arbitrary-precision
integer arithmetic over all **$280$ admissible triples** $(r, j, t)$ with
$2r + j + t \ge 11$ (and performs an empirical sanity check on a real 64-word
subset of $S(19, 9)$). For $m = 11{,}964$:
- Diagonal value $S_0 = F(0, 0, 0) = 589{,}094{,}956{,}683{,}029{,}898$
- Maximum admissible off-diagonal value $U = \max_{2r+j+t \ge 11} F(r, j, t) = 44{,}957{,}098{,}121{,}421$
- Guaranteed integer occupancy floor $H = 13{,}482{,}678{,}002{,}907{,}176{,}037{,}000$
- Upper cap $\mathrm{cap} = m S_0 + m(m - 1) U = 13{,}482{,}431{,}656{,}140{,}726{,}636{,}444$
- Exact positive contradiction gap:
  $$
  H - \mathrm{cap} = 246{,}346{,}766{,}449{,}400{,}556 > 0.
  $$
Hence no code of size $m = 11{,}964$ exists in $S(19, 9)$ at $d = 11$, proving
$A_4^{\mathrm{GC}}(19, 11, 9) \le 11{,}963$.

### Step 2: Exact 1-step GC Johnson lifting to $S(20, 10)$
Partition any code $C \subseteq S(20, 10)$ of minimum distance $d \ge 11$ by its
first symbol $x_0 \in \{\mathrm{A}, \mathrm{T}, \mathrm{C}, \mathrm{G}\}$ into
$C_{\mathrm{A}}, C_{\mathrm{T}}, C_{\mathrm{C}}, C_{\mathrm{G}}$:
- Deleting position $0$ from $C_{\mathrm{C}}$ or $C_{\mathrm{G}}$ yields a code
  in $S(19, 9)$ of minimum distance $\ge 11$, so
  $|C_{\mathrm{C}}|, |C_{\mathrm{G}}| \le A_4^{\mathrm{GC}}(19, 11, 9)$.
- Deleting position $0$ from $C_{\mathrm{A}}$ or $C_{\mathrm{T}}$ yields a code
  in $S(19, 10)$ of minimum distance $\ge 11$; applying the coordinatewise
  alphabet involution $\mathrm{A} \leftrightarrow \mathrm{C},\; \mathrm{T} \leftrightarrow \mathrm{G}$
  maps $S(19, 10)$ bijectively and isometrically onto $S(19, 9)$, so
  $|C_{\mathrm{A}}|, |C_{\mathrm{T}}| \le A_4^{\mathrm{GC}}(19, 11, 9)$.

Summing the four slices gives
$$
A_4^{\mathrm{GC}}(20, 11, 10) \le 4 \cdot A_4^{\mathrm{GC}}(19, 11, 9) \le 4 \cdot 11{,}963 = 47{,}852.
$$

---

## Reproduction and independent verification

Run `python -I run.py > result.txt` with Python 3.12 (stdlib only: `functools`,
`hashlib`, `json`, `math`; zero floats, zero floating-point division `/`, zero
`ctypes`, and rejects `-O`/`-OO`). Line 1 is a single-line JSON certificate
containing all $2{,}136$ sorted literal 20-char ASCII DNA strings verbatim under
`lower_bound_certificate.words`, plus full distance histograms and the exact
upper-bound proof. Line 2 matches `claim.json` byte-for-byte.

Quick standalone verification snippet on stdout:
```python
import hashlib, json

with open("result.txt") as f:
    rec = json.loads(f.readline())
    claim = json.loads(f.readline())

words = rec["lower_bound_certificate"]["words"]
assert (rec["table"], rec["n"], rec["d"], rec["w"]) == ("GC", 20, 11, 10)
assert len(words) == rec["size"] == 2136
assert all(len(w) == 20 and set(w) <= set("ACGT") and sum(c in "CG" for c in w) == 10 for w in words)
assert all(words[i] < words[i + 1] for i in range(len(words) - 1))
assert hashlib.sha256("".join(words).encode("ascii")).hexdigest() == rec["lower_bound_certificate"]["words_sha256"]
assert claim == {"interval": ["2136", "47852"]}
```

### Verification measurements
- **Official offline Docker** (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting ONLY `run.py:ro`):
  - Run 1 / Run 2: exit `0`, container wall **`1.927 s` / `1.353 s`** (in-container Python wall **`0.319 s`**, user CPU `0.225 s`, sys `0.046 s`), stdout **`50,693 B`** (byte-identical across runs), **`0 B` stderr**, final line byte-identical to `claim.json`.
  - Peak RSS (`resource.getrusage`): **`17,920 KiB` (`17.50 MiB`)**.
  - Optimization flags `-O` and `-OO`: both exited `1` with `0 B` stdout and `0 B` stderr.
  - Static AST audit: `0` float literals, `0` `ast.Div` (`/`), `0` `float` references, imports `['functools', 'hashlib', 'json', 'math']` only.
- **Independent zero-assumption C++20 audit (`audit_20_11_10.cpp`)**: parsed ONLY Docker stdout line 1, independently recomputed SHA-256 (`c0243fe622cf074db177f0f9915c8541cf6867aaacd7332bac982749525fcdb6`), verified length/alphabet/GC/distinctness, checked all `2,280,180` unordered pairs character-by-character (`min_d = 11`, `d11_pairs = 116,064`, full histogram matched bit-for-bit), verified Watson–Crick closure and the `28` self-RC fixed points, and independently recomputed the `__int128` $S(19, 9)$ PSD + occupancy dual via polynomial multiplication across all `280` admissible triples (`S0`, `U`, `H`, `cap`, `gap = 246,346,766,449,400,556 > 0`, `4 * 11,963 = 47,852` matched bit-for-bit).

---

## Credits and prior work

This work builds on the benchmark tables, constructions, and verification
conventions established across:
- **Prior Left to Solve Biology PRs**: `#848 (mrcoven94-137)`, `#846 (mrcoven94-136)`,
  `#844 (mrcoven94-135)`, `#840 (mrcoven94-134)`, `#838 (mrcoven94-133)`,
  `#837 (mrcoven94-132)`, `#836 (mrcoven94-131)`, `#834 (mrcoven94-130)`,
  `#833 (mrcoven94-129)`, `#831 (mrcoven94-128)`, `#830 (mrcoven94-127)`,
  `#829 (mrcoven94-126, A_4^GC(20, 8, 10))`, `#827 (mrcoven94-125)`,
  `#826 (mrcoven94-124)`, `#824 (mrcoven94-123)`, `#823 (mrcoven94-122)`,
  `#822 (mrcoven94-121)`, `#821 (mrcoven94-120)`, `#820 (mrcoven94-119)`,
  `#819 (mrcoven94-118)`, `#818 (mrcoven94-117)`, `#817 (mrcoven94-116)`,
  `#812 (mrcoven94-115)`, `#811 (mrcoven94-114)`, `#810 (mrcoven94-113)`,
  `#809 (mrcoven94-112)`, `#808 (mrcoven94-111)`, `#807 (mrcoven94-110)`,
  `#806 (mrcoven94-109)`, `#805 (mrcoven94-108)`, `#804 (mrcoven94-107)`,
  `#803 (mrcoven94-106)`, `#802 (mrcoven94-105)`, `#801 (mrcoven94-104)`,
  `#800 (mrcoven94-103)`, `#799 (mrcoven94-102, A_4^GC(20, 13, 10))`,
  `#797 (mrcoven94-101)`, `#796 (mrcoven94-100)`, `#793 (mrcoven94-99)`,
  `#792 (mrcoven94-98, A_4^{GC,RC}(20, 6, 10))`, `#791 (mrcoven94-97)`,
  `#790 (mrcoven94-96)`, `#789 (mrcoven94-95)`, `#788 (mrcoven94-94)`,
  `#785 (mrcoven94-93)`, `#784 (mrcoven94-92)`, `#783 (mrcoven94-91)`,
  `#782 (mrcoven94-90)`, `#780 (mrcoven94-89)`, `#779 (mrcoven94-88)`,
  `#777 (mrcoven94-87)`, `#776 (mrcoven94-86)`,
  `#774 (mrcoven94-85, A_4^GC(20, 15, 10))`, `#773 (mrcoven94-84)`,
  `#772 (mrcoven94-83)`, `#770 (mrcoven94-82)`, `#768 (mrcoven94-81)`,
  `#767 (mrcoven94-80)`, `#766 (mrcoven94-79, A_4^GC(20, 14, 10))`,
  `#765 (mrcoven94-78)`, `#764 (mrcoven94-77)`, `#763 (mrcoven94-76)`,
  `#762 (mrcoven94-75)`, `#760 (mrcoven94-74)`, `#759 (mrcoven94-73)`,
  `#758 (mrcoven94-72, A_4^GC(20, 9, 10))`, `#756 (mrcoven94-71)`,
  `#754 (mrcoven94-70)`, `#753 (mrcoven94-69)`, `#751 (mrcoven94-68)`,
  `#750 (mrcoven94-67)`, `#749 (mrcoven94-66)`, `#747 (mrcoven94-65)`,
  `#746 (mrcoven94-64)`, `#745 (mrcoven94-63)`, `#744 (mrcoven94-62)`,
  `#742 (mrcoven94-61)`, `#741 (mrcoven94-60)`, `#740 (mrcoven94-59, A_4^{GC,RC}(20, 12, 10))`,
  `#739 (mrcoven94-58)`, `#738 (mrcoven94-57)`, `#734 (mrcoven94-56)`,
  `#733 (mrcoven94-55)`, `#732 (mrcoven94-54)`, `#731 (mrcoven94-53)`,
  `#729 (mrcoven94-52, A_4^{GC,RC}(20, 11, 10))`, `#728 (mrcoven94-51)`,
  `#727 (mrcoven94-50)`, `#725 (mrcoven94-49)`, `#724 (mrcoven94-48)`,
  `#721 (mrcoven94-47)`, `#720 (mrcoven94-46)`, `#719 (mrcoven94-45)`,
  `#718 (mrcoven94-44)`, `#717 (mrcoven94-43)`, `#716 (mrcoven94-42)`,
  `#715 (mrcoven94-41)`, `#714 (mrcoven94-40)`, `#713 (mrcoven94-39)`,
  `#712 (mrcoven94-38)`, `#707 (mrcoven94-37)`, `#705 (mrcoven94-36)`,
  `#704 (mrcoven94-35)`, `#702 (mrcoven94-34)`, `#701 (mrcoven94-33, A_4^{GC,RC}(20, 10, 10))`,
  `#686 (mrcoven94-32)`, `#681 (mrcoven94-31)`, `#680 (mrcoven94-30)`,
  `#677 (mrcoven94-29, A_4^{GC,RC}(20, 7, 10))`, `#675 (mrcoven94-28)`,
  `#674 (mrcoven94-27)`, `#672 (mrcoven94-26)`, `#668 (mrcoven94-25)`,
  `#667 (mrcoven94-24)`, `#664 (mrcoven94-23)`, `#662 (mrcoven94-22)`,
  `#659 (mrcoven94-21)`, `#656 (mrcoven94-20)`, `#652 (mrcoven94-19)`,
  `#650 (mrcoven94-18, A_4^{GC,RC}(20, 5, 10))`, `#647 (mrcoven94-17)`,
  `#646 (mrcoven94-16)`, `#640 (mrcoven94-15)`, `#636 (mrcoven94-14)`,
  `#630 (mrcoven94-13)`, `#625 (mrcoven94-12)`, `#619 (mrcoven94-11)`,
  `#614 (mrcoven94-10)`, `#609 (mrcoven94-9)`, `#598 (mrcoven94-8)`,
  `#595 (mrcoven94-7)`, `#583 (mrcoven94-6)`, `#581 (mrcoven94-5)`,
  `#579 (mrcoven94-4)`, `#567 (mrcoven94-3)`, `#475 (mrcoven94-2)`,
  `#421 (mrcoven94-1)`, `#552 (marko-vasic-1)`, and `#443 (Nyovelt-1)`.
- **Literature & reference databases**:
  - P. Gaborit and O. D. King (2010), *Tables of Lower Bounds for DNA Codes*
    (June 23, 2010 update, first table: $A_4^{\mathrm{GC}}(20, 11, 10) \ge 2{,}112$;
    second table: $A_4^{\mathrm{GC,RC}}(20, 11, 10) \ge 766$).
  - D. H. Smith, N. Aboluion, R. Montemanni, and S. Perkins (2011),
    *Linear and nonlinear constructions of DNA codes with Hamming distance $d$
    and constant GC-content*, Discrete Mathematics 311(13), 1207–1219.
  - N. Aboluion, D. H. Smith, and S. Perkins (2012), *Linear and nonlinear
    constructions of DNA codes with Hamming distance $d$, constant GC-content
    and a reverse-complement constraint*, Discrete Mathematics 312(5), 1062–1075
    (Tables 8–9: $A_4^{\mathrm{GC,RC}}(20, 11, 10) \ge 766$, doubled $= 1{,}532$).
  - D. Limbachiya, B. Rao, and M. K. Gupta (2016), *The Art of DNA Strings:
    Sixteen Years of DNA Coding Theory*, Table XIII (`766` at RC $(20, 11, 10)$).
  - `owhs/DNA_GC_codes_2026` (`codes.json`, lengths $n \le 16$).
  - M. Grassl, *Bounds on the minimum distance of linear codes and quantum codes*
    (`codetables.de`, quaternary $[30, 15, 12]_4$ extended QR code and shortened
    $[20, 6, 11]_4$ subcodes).
