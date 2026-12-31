# 12,208 ordinary constant-GC DNA words at $(20, 10, 10)$

$$
\boxed{12{,}208 \le A_4^{\mathrm{GC}}(20, 10, 10) \le 268{,}955}
$$

This submission improves a **single primary-table cell**—ordinary constant-GC
DNA codes $A_4^{\mathrm{GC}}(20, 10, 10)$ of length $n = 20$, minimum Hamming
distance $d = 10$, and constant GC content $w = 10$ (50% GC)—without a
reverse-complement exclusion constraint.

The explicit witness contains **$12{,}208$ distinct 20-letter DNA strings** over
$\{\mathrm{A}, \mathrm{C}, \mathrm{G}, \mathrm{T}\}$, each with exactly ten
$\mathrm{C}/\mathrm{G}$ letters and minimum pairwise Hamming distance $10$
across all $\binom{12{,}208}{2} = 74{,}511{,}528$ unordered pairs (attained by
$1{,}852{,}596$ pairs). It more than doubles every published benchmark and
strictly beats the doubled open reverse-complement record:

| Benchmark for $A_4^{\mathrm{GC}}(20, 10, 10)$ | Baseline | Added | Increase |
| --- | ---: | ---: | ---: |
| [Gaborit–King (2010), first table](https://rambutan.umassmed.edu/king/dnacodes.html) (`5882 c`, incorporating [SAMP 2011](https://doi.org/10.1016/j.disc.2010.03.005)) | 5,882 | +6,326 | +107.5485% |
| Doubled [Aboluion–Smith–Perkins (2012), Table 8/9](https://doi.org/10.1016/j.disc.2011.11.021) & [Limbachiya–Rao–Gupta (2016), Table XIII](https://arxiv.org/pdf/1607.00266) ($2 \times 2{,}868$) | 5,736 | +6,472 | +112.8312% |
| Doubled open RC PR `#701 (mrcoven94-33)` ($2 \times 6{,}076$) | 12,152 | +56 | +0.4608% |

The upper bound **$A_4^{\mathrm{GC}}(20, 10, 10) \le 268{,}955$** is proved by
exact pure-integer association-scheme PSD ($103$ symmetrized / $181$
unsymmetrized terms) + occupancy ($2$ symmetrized / $4$ unsymmetrized cells)
dual refutation of $m = 268{,}956$ directly on $S(20, 10)$ at $d = 10$. This
cuts **$-672$ words** below the raw $S(20, 10)$ Delsarte LP bound
($\lfloor 269{,}627.3958 \rfloor = 269{,}627$), **$-27{,}053$ words** below
1-step GC Johnson lifting from $S(19, 9)$ ($4 \times 74{,}002 = 296{,}008$), and
**$-1$ word** below doubled open RC PR `#701` ($2 \times 134{,}478 = 268{,}956$;
halving also implies $A_4^{\mathrm{GC,RC}}(20, 10, 10) \le 134{,}477$). The exact
value of $A_4^{\mathrm{GC}}(20, 10, 10)$ remains open.

---

## Scope, uniqueness, and cell selection

Among the five remaining untouched ordinary constant-GC cells at length
$n = 20, w = 10$ ($d \in \{5, 6, 7, 10, 12\}$; noting that $d = 8$ is `#829`,
$d = 9$ is `#758`, $d = 11$ is `#852`, $d = 13$ is `#799`, $d = 14$ is `#766`,
and $d = 15$ is `#774`), we screened each cell against both published tables and
$2 \times$ the open RC PRs:

- **$d = 5$** (GK `94,595,072`, `2 × #650 = 57,279,488`): screened shortened
  constacyclic $[21, 15, 5]_4$, dropping rows from `#792`, and $k_U = 2$
  additive SA over binary $[20, 10, 6]_2$ (`best_raw = 34`); no code exceeded
  `94,595,072`.
- **$d = 6$** (GK `23,688,192`, `2 × #792 = 23,688,192`): no $[20, 13, 6]_4$
  $\mathrm{GF}(4)$-linear code admits a dual word of weight $\le 6$ (since
  $[16, 10]_4$ has $d \le 5$), so `2 × #792` already attains the linear ceiling.
- **$d = 7$** (GK `1,478,048`, `2 × #677 = 1,478,048`): screened shortened
  constacyclic $[21, 12, 7]_4$, symmetric and general $\mathbb{Z}_{20}$-circulant
  4-coset cliques with all symplectic projections, and $k_U \ge 2$ additive SA;
  maximum attained remained `1,478,048`.
- **$d = 12$** (GK `520`, `2 × #740 = 764`): screened König bipartite swaps
  against all $B_1(10)$ and $B_2(10)$ cosets, non-RC $\{0, 29\} \subset K$
  orbits (`best = 736`), direct `S(20, 10)` extension / `1 -> 2` swap SA around
  `#740` (`best_violations = 4`), and additive $(20, 2^{10}, 12)_4$ SA; maximum
  attained remained `764`.
- **$d = 10$** (GK `5,882`, `2 × ASP = 5,736`, `2 × #701 = 12,152`): **strict
  breakthrough of `12,208` words**—the **proven global optimum** over all
  $\binom{30}{10} = 30{,}045{,}015$ coordinate shortenings of $\mathrm{QR}(29)$
  $B_1(10)$ ($1{,}339$ $\mathrm{PGL}(2, 29)$ orbits, $9{,}072$ exact 64-bit
  FWHTs covering all Hermitian all-even dual projections and all $2^{20}$ GC
  shifts)—simultaneously beating GK/SAMP by **`+107.55%`**, doubled ASP by
  **`+112.83%`**, and doubled `#701` by **`+56` words (`+0.4608%`)**, while
  admitting a verbatim uncompressed literal word list (`282,394 B << 950,000 B`)
  and full zero-gap verification in `1.54 s` inside Docker.

All 39 entries of [`owhs/DNA_GC_codes_2026`](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
have length $n \le 16$. All open pull requests in
`lefttosolve-bio/left-to-solve-biology` through `#855 (mrcoven94-139)` were
checked on December 15, 2026; zero open PRs claim ordinary
$A_4^{\mathrm{GC}}(20, 10, 10)$.

---

## Lower-bound construction: Non-RC fixed-point involution on $\mathrm{QR}(29)$ $B_1(10)$

### 1. Parent $\mathrm{QR}(29)$ $B_1(10)$ union ($31{,}744$ words, $d = 10$)
Over $\mathrm{GF}(4) = \{0, 1, \omega, \omega^2\}$ ($\omega^2 + \omega + 1 = 0$,
encoded as $\{0, 1, 2, 3\}$), `run.py` builds from first principles the
Hermitian self-dual extended quaternary quadratic residue code
$\mathrm{QR}(29)$ of parameters $[30, 15, 12]_4$ on $\mathbb{F}_{29} \cup \{\infty\}$
(with $\infty$ at index $29$) and explicitly verifies rank $15$ and
$G G^\dagger = 0$.

For any $10$-element coordinate subset $S_{10} \subset \mathrm{PG}(1, 29)$ with
complement $K_{20} = \mathrm{PG}(1, 29) \setminus S_{10}$, define the nonlinear
weight-$\le 1$ ball union
$$
B_1(S_{10}) = \bigl\{\, c|_{K_{20}} \;:\; c \in \mathrm{QR}(29),\; \mathrm{wt}_4(c|_{S_{10}}) \le 1 \,\bigr\} \subset \mathrm{GF}(4)^{20}.
$$
Any two distinct codewords $c, c' \in \mathrm{QR}(29)$ with
$\mathrm{wt}_4(c|_{S_{10}}), \mathrm{wt}_4(c'|_{S_{10}}) \le 1$ satisfy
$\mathrm{wt}_4((c - c')|_{S_{10}}) \le 2$, hence
$d_H(c|_{K_{20}}, c'|_{K_{20}}) \ge 12 - 2 = 10$. Equivalently, $B_1(S_{10})$ is
the disjoint union of **$31$ cosets** ($1 + 10 \times 3$) of the shortened
$[20, 5, 12]_4$ subcode $C_0 = \mathrm{QR}(29)_{S_{10}}$ ($|C_0| = 4^5 = 1{,}024$),
giving $|B_1(S_{10})| = 31 \times 1{,}024 = 31{,}744$ parent quaternary words.

### 2. Why retaining the fixed points $\{0, 29\}$ beats every RC construction
The coordinate involution $x \mapsto -x \pmod{29}$ in $\mathrm{PSL}(2, 29)$ has
exactly **two fixed points**: $0$ and $\infty$ (index $29$).
- Every reverse-complement construction at length $n = 20$ (including `#701`,
  whose $2 \times 6{,}076 = 12{,}152$ matches the exact maximum over all $143$
  orbits with $\{0, 29\} \subset S_{10}$ and all $111$ fixed-point-free
  $J(x) = 2/x$ orbits) must place $\{0, 29\} \subset S_{10}$ so that the $20$
  retained coordinates split into $10$ swapped pairs $\{x, -x\}$.
- Dropping the reverse-complement constraint allows the complementary involution
  geometry in which $S_{10}$ consists of **five swapped pairs** and **both fixed
  points $\{0, 29\}$ remain inside $K_{20}$**:
  $$
  S_{10} = \{\pm 1, \pm 4, \pm 6, \pm 8, \pm 9\} \pmod{29} = (1, 28, 4, 25, 6, 23, 8, 21, 9, 20),
  $$
  $$
  K_{20} = (2, 3, 5, 7, 10, 11, 12, 13, 14,\; 27, 26, 24, 22, 19, 18, 17, 16, 15,\; 0, 29).
  $$

Exhaustive enumeration of all **$1{,}339$ $\mathrm{PGL}(2, 29)$ orbits**
(covering all $\binom{30}{10} = 30{,}045{,}015$ subsets of $\mathrm{PG}(1, 29)$)
and exact 64-bit integer FWHT across all **$9{,}072$** Hermitian all-even dual
GC projections ($> 9.5 \times 10^9$ shift evaluations) proves that this orbit
attains the **unique global maximum of $12{,}208$ words** (exceeding `12,152` by
`+56` words). Checking all $145{,}160$ GC-weight-10 words in
$B_2(S_{10}) \setminus B_1(S_{10})$ gives minimum conflict degree $57$ against
this $12{,}208$-word code, confirming $B_2$-saturation.

### 3. Hermitian all-even GC projection, coset profile, and non-RC structure
Writing each codeword $c \in B_1(S_{10})$ on $K_{20}$ as two 20-bit planes
$(p, q)$ ($c_j = 2 p_j + q_j$), the Hermitian dual condition
$\mathrm{Tr}(c \cdot y^2) = 0$ for the unique weight-$20$ codeword
$y = (V, U) \in C_0$ with
$$
U = \mathtt{0xCD068}, \qquad V = \mathtt{0x33F9F}, \qquad S = \mathtt{0x0025D}
$$
guarantees that the GC-indicator bit vector
$g = (p \mathbin{\&} U) \oplus (q \mathbin{\&} V) \oplus S$ has **even Hamming
weight on all $31$ cosets** (notice $U$ and $V$ share exact 9-pair symmetry on
positions $0..8 \leftrightarrow 9..17$ while assigning $U_{18}=U_{19}=1, V_{18}=V_{19}=0$
on the two fixed points $\{0, 29\}$). Pairing $g$ with the complementary bit
$t = (p \mathbin{\&} ((\neg U) \mid (U \mathbin{\&} V))) \oplus (q \mathbin{\&} (U \mathbin{\&} \neg V))$
yields a coordinatewise bijection $\mathrm{GF}(4) \to \{\mathrm{A}, \mathrm{T}, \mathrm{C}, \mathrm{G}\}$
preserving Hamming distance identically.

Across the $31$ cosets, the weight-$10$ GC counts split symmetrically across the
five $S_{10}$ pairs:
- $C_0$: `248`
- $\{1, 28\}$: `376, 360, 356` (each)
- $\{4, 25\}$: `456, 424, 456` (each)
- $\{6, 23\}$: `368, 360, 368` (each)
- $\{8, 21\}$: `376, 352, 364` (each)
- $\{9, 20\}$: `440, 456, 468` (each)
- Total: $248 + 2(1092 + 1336 + 1096 + 1092 + 1364) = 12{,}208$ ($38.458\%$ of
  $31{,}744$, versus $35.239\%$ even-parity expectation).

Because $(V, U) \in C_0$ has weight $20$, all $12{,}208$ words are closed under
pointwise Watson–Crick complementation ($\mathrm{A}\leftrightarrow\mathrm{T}$,
$\mathrm{C}\leftrightarrow\mathrm{G}$), while **zero** words have their
reverse complement inside the code (`rc_in_code = 0`, `self_rc = 0`,
$\min d(w, \mathrm{rc}(w)) = 4$ in natural order and $6$ in mirrored order with
$\{0, 29\}$ centered).

### 4. Exact pairwise distance histogram
Certified exhaustively across all $\binom{12{,}208}{2} = 74{,}511{,}528$
unordered pairs (both in `run.py` via all $466$ parent coset-difference checks +
exact 10-stage integer Walsh–Hadamard convolution over $\mathbb{F}_2^{10}$, and
independently in C++20 by direct all-pairs comparison of the $12{,}208$ emitted
literal ASCII strings):

| Hamming distance $d$ | Unordered pairs |
| ---: | ---: |
| 0–9 | 0 |
| 10 | 1,852,596 |
| 11 | 596,984 |
| 12 | 7,417,592 |
| 13 | 1,561,864 |
| 14 | 22,920,076 |
| 15 | 3,214,864 |
| 16 | 24,995,972 |
| 17 | 2,067,688 |
| 18 | 9,083,840 |
| 19 | 344,072 |
| 20 | 455,980 |
| **Total** | **74,511,528** |

The canonical SHA-256 digest of the newline-joined sorted 20-char ASCII DNA
strings (`"\n".join(words)`) is
`290956a8cf5aeb4b8908e8ab876dcb0b744d2507fe55b4d723c02e441089e4e9`.

---

## Upper-bound proof: $A_4^{\mathrm{GC}}(20, 10, 10) \le 268{,}955$

On the constant-GC association scheme $S(20, 10)$ ($N = 20, W = 10, N - W = 10$),
every ordered pair $(x, y)$ is classified by the triple $(r, j, t)$ where $r$
counts positions switching from GC to AT (equally, AT to GC), $j$ counts
mismatches on the $u = 10 - r$ shared GC positions, and $t$ counts mismatches on
the $v = 10 - r$ shared AT positions, so $d(x, y) = 2r + j + t$.

For any finite code $C \subseteq S(20, 10)$ of size $m$ and minimum distance
$d \ge 10$:
1. **Association-scheme PSD kernels**: For every $(a, b, \ell) \neq (0, 0, 0)$
   with $0 \le a, b \le 10$ and $0 \le \ell \le \min(10 - a, 10 - b)$, the zonal
   kernel
   $$
   K^{\mathrm{PSD}}_{a,b,\ell}(r, j, t) =
   \mathbf{1}_{a \le u,\; b \le v}\;
   K_a^{(u)}(j)\, K_b^{(v)}(t)\,
   \sum_{i=0}^{\ell} (-1)^i \binom{\ell}{i} (u - a)_{\ell - i}\, (v - b)_{\ell - i}\, (r)_i^2
   $$
   is positive semidefinite over $S(20, 10)$, so
   $\sum_{x, y \in C} K^{\mathrm{PSD}}_{a,b,\ell}(x, y) \ge 0$.
2. **Occupancy-cell Jensen convexity**: For any cell signature $(a, b, c, d)$
   fixing $a$ exact GC letters, $b$ exact AT letters, $c$ additional shared GC
   positions, and $d$ additional shared AT positions, the ordered-pair collision
   kernel
   $$
   K^{\mathrm{cell}}_{a,b,c,d}(r, j, t) =
   \mathbf{1}_{a \le u,\; b \le v}
   \binom{u - j}{a}\binom{v - t}{b}\binom{u - a}{c}\binom{v - b}{d}
   $$
   sums over $x, y \in C$ to $\sum_{\gamma} n_\gamma^2$, bounded below by the
   exact discrete convexity floor
   $H_{a,b,c,d}(m) = (N_{\mathrm{cell}} - e) q^2 + e (q + 1)^2$ where
   $N_{\mathrm{cell}} = \binom{20}{a}\binom{20-a}{b}\binom{20-a-b}{c}\binom{20-a-b-c}{d} 2^{a+b}$
   and $m \binom{10}{a}\binom{10}{b}\binom{10-a}{c}\binom{10-b}{d} = q N_{\mathrm{cell}} + e$
   ($0 \le e < N_{\mathrm{cell}}$).

Combining **$103$ symmetrized ($181$ unsymmetrized) positive integer PSD
weights** (`PSD_SYM`) and **$2$ symmetrized ($4$ unsymmetrized) positive integer
occupancy-cell weights** (`CELL_SYM`: `(5,2,0,0)`, `(2,5,0,0)`, `(6,0,1,0)`,
`(0,6,0,1)`), `run.py` evaluates $F(r, j, t)$ in pure arbitrary-precision
integer arithmetic over all **$381$ unsymmetrized admissible triples**
$(r, j, t)$ with $2r + j + t \ge 10$ (and verifies both PSD nonnegativity and
occupancy convexity empirically on a 64-word subset of our own code). For
$m = 268{,}956$:
- Diagonal value $S_0 = F(0, 0, 0) = 10{,}000{,}000{,}000{,}000{,}078{,}397{,}362{,}047{,}432$
- Maximum admissible off-diagonal value $U = \max_{2r+j+t \ge 10} F(r, j, t) = 22{,}728{,}846{,}643{,}019{,}238{,}121{,}045$
- Guaranteed integer occupancy floor $H = 4{,}333{,}697{,}982{,}719{,}902{,}759{,}760{,}044{,}212{,}087{,}360$
- Upper cap $\mathrm{cap} = m S_0 + m(m - 1) U = 4{,}333{,}697{,}965{,}621{,}172{,}004{,}716{,}079{,}615{,}445{,}092$
- Exact positive contradiction gap:
  $$
  H - \mathrm{cap} = 17{,}098{,}730{,}755{,}043{,}964{,}596{,}642{,}268 > 0.
  $$

Hence no constant-GC code of size $m = 268{,}956$ exists in $S(20, 10)$ at
$d = 10$, certifying $A_4^{\mathrm{GC}}(20, 10, 10) \le 268{,}955$ (`-672` below
raw $S(20, 10)$ Delsarte LP `269,627`, `-27,053` below 1-step GC Johnson
`296,008`, and `-1` below $2 \times 134{,}478 = 268{,}956$ from `#701`).

---

## Reproduction and independent verification

Run `python -I run.py > result.txt` with Python 3.12 (stdlib only: `functools`,
`hashlib`, `json`, `math`; zero floats, zero floating-point division `/`, zero
`ctypes`, and rejects `-O`/`-OO`). Line 1 is a single-line JSON certificate
containing all $12{,}208$ sorted literal 20-char ASCII DNA strings verbatim under
`lower_bound_certificate.words`, plus the full distance histogram and exact
upper-bound dual proof. Line 2 matches `claim.json` byte-for-byte.

Quick standalone verification snippet on stdout:
```python
import hashlib, json

with open("result.txt") as f:
    rec = json.loads(f.readline())
    claim = json.loads(f.readline())

lb = rec["lower_bound_certificate"]
words = lb["words"]
assert (rec["table"], rec["n"], rec["d"], rec["w"]) == ("GC", 20, 10, 10)
assert len(words) == rec["lower_bound"] == 12208
assert all(len(w) == 20 and set(w) <= set("ACGT") and sum(c in "CG" for c in w) == 10 for w in words)
assert all(words[i] < words[i + 1] for i in range(len(words) - 1))
assert hashlib.sha256("\n".join(words).encode("ascii")).hexdigest() == lb["words_sorted_sha256"]
assert claim == {"interval": ["12208", "268955"]}
```

### Verification measurements
- **Official offline Docker** (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting ONLY `run.py:ro`):
  - Run 1 / Run 2: exit `0`, container wall **`2.446 s` / `2.202 s`** (in-container Python wall **`1.542 s`**, user CPU `0.786 s`, sys `0.016 s`), stdout **`282,394 B`** (byte-identical across runs), **`0 B` stderr**, final line byte-identical to `claim.json`.
  - Peak RSS (`resource.getrusage`): **`20,216 KiB` (`19.74 MiB`)**.
  - Optimization flags `-O` and `-OO`: both exited `1` with `0 B` stdout and `0 B` stderr.
  - Static AST audit: `0` float literals, `0` `ast.Div` (`/`), `0` `float` references, `0` `ctypes`, imports `['functools', 'hashlib', 'json', 'math']` only.
- **Independent zero-assumption C++20 audit (`audit_20_10_10.cpp`)**: parsed ONLY Docker stdout line 1, verified all `12,208` literal ASCII strings (strictly sorted, distinct, length `20`, alphabet `{A,C,G,T}`, GC weight `10`, `rc_in_code = 0`, `self_rc = 0`), and brute-forced all `74,511,528` unordered pairs directly (`min_dist = 10`, `d10 = 1,852,596`, all 11 distance bins `d = 10..20` matched bit-for-bit against `run.py`'s exact 10-stage integer FWHT certificate).

---

## Credits and prior work

This work builds on the benchmark tables, constructions, and verification
conventions established across:
- **Prior Left to Solve Biology PRs**: `#855 (mrcoven94-139)`,
  `#852 (mrcoven94-138, A_4^GC(20, 11, 10))`, `#849 (mrcoven94-137)`,
  `#848 (mrcoven94-136)`, `#846 (mrcoven94-135)`, `#844 (mrcoven94-134)`,
  `#840 (mrcoven94-133)`, `#838 (mrcoven94-132)`, `#837 (mrcoven94-131)`,
  `#836 (mrcoven94-130)`, `#834 (mrcoven94-129)`, `#833 (mrcoven94-128)`,
  `#831 (mrcoven94-127)`, `#830`, `#829 (mrcoven94-126, A_4^GC(20, 8, 10))`,
  `#827 (mrcoven94-125)`, `#826 (mrcoven94-124)`, `#824 (mrcoven94-123)`,
  `#823 (mrcoven94-122)`, `#822 (mrcoven94-121)`, `#821 (mrcoven94-120)`,
  `#820 (mrcoven94-119)`, `#819 (mrcoven94-118)`, `#818 (mrcoven94-117)`,
  `#817 (mrcoven94-116)`, `#812 (mrcoven94-115)`, `#811 (mrcoven94-114)`,
  `#810 (mrcoven94-113)`, `#809 (mrcoven94-112)`, `#808 (mrcoven94-111)`,
  `#807 (mrcoven94-110)`, `#806 (mrcoven94-109)`, `#805 (mrcoven94-108)`,
  `#804 (mrcoven94-107)`, `#803 (mrcoven94-106)`, `#802 (mrcoven94-105)`,
  `#801 (mrcoven94-104)`, `#800 (mrcoven94-103)`,
  `#799 (mrcoven94-102, A_4^GC(20, 13, 10))`, `#797 (mrcoven94-101)`,
  `#796 (mrcoven94-100)`, `#793 (mrcoven94-99)`,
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
  `#742 (mrcoven94-61)`, `#741 (mrcoven94-60)`,
  `#740 (mrcoven94-59, A_4^{GC,RC}(20, 12, 10))`, `#739 (mrcoven94-58)`,
  `#738 (mrcoven94-57)`, `#734 (mrcoven94-56)`, `#733 (mrcoven94-55)`,
  `#732 (mrcoven94-54)`, `#731 (mrcoven94-53)`,
  `#729 (mrcoven94-52, A_4^{GC,RC}(20, 11, 10))`, `#728 (mrcoven94-51)`,
  `#727 (mrcoven94-50)`, `#725 (mrcoven94-49)`, `#724 (mrcoven94-48)`,
  `#721 (mrcoven94-47)`, `#720 (mrcoven94-46)`, `#719 (mrcoven94-45)`,
  `#718 (mrcoven94-44)`, `#717 (mrcoven94-43)`, `#716 (mrcoven94-42)`,
  `#715 (mrcoven94-41)`, `#714 (mrcoven94-40)`, `#713 (mrcoven94-39)`,
  `#712 (mrcoven94-38)`, `#707 (mrcoven94-37)`, `#705 (mrcoven94-36)`,
  `#704 (mrcoven94-35)`, `#702 (mrcoven94-34)`,
  `#701 (mrcoven94-33, A_4^{GC,RC}(20, 10, 10))`, `#686 (mrcoven94-32)`,
  `#681 (mrcoven94-31)`, `#680 (mrcoven94-30)`,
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
    (June 23, 2010 update, first table: $A_4^{\mathrm{GC}}(20, 10, 10) \ge 5{,}882$;
    second table: $A_4^{\mathrm{GC,RC}}(20, 10, 10) \ge 2{,}868$).
  - D. H. Smith, N. Aboluion, R. Montemanni, and S. Perkins (2011),
    *Linear and nonlinear constructions of DNA codes with Hamming distance $d$
    and constant GC-content*, Discrete Mathematics 311(13), 1207–1219.
  - N. Aboluion, D. H. Smith, and S. Perkins (2012), *Linear and nonlinear
    constructions of DNA codes with Hamming distance $d$, constant GC-content
    and a reverse-complement constraint*, Discrete Mathematics 312(5), 1062–1075
    (Tables 8–9: $A_4^{\mathrm{GC,RC}}(20, 10, 10) \ge 2{,}868$, doubled $= 5{,}736$).
  - D. Limbachiya, B. Rao, and M. K. Gupta (2016), *The Art of DNA Strings:
    Sixteen Years of DNA Coding Theory*, Table XIII (`2,868` at RC $(20, 10, 10)$).
  - `owhs/DNA_GC_codes_2026` (`codes.json`, lengths $n \le 16$).
  - M. Grassl, *Bounds on the minimum distance of linear codes and quantum codes*
    (`codetables.de`, quaternary $[30, 15, 12]_4$ extended QR code and shortened
    $[20, 5, 12]_4$ subcodes).
