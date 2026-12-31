# 792 ordinary constant-GC DNA words at $(20, 12, 10)$

$$
\boxed{792 \le A_4^{\mathrm{GC}}(20, 12, 10) \le 9{,}083}
$$

This submission improves a **single primary-table cell**—ordinary constant-GC
DNA codes $A_4^{\mathrm{GC}}(20, 12, 10)$ of length $n = 20$, minimum Hamming
distance $d = 12$, and constant GC content $w = 10$ (50% GC)—without a
reverse-complement exclusion constraint.

The explicit witness contains **$792$ distinct 20-letter DNA strings** over
$\{\mathrm{A}, \mathrm{C}, \mathrm{G}, \mathrm{T}\}$, each with exactly ten
$\mathrm{C}/\mathrm{G}$ letters and minimum pairwise Hamming distance $12$
across all $\binom{792}{2} = 313{,}236$ unordered pairs (attained by
$69{,}176$ pairs). It improves every published benchmark by more than $50\%$
and strictly beats the doubled open reverse-complement record:

| Benchmark for $A_4^{\mathrm{GC}}(20, 12, 10)$ | Baseline | Added | Increase |
| --- | ---: | ---: | ---: |
| [Gaborit–King (2010), first table](https://rambutan.umassmed.edu/king/dnacodes.html) (`520 x`, incorporating [SAMP 2011](https://doi.org/10.1016/j.disc.2010.03.005)) | 520 | +272 | +52.3077% |
| Doubled [Gaborit–King (2010), second table](https://rambutan.umassmed.edu/king/dnacodes.html) / [Aboluion–Smith–Perkins (2012), Tables 8–9](https://doi.org/10.1016/j.disc.2011.11.021) / [Limbachiya–Rao–Gupta (2016), Table XIII](https://arxiv.org/pdf/1607.00266) ($2 \times 179$) | 358 | +434 | +121.2291% |
| Doubled open RC PR `#740 (mrcoven94-59)` ($2 \times 382$) | 764 | +28 | +3.6649% |

The upper bound **$A_4^{\mathrm{GC}}(20, 12, 10) \le 9{,}083$** is proved by
exact pure-integer association-scheme PSD ($31$ symmetrized / $57$
unsymmetrized terms) + occupancy ($2$ symmetrized / $4$ unsymmetrized cells)
dual refutation of $m = 9{,}084$ directly on $S(20, 10)$ at $d = 12$. This cuts
**$-75$ words** below the raw $S(20, 10)$ Delsarte LP bound
($\lfloor 9{,}158.4622 \rfloor = 9{,}158$), **$-33$ words** below 1-step GC
Johnson lifting from $S(19, 9)$ ($4 \times 2{,}279 = 9{,}116$), and **$-21$
words** below 2-step GC Johnson lifting via $S(18, 9)$ ($9{,}104$). Halving
recovers $\lfloor 9{,}083 / 2 \rfloor = 4{,}541$, matching `#740`'s RC upper
bound. The exact value of $A_4^{\mathrm{GC}}(20, 12, 10)$ remains open.

---

## Scope, uniqueness, and cell selection

At length $n = 20, w = 10$, ordinary constant-GC cells $d \in \{8, 9, 10, 11,
13, 14, 15\}$ are already covered by open PRs (`#829`, `#758`, `#860`, `#852`,
`#799`, `#766`, `#774`). Among the four remaining untouched cells
$d \in \{5, 6, 7, 12\}$:
- **$d = 5, 6, 7$** have published baselines of `94,595,072`, `23,688,192`, and
  `1,478,048` words respectively; even the smallest ($1{,}478{,}048 \times 20
  \approx 29.56\text{ MB}$ of letters alone) cannot emit an explicit verbatim
  word list within the `950,000`-byte stdout budget.
- **$d = 12$** is the sole remaining verbatim-feasible ordinary cell at
  $(n, w) = (20, 10)$ (`520` published, `764` from doubling `#740`), and our
  **`792`-word witness** improves both while fitting verbatim in `19,892 B` of
  stdout and verifying every one of the `313,236` pairs directly in `1.3 s`
  inside Docker.

All 39 entries of
[`owhs/DNA_GC_codes_2026`](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
have length $n \le 16$. All open pull requests in
`lefttosolve-bio/left-to-solve-biology` through `#869 (mrcoven94-144)` were
checked on December 15, 2026; zero open PRs claim ordinary
$A_4^{\mathrm{GC}}(20, 12, 10)$.

---

## Lower-bound construction: New Hermitian self-orthogonal $[20, 5, 12]_4$ code over $\mathrm{Ham}[8, 4, 4]_2^2 \times A^2$

### 1. Why a non-$\mathrm{QR}(29)$ parent code beats shortened $\mathrm{QR}(29)$ (`764`)
In `#740`, shortening the extended quadratic-residue code $\mathrm{QR}(29)$
$[30, 15, 12]_4$ produces a $[20, 5, 12]_4$ code whose $20$ columns are all
projectively distinct in $\mathrm{PG}(4, 4)$, reaching at most $764$ GC-weight-10
words ($382$ RC pairs) across all screened projections.

To exceed $764$ inside a $1{,}024$-word $[20, 5, 12]_4$ code, we prescribe a
binary GC-indicator space $G \subset \mathbb{F}_2^{20}$ of dimension $10$ with
maximally concentrated weight-$10$ coset mass while keeping its dual weight-$2$
pair count minimal:
$$
G = \mathrm{Ham}[8, 4, 4]_2 \times \mathrm{Ham}[8, 4, 4]_2 \times A^2,
\qquad A = \{00, 11\} \subset \mathbb{F}_2^2.
$$
By Gleason–Pierce, doubly-even self-dual binary codes exist only at lengths
divisible by $8$; hence length $16 = 8 + 8$ is the largest doubly-even factor
inside $n = 20$. The weight distribution of $\mathrm{Ham}[8, 4, 4]_2$ is
$A_0 = 1, A_4 = 14, A_8 = 1$, so $\mathrm{Ham}[8, 4, 4]_2^2$ has
$A_8 = 14^2 + 1 + 1 = 198$ words of weight $8$ out of $256$ ($77.34375\%$).
Appending $A^2$ on coordinates $(16, 17)$ and $(18, 19)$ and shifting the GC
bits on coordinates $16$ and $18$ forces each tail pair into $\{01, 10\}$
(constant GC weight $1 + 1 = 2$ for all $4$ choices of the two free tail bits),
yielding exactly
$$
198 \times 4 = 792 \text{ words of GC weight } 10
$$
out of $1{,}024$ ($77.34375\%$)—the exact global maximum over all $2^{20}$
cosets of $G$ (weight-$1$ and weight-$2$ cosets of $\mathrm{Ham}[8, 4, 4]_2$
give at most $100 \times 4 = 400$ and $96 \times 4 = 384$ words, respectively).

### 2. Constructing the $\mathrm{GF}(4)$-linear parent code $C_4$
Any $\mathrm{GF}(4)$-linear $[20, 5]_4$ code projecting onto $G$ satisfies
$t(i) = g(M_\omega i)$ on $i \in \mathbb{F}_2^{10}$ for an invertible binary
operator $M_\omega = P^{-1} J P \in \mathrm{GL}(10, 2)$ satisfying
$M_\omega^2 + M_\omega + I = 0$ (where $J$ is five $2 \times 2$ companion blocks
for $\omega^2 + \omega + 1 = 0$), collapsing the $1{,}023$ nonzero distance
constraints into $341$ projective orbits. Note that every weight-$2$ dual
vector of $G$ forces an identical column pair in the resulting $[20, 5]_4$
code; while $4$-pair (`832`) and $6$-pair (`896`) templates failed to clear
distance $12$, the $2$-pair space $G$ admits an exact distance-$12$ operator
$M_\omega$, yielding the **five-row $\mathrm{GF}(4)$ generator matrix**
`G4_ROWS` (digits $0 = 0, 1 = 1, 2 = \omega, 3 = \omega + 1$, with
$d = g + 2t$ mapped by `0 -> A`, `1 -> C`, `2 -> T`, `3 -> G`):

```text
G4[0] = 20023113002200220022
G4[1] = 02310231022002202222
G4[2] = 03212103002222002200
G4[3] = 11111111200202200000
G4[4] = 02022020220011332222
```

Every invariant below is directly certified from first principles in `run.py`:
- **Hermitian self-orthogonality**: $\langle r_i, r_j \rangle_H = \sum_{k=0}^{19} r_{i,k} r_{j,k}^2 = 0$ in $\mathrm{GF}(4)$ for all $25$ row pairs $(i, j) \in \{0,\dots,4\}^2$, forcing every codeword weight in $C_4$ to be even.
- **Projective geometry in $\mathrm{PG}(4, 4)$**: $18$ distinct projective columns, with exactly two strictly identical column pairs `(16, 17)` and `(18, 19)` (proving $C_4$ is non-isomorphic to any $10$-shortening of $\mathrm{QR}(29)$).
- **Exact parent $[20, 5, 12]_4$ weight enumerator** ($1{,}024$ codewords):
  $$
  A_0 = 1,\quad A_{12} = 222,\quad A_{14} = 240,\quad A_{16} = 399,\quad A_{18} = 144,\quad A_{20} = 18.
  $$
- **Exact shifted GC-weight distribution** on the coset $(e_{16} + e_{18}) + C_4$:
  $$
  \text{GC } 2: 4,\quad \text{GC } 6: 112,\quad \text{GC } 10: 792,\quad \text{GC } 14: 112,\quad \text{GC } 18: 4.
  $$
- **Non-RC / non-complement structure**: zero words have their pointwise complement or reverse complement inside the $792$-word set (`comp_in_code = 0`, `rc_in_code = 0`, `self_rc = 0`).

### 3. Exact pairwise distance histogram
Certified exhaustively by **direct character-by-character comparison** across
all $\binom{792}{2} = 313{,}236$ unordered pairs of literal 20-char ASCII DNA
strings (both inside `run.py` and independently in C++20):

| Hamming distance $d$ | Unordered pairs |
| ---: | ---: |
| 0–11 | 0 |
| 12 | 69,176 |
| 13 | 0 |
| 14 | 72,640 |
| 15 | 0 |
| 16 | 120,316 |
| 17 | 0 |
| 18 | 44,864 |
| 19 | 0 |
| 20 | 6,240 |
| **Total** | **313,236** |

The canonical SHA-256 digest of the sorted, newline-terminated 20-char ASCII
DNA strings (`"\n".join(words) + "\n"`) is
`0bf36e5c382d45826ca02d16ea3714bf02289422efdd0e862bba6353d7ddac2c`.

---

## Upper-bound proof: $A_4^{\mathrm{GC}}(20, 12, 10) \le 9{,}083$

On the constant-GC association scheme $S(20, 10)$ ($N = 20, W = 10, N - W = 10$),
every ordered pair $(x, y)$ is classified by $(r, j, t)$ where $r$ counts GC-to-AT
switches (equally, AT-to-GC switches), $j$ counts mismatches on the $u = 10 - r$
shared GC positions, and $t$ counts mismatches on the $v = 10 - r$ shared AT
positions, so $d(x, y) = 2r + j + t$.

For any finite code $C \subseteq S(20, 10)$ of size $m$ and minimum distance
$d \ge 12$:
1. **Association-scheme PSD kernels**: For each $(a, b, \ell) \neq (0, 0, 0)$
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
2. **Occupancy-cell discrete convexity**: For each cell signature $(a, b, c, d)$
   fixing $a$ exact GC letters, $b$ exact AT letters, $c$ additional shared GC
   positions, and $d$ additional shared AT positions, the ordered-pair collision
   kernel
   $$
   K^{\mathrm{cell}}_{a,b,c,d}(r, j, t) =
   \mathbf{1}_{a \le u,\; b \le v}
   \binom{u - j}{a}\binom{v - t}{b}\binom{u - a}{c}\binom{v - b}{d}
   $$
   sums over $x, y \in C$ to $\sum_{\gamma} n_\gamma^2 \ge H_{a,b,c,d}(m) =
   (N_{\mathrm{cell}} - e) q^2 + e (q + 1)^2$, where
   $N_{\mathrm{cell}} = \binom{20}{a}\binom{20-a}{b}\binom{20-a-b}{c}\binom{20-a-b-c}{d} 2^{a+b}$
   and $m \binom{10}{a}\binom{10}{b}\binom{10-a}{c}\binom{10-b}{d} = q N_{\mathrm{cell}} + e$
   ($0 \le e < N_{\mathrm{cell}}$).

Combining **$31$ symmetrized ($57$ unsymmetrized) positive integer PSD
weights** (`PSD_SYM`) and **$2$ symmetrized ($4$ unsymmetrized) positive integer
occupancy-cell weights** (`CELL_SYM`: `(4,1,0,0)`, `(1,4,0,0)`, `(5,0,0,0)`,
`(0,5,0,0)`), `run.py` evaluates $F(r, j, t)$ in pure arbitrary-precision
integer arithmetic over all **$305$ unsymmetrized admissible triples**
$(r, j, t)$ with $2r + j + t \ge 12$, and additionally checks both PSD
nonnegativity and occupancy convexity empirically across all
$792^2 = 627{,}264$ ordered pairs of our own $792$-word witness. For
$m = 9{,}084$:
- Diagonal value $S_0 = F(0, 0, 0) = 26{,}336{,}378{,}879{,}355{,}560{,}910$
- Maximum admissible off-diagonal value $U = \max_{2r+j+t \ge 12} F(r, j, t) = 1{,}981{,}233{,}772{,}136{,}508$
- Guaranteed integer occupancy floor $H = 402{,}724{,}866{,}422{,}110{,}669{,}678{,}560$
- Upper cap $\mathrm{cap} = m S_0 + m(m - 1) U = 402{,}711{,}208{,}804{,}503{,}570{,}564{,}216$
- Exact positive contradiction gap:
  $$
  H - \mathrm{cap} = 13{,}657{,}617{,}607{,}099{,}114{,}344 > 0.
  $$

Hence no constant-GC code of size $m = 9{,}084$ exists in $S(20, 10)$ at
$d = 12$, certifying $A_4^{\mathrm{GC}}(20, 12, 10) \le 9{,}083$ (`-75` below
raw $S(20, 10)$ Delsarte LP `9,158`, `-33` below 1-step GC Johnson `9,116`,
and `-21` below 2-step GC Johnson `9,104`).

---

## Reproduction and independent verification

Run `python -I run.py > result.txt` with Python 3.12 (stdlib only: `functools`,
`hashlib`, `json`, `math`; zero floats, zero floating-point division `/`, zero
`ctypes`, and rejects `-O`/`-OO`). Line 1 is a single-line JSON certificate
containing all $792$ sorted literal 20-char ASCII DNA strings verbatim under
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
assert (rec["table"], rec["n"], rec["d"], rec["w"]) == ("GC", 20, 12, 10)
assert len(words) == rec["lower_bound"] == 792
assert all(len(w) == 20 and set(w) <= set("ACGT") and sum(c in "CG" for c in w) == 10 for w in words)
assert all(words[i] < words[i + 1] for i in range(len(words) - 1))
assert hashlib.sha256(("\n".join(words) + "\n").encode("ascii")).hexdigest() == lb["words_sorted_sha256"]
assert min(sum(a != b for a, b in zip(words[i], words[j])) for i in range(len(words)) for j in range(i + 1, len(words))) == 12
assert claim == {"interval": ["792", "9083"]}
```

### Verification measurements
- **Official offline Docker** (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, mounting ONLY `run.py:ro`):
  - Run 1 / Run 2: exit `0`, container wall **`1.362 s` / `1.319 s`** (in-container Python 3.12.16 `getrusage`: **`1.491 s`** wall, `0.728 s` user, `0.013 s` sys), stdout **`19,892 B`** (byte-identical across runs), **`0 B` stderr**, final line byte-identical to `claim.json`.
  - Peak RSS (`resource.getrusage`): **`17,016 KiB` (`16.62 MiB`)**.
  - Optimization flags `-O` and `-OO`: both exited `1` with `0 B` stdout and `0 B` stderr.
  - Static AST audit: `0` float literals, `0` `ast.Div` (`/`), `0` `float` references, `0` `ctypes`, imports `['functools', 'hashlib', 'json', 'math']` only.
- **Independent zero-assumption C++20 audit (`audit_20_12_10.cpp`, `-Wall -Wextra`)**: parsed ONLY Docker stdout line 1, verified all `792` strictly sorted distinct 20-char `{A, C, G, T}` strings with exact GC weight `10`, independently recomputed FIPS 180-4 SHA-256 (`0bf36e5c382d45826ca02d16ea3714bf02289422efdd0e862bba6353d7ddac2c`), and brute-forced all `313,236` unordered pairs character-by-character (`min_dist = 12`, matching `d12 = 69,176, d14 = 72,640, d16 = 120,316, d18 = 44,864, d20 = 6,240`, all odd distances `0`, `comp_in_code = 0`, `rc_in_code = 0`, `self_rc = 0` bit-for-bit).
- **Independent polynomial-Krawtchouk + recurrence-contrast exact-integer UB audit (`audit_ub_poly_20_12_10.py`)**: parsed ONLY `PSD_SYM` and `CELL_SYM` from `run.py` AST plus Docker stdout line 1, evaluated $K_a^{(u)}(j)$ by explicit polynomial multiplication $[z^a](1 - z)^j (1 + z)^{u - j}$ and contrast by the two-term linear recurrence $f(A, B, r, \ell) = A B f(A - 1, B - 1, r, \ell - 1) - r^2 f(A, B, r - 1, \ell - 1)$, matching `checked_triples = 305`, `diag`, `max_off`, `cap`, `floor`, and `gap > 0` bit-for-bit plus full-code empirical checks across all `627,264` ordered pairs.

---

## Credits and prior work

This work builds on the benchmark tables, constructions, and verification
conventions established across:
- **Prior Left to Solve Biology PRs**: `#869 (mrcoven94-144)`,
  `#862 (mrcoven94-143)`, `#860 (mrcoven94-142, A_4^GC(20, 10, 10))`,
  `#858 (mrcoven94-141)`, `#855 (mrcoven94-140)`,
  `#852 (mrcoven94-139, A_4^GC(20, 11, 10))`, `#849 (mrcoven94-138)`,
  `#848 (mrcoven94-137)`, `#846 (mrcoven94-136)`, `#844 (mrcoven94-135)`,
  `#840 (mrcoven94-134)`, `#838 (mrcoven94-133)`, `#837 (mrcoven94-132)`,
  `#836 (mrcoven94-131)`, `#834 (mrcoven94-130)`, `#833 (mrcoven94-129)`,
  `#831 (mrcoven94-128)`, `#830`, `#829 (mrcoven94-126, A_4^GC(20, 8, 10))`,
  `#827`, `#826`, `#824`, `#823`, `#822`, `#821`, `#820`, `#819`, `#818`,
  `#817`, `#812`, `#811`, `#810`, `#809`, `#808`, `#807`, `#806`, `#805`,
  `#804`, `#803`, `#802`, `#801`, `#800`,
  `#799 (mrcoven94-102, A_4^GC(20, 13, 10))`, `#797`, `#796`, `#793`,
  `#792 (mrcoven94-98, A_4^{GC,RC}(20, 6, 10))`, `#791`, `#790`, `#789`, `#788`,
  `#785`, `#784`, `#783`, `#782`, `#780`, `#779`, `#777`, `#776`,
  `#774 (mrcoven94-85, A_4^GC(20, 15, 10))`, `#773`, `#772`, `#770`, `#768`,
  `#767`, `#766 (mrcoven94-79, A_4^GC(20, 14, 10))`, `#765`, `#764`, `#763`,
  `#762`, `#760`, `#759`, `#758 (mrcoven94-72, A_4^GC(20, 9, 10))`, `#756`,
  `#754`, `#753`, `#751`, `#750`, `#749`, `#747`, `#746`, `#745`, `#744`,
  `#742`, `#741`, `#740 (mrcoven94-59, A_4^{GC,RC}(20, 12, 10))`, `#739`,
  `#738`, `#734`, `#733`, `#732`, `#731`,
  `#729 (mrcoven94-52, A_4^{GC,RC}(20, 11, 10))`, `#728`, `#727`, `#725`,
  `#724`, `#721`, `#720`, `#719`, `#718`, `#717`, `#716`, `#715`, `#714`,
  `#713`, `#712`, `#707`, `#705`, `#704`, `#702`,
  `#701 (mrcoven94-33, A_4^{GC,RC}(20, 10, 10))`, `#686`, `#681`, `#680`,
  `#677 (mrcoven94-29, A_4^{GC,RC}(20, 7, 10))`, `#675`, `#674`, `#672`,
  `#668`, `#667`, `#664`, `#662`, `#659`, `#656`, `#652`,
  `#650 (mrcoven94-18, A_4^{GC,RC}(20, 5, 10))`, `#647`,
  `#646 (mrcoven94-16)`, `#640 (mrcoven94-15)`, `#636 (mrcoven94-14)`,
  `#630 (mrcoven94-13)`, `#625 (mrcoven94-12)`, `#619 (mrcoven94-11)`,
  `#614 (mrcoven94-10)`, `#609 (mrcoven94-9)`, `#598 (mrcoven94-8)`,
  `#595 (mrcoven94-7)`, `#583 (mrcoven94-6)`, `#581 (mrcoven94-5)`,
  `#579 (mrcoven94-4)`, `#567 (mrcoven94-3)`, `#475 (mrcoven94-2)`,
  `#421 (mrcoven94-1)`, `#552 (marko-vasic-1)`, and `#443 (Nyovelt-1)`.
- **Literature & reference databases**:
  - P. Gaborit and O. D. King (2010), *Tables of Lower Bounds for DNA Codes*
    (June 23, 2010 update, first table: $A_4^{\mathrm{GC}}(20, 12, 10) \ge 520$;
    second table: $A_4^{\mathrm{GC,RC}}(20, 12, 10) \ge 179$).
  - D. H. Smith, N. Aboluion, R. Montemanni, and S. Perkins (2011),
    *Linear and nonlinear constructions of DNA codes with Hamming distance $d$
    and constant GC-content*, Discrete Mathematics 311(13), 1207–1219.
  - N. Aboluion, D. H. Smith, and S. Perkins (2012), *Linear and nonlinear
    constructions of DNA codes with Hamming distance $d$, constant GC-content
    and a reverse-complement constraint*, Discrete Mathematics 312(5), 1062–1075
    (Tables 8–9: $A_4^{\mathrm{GC,RC}}(20, 12, 10) \ge 179$, doubled $= 358$).
  - D. Limbachiya, B. Rao, and M. K. Gupta (2016), *The Art of DNA Strings:
    Sixteen Years of DNA Coding Theory*, Table XIII (`179` at RC $(20, 12, 10)$).
  - `owhs/DNA_GC_codes_2026` (`codes.json`, lengths $n \le 16$).
  - M. Grassl, *Bounds on the minimum distance of linear codes and quantum codes*
    (`codetables.de`, quaternary $[20, 5, 12]_4$ linear codes).
