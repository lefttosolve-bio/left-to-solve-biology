# 792 ordinary constant-GC words at (16, 9, 8)

$$
792 \le A_4^{\mathrm{GC}}(16, 9, 8) \le 7{,}940.
$$

Each codeword has length 16 over `{A, C, G, T}` and contains exactly
eight GC letters (`C` or `G`), with pairwise Hamming distance at least
nine across all $\binom{792}{2} = 313{,}236$ unordered pairs. This
claims only the ordinary constant-GC cell $(16, 9, 8)$ (first table, no
reverse-complement constraint), raising the published lower bound by
48.87% over Gaborit–King (2010) and 62.96% over doubled
Aboluion–Smith–Perkins (2012) while cutting 88 below the raw Delsarte
association-scheme LP ceiling ($8{,}028 \to 7{,}940$) via an exact
pure-integer PSD + occupancy dual certificate. The exact maximum remains
open.

| Benchmark | Previous lower bound | Added | Increase |
| --- | ---: | ---: | ---: |
| [Gaborit–King (2010), first table](https://rambutan.umassmed.edu/king/dnacodes.html) (incorporating [SAMP 2011](https://doi.org/10.1016/j.disc.2010.03.005)) | 532 | 260 | 48.87% |
| Doubled [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021) ($2 \times 243$) | 486 | 306 | 62.96% |

The June 23, 2010 Gaborit–King first table already incorporates the
constructions of Smith, Aboluion, Montemanni, and Perkins (2011,
*Discrete Mathematics* 311, 1207–1219) and records $532$ for
$A_4^{\mathrm{GC}}(16, 9, 8)$. Our lower bound extracts the exact
weight-8 GC slice of an explicit 10-generator $\mathbb{F}_2$-additive
$(16, 2^{10}, 9)_4$ code whose GC-mask projection is the direct sum
$V_8 = \mathrm{RM}(1, 3) \oplus \mathrm{RM}(1, 3)$ (concentrating 198 of
its 256 masks, or $77.34\%$, at exact GC weight 8 — a $3.94\times$
enrichment over the uniform density $\binom{16}{8}/2^{16} = 19.64\%$)
and whose binary kernel $K_2$ supplies 4 words per mask, yielding
$198 \times 4 = 792$ words.

## Reproduce and read the list

Run `python -I run.py > result.txt` in Python 3.12. The verifier takes
no input and uses standard-library exact integer arithmetic with zero
floating-point operations or true divisions (`/`). Its second line
matches `claim.json` byte-for-byte. Its first JSON line contains the
exact parameters, 10 hex generators, exact pairwise Hamming distance
histogram, exact upper-bound certificate metrics, and all 792 literal
16-character ASCII DNA strings directly under `"words"` (no compression
or custom decoder needed):

```python
import json

with open("result.txt") as f:
    record = json.loads(f.readline())
    claim = json.loads(f.readline())

words = record["words"]
assert len(words) == 792
assert claim == {"interval": [str(record["lower_bound"]), str(record["upper_bound"])]}
```

With only `run.py` mounted read-only, the official offline Docker
command (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1
--memory 2g --read-only`) ran in 3.332 s wall time on run 1 and 1.566 s
on run 2 (1.067 s inner Python time), peaked at 12,176 KiB (11.89 MiB)
process RSS, emitted 15,839 bytes of stdout, and produced byte-identical
output across both runs. Both `-O` and `-OO` exited with status 1 and
empty stdout. Static AST inspection confirmed zero float literals, zero
`float` references, zero `ast.Div` (`/`) nodes, and stdlib-only imports
(`functools`, `json`, `math`, `operator`).

Both `run.py` itself and an independent zero-assumption C++ brute-force
auditor (reading only line 1 of the Docker stdout) directly checked
length 16, alphabet `{A, C, G, T}`, exact GC weight 8, exact
distinctness across all 792 emitted ASCII strings, and the literal
character-by-character Hamming distance of all
$\binom{792}{2} = 313{,}236$ unordered pairs. Zero pairs had distance
below 9 (attaining exact minimum 9, e.g. `AAAACCGCTCAGGACA` and
`AAAAGGGGAAATCGCC`), with exact complete pairwise distance distribution:

- $d = 9$: 29,704
- $d = 10$: 34,292
- $d = 11$: 54,728
- $d = 12$: 67,448
- $d = 13$: 65,744
- $d = 14$: 38,464
- $d = 15$: 17,064
- $d = 16$: 5,792

## Construction

Encode a length-16 DNA word by two 16-bit masks $(g, t)$ with letter
$2g_i + t_i$ in zero-based `ATCG` order at position
$i \in \{0, \dots, 15\}$, so $g_i = 1$ marks GC letters (`C` or `G`) and
the DNA Hamming distance between $(g_1, t_1)$ and $(g_2, t_2)$ equals
$\mathrm{wt}((g_1 \oplus g_2) \mathbin{\mathrm{OR}} (t_1 \oplus t_2))$.

### Additive $(16, 2^{10}, 9)_4$ code with $V_8 \times K_2$ GC concentration

Identify the 16 coordinates with $\mathbb{F}_2^4$. Let $V_8 \subset
\mathrm{RM}(2, 4)$ be the 8-dimensional binary subspace spanned by
$\mathrm{RM}(1, 4)$ together with the three star quadratic forms
$x_0 x_1$, $x_0 x_2$, $x_0 x_3$:

$$
G_{\mathrm{BASIS}} = (\texttt{0xFFFF}, \texttt{0xAAAA}, \texttt{0xCCCC},
\texttt{0xF0F0}, \texttt{0xFF00}, \texttt{0x8888}, \texttt{0xA0A0},
\texttt{0xAA00}).
$$

On the two complementary 8-coordinate halves $\{x_0 = 0\}$ and
$\{x_0 = 1\}$, $V_8$ decomposes as the direct sum
$\mathrm{RM}(1, 3) \oplus \mathrm{RM}(1, 3)$. Because $\mathrm{RM}(1, 3)$
has weight distribution $(1, 14, 1)$ at weights $(0, 4, 8)$, the
convolution gives $1^2 + 14^2 + 1^2 = 198$ weight-8 masks out of 256
(plus 1 weight-0, 28 weight-4, 28 weight-12, and 1 weight-16).

We lift $V_8$ into an $\mathbb{F}_2$-additive code
$C_{\mathrm{full}} = \{(g, f(g) \oplus k) : g \in V_8,\ k \in K_2\}
\subset \mathbb{F}_4^{16}$ of total cardinality $2^{10} = 1{,}024$
(matching the dimension of optimal quaternary linear $[16, 5, 9]_4$
codes) using the 2-dimensional binary kernel
$K_2 = \langle \texttt{0xAE69}, \texttt{0xF4B5} \rangle$ (whose three
nonzero words have binary weights $9, 10, 9$) and the linear map
$f : V_8 \to \mathbb{F}_2^{16}$ defined on $G_{\mathrm{BASIS}}$ by

$$
F_{\mathrm{BASIS}} = (\texttt{0xE24D}, \texttt{0xF639}, \texttt{0x3CB2},
\texttt{0xDC45}, \texttt{0x9628}, \texttt{0x44D1}, \texttt{0x36D6},
\texttt{0x9FD9}),
$$

discovered via clause-weighted breakout local search (PAWS) over the 226
nonzero difference masks of weight $< 9$ in $V_8$. Taking the exact
GC-weight-8 slice $\{ (g, f(g) \oplus k) \in C_{\mathrm{full}} :
\mathrm{wt}(g) = 8 \}$ yields $198 \times 4 = 792$ codewords at minimum
Hamming distance 9. Across 3,000,000 random augmentation trials over all
12,870 weight-8 masks, plus exhaustive sweeps of all 65,536 $t$-masks on
sample unused rank-2 and non-$\mathrm{RM}(2, 4)$ masks and all possible
5th kernel shifts, zero additional words were compatible with the
792-word code.

### Screening across uncontested ordinary $n = 16$ cells

Before locking `A_4^{GC}(16, 9, 8)`, I screened the remaining untouched
ordinary constant-GC cells of length 16 (excluding `(16, 6, 8)`, already
claimed by `#717`):

- **`A_4^{GC}(16, 9, 8)` (selected)**: $792$ vs $532$ GK / $486$
  ($2 \times$ ASP 2012) (**$+48.87\%$** / **$+62.96\%$**), paired with
  exact global occupancy-LP upper bound $7{,}940$ ($-88$ below raw
  Delsarte LP $8{,}028$).
- `A_4^{GC}(16, 10, 8)`: $216$ vs $177$ GK / $166$ ($2 \times$ ASP 2012)
  ($+22.03\%$ / $+30.12\%$), CP upper bound $1{,}434$ ($-30$ vs LP
  $1{,}464$).
- `A_4^{GC}(16, 11, 8)`: $144$ vs $117$ GK / $136$ ($2 \times$ ASP 2012)
  ($+23.08\%$ / $+5.88\%$), CP upper bound $285$ ($-8$ vs LP $293$).
- `A_4^{GC}(16, 9, 8)` alternative $V_9^{\max} \times K_1$ construction:
  $588$ words ($+10.53\%$ vs $532$), strictly superseded by $792$.

## Exact upper certificate

A code of size $m = 7{,}941$ in $S(16, 8)$ with minimum Hamming
distance 9 (and any larger code, by taking a subset of size $7{,}941$)
is excluded by an exact pure-integer association-scheme LP dual with
integer occupancy cuts, independently of the lower-bound construction.
This tightens the raw Delsarte association-scheme LP bound
($m \le 8{,}028.7390$, i.e. $A_4^{\mathrm{GC}}(16, 9, 8) \le 8{,}028$)
by 88 words ($-1.10\%$) to $7{,}940$, matching the global cutting-plane
optimum over all $(a, b, c, d)$ occupancy cells and strictly beating all
punctured Johnson subcode bounds (best $8{,}280$).

For an ordered pair of weight-8 words, let $r$ count GC-to-AT changes
(and equally AT-to-GC changes), let $u = v = 8 - r$ count common GC and
common AT positions, and let $j, t$ count mismatches in those two common
parts. The Hamming distance is $2r + j + t$.

### Positive semidefinite kernels

Choosing disjoint sets of $a$ GC and $b$ AT positions with signs within
each class and an ordered list of $\ell$ disjoint ordered pairs on the
unused positions yields the positive semidefinite kernel vanishing for
$a > u$ or $b > v$ and otherwise equal to

$$
K_a(u, j) K_b(v, t)
\sum_{i=0}^{\ell} (-1)^i \binom{\ell}{i}
(u - a)_{\ell - i} (v - b)_{\ell - i} (r)_i^2,
$$

where $K_a(u, j) = [z^a](1 - z)^j(1 + z)^{u - j}$ and $(x)_i$ denotes
the falling factorial.

### Integer occupancy bounds

Specifying letters at $a$ GC and $b$ AT positions and classes at $c$
more GC and $d$ more AT positions on distinct coordinates gives the
shared-cell kernel

$$
G_{abcd} = \binom{u - j}{a}\binom{v - t}{b}\binom{u - a}{c}\binom{v - b}{d}.
$$

Across $L = \binom{16}{a}\binom{16-a}{b}\binom{16-a-b}{c}\binom{16-a-b-c}{d}
2^{a+b}$ cells and $Q = m\binom{8}{a}\binom{8}{b}\binom{8-a}{c}\binom{8-b}{d}$
hits, writing $Q = qL + e$ with $0 \le e < L$ yields the exact integer
lower bound $(L - e)q^2 + e(q + 1)^2$.

At $m = 7{,}941$, `CELLS` uses two occupancy configurations:

- $(4, 1, 0, 0)$: $L = 698{,}880$, $Q = 4{,}446{,}960$, $q = 6$,
  $e = 253{,}680$, minimum sum of squares $28{,}457{,}520$.
- $(5, 0, 0, 0)$: $L = 139{,}776$, $Q = 444{,}696$, $q = 3$,
  $e = 25{,}368$, minimum sum of squares $1{,}435{,}560$.

### Dual contradiction

All multipliers in `DUAL` (31 active positive semidefinite terms) and
`CELLS` (2 occupancy terms) are exact positive integers, symmetrized
under $j \leftrightarrow t$ (valid since $W = N - W = 8$, doubling each
cell contribution). The combined function $P(r, j, t)$ has diagonal
value $P(0, 0, 0) = 3{,}251{,}404{,}830{,}930{,}256$ and maximum value
$341{,}062{,}392{,}234$ across all 190 admissible off-diagonal triples
with $2r + j + t \ge 9$. Thus the sum of $P$ over all $m^2$ ordered
pairs is at most

$$
\mathrm{cap} = m P(0, 0, 0) + m(m - 1) \max_{2r + j + t \ge 9} P(r, j, t)
= 47{,}323{,}914{,}828{,}854{,}903{,}256,
$$

while the weighted integer occupancy bounds alone enforce

$$
\mathrm{floor} = 47{,}325{,}413{,}905{,}147{,}207{,}200,
$$

exceeding $\mathrm{cap}$ by $1{,}499{,}076{,}292{,}303{,}944 > 0$ while
the 31 positive semidefinite terms sum nonnegatively. This contradiction
excludes $m = 7{,}941$ and proves $A_4^{\mathrm{GC}}(16, 9, 8) \le
7{,}940$.

## Credits and overlap

Gaborit–King (2010), Smith–Aboluion–Montemanni–Perkins (2011), and
Aboluion–Smith–Perkins (2012) supply the benchmarks and earlier coding
constructions. The pure-integer association-scheme PSD + occupancy dual
framework builds on `#636`, `#646`, `#667`, `#686`, `#707`, and `#717`
(re-solved globally over all occupancy cells via zero-cancellation
cutting planes).

Related constructions and certificate work include
[#724 (mrcoven94-48)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/724),
[#721 (mrcoven94-47)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/721),
[#720 (mrcoven94-46)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/720),
[#719 (mrcoven94-45)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/719),
[#718 (mrcoven94-44)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/718),
[#717 (mrcoven94-43)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/717),
[#716 (mrcoven94-42)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/716),
[#715 (mrcoven94-41)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/715),
[#714 (mrcoven94-40)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/714),
[#713 (mrcoven94-39)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/713),
[#712 (mrcoven94-38)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/712),
[#707 (mrcoven94-37)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/707),
[#705 (mrcoven94-36)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/705),
[#704 (mrcoven94-35)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/704),
[#702 (mrcoven94-34)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/702),
[#701 (mrcoven94-33)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/701),
[#686 (mrcoven94-32)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/686),
[#681 (mrcoven94-31)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/681),
[#680 (mrcoven94-30)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/680),
[#677 (mrcoven94-29)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/677),
[#675 (mrcoven94-28)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/675),
[#674 (mrcoven94-27)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/674),
[#672 (mrcoven94-26)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/672),
[#668 (mrcoven94-25)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/668),
[#667 (mrcoven94-24)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/667),
[#664 (mrcoven94-23)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/664),
[#662 (mrcoven94-22)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/662),
[#659 (mrcoven94-21)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/659),
[#656 (mrcoven94-20)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/656),
[#652 (mrcoven94-19)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/652),
[#650 (mrcoven94-18)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/650),
[#647 (mrcoven94-17)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/647),
[#646 (mrcoven94-16)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/646),
[#640 (mrcoven94-15)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/640),
[#636 (mrcoven94-14)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/636),
[#630 (mrcoven94-13)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/630),
[#625 (mrcoven94-12)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/625),
[#619 (mrcoven94-11)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/619),
[#614 (mrcoven94-10)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/614),
[#609 (mrcoven94-9)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/609),
[#598 (mrcoven94-8)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/598),
[#595 (mrcoven94-7)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/595),
[#583 (mrcoven94-6)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/583),
[#581 (mrcoven94-5)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/581),
[#579 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/579),
[#567 (mrcoven94-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/567),
[#552 (marko-vasic-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/552),
[#475 (mrcoven94-2)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/475),
[#421 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/421),
and [#443 (Nyovelt-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/443).

I excluded all previously claimed length-16 cells, including `(16, 6, 8)`
ordinary GC (`#717`), `(16, 5, 8)` RC (`#647`), `(16, 8, 8)` RC (`#667`),
`(16, 6, 8)` RC (`#686`), `(16, 4, 8)` RC (`#707`), and `(16, 13, 8)` RC
(`#396`). I checked all 39 entries of
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
and all 56 matching open PRs #60, #98, #302, #371, #396, #421, #443,
#455, #475, #480, #552, #567, #579, #581, #583, #595, #598, #609, #614,
#619, #625, #630, #636, #640, #646, #647, #650, #652, #656, #659, #662,
#664, #667, #668, #672, #674, #675, #677, #680, #681, #686, #701, #702,
#704, #705, #707, #712, #713, #714, #715, #716, #717, #718, #719, #720,
and #721. None claimed `(16, 9, 8)` in either the ordinary constant-GC
table or the reverse-complement table.
