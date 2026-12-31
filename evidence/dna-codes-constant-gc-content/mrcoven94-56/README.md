# 396 ordinary constant-GC words at (16, 10, 8)

$$
396 \le A_4^{\mathrm{GC}}(16, 10, 8) \le 1{,}434.
$$

Each codeword has length 16 over `{A, C, G, T}` and contains exactly
eight GC letters (`C` or `G`), with pairwise Hamming distance at least
ten across all $\binom{396}{2} = 78{,}210$ unordered pairs. This claims
only the ordinary constant-GC cell $(16, 10, 8)$ (first table, no
reverse-complement constraint), more than doubling the published lower
bound (+123.73% over Gaborit–King 2010 and +138.55% over doubled
Aboluion–Smith–Perkins 2012) while cutting 30 below the raw Delsarte
association-scheme LP ceiling ($1{,}464 \to 1{,}434$, $-2.05\%$) via an
exact pure-integer PSD + occupancy dual certificate. The exact maximum
remains open.

| Benchmark | Previous lower bound | Added | Increase |
| --- | ---: | ---: | ---: |
| [Gaborit–King (2010), first table](https://rambutan.umassmed.edu/king/dnacodes.html) (incorporating [SAMP 2011](https://doi.org/10.1016/j.disc.2010.03.005)) | 177 | 219 | 123.73% |
| Doubled [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021) ($2 \times 83$) | 166 | 230 | 138.55% |

The June 23, 2010 Gaborit–King first table already incorporates the
constructions of Smith, Aboluion, Montemanni, and Perkins (2011,
*Discrete Mathematics* 311, 1207–1219) and records $177$ for
$A_4^{\mathrm{GC}}(16, 10, 8)$. Our witness extracts the exact weight-8
GC slice of an explicit 9-generator $\mathbb{F}_2$-additive
$(16, 2^9 = 512, 10)_4$ quaternary code (double the size of optimal
$\mathbb{F}_4$-linear $[16, 4, 10]_4$ codes!) whose GC-mask projection
is $W_8 = \langle U_7, \texttt{0x5555} \rangle$ (where $U_7$ is the
doubled binary $[8, 7, 2]_2$ code), concentrating 198 of 256 masks
($77.34\%$, a $3.94\times$ enrichment over the uniform weight-8 density
$\binom{16}{8}/2^{16} = 19.64\%$) at exact GC weight 8 and pairing each
mask with its Watson–Crick complement kernel $K_1 = \{\texttt{0x0000},
\texttt{0xFFFF}\}$ for $198 \times 2 = 396$ words.

## Reproduce and read the list

Run `python -I run.py > result.txt` in Python 3.12. The verifier takes
no input and uses standard-library exact integer arithmetic with zero
floating-point operations or true divisions (`/`). Its second line
matches `claim.json` byte-for-byte. Its first JSON line contains the
exact parameters, 9 hex generators, exact pairwise Hamming distance
histogram, exact upper-bound certificate metrics, and all 396 literal
16-character ASCII DNA strings directly under `"words"` (no compression
or custom decoder needed):

```python
import json

with open("result.txt") as f:
    record = json.loads(f.readline())
    claim = json.loads(f.readline())

words = record["words"]
assert len(words) == 396
assert claim == {"interval": [str(record["lower_bound"]), str(record["upper_bound"])]}
```

With only `run.py` mounted read-only, the official offline Docker
command (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1
--memory 2g --read-only`) ran in 5.583 s wall time on run 1 and 1.424 s
on run 2 (0.282 s inner Python time), peaked at 12,176 KiB (11.89 MiB)
process RSS, emitted 8,254 bytes of stdout, and produced byte-identical
output across both runs. Both `-O` and `-OO` exited with status 1 and
empty stdout. Static AST inspection confirmed zero float literals, zero
`float` references, zero `ast.Div` (`/`) nodes, and stdlib-only imports
(`functools`, `json`, `math`, `operator`).

Both `run.py` itself and an independent zero-assumption C++ brute-force
auditor (reading only line 1 of the Docker stdout) directly checked
length 16, alphabet `{A, C, G, T}`, exact GC weight 8, exact
distinctness across all 396 emitted ASCII strings, and the literal
character-by-character Hamming distance of all
$\binom{396}{2} = 78{,}210$ unordered pairs. Zero pairs had distance
below 10 (attaining exact minimum 10, e.g. `AAAACCATCCATGGCG` and
`AAAAGCGCCGCGTATA`). The code is an even-distance self-complementary
code whose pairwise distance distribution is palindromically symmetric
around 12 with only four distinct distances:

- $d = 10$: 26,240
- $d = 12$: 25,136
- $d = 14$: 26,240
- $d = 16$: 594

## Construction

Encode a length-16 DNA word by two 16-bit masks $(g, t)$ with letter
$2g_i + t_i$ in zero-based `ATCG` order at position
$i \in \{0, \dots, 15\}$, so $g_i = 1$ marks GC letters (`C` or `G`),
$t \mapsto t \oplus \texttt{0xFFFF}$ is Watson–Crick complementation,
and the DNA Hamming distance between $(g_1, t_1)$ and $(g_2, t_2)$
equals $\mathrm{wt}((g_1 \oplus g_2) \mathbin{\mathrm{OR}} (t_1 \oplus t_2))$.

### Additive $(16, 2^9 = 512, 10)_4$ code with $W_8 \times K_1$ GC concentration

Partition the 16 coordinate positions into eight disjoint adjacent pairs
$\{0, 1\}, \{2, 3\}, \dots, \{14, 15\}$. Let $U_7 \subset \mathbb{F}_2^{16}$
be the 7-dimensional doubled even-weight code $[8, 7, 2]_2^{\mathrm{dbl}}$
(every bit repeated on its pair, with even pair-weight), and adjoin the
alternating-pair vector $\texttt{0x5555}$ to form the 8-dimensional
binary subspace $W_8 = \langle U_7, \texttt{0x5555} \rangle$:

$$
G_{\mathrm{BASIS}} = (\texttt{0x000F}, \texttt{0x0033}, \texttt{0x00C3},
\texttt{0x0303}, \texttt{0x0C03}, \texttt{0x3003}, \texttt{0xC003},
\texttt{0x5555}).
$$

The 256 masks of $W_8$ decompose into two 128-mask cosets of $U_7$:

1. The shifted pair-balanced coset $\texttt{0x5555} + U_7$: every pair
   $\{2i, 2i+1\}$ holds `01` or `10`, so **all 128 masks** ($100\%$)
   have exact GC weight 8.
2. The unshifted doubled coset $U_7$: each pair holds `00` or `11`,
   contributing $\binom{8}{4} = 70$ weight-8 masks (plus 1 weight-0,
   28 weight-4, 28 weight-12, and 1 weight-16).

Together, $W_8$ contains $128 + 70 = 198$ weight-8 masks ($77.34\%$),
and every mask in $\texttt{0x5555} + U_7$ lies at exact Hamming distance
8 from every mask in $U_7$.

We first solved for a linear map $f|_{U_7} : U_7 \to \mathbb{F}_2^{16}$
with complement kernel $K_1 = \{\texttt{0x0000}, \texttt{0xFFFF}\}$ via
clause-weighted breakout local search (PAWS), yielding 256 weight-8
codewords on $\texttt{0x5555} + U_7$ at minimum distance 10. Exhaustive
enumeration of all $32{,}768$ complement-pair shifts for the 8th basis
vector $f(\texttt{0x5555})$ then revealed 30 exact algebraic lifts
(starting with $\texttt{0x005A}$) that simultaneously satisfy minimum
distance 10 across the entire $2^9 = 512$-word additive quaternary code
$C_{\mathrm{full}} = \{(g, f(g) \oplus k) : g \in W_8,\ k \in K_1\}$:

$$
F_{\mathrm{BASIS}} = (\texttt{0x62EF}, \texttt{0x54F4}, \texttt{0x17F3},
\texttt{0x81F8}, \texttt{0x98AF}, \texttt{0xBEC2}, \texttt{0xD34E},
\texttt{0x005A}).
$$

Restricting $C_{\mathrm{full}}$ to exact GC weight 8 yields
$198 \times 2 = 396$ codewords at minimum Hamming distance 10.
Exhaustive checks over all 128 cosets of $W_8$ in $\mathrm{RM}(3, 4)$
across all $32{,}768$ complement shifts, all 29 other algebraic lifts,
and 5,000,000 random augmentation trials across all 12,870 weight-8
masks found zero compatible extra words.

### Screening across remaining untouched ordinary $n = 16$ cells

Before locking `A_4^{GC}(16, 10, 8)`, I screened the remaining untouched
ordinary constant-GC cells of length 16 (excluding `(16, 6, 8)` in
`#717` and `(16, 9, 8)` in `#725`):

- **`A_4^{GC}(16, 10, 8)` (selected)**: $396$ vs $177$ GK / $166$
  ($2 \times$ ASP 2012) (**$+123.73\%$** / **$+138.55\%$**), paired with
  exact global occupancy-LP upper bound $1{,}434$ ($-30$ / $-2.05\%$
  below raw Delsarte LP $1{,}464$).
- `A_4^{GC}(16, 11, 8)`: $144$ vs $117$ GK / $136$ ($2 \times$ ASP 2012)
  ($+23.08\%$ / $+5.88\%$), CP upper bound $285$ ($-8$ vs LP $293$).
- `A_4^{GC}(16, 8, 8)`: $7{,}680$ from BCH $[16, 7, 8]_4$ (= $2 \times$
  `#667`, $+14.97\%$ vs GK $6{,}680$); strictly 2-dominating maximal in
  $\mathrm{RM}(2, 4) / \mathrm{RM}(1, 4)$ under the BCH linear map.
- `A_4^{GC}(16, 7, 8)`: $27{,}840$ from BCH $[16, 8, 7]_4$ (= GK 2010);
  strictly maximal over all $1{,}024 \times 2{,}048$ blocks of
  $\mathrm{RM}(3, 4) / \mathrm{RM}(1, 4)$ under the BCH linear map.

## Exact upper certificate

A code of size $m = 1{,}435$ in $S(16, 8)$ with minimum Hamming
distance 10 (and any larger code, by taking a subset of size $1{,}435$)
is excluded by an exact pure-integer association-scheme LP dual with
integer occupancy cuts, independently of the lower-bound construction.
This tightens the raw Delsarte association-scheme LP bound
($m \le 1{,}464.6376$, i.e. $A_4^{\mathrm{GC}}(16, 10, 8) \le 1{,}464$)
by 30 words ($-2.05\%$) to $1{,}434$, matching the global cutting-plane
optimum over all $(a, b, c, d)$ occupancy cells and strictly beating all
punctured Johnson subcode bounds (best $1{,}464 = 4 \times 366$).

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

At $m = 1{,}435$, `CELLS` uses two occupancy configurations:

- $(3, 1, 0, 0)$: $L = 116{,}480$, $Q = 642{,}880$, $q = 5$,
  $e = 60{,}480$, minimum sum of squares $3{,}577{,}280$.
- $(4, 0, 0, 0)$: $L = 29{,}120$, $Q = 100{,}450$, $q = 3$,
  $e = 13{,}090$, minimum sum of squares $353{,}710$.

### Dual contradiction

All multipliers in `DUAL` (19 active positive semidefinite terms) and
`CELLS` (2 occupancy terms) are exact positive integers, symmetrized
under $j \leftrightarrow t$ (valid since $W = N - W = 8$, doubling each
cell contribution). The combined function $P(r, j, t)$ has diagonal
value $P(0, 0, 0) = 325{,}140{,}477{,}665{,}336$ and maximum value
$200{,}838{,}016{,}010$ across all 162 admissible off-diagonal triples
with $2r + j + t \ge 10$. Thus the sum of $P$ over all $m^2$ ordered
pairs is at most

$$
\mathrm{cap} = m P(0, 0, 0) + m(m - 1) \max_{2r + j + t \ge 10} P(r, j, t)
= 879{,}859{,}046{,}414{,}975{,}060,
$$

while the weighted integer occupancy bounds alone enforce

$$
\mathrm{floor} = 879{,}894{,}937{,}547{,}951{,}080,
$$

exceeding $\mathrm{cap}$ by $35{,}891{,}132{,}976{,}020 > 0$ while the
19 positive semidefinite terms sum nonnegatively. This contradiction
excludes $m = 1{,}435$ and proves $A_4^{\mathrm{GC}}(16, 10, 8) \le
1{,}434$.

## Credits and overlap

Gaborit–King (2010), Smith–Aboluion–Montemanni–Perkins (2011), and
Aboluion–Smith–Perkins (2012) supply the benchmarks and earlier coding
constructions. The PAWS additive weight-8 slicing approach builds on
`#725 (mrcoven94-49)`, and the pure-integer association-scheme PSD +
occupancy dual framework builds on `#636`, `#646`, `#667`, `#686`,
`#707`, `#717`, and `#725` (re-solved globally over all occupancy cells
via zero-cancellation cutting planes).

Related constructions and certificate work include
[#733 (mrcoven94-55)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/733),
[#732 (mrcoven94-54)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/732),
[#731 (mrcoven94-53)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/731),
[#729 (mrcoven94-52)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/729),
[#728 (mrcoven94-51)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/728),
[#727 (mrcoven94-50)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/727),
[#725 (mrcoven94-49)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/725),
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
ordinary GC (`#717`), `(16, 9, 8)` ordinary GC (`#725`), `(16, 5, 8)` RC
(`#647`), `(16, 8, 8)` RC (`#667`), `(16, 6, 8)` RC (`#686`),
`(16, 4, 8)` RC (`#707`), and `(16, 13, 8)` RC (`#396`). I checked all
39 entries of
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
and all 63 matching open PRs #60, #98, #302, #371, #396, #421, #443,
#455, #475, #480, #552, #567, #579, #581, #583, #595, #598, #609, #614,
#619, #625, #630, #636, #640, #646, #647, #650, #652, #656, #659, #662,
#664, #667, #668, #672, #674, #675, #677, #680, #681, #686, #701, #702,
#704, #705, #707, #712, #713, #714, #715, #716, #717, #718, #719, #720,
#721, #724, #725, #727, #728, #729, #731, and #732. None claimed
`(16, 10, 8)` in either the ordinary constant-GC table or the
reverse-complement table.
