# 144 ordinary constant-GC words at (16, 11, 8)

$$
144 \le A_4^{\mathrm{GC}}(16, 11, 8) \le 285.
$$

Each codeword has length 16 over `{A, C, G, T}` and contains exactly
eight GC letters (`C` or `G`), with pairwise Hamming distance at least
eleven across all $\binom{144}{2} = 10{,}296$ unordered pairs. This
claims only the ordinary constant-GC cell $(16, 11, 8)$ (first table,
no reverse-complement constraint), beating both published benchmarks
(+23.08% over Gaborit–King 2010 / SAMP 2011 and +5.88% over doubled
Aboluion–Smith–Perkins 2012) while cutting 8 below the raw Delsarte
association-scheme LP ceiling ($293 \to 285$, $-2.73\%$) via an exact
pure-integer PSD + occupancy dual certificate. The certified lower bound
reaches $50.53\%$ of the certified upper bound (ratio $1.98\times$); the
exact maximum remains open.

| Benchmark | Previous lower bound | Added | Increase |
| --- | ---: | ---: | ---: |
| [Gaborit–King (2010), first table](https://rambutan.umassmed.edu/king/dnacodes.html) (incorporating [SAMP 2011](https://doi.org/10.1016/j.disc.2010.03.005)) | 117 | 27 | 23.08% |
| Doubled [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021) ($2 \times 68$) | 136 | 8 | 5.88% |

The June 23, 2010 Gaborit–King first table incorporates Smith, Aboluion,
Montemanni, and Perkins (2011, *Discrete Mathematics* 311, 1207–1219)
and records $117$ for $A_4^{\mathrm{GC}}(16, 11, 8)$, while doubling the
reverse-complement entry $A_4^{\mathrm{GC,RC}}(16, 11, 8) \ge 68$ of
Aboluion–Smith–Perkins (2012, Table 8) yields $136$. Our witness
extracts the exact weight-8 GC slice of the affine coset
$C_{\mathrm{ovoid}} + \omega \cdot \mathbf{1}_{\mathbb{F}_2^2}$ of the
Griesmer-optimal $[16, 4, 11]_4$ $\mathbb{F}_4$-linear code obtained by
puncturing the 17-point elliptic quadric ovoid $Q^-(3, 4)$ in
$\mathrm{PG}(3, 4)$ at its point at infinity. Under the canonical
identification $\mathbb{F}_4 = \{0, 1, \omega, \omega^2\} \to
\{\texttt{A}, \texttt{T}, \texttt{C}, \texttt{G}\}$, shifting by
$\omega$ on the 4-point affine subfield $\mathbb{F}_2^2 \subset
\mathbb{F}_4^2$ (mask `0x0033`) concentrates 144 of 256 codewords
($56.25\%$, a $2.86\times$ enrichment over the uniform weight-8 density
$\binom{16}{8}/2^{16} = 19.64\%$) at exact GC weight 8.

## Reproduce and read the list

Run `python -I run.py > result.txt` in Python 3.12. The verifier takes
no input and uses standard-library exact integer arithmetic with zero
floating-point operations or true divisions (`/`). Its second line
matches `claim.json` byte-for-byte. Its first JSON line contains the
exact parameters, the four $\mathbb{F}_4$ generator rows, the parent
code weight distribution, the exact pairwise Hamming distance histogram,
the exact upper-bound certificate metrics, and all 144 literal
16-character ASCII DNA strings directly under `"words"` (no compression
or custom decoder needed):

```python
import json

with open("result.txt") as f:
    record = json.loads(f.readline())
    claim = json.loads(f.readline())

words = record["words"]
assert len(words) == 144
assert claim == {"interval": [str(record["lower_bound"]), str(record["upper_bound"])]}
```

With only `run.py` mounted read-only, the official offline Docker
command (`lts-biology-run:ba0c7bb96b07`, `--network none --cpus 1
--memory 2g --read-only`) ran in 1.180 s wall time on run 1 and 0.869 s
on run 2 (0.0477 s inner Python time), peaked at 11,792 KiB (11.52 MiB)
process RSS, emitted 3,583 bytes of stdout, and produced byte-identical
output across both runs. Both `-O` and `-OO` exited with status 1 and
empty stdout. Static AST inspection confirmed zero float literals, zero
`float` references, zero `ast.Div` (`/`) nodes, and stdlib-only imports
(`functools`, `json`, `math`, `operator`).

Both `run.py` itself and an independent zero-assumption C++20
brute-force auditor (reading only line 1 of the Docker stdout) directly
checked length 16, alphabet `{A, C, G, T}`, exact GC weight 8, exact
distinctness across all 144 emitted ASCII strings, and the literal
character-by-character Hamming distance of all
$\binom{144}{2} = 10{,}296$ unordered pairs. Zero pairs had distance
below 11 (attaining exact minimum 11, e.g. `AACCCCAATTTTGGGG` and
`AAGGAGCTTACGTGGT`). The code is both Watson–Crick self-complementary
($144/144$ closed under $\texttt{A} \leftrightarrow \texttt{T}$,
$\texttt{C} \leftrightarrow \texttt{G}$) and **strictly
distance-invariant** — every codeword has the exact same neighbor
profile $(d_{11}=72,\ d_{12}=44,\ d_{15}=24,\ d_{16}=3)$, giving only
four pairwise distances across all 10,296 unordered pairs:

- $d = 11$: 5,184
- $d = 12$: 3,168
- $d = 15$: 1,728
- $d = 16$: 216

## Construction

### Punctured elliptic quadric ovoid $Q^-(3, 4)$ in $\mathrm{PG}(3, 4)$

Let $\mathbb{F}_4 = \{0, 1, \omega, \omega^2\}$ with $\omega^2 + \omega
+ 1 = 0$, encoded as integers `0, 1, 2, 3` with XOR addition and
multiplication table `MUL4`. The quadratic form
$q(x, y) = x^2 + xy + \omega y^2$ is irreducible over $\mathbb{F}_4$,
so the projective quadric $z_0 z_1 + q(x, y) = 0$ in $\mathrm{PG}(3, 4)$
is the 17-point elliptic quadric ovoid $Q^-(3, 4)$ consisting of the
point at infinity $[0 : 1 : 0 : 0]$ together with the 16 affine points
$[1 : q(x, y) : x : y]$ for $(x, y) \in \mathbb{F}_4^2$.

Indexing the 16 coordinates by $\mathrm{col} = 4x + y \in \{0, \dots,
15\}$, the four affine coordinate functions form the $4 \times 16$
generator matrix of the punctured ovoid code $C_{\mathrm{ovoid}}$:

$$
f_{a,b,u,v}(x, y) = a + b(x^2 + xy + \omega y^2) + ux + vy
\qquad (a, b, u, v \in \mathbb{F}_4).
$$

Every hyperplane of $\mathrm{PG}(3, 4)$ intersects the 17-point ovoid in
either 1 point (tangent plane) or $4 + 1 = 5$ points (secant plane).
Deleting the point at infinity leaves 0, 1, 4, or 5 affine zeros per
nonzero codeword, so $C_{\mathrm{ovoid}}$ is a Griesmer-optimal
$[16, 4, 11]_4$ $\mathbb{F}_4$-linear code of 256 words with exact
weight enumerator
$W(z) = 1 + 144z^{11} + 60z^{12} + 48z^{15} + 3z^{16}$.

### Isometric $\mathbb{F}_2^2$ coset shift and GC concentration

Map $\mathbb{F}_4 \to \{\texttt{A}, \texttt{T}, \texttt{C}, \texttt{G}\}$
via $0 \mapsto \texttt{A},\ 1 \mapsto \texttt{T},\ \omega \mapsto
\texttt{C},\ \omega^2 \mapsto \texttt{G}$, so GC letters are precisely
elements with nonzero $\omega$-bit (`s >= 2`) and adding $1 \in
\mathbb{F}_4$ uniformly across all 16 coordinates is Watson–Crick
complementation ($\texttt{A} \leftrightarrow \texttt{T}$,
$\texttt{C} \leftrightarrow \texttt{G}$). Projecting $C_{\mathrm{ovoid}}$
onto its GC-mask bit yields the 7-dimensional binary extended BCH code
$[16, 7, 6]_2$ with complement kernel $K_1 = \{\texttt{0x0000},
\texttt{0xFFFF}\}$.

Adding the constant vector $\omega \cdot \mathbf{1}_{\mathbb{F}_2^2}$
(mask `G_SHIFT = 0x0033`, flipping $\{\texttt{A}, \texttt{T}\}
\leftrightarrow \{\texttt{C}, \texttt{G}\}$ on the four subfield points
$(x, y) \in \{0, 1\}^2$, i.e. coordinates `{0, 1, 4, 5}`) is an isometry
of Hamming distance on $\mathbb{F}_4^{16}$ whose GC-mask coset
$\texttt{0x0033} + [16, 7, 6]_2$ attains the exact maximum weight-8
occupancy of 72 masks. Pairing each mask with its Watson–Crick
complement kernel $K_1$ yields $72 \times 2 = 144$ codewords at exact GC
weight 8 and minimum Hamming distance 11.

Note that for any self-complementary $K_1$-closed code at $d = 11$, two
distinct GC masks at binary distance $d_g$ satisfy
$d(w_1, w_2) + d(w_1, \overline{w_2}) = 16 + d_g$, so $d_g \le 4$ forces
$\min \le 10 < 11$; thus the GC-mask projection must have minimum
distance $d_g \ge 6$, where $[16, 7, 6]_2$ is optimal. Exhaustive search
over all 48 weight-8 masks at $d_g \ge 6$ from this code across all
$32{,}768$ complement pairs ($1{,}572{,}864$ candidates), 8,000,000
random word-level augmentation trials, and 40,000,000-step 1-for-2 local
search steps found zero strictly larger codes.

### Screening across remaining untouched ordinary $n = 16$ cells

Before locking `A_4^{GC}(16, 11, 8)`, I screened all six remaining
untouched ordinary constant-GC cells of length 16 (excluding
`(16, 6, 8)` in `#717`, `(16, 9, 8)` in `#725`, and `(16, 10, 8)` in
`#734`):

- **`A_4^{GC}(16, 11, 8)` (selected)**: $144$ vs $117$ GK / $136$
  ($2 \times$ ASP 2012) (**$+23.08\%$** / **$+5.88\%$**), paired with
  exact global occupancy-LP upper bound $285$ ($-8$ / $-2.73\%$ below
  raw Delsarte LP $293$).
- `A_4^{GC}(16, 8, 8)`: $7{,}680$ from BCH $[16, 7, 8]_4$ (= $2 \times$
  `#667`, $+0\%$ over doubling our own RC record).
- `A_4^{GC}(16, 7, 8)`: $27{,}840$ from BCH $[16, 8, 7]_4$ (= GK 2010,
  $+0\%$).
- `A_4^{GC}(16, 5, 8)`: GK $414{,}720$, $2 \times$ `#647` $= 422{,}656$;
  structured additive coset lifts did not surpass $422{,}656$.
- `A_4^{GC}(16, 4, 8)`: GK $6{,}589{,}440$ (= $2 \times$ `#707`);
  proved `rank(B) = 5` ($k = 2$) algebraically infeasible via weight-3
  collision, capping $k = 1$ below $+6.7\%$.
- `A_4^{GC}(16, 12, 8)`: GK $60$ vs raw LP $62$ ($\le +3.3\%$).

## Exact upper certificate

A code of size $m = 286$ in $S(16, 8)$ with minimum Hamming distance 11
(and any larger code, by taking a subset of size $286$) is excluded by
an exact pure-integer association-scheme LP dual with integer occupancy
cuts, independently of the lower-bound construction. This tightens the
raw Delsarte association-scheme LP bound ($m \le 293.6441$, i.e.
$A_4^{\mathrm{GC}}(16, 11, 8) \le 293$) by 8 words ($-2.73\%$) to $285$,
matching the global cutting-plane optimum over all $(a, b, c, d)$
occupancy cells and improving sharply on all punctured Johnson subcode
bounds (best $325$, via $A_4^{\mathrm{GC}}(14, 11, 6) \le 19$).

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

At $m = 286$, `CELLS` uses two occupancy configurations:

- $(2, 1, 0, 0)$: $L = 13{,}440$, $Q = 64{,}064$, $q = 4$,
  $e = 10{,}304$, minimum sum of squares $307{,}776$.
- $(3, 0, 0, 0)$: $L = 4{,}480$, $Q = 16{,}016$, $q = 3$,
  $e = 2{,}576$, minimum sum of squares $58{,}352$.

### Dual contradiction

All multipliers in `DUAL` (10 active positive semidefinite terms) and
`CELLS` (2 occupancy terms) are exact positive integers, symmetrized
under $j \leftrightarrow t$ (valid since $W = N - W = 8$, doubling each
cell contribution). The combined function $P(r, j, t)$ has diagonal
value $P(0, 0, 0) = 325{,}140{,}479{,}982{,}840$ and maximum value
$1{,}010{,}275{,}966{,}668$ across all 132 admissible off-diagonal
triples with $2r + j + t \ge 11$. Thus the sum of $P$ over all $m^2$
ordered pairs is at most

$$
\mathrm{cap} = m P(0, 0, 0) + m(m - 1) \max_{2r + j + t \ge 11} P(r, j, t)
= 175{,}337{,}771{,}318{,}200{,}920,
$$

while the weighted integer occupancy bounds alone enforce

$$
\mathrm{floor} = 175{,}370{,}436{,}421{,}401{,}088,
$$

exceeding $\mathrm{cap}$ by $32{,}665{,}103{,}200{,}168 > 0$ while the
10 positive semidefinite terms sum nonnegatively. This contradiction
excludes $m = 286$ and proves $A_4^{\mathrm{GC}}(16, 11, 8) \le 285$.

## Credits and overlap

Gaborit–King (2010), Smith–Aboluion–Montemanni–Perkins (2011), and
Aboluion–Smith–Perkins (2012) supply the benchmarks and earlier coding
constructions. The pure-integer association-scheme PSD + occupancy dual
framework builds on `#636`, `#646`, `#667`, `#686`, `#707`, `#717`,
`#725`, and `#734` (re-solved globally over all occupancy cells via
zero-cancellation cutting planes).

Related constructions and certificate work include
[#741 (mrcoven94-60)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/741),
[#740 (mrcoven94-59)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/740),
[#739 (mrcoven94-58)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/739),
[#738 (mrcoven94-57)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/738),
[#734 (mrcoven94-56)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/734),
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
ordinary GC (`#717`), `(16, 9, 8)` ordinary GC (`#725`), `(16, 10, 8)`
ordinary GC (`#734`), `(16, 5, 8)` RC (`#647`), `(16, 8, 8)` RC
(`#667`), `(16, 6, 8)` RC (`#686`), `(16, 4, 8)` RC (`#707`), and
`(16, 13, 8)` RC (`#396`). I checked all 39 entries of
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
and all 68 matching open PRs #60, #98, #302, #371, #396, #421, #443,
#455, #475, #480, #552, #567, #579, #581, #583, #595, #598, #609, #614,
#619, #625, #630, #636, #640, #646, #647, #650, #652, #656, #659, #662,
#664, #667, #668, #672, #674, #675, #677, #680, #681, #686, #701, #702,
#704, #705, #707, #712, #713, #714, #715, #716, #717, #718, #719, #720,
#721, #724, #725, #727, #728, #729, #731, #732, #733, #734, #738, #739,
and #740. None claimed `(16, 11, 8)` in either the ordinary constant-GC
table or the reverse-complement table.
