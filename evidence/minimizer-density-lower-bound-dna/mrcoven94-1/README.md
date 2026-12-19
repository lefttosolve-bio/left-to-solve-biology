# Optimal forward sampling for four consecutive DNA 13-mers

For $(w,k)=(4,13)$, the scheme charges **5,052,902,704 of 17,179,869,184**
contexts. Its exact density is **315806419/1073741824**, attaining the
[Kille et al. lower bound](https://doi.org/10.1093/bioinformatics/btae736).
This certifies one case of Conjecture 1 for the uniform four-letter source.
The construction uses general forward offsets and requires no fixed order
on DNA 13-mers.

## How to sample

Given a 16-letter window, put a 1 at every occurrence of its least letter
under A < C < G < T. Put a 0 elsewhere. Read this mask as an integer with
the first position most significant. Return `TABLE[mask]` as the zero-based
start of the selected 13-mer. For example, a unique A at the left end
gives mask 32768 and offset 0. A unique A at the right end gives mask 1
and offset 3. The function `f(window)` implements this rule in `run.py`.

The table contains 65,536 unsigned bytes in increasing mask order. Entry
zero is used only for the binary check. The Python source stores the bytes
using XZ compression and Base85. The SHA-256 of the decompressed bytes is
`460a60275799f4e39fbdd1999c40ea2d584704c46cf81dc3c9448daf834866ac`.

## Why five charges suffice and are necessary

For a 17-letter context, let $a$ and $b$ denote the offsets in its prefix
and suffix of length 16. The change in absolute position is $J=1+b-a$.
A forward scheme has $J\ge 0$, and a charge occurs exactly when $J>0$.

Since 17 is prime, every nonconstant rotation class has 17 distinct
contexts. Around the class the offset differences telescope, so the
jumps sum to 17. Every jump is at most 4, hence at least five jumps
must be positive. Each constant context has jump 1. For alphabet size
$q$, the lower bound on the number of charges is therefore

$$q+5(q^{17}-q)/17.$$

First, apply the table to binary windows directly. For all 131,072 binary
contexts $x$, `check_binary()` tests the jump from the high 16 bits to the
low 16 bits. It checks the range and the two singleton entries, finds
38,552 charges, and independently visits all 7,710 nonconstant rotation
classes to check that each has exactly five charges.

Now mark every occurrence of the least letter of a nonconstant DNA
circle. If it occurs at least twice, all 16-letter windows contain it.
Their local masks agree with the circular marks, so their jumps equal
the binary jumps. If it occurs once, exactly one window misses it.
The preceding window starts with the mark and returns 0. The following
window ends with the mark and returns 3. For any offset $t$ in the
exceptional window, the incident jumps are $1+t$ and $4-t$. Both are
positive for every $t$ from 0 through 3, including the value at binary
mask zero. Replacing that value by the local result preserves both
charges. All other jumps agree with the binary ones. This proves
forwardness and tightness on every nonconstant DNA circle.

## Independent DNA count

Run `python3 -I run.py` with Python 3.12. The program uses the standard
library and takes about a second. It refuses optimized mode. The last
line gives the exact interval for `claim.json`.

Write a context as a first letter, a middle of length 15, and a last
letter. Number the letters 0 through 3. For middle minimum $m$ and
nonempty mask $B$, exactly $(3-m)^{15-\mathrm{popcount}(B)}$ middles
realize this pair. Marked letters equal $m$, and every other position
independently takes a larger letter. The count is one when all positions
are marked, including the case $m=3$.

For each positive-weight pair, `dna_histogram` visits all 16 endpoint
pairs. An endpoint below $m$ becomes the sole mark, an equal endpoint
adds its own mark, and a larger endpoint leaves only the middle marks.
These comparisons determine both offsets. Every context belongs to
exactly one such group, so testing its jump once and adding the exact
multiplicity accounts for every member.

| Jump | DNA contexts |
| ---: | ---: |
| 0 | 12,126,966,480 |
| 1 | 257,222,948 |
| 2 | 475,592,994 |
| 3 | 1,308,886,800 |
| 4 | 3,011,199,962 |

The checker verifies the middle count $4^{15}$, the full count $4^{17}$,
the sum of jumps $4^{17}$ and the charge identity $4+5(4^{17}-4)/17$.
It also compares the grouped histogram with direct enumeration of all
16,384 seven-letter strings for a small test rule. All counts use Python
integers and the density uses `Fraction`. There is no rounding or sampling
error.

## Construction and credit

A weighted reinsertion search on binary 13-mer orders gave an initial
table. We then changed offsets directly, trying five-charge patterns on
rotation classes and repairing shared windows. A local SAT search with
CaDiCaL resolved the remaining classes by expanding the neighborhood
when fixed boundary values conflicted. The table alone is sufficient to
reproduce the result. The checker has no solver dependency.

The least-letter lift and singleton argument build on
[PR #46](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/46).
[PR #83](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/83)
informed the weighted order search. [PR #107](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/107)
and [PR #407](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/407)
provided precedents for the binary construction, cycle repairs and exact
four-letter checks. Left to Solve desk note #3945 helped identify cases
already covered. The table here was generated for $(4,13)$.
