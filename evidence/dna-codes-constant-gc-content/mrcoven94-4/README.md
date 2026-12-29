# A 24-word ordinary constant-GC code at (18, 14, 9)

The certified interval is $24 \le A_4^{\mathrm{GC}}(18,14,9) \le 28$.
The new result is the lower bound of 24, up from 20 in the
[Gaborit–King table of June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html).
The ordinary GC table lists $20^v$ at row 18, column 14, without an
optimality mark. The superscript credits Montemanni and Smith.
None of the 39 entries in the [October 2026 update by owhs](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
covers this cell. The reverse-complement condition does not apply here.

The upper endpoint is the standard column bound. The unrestricted
maximum remains open. We also show that 27 cannot be the maximum and
that 24 is optimal among codes invariant under the particular shift below.

## Construction

Split a word into a block of 12 letters and a block of six. Let $T$
rotate each block one step left, complementing the letter that wraps
around in the second block only. Complementation exchanges A with T
and C with G. Apply $T^j$ for $0 \le j < 12$ to each of these seeds.

```text
TGGCGCTTACTT GTGCAT
CCGAGAATGCAA AGCTTC
```

I found the seeds by local search, changing letters within a GC or AT
class or exchanging two positions. The objective penalized squared
shortfalls below distance 14 among the generated words. The proof
uses only the resulting seeds.

The shift preserves GC weight and Hamming distance. The verifier
generates the two orbits, checks that both return after 12 steps, and
checks the entire list for distinctness, length 18, alphabet and
exactly nine C or G letters per word. Direct comparison of all 276
unordered pairs gives 264 at distance 14 and 12 at distance 16.

Each column contains six copies of each letter. Any additional word
would have $18\cdot6=108$ agreements with the existing rows in total.
It could have at most $24\cdot4=96$ if all distances were at least 14.
Thus a larger code would have to change the construction.

## Upper bound and the case of 27 words

For $m$ rows, let $S$ count agreements over all unordered pairs.
Each pair agrees in at most four places. A column with letter counts
$h=(a,c,g,t)$ contributes $P(h)=\sum_i\binom{h_i}{2}$ to $S$.
The verifier enumerates all $\binom{m+3}{3}$ nonnegative histograms
of total $m$. The minimum is a dual certificate for the column
counting bound since each of the 18 columns costs at least this much.

| Rows | Minimizing counts, sorted | Minimum per column | Lower bound on S | Pair cap on S |
| ---: | --- | ---: | ---: | ---: |
| 29 | 7, 7, 7, 8 | 91 | 1638 | 1624 |
| 28 | 7, 7, 7, 7 | 84 | 1512 | 1512 |
| 27 | 6, 7, 7, 7 | 78 | 1404 | 1404 |

The first line excludes every 29-row subset. In either equality
case every column minimizes and every pair agrees exactly four times.

With 27 rows, form a new word by taking the unique letter occurring
six times in each column. This brings each letter count to seven, so
the new word has $18\cdot14-27\cdot9=9$ GC letters. If an existing
row matches it in $t$ places, that row has $5t+6(18-t)$ agreements
with the other 26 old rows. This equals $26\cdot4$, forcing $t=4$.
The new word is therefore at distance 14 from every old word. Every
27-word code extends to 28.

## Optimality under the specified shift

Suppose a code is closed under $T$. Since $T^{12}$ is the identity
and $T^6$ complements every letter in the second block, a word's
period divides 12 and cannot divide six. All orbits have size 4 or
12. The only possible total above 24 and at most 28 is 28. This
would require a four-word orbit, since 12 does not divide 28.

Choose two different words from that orbit. Both are fixed by $T^4$.
Its position permutation consists of six cycles of length three.
At any position the same letter bijection acts on both words, so
disagreement is constant along each cycle. Their distance must be
divisible by three, contradicting the required distance 14 at size 28.
The shift hypothesis is essential to this argument.

## Replay and credits

Run `python3 -I run.py` with Python 3.12. The first output line gives
the table, parameters and explicit words. The last line is
`{"interval": ["24", "28"]}`. All calculations are exact integers
using the standard library. Optimized execution is rejected. The
checker needs no search software, network, input files or tolerances.

The column argument follows [King, Theorem 4](https://arxiv.org/abs/math/0306197).
Earlier certificates for the same benchmark include
[#475 (mrcoven94-2)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/475)
and [#480 (Faisven22-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/480)
for ordinary GC codes, and
[#567 (mrcoven94-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/567),
[#552 (marko-vasic-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/552)
and [#421 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/421)
for reverse-complement codes. These informed the construction and
verification approach. No earlier certificate is needed for replay.
