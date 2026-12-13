# Nineteen words are optimal for ordinary GC(19, 15, 9)

The certified interval for $A_4^{\mathrm{GC}}(19,15,9)$ is `["19", "19"]`.
This is the ordinary constant-GC table. It imposes no reverse-complement
constraint.

The [Gaborit and King table](https://rambutan.umassmed.edu/king/dnacodes.html)
lists 17 with superscript m at row 19, column 15. The
[October 2026 update](https://github.com/owhs/DNA_GC_codes_2026/tree/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853)
has no entry for this cell. The construction raises that lower bound by
two and attains the upper bound from the column counting method of
[King, Theorem 4](https://arxiv.org/abs/math/0306197).

## Construction

Take all 19 cyclic left shifts of `ACTCGACGTTTGGAGACTA`, including shift
zero. The seed contains five A, four C, five G and five T. Each nonzero
shift agrees with the seed in exactly four places. Rotating any pair
back by the first shift preserves distance, so all distinct shifts have
distance 15.

I found the seed by shuffling this multiset of letters and testing
agreement counts at shifts 1 through 9. The opposite shifts have the
same counts. The search is unnecessary for verification. The full list
is in `WORDS` in `run.py`. The program checks distinctness, length,
alphabet, GC weight and the rotation formula, then computes all 171
pairwise Hamming distances directly.

## Exact upper certificate

From any code of size at least 20, choose 20 words. Let $S$ count
agreements summed over unordered pairs and coordinates. Each pair
agrees at most four times, so $S \le 4\binom{20}{2}=760$.

For a column histogram $h=(a,c,g,t)$ of total 20, put
$P(h)=\sum_{k\in h}\binom{k}{2}$, counting all four entries with
multiplicity, and $G(h)=c+g$. These count agreeing pairs and GC
entries in that column. The checker enumerates all $\binom{23}{3}=1771$
histograms by choosing A, C and G counts successively from the
remaining total and assigning the remainder to T. It verifies

$$P(h)+G(h)\ge 50.$$

This is an integer LP dual certificate. In the relaxation minimizing
$\sum_h P(h)x_h$ over nonnegative histogram frequencies with
$\sum_h x_h=19$ and $\sum_h G(h)x_h=180$, the two dual multipliers
are $50$ and $-1$. Every putative code gives feasible frequencies,
since each of its 20 rows has GC weight nine. Thus

$$S\ge 50\cdot19-20\cdot9=770>760.$$

This rules out the subset and hence every code of size above 19.
The inequality can also be checked by hand. Twice its slack equals

$$
(a-5)(a-6)+(t-5)(t-6)+(c-4)(c-5)+(g-4)(g-5),
$$

a sum of products of consecutive integers, all nonnegative.

## Replay and error analysis

Run `python3 -I run.py` with Python 3.12. The only output is
`{"interval": ["19", "19"]}`. All counts and comparisons use exact
integers. There is no rounding, solver tolerance, random sampling or
external data in the verification. Failed checks raise exceptions even
when Python optimization is enabled.
