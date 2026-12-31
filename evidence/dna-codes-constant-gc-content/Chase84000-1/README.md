# Exact determination: $A_4^{mathrm{GC}}(19, 15, 9) = 19$

**Result.** $A_4^{mathrm{GC}}(19, 15, 9) = 19$, certified interval `["19", "19"]`.

This closes the open cell $(n, d, w) = (19, 15, 9)$ in the first
[Gaborit–King DNA code table](https://rambutan.umassmed.edu/king/dnacodes.html)
(ordinary constant-GC codes, no reverse-complement constraint, last updated 23 June 2010), where
row $n = 19$, column $d = 15$ is listed as `17 m` (without an optimality mark). This cell was not
updated in [owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026). Note that this is
the ordinary constant-GC table $A_4^{mathrm{GC}}(19, 15, 9)$, distinct from the reverse-complement
table $A_4^{mathrm{GC,RC}}(19, 15, 9)$.

| Source for $A_4^{mathrm{GC}}(19, 15, 9)$ | Lower bound | Upper bound |
| --- | ---: | ---: |
| Gaborit–King table (23 June 2010), entry `17 m` | 17 | open |
| This submission | **19** | **19** |

## 1. Lower bound: $A_4^{mathrm{GC}}(19, 15, 9) ge 19$

The 19 codewords are the full cyclic orbit under $mathbb{Z}_{19}$ of the generator word
`AATGCCGCTTACTTGAGAC`:

```text
AATGCCGCTTACTTGAGAC  ACAATGCCGCTTACTTGAG  ACTTGAGACAATGCCGCTT
AGACAATGCCGCTTACTTG  ATGCCGCTTACTTGAGACA  CAATGCCGCTTACTTGAGA
CCGCTTACTTGAGACAATG  CGCTTACTTGAGACAATGC  CTTACTTGAGACAATGCCG
CTTGAGACAATGCCGCTTA  GACAATGCCGCTTACTTGA  GAGACAATGCCGCTTACTT
GCCGCTTACTTGAGACAAT  GCTTACTTGAGACAATGCC  TACTTGAGACAATGCCGCT
TGAGACAATGCCGCTTACT  TGCCGCTTACTTGAGACAA  TTACTTGAGACAATGCCGC
TTGAGACAATGCCGCTTAC
```

`run.py` checks directly using exact integer and string operations that:
- all 19 words are distinct,
- every word has length 19 over `{A, C, G, T}`,
- every word contains exactly 9 letters in `{C, G}`, and
- all $inom{19}{2} = 171$ unordered pairs have Hamming distance $ge 15$ (in fact, all 171 pairs
  have Hamming distance exactly 15, so the code is equidistant).

## 2. Upper bound: $A_4^{mathrm{GC}}(19, 15, 9) le 19$

Suppose for contradiction that a constant-GC code $C$ with parameters $(n, d, w) = (19, 15, 9)$ has
$M = 20$ codewords. Since any two distinct codewords have Hamming distance $ge 15$, they agree in
at most $n - d = 4$ coordinate positions. Summing over all $inom{20}{2} = 190$ unordered pairs gives
an upper bound on total coordinate agreements:

$$	ext{total agreements} le (19 - 15)inom{20}{2} = 4 cdot 190 = 760.$$

On the other hand, in each column $p in {1, dots, 19}$ with letter counts $(a_p, t_p, c_p, g_p)$
satisfying $a_p + t_p + c_p + g_p = 20$, the number of agreeing pairs in column $p$ is
$inom{a_p}{2} + inom{t_p}{2} + inom{c_p}{2} + inom{g_p}{2}$, and the total number of
`{C, G}` letters across all 19 columns is $sum_{p=1}^{19} (c_p + g_p) = 20 cdot 9 = 180$.

`min_agreements_dp(20, 19, 9)` in `run.py` enumerates all nonnegative integer quadruples
$(a, t, c, g)$ summing to 20 to obtain the exact minimum agreements for each column GC count
$g in {0, dots, 20}$, and runs an exact integer dynamic program over all 19 columns to compute
the global minimum of total agreements subject to $sum (c_p + g_p) = 180$. This exact minimum is
$770$ (achieved by 9 columns with counts $(5,5,5,5)$ giving 40 agreements each and 10 columns with
counts $(5,6,4,5)$ giving 41 agreements each: $9 cdot 40 + 10 cdot 41 = 770$).

Since $770 > 760$, no 20-word code exists, proving $A_4^{mathrm{GC}}(19, 15, 9) le 19$.

## 3. Error analysis

All computations in `run.py` use Python's arbitrary-precision exact integers and exact character
equality, with zero floating-point arithmetic, zero randomization, and zero external dependencies.
There is no numerical or approximation error; the interval `["19", "19"]` is exact.
