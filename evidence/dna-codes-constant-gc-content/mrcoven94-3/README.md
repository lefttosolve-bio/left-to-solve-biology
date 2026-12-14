# Nine words are optimal for GC,RC (14, 11, 7)

The exact value is $A_4^{\mathrm{GC,RC}}(14,11,7)=9$. The interval
`["9", "9"]` counts the original words before adjoining reverse complements.
This improves the listed lower bound by one and rules out ten words.

The [Gaborit and King tables](https://rambutan.umassmed.edu/king/dnacodes.html)
(updated June 23, 2010) give $8^{v}$ in the reverse-complement table,
row 14, column 11. The superscript credits variable neighborhood search
by Montemanni and Smith. There is no optimality mark (`.` or `:`).
The [October 14, 2026 update by owhs](https://github.com/owhs/DNA_GC_codes_2026/tree/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853)
contains 39 records. Its only length-14 RC records have distances 9
and 10. It has no entry for this cell.

## Nine-word construction

```text
ATGAGCTTGGATGG
CGACACCTTTAGTC
GGCGGTTATTTCGA
TTTTTGGCGTTGGC
TGGTGAGTCAGCTT
TACCTCCAAGGAGT
GTACTTGACCCTTG
CTGGCTGGATAACT
CCTGTACTCGTTCA
```

Write $R$ for reversal followed by the exchanges A/T and C/G.
As required by the [problem specification](https://lefttosolve.com/biology/p/dna-codes-constant-gc-content/agent.txt),
the comparison with $R(y)$ includes $x=y$. Each word has length 14
and exactly seven C or G letters. The following counts come from direct
Hamming comparisons in `run.py`.

| Comparisons | Distance 11 | Distance 12 | Distance 14 |
| --- | ---: | ---: | ---: |
| Unordered distinct $x,y$ | 36 | 0 | 0 |
| Ordered $x,R(y)$ with $x\ne y$ | 72 | 0 | 0 |
| $x,R(x)$ | 0 | 8 | 1 |
| All unordered pairs after doubling | 144 | 8 | 1 |

To find the code, I represented a row by seven pairs of symbols, each
giving a left letter and the complement of its mirror. In this form
$R$ swaps the endpoints of every pair. I kept three rows from a
distance-compatible construction with cyclic symmetry of order three
and searched for six mutually compatible extensions by clique search.
For each mirror position I tried assignments of two of the four
symbols to the GC class, using the same assignment at both endpoints.
The displayed strings suffice to verify the construction independently
of the search.

## Why ten words are impossible

Suppose we could choose ten words $x_1,\ldots,x_{10}$ from a valid
code. Put $y_i=R(x_i)$. The two sets are disjoint because every
$x_i,y_j$ distance is at least 11. Since $R$ is a bijective isometry,
the doubled set has 20 distinct words at pairwise distances at least
11. Call $x_i,y_i$ mates. Let $A(u,v)=14-d_H(u,v)$ count agreements.

### The column bound forces equality

Every distinct pair has at most three agreements. A mate pair has at
most two. Indeed, a letter and the complement of its mirror agree
exactly when the mirror and the complement of that letter agree.
Thus mate agreements occur in pairs. The total $S$ of agreements over
unordered pairs satisfies

$$
S \le 10\cdot 2 + \left(\binom{20}{2}-10\right)\cdot 3 = 560.
$$

For a column with four letter counts $h=(h_1,h_2,h_3,h_4)$ summing
to 20, its contribution is

$$
P(h)=\sum_{j=1}^4\binom{h_j}{2}
    =40+\frac12\sum_{j=1}^4(h_j-5)^2.
$$

This gives a feasible dual multiplier 40 for the column linear program
minimizing $\sum_h P(h)z_h$ subject to $z_h\ge 0$ and $\sum_h z_h=14$,
where $z_h$ counts columns of type $h$. The program checks all
$\binom{23}{3}=1771$ histograms, including those with zero counts.
Only $(5,5,5,5)$ attains 40. Since $S\ge 14\cdot40=560$, both
bounds are tight. Every column is balanced, every mate pair agrees
twice, and every other distinct pair agrees three times. Any strict
inequality in either sum would contradict equality.

### Two computations of the same squared norm

For each $i$ define an integer vector $V_i$ with 28 components indexed
by a left position $p=1,\ldots,7$ and a letter $t$. With brackets
denoting indicators, set

$$
V_i(p,t)=[x_i(p)=t]-[y_i(p)=t].
$$

At one mirror pair let the letters in $x_i$ be $(a,b)$ and those in
$x_j$ be $(c,d)$, in left then right order. The corresponding left
letters of $y_i,y_j$ are $\bar b,\bar d$, where a bar denotes
complementation. Expanding the four products and summing over $t$ gives

$$
\sum_t ([a=t]-[\bar b=t])([c=t]-[\bar d=t])
= [a=c]+[b=d]-[a=\bar d]-[b=\bar c].
$$

The program checks all $4^4=256$ choices of the four letters.
Summing over the seven mirror pairs gives
$V_i\cdot V_j=A(x_i,x_j)-A(x_i,y_j)$.
For $i=j$ this is $14-2=12$. For $i\ne j$ it is $3-3=0$.
Consequently the vector $V=\sum_i V_i$ satisfies

$$
\lVert V\rVert^2=10\cdot12=120\equiv 0\pmod 8.
$$

But for each $(p,t)$ the balanced column contains five copies of $t$.
If $k$ copies occur among the originals, the images supply $5-k$.
Hence $V(p,t)=2k-5$ is odd and its square is 1 modulo 8.
Summing the 28 squares gives $28\equiv4\pmod8$, a contradiction.
The verifier checks every split $0\le k\le5$ and accumulates the
possible residues. This excludes any ten-word subset even without the
GC restriction. Together with the witness it proves the claimed optimum.

## Replay and credits

Run `python3 -I run.py` with Python 3.12. The verifier uses only the
standard library and exact integer operations. It rejects optimized
execution, checks the witness and upper certificate, prints the cell
and words, then prints `{"interval": ["9", "9"]}`. The proof has no
numerical tolerance, external solver, or dependence on the discovery
search.

The counting and doubling arguments follow [King, Theorems 4 and 7](https://arxiv.org/abs/math/0306197).
[PR #396](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/396)
gives the signed-vector argument adapted here from its proof for a different cell.
[PR #371](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/371)
uses the mate parity refinement.
[PR #421](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/421)
checks the same diagonal-inclusive RC convention and uses paired halves.
[PR #475](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/475)
and [PR #480](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/480)
give ordinary GC column-count certificates.
[PR #552](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/552)
and [PR #443](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/443)
give other exact RC constructions and upper bounds. None of those
results is assumed by the verifier.
