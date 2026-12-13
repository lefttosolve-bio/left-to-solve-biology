# Exact determination: $A_4^{\mathrm{GC}}(15, 12, 7) = 15$

The certified interval for $A_4^{\mathrm{GC}}(15, 12, 7)$ is `["15", "15"]`.
This is the ordinary constant-GC table (no reverse-complement constraint),
closing the open cell at row $n = 15$, column $d = 12$ ($w = \lfloor 15/2 \rfloor = 7$).

The [Gaborit and King table](https://rambutan.umassmed.edu/king/dnacodes.html)
lists `15 v` (without a period, i.e., unproved optimal) at $(15, 12, 7)$, and the
[October 2026 update](https://github.com/owhs/DNA_GC_codes_2026) has no entry
for this cell. Notice that the unconstrained quaternary Plotkin bound allows
$\lfloor 4 \cdot 12 / (4 \cdot 12 - 3 \cdot 15) \rfloor = 16$ codewords, so the
constant-GC-weight constraint is essential to rule out size $16$ and close the cell.

## Explicit lower-bound construction ($M = 15$)

Take all $15$ cyclic left shifts of the length-$15$ seed word

```text
CGATCTTAAGTGGCA
```

The seed contains $4$ `A`, $3$ `C`, $4$ `G`, and $4$ `T`, so every cyclic shift
has GC-weight $3 + 4 = 7$. Every nonzero shift $k \in \{1, \dots, 14\}$ has
Hamming distance at least $12$ from the seed (in fact, shifts agree in at most
$3$ positions). Since cyclic shifts are isometries, all $\binom{15}{2} = 105$
pairs of distinct codewords satisfy $d_H(u, v) \ge 12$. Thus
$A_4^{\mathrm{GC}}(15, 12, 7) \ge 15$.

## Exact upper-bound certificate ($M \le 15$)

Suppose for contradiction that a constant-GC code $C \subseteq \{A, C, G, T\}^{15}$
of GC-weight $7$ and minimum Hamming distance $12$ has $|C| \ge 16$, and choose
a $16$-word subset $C' \subseteq C$. Let $S$ be the total number of coordinate
agreements summed over all $\binom{16}{2} = 120$ unordered pairs of distinct
words in $C'$ and all $15$ coordinates.

1. **Upper bound on $S$:** Each unordered pair disagrees in at least $12$
   coordinates, hence agrees in at most $15 - 12 = 3$ coordinates, so
   $$S \le 3 \binom{16}{2} = 360.$$

2. **Lower bound on $S$ via column histograms:** For each column
   $i \in \{1, \dots, 15\}$ with letter counts $h_i = (a_i, c_i, g_i, t_i)$
   summing to $16$, let $P(h_i) = \binom{a_i}{2} + \binom{c_i}{2} + \binom{g_i}{2} + \binom{t_i}{2}$
   be the agreeing pairs in column $i$ and $G(h_i) = c_i + g_i$ be the GC count
   in column $i$. For every nonnegative integer tuple $(a, c, g, t)$ with
   $a + c + g + t = 16$,
   $$2\bigl(P(h) + G(h) - 32\bigr) = (a-4)(a-5) + (t-4)(t-5) + (c-3)(c-4) + (g-3)(g-4) \ge 0,$$
   since each product of consecutive integers is nonnegative. Hence
   $P(h) + G(h) \ge 32$ for every column histogram $h$ (also verified
   exhaustively over all $\binom{19}{3} = 969$ histograms in `run.py`).

   Summing over all $15$ columns and using $\sum_{i=1}^{15} G(h_i) = 16 \cdot 7 = 112$,
   $$S = \sum_{i=1}^{15} P(h_i) \ge 32 \cdot 15 - 112 = 480 - 112 = 368 > 360,$$
   a contradiction. Therefore $A_4^{\mathrm{GC}}(15, 12, 7) \le 15$.

## Replay

Run `python3 -I run.py` with Python 3.12+. All arithmetic uses exact integers
with zero floating-point operations, randomness, or external dependencies.
The program checks all $105$ pairwise distances of the $15$-word cyclic code
and all $969$ column histograms for $K = 16$, printing `{"interval": ["15", "15"]}`.
