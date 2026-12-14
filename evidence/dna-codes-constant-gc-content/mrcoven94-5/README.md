# Twelve reverse-complement words at (18, 14, 9)

The certified interval is $12 \le A_4^{\mathrm{GC,RC}}(18,14,9) \le 14$.
The [Gaborit–King tables](https://rambutan.umassmed.edu/king/dnacodes.html)
(June 23, 2010) give $10^v$ in the reverse-complement table, row 18,
column 14. The superscript credits Montemanni and Smith. This construction
raises that lower bound by 20%. None of the 39 entries in
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
covers this cell.

The unrestricted maximum remains open. A second result is exact under
a symmetry assumption. Twelve is optimal if the doubled code admits
a nonidentity permutation of the positions of odd order that commutes
with reversal. The construction has such a permutation of order three.

## Construction

Write $R$ for Watson–Crick reverse complement, exchanging A with T
and C with G. Use the following four seeds.

```text
ACC GGT TAG GCT TTG GTT
GGC AAG GAT GAG ATA AGC
TGA CCG TTC CGT CTC ATA
GTC CCT ACA ACC AGA CTA
```

Rotate each of the first three triples left by one and each of the last
three right by one, all at once. Take each seed and its first two rotations.
This position permutation commutes with reversal and with $R$.
I found the words by simulated annealing on a 24-element group of
position permutations and letter complementation operations, isomorphic
to $A_4 \times C_2$. Regrouping the positions gives the shorter description
above. The certificate uses only the four seeds and the rotation.

The verifier checks the alphabet, length, GC weight nine and distinctness
on $B=C\cup R(C)$, including $|C|=12$ and $|B|=24$. It compares every
unordered pair in $B$. Exactly 264 distances are 14 and 12 are 16.
All 144 ordered comparisons of $x$ with $R(y)$ for $x,y\in C$ have
distance 14, including the twelve with $x=y$.

Each column of $B$ contains six copies of every letter. A new word
would have 108 agreements with these rows, exceeding the allowed
$24\cdot4=96$. The witness cannot be extended by even one more row.

## Unrestricted upper endpoint

For any feasible code of size $M$, doubling gives $2M$ distinct rows
at distance at least 14. The crossed comparisons ensure disjointness
and $R$ is an isometry. For $m$ rows let $S$ count agreements over
unordered pairs. Every pair contributes at most four. A column of
multiplicities $h$ contributes $P(h)=\sum_i\binom{h_i}{2}$.
The program enumerates all $\binom{m+3}{3}$ histograms per row count,
certifying the minimum and all equality cases.

| Rows | Sorted minimizing counts | Minimum per column | Lower bound on S | Pair cap | Slack |
| ---: | --- | ---: | ---: | ---: | ---: |
| 30 | 7, 7, 8, 8 | 98 | 1764 | 1740 | -24 |
| 28 | 7, 7, 7, 7 | 84 | 1512 | 1512 | 0 |
| 26 | 6, 6, 7, 7 | 72 | 1296 | 1300 | 4 |

The first row excludes doubling any 15-word subset. This proves the
upper endpoint 14 independently of all subsequent work. The slack equals
the sum of the excesses of the column costs above their minima plus the
sum of the shortfalls of the pair agreement counts below four.

## Why odd-order symmetry forces at most twelve

Suppose $B$ has 26 or 28 rows and admits the stated symmetry. Taking
a power gives a permutation $T$ of odd prime order $p$ commuting with
reversal. It acts on the nine mirrored pairs. A fixed pair is fixed
pointwise, and each cycle of $p$ pairs gives two position cycles of
length $p$. Thus $p$ is 3, 5 or 7. Some row must move. Otherwise the
two symbols on two nontrivial cycles would distinguish every row, since
matching both costs at least six agreements. Only 16 choices exist.

Compare the $p$ rows in a moving orbit. With $k$ cycles of pairs, each
of the $18-2pk$ fixed positions contributes $\binom p2$ agreements.
Every other position contributes at least the balanced four-letter
minimum for $p$ rows. The program checks all possibilities against
$4\binom p2$. Only $p=3,k=3$ survives.

The operations $T$ and $R$ commute, so $TR$ generates a cyclic group
of order six. Its row orbits have size two or six because $R$ fixes
no row. A two-row orbit consists of a $T$-fixed word and its mate.
Their agreements come in multiples of three and are even by reversal,
so they have zero agreements. This costs four units of slack. At 28
there is no slack and six does not divide 28. At 26 there must be
exactly one two-row orbit and four six-row orbits. Thus every column
minimizes and every pair except the fixed mates agrees exactly four times.

## Exhaustive check for the 26-row case

Complementing the last nine columns conjugates $R$ to plain reversal.
For a general $T$, choose instead one of the two position cycles in
each mirrored pair of cycles and complement all positions in that cycle.
This leaves $T$ unchanged and turns $TR$ into a position shift on three
blocks of six. Order each block along this shift. The fixed mates
alternate two different letters in each block. Relabel separately in
each block so the mates are 010101 and 101010 throughout. These changes
preserve agreement counts. We can drop the GC requirement for this
impossibility check.

For each long orbit choose a representative and concatenate its three
four-letter block histograms into a profile $x$. These are also the
column counts contributed by that orbit in the three blocks. Put
$e=(1,1,0,0)$ repeated three times. Summing agreements against all
shifts, or against the two fixed words, gives

$$
x\cdot x=18+5\cdot4=38,\qquad
x\cdot y=6\cdot4=24\quad(x\ne y),\qquad
x\cdot e=8.
$$

Different orbits must have different profiles since 38 differs from 24.
Each block has squared norm at least 10, so none exceeds 18. For the
sum $h$ of the four profiles, each block of $h+e$ is a permutation
of $(6,6,7,7)$. Also $h\cdot e=32$ and $h\cdot x=110$.

1. `profiles` enumerates 2,661 eligible single profiles and 51 possible
   totals. It selects a first profile of least sorted form, orders the
   other three lexicographically and recovers the last by subtraction.
   Sorting can permute blocks and independently swap 0 with 1 or 2
   with 3 in each block. A 0 with 1 swap is accompanied by a one-place
   block rotation to preserve the alternating reference words. All these
   operations commute with the shift. The 1,914 resulting tuples reduce
   to 710 cases in `minimal`, which chooses a convenient first profile
   and uses the same equivalences.
2. `blocks` permutes every multiset of six letters. Each position uses
   four bits with just its symbol bit set. Counting set bits in a
   bitwise intersection gives the exact agreement count. `seeds` joins
   three blocks requiring four agreements against the first fixed word
   and against self shifts 1, 2 and 3. The remaining self shifts are
   inverses. The other fixed word follows from $x\cdot e=8$.
3. For the first representative we can rotate blocks independently by
   even offsets, preserving the fixed words. We minimize each block
   under those rotations. `canonical` also allows an odd shift of the
   representative and simultaneous reflection of all blocks about
   position zero, which inverts the shift and preserves the fixed words.
   Each time we restore the even-offset minima. For every other orbit
   we simply take its least packed shift. The most significant block
   must then be minimal under the same shifts.
4. `neighbors` tests all six relative offsets. For each first orbit the
   program filters the other three lists by compatibility with it, then
   checks every compatible choice from the next two for a common final
   neighbor. None exists. This rules out the 26-row case under the
   symmetry hypothesis.

## Replay and credits

Run `python3 -I run.py` with Python 3.12. The first line gives the table,
parameters and twelve explicit words. The last line is
`{"interval": ["12", "14"]}`. The program uses exact standard-library
integer arithmetic and no external inputs. It rejects optimized
execution. The heuristic discovery search is unnecessary for replay.

The counting argument follows [King, Theorem 4](https://arxiv.org/abs/math/0306197).
The ordinary length-18 result
[#579 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/579)
motivated the orbit search. The present construction enforces reverse
complement on a different set of words. Earlier certificates informed
the counting and verification methods, including
[#567 (mrcoven94-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/567),
[#552 (marko-vasic-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/552),
[#475 (mrcoven94-2)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/475)
and [#421 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/421).
