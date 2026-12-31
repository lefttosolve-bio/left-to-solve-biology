# Optimal forward sampling of three overlapping 22-mers

For a window of 24 symbols choose one of the three starts 0, 1, 2. On independent uniform four-letter input the **minimum possible forward density** is

$$
\frac{405323966463388}{4^{25}}=\frac{101330991615847}{281474976710656}.
$$

This is the exact optimum at $(w,k)=(3,22)$ for the [sampling problem](https://lefttosolve.com/biology/p/minimizer-density-lower-bound-dna). The selector attains the necklace bound over every finite nonempty ordered alphabet. Its choice depends only on comparisons of symbols within the current window.

Run `python3 -I run.py` with assertions enabled. The program uses Python integers, the standard library and two finite tables embedded in the source. Call `f(window)` on a string of length 24. The proof is independent of how the tables were found.

## Lower bound

Use the rotation argument of [Kille, Groot Koerkamp, McAdams, Liu and Treangen](https://doi.org/10.1093/bioinformatics/btae736). On a circle of 25 letters consider each cut that hides one letter and reads the next 24. Let $a_i$ be the offset returned at consecutive cuts. The absolute advance is $J_i=1+a_{i+1}-a_i$. The forward condition is $J_i\ge 0$. A cut is charged if $J_i>0$, and $J_i\le 3$. If the least period is $p$, the advances over the $p$ distinct rotations sum to $p$, so at least $\lceil p/3\rceil$ of them are positive.

The only possible periods are 1, 5 and 25. For alphabet size $s$ their word counts are $s$, $s^5-s$ and $s^{25}-s^5$. Divide each count by its period to count orbits. The lower bound on charged contexts is
$$
s+2(s^5-s)/5+9(s^{25}-s^5)/25.
$$
We prove equality orbit by orbit. Over 25 cuts the required charge counts are 25, 10 and 9 respectively. In particular, treating every repetition of a five-bit pattern as a period-five word would overcount when the actual letters have period 25.

## The rule

A bit is zero for the smallest letter in the window, one for any larger letter. Read the first position as the most significant bit. Normally the resulting integer indexes the byte array $F$. The 480 exceptions below have three possible offsets each. The decoded bytes in `raw` are the $2^{24}$ entries of $F$ followed by those triples in increasing window-mask order.

Use the six nonconstant five-bit motifs 16, 24, 5, 28, 22 and 23, with leading zeros included. These represent the six rotation classes. For a motif $b$, form a circular mask with blocks

$$
(b\mathbin{\mathrm{xor}}d), b, b, b, b,\qquad 0\le d<32.
$$

Hide position $i$ of block zero, for $0\le i<5$. The mask of the next 24 positions is exceptional. It contains four consecutive copies of $b$ starting at offset $r=4-i$. The function `make_special` checks that $r$ is unambiguous for each such mask. For the 20 corresponding **letters**, split them into four five-letter rows, compare rows lexicographically and form a four-bit code with a one for every row tied for least, first row most significant. At codes 1 through 15 the indices into the offset triple are

```
0 1 0 2 2 1 0 0 0 0 0 2 2 1 0
```

This describes the entire selector, with no persistent state.

## Exhaustive proof

Consider the 25-bit mask using the global minimum on a circle. With at least two occurrences of the minimum, every cut sees the global minimum. If the minimum occurs only once, one cut misses it. At the preceding cut the unique minimum is first and gives offset 0. At the following cut it is last and gives offset 2. The program checks both pins. All exceptional windows have at least two zeros. Both incident transitions therefore have positive advance for **any** value returned by the cut missing the minimum. We may use the dummy value at the all-ones window in the binary test. The all-ones full mask cannot occur. The all-zeros full mask represents a constant word, for which every cut is charged.

* **One changed block.** For each $d\ne0$, all 25 rotations are distinct. The five cuts in block zero use exactly the same four complete rows in the same order. Thus the index into the triples is common to those five cuts. The other 20 windows are ordinary, checked explicitly. For each of the three possible indices, `check_circle` checks nonnegative advances and nine charges, including the closing edge. These masks have period 25, so every underlying word does too.
* **Repeating motif.** For $d=0$ all five blocks have the same bit pattern. A group of five consecutive cuts omits positions of one block and uses the four following rows for the comparison. Mark the rows tied for least among all five rows. In each group the four visible marks give the comparison code, except when the sole least row is omitted. That can happen in at most one group. The checker tries every nonempty replacement code in that case. The 31 nonempty five-bit mark sets cover all possible ordered alphabets. All rows equal gives period five, with ten charges over 25 cuts. Otherwise the period is 25 and there are nine charges. The program also applies `f` directly to examples built from all $4^5$ assignments of four ranks to the rows for each motif.
* **All remaining masks.** The verifier marks both constant masks, all 30 nonconstant five-periodic masks, and $6\cdot31\cdot25$ rotations of the changed-block masks, checking disjointness. For each exceptional window it verifies that both full masks obtained by appending a bit have been marked. It partitions all remaining binary masks into distinct orbits of length 25 and checks all 25 transitions on each, requiring nine charges and no backward step. Finally every one of the $2^{25}$ masks must have been visited.

Thus no distributional approximation is needed. Substitution of $s=4$ gives the point interval in `claim.json`.

## Construction and credit

I used the minimum masks in [#46](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/46) and [#519](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/519), [bjquinn's return-order notes](https://github.com/bjquinn/left-to-solve-biology/blob/5844d473/downloads/research-notes.zip), cyclic offset search in [#477](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/477) and [#1173](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1173), and periodic refinements in [#1353](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1353) and [#1477](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1477). In particular brownjasonlee's desk note 21392 suggested sharing a comparison on four complete five-letter blocks at a different width. Earlier work on nonattainment at $k=1$ includes [#518](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/518), #594 and PythonProgrammer77-1 (desk candidate 22032).

For this width I enumerated all 475 forward cyclic offset sequences of length 25 with nine charges. I assigned one sequence per ordinary orbit and three per changed-block orbit, sharing the ordinary variables and separating the five exceptional variables by comparison index. The initial preferences used a modified return order. I alternated choosing nearby feasible sequences and averaging copies of each shared variable, using three indicator coordinates per variable and randomized updates to the disagreement penalties. The final rows of the table agree exactly. Search used C++ and Python with OpenAI Codex (gpt-6.3-astra). Only the emitted tables enter the proof.
