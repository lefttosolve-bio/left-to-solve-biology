# An exact forward sampler at (w,k) = (3,13)

Given a word of length 15, choose the start of one of its three length-13 fragments. On the uniform four-letter alphabet the minimum possible density of a forward rule is

$$
d^*(3,13) = \frac{1\,610\,612\,770}{4^{16}}
           = \frac{805306385}{2147483648}.
$$

The key step is to change how the rule handles **seven windows of minimum positions that follow a periodic pattern with one changed bit**. For those masks the next choice depends on whether the preceding periodic choice would have been 2. The overlapping letters provide exactly the information needed. This avoids a conflict between two short rotation classes.

The point interval in `claim.json` is for the [four-letter problem](https://lefttosolve.com/biology/p/minimizer-density-lower-bound-dna). The construction also gives a rule at this pair for every finite ordered alphabet. This does not settle other parameter pairs.

## Reproduction

Run `python3 -I -B run.py` in the repository's Python 3.12 environment with NumPy and assertions enabled. Call `f(window)` on a 15-character string over A,C,G,T for a zero-based offset. The program has two checks.

* `enumerate_all` tests the four-letter selector on **every** 16-letter context. It does not rely on any part of the search, or on the extension below.
* `check_rows`, `check_alternating` and `check_masks` check a separate description by rotation classes, including the extension `ordered(window)` to general alphabets. This also explains the structure of the witness.

## 1. Why the count is optimal

Use the necklace argument of [Kille et al.](https://doi.org/10.1093/bioinformatics/btae736). Let $x_i$ be the offset at position $i$ on a circular 16-letter context. On the next shift the absolute position advances by $J_i=1+x_{i+1}-x_i$. Forwardness says $J_i\ge 0$. The context is charged if $J_i>0$. Also $J_i\le 3$. On a circle of least period $p$ the offsets repeat after $p$ steps, so the advances sum to $p$ over the $p$ distinct rotations. The orbit needs at least $\lceil p/3\rceil$ charges.

| Least period | Four-letter words of this period | Charges needed per orbit |
|---:|---:|---:|
| 1 | 4 | 1 |
| 2 | 12 | 1 |
| 4 | 240 | 2 |
| 8 | 65,280 | 3 |
| 16 | 4,294,901,760 | 6 |

For alphabet size $q$ the counts are $q$ at period one and $q^p-q^{p/2}$ at higher periods, since the proper divisors of $p$ all divide $p/2$. Divide each count by $p$ and multiply by the last column. The lower bound on total charges is

$$
B_q = \frac{3q^{16}+q^4+4q}{8}.
$$

For $q=4$ this is exactly 1,610,612,770. Equality requires equality in every orbit. In particular, a mask of period eight may conceal a word of period sixteen without changing the required charge rate. Periods four and eight have different rates.

## 2. The selector

Number positions from zero. A mark means the letter is the smallest in the visible window. Put $u=\sum_{i=0}^{14}2^i[\text{position }i\text{ is marked}]$. In the **primary** mask, the first letter has the low bit. Except in the following 21 cases, return `PRIMARY[u]`. This array has 32,768 trits packed five per byte, least significant first, then encoded in Base64. The last two trits are padding. An all-marked window returns 0.

The code uses two lists of exceptions. Write $R_b=4369b$ for four repetitions of a four-bit motif $b$.

1. For $1\le b\le14$, the low 15 bits of $R_b$ describe a periodic window. Use the rules below.
2. For $8\le b\le14$, flip bit 15 of $R_b$ from 1 to 0 and shift right one bit. This gives a **following window**. These seven masks are disjoint from the fourteen above. The action depends on the observed mask alone and never requires memory of an earlier call.

In the smaller, **secondary** mask codes the first item has the high bit. As before, the ones denote all items tied for the minimum.

### Rows of four

For a periodic motif other than 5 or 10, let $r\in\{0,1,2,3\}$ be the start of the lexicographically greatest cyclic rotation of the four indicator bits in reading order. It is unique and begins on a mark. From position $r$ read three disjoint rows of four letters. They fit even at $r=3$. Order rows by any fixed total order. The four-letter implementation compares the pair of integers obtained from the high and low planes of each row, with first symbol in the low bit. The general version uses lexicographic order.

Form the three-bit secondary minimum code $c$ of the three rows. For $c=1,\ldots,7$ respectively let $H(c)=2,1,1,0,0,1,0$. Return $(H(c)+r)\bmod 3$. The array `P` tabulates this value in reverse order of $r$.

### Alternating marks

For seven letters $t$ define $B(t)$ using the 152 digits in `DIGITS`. Use the secondary minimum code as the zero-based index, with two exceptions. At code 42 take the four unmarked letters in order, recompute their minimum code and add 128. At code 85 use the three unmarked letters and add 144.

For an arbitrary alphabet, in either exceptional case first replace the unmarked letters by their ranks among the distinct unmarked values, starting at zero. If this tuple is in `REFINE`, return that entry instead. These 19 tuples each involve at least three distinct unmarked values. They are impossible for the four-letter problem because a smaller letter in $t$ and the original marked letter would require two more values.

For $b=5$ there are seven unmarked letters. Return $B$ on those letters. For $b=10$ there are eight. On these eight letters $s$ use

$$
A(s)=[B(s_0,\ldots,s_6)\ne 1]+[B(s_1,\ldots,s_7)=1].
$$

### The seven following windows

For $b=10$, return 1 if $B$ on positions 1,3,5,7,9,11,13 is 1, otherwise 0. For the other six masks remove the last letter, prepend a copy of the smallest visible letter, and apply the row rule with the **original motif $b$**. Return 1 if the row rule gives 2, otherwise 0.

Why this works will matter when the previous window really is periodic. For a row motif, if $r>0$ the dropped first letter is irrelevant. If $r=0$ it was a minimum, which can be recovered. For alternating marks, the check below establishes $A(s)=2$ exactly when $B$ on the last seven entries of $s$ is 1. Thus in either case the following window recovers the predicate that the previous choice was 2, without having to recover the entire choice.

## 3. Exhaustive four-letter verification

Encode A,C,G,T by 0,1,2,3. The two 15-bit integers $h,l$ give all high and low bits of a window. This is a bijection. Among the positions with the minimum high bit, those with low bit zero win if any exist. This explains `available` and `marks` in `select`. Each exception is evaluated elementwise on its own window. Batched execution therefore gives exactly the selector called by `f`.

The program fills a byte array indexed by $h,l$, in blocks of 128 rows, and checks every entry is at most 2. For a 14-letter middle word with planes $a,b$ the four incoming windows have indices $(2a+i,2b+j)$ and the four outgoing windows have indices $(a+2^{14}i',b+2^{14}j')$, with four independent endpoint bits. The program compares all 16 pairs, in blocks of 64 high-plane indices. This enumerates each 16-letter word once. On every pair of offsets $x,y$ it rejects $x>y+1$ and counts $x\le y$. Hence it checks forwardness and counts precisely the charged contexts.

All plane codes fit in 15 bits. Within a 16-bit unsigned array, even a left shift by one has value at most 65,534. Row keys are at most 255. Offsets and their one-step increments fit in unsigned bytes. The largest block count is at most $2^{20}$. All totals use Python integers and the final interval uses an exact fraction. The large array takes $2^{30}$ bytes. No floating point or random sampling enters acceptance.

## 4. Verification by structure for arbitrary finite ordered alphabets

The following additionally proves attainment for the general selector at $(3,13)$. The program checks 16 steps including wraparound, and requires exactly $(16/p)\lceil p/3\rceil$ positive advances. All comparisons below depend only on equalities and order. The two levels of masks are checks on circular inputs, even though each actual call uses a linear window.

**Period four.** If the circular minimum mask has least period four, all cuts agree on the phase of the row boundaries. They see three complete rows in order. The true period equals four times the least period of the four rows, since a period must preserve the minimum mask. Four rows have 75 weak order types. For each of the 12 motifs `check_rows` realizes each type by varying one unmarked column using the prescribed row ranks. Since only comparisons of entire rows enter the rule, this covers every filling, including any total order of the rows. It also checks the one-letter reconstruction used by following windows.

**Period two.** There are eight intervening letters. On their circle look at the nonempty eight-bit mask of their own minimum. Rotate so that a step at $A$ is followed by one at $B$. With $a_i=B(s_i,\ldots,s_{i+6})$, indices cyclic, the two offsets at step pair $i$ are $[a_i\ne1]+[a_{i+1}=1]$ and $a_{i+1}$. The checker tests both the costs and the identity about offset 2 above.

If this inner mask has period two, vary the four unmarked letters over all 75 weak order types at each of two phases. This determines every use of $B$, and the full period is twice the period of these eight letters. Otherwise a seven-letter cut has a known code unless it loses the minimum or has code 42 or 85. In each such case allow every return value independently. For an inner mask of period one the letters are all equal. For period four the letters may have period four or eight, yielding full period eight or sixteen with equal required charge rate. For period eight the full period is sixteen. The checker covers 451 cases in total.

**Other masks.** The all-marked circle has constant offset zero. For each remaining full mask of period eight or sixteen, remove one bit at a time in circular order. A nonzero restriction is the true window mask. A zero restriction has lost the sole minimum, so any offset is allowed. The following exhaustive partition is checked by `check_masks`.

| Full masks | Test |
|---:|---|
| 15 | Constant, alternating and four-periodic cases above |
| 256 | One bit changed from a periodic mask |
| 65,152 | Ordinary lookups only |
| 112 | One following-window override, both possible values checked |

In the second class the checker finds one exceptional cut, rotates it to the front, and verifies the full mask is $R_b$ with bit 15 flipped. If $b=15$ the first offset is zero. Otherwise the test tries every first offset $x$. A following override occurs precisely for $8\le b\le14$ and returns $[x=2]$ by the reconstruction argument. All other offsets are fixed. In the last two classes, a mask of period eight can conceal true period sixteen. The count again remains exact because both require six charges over 16 shifts. This exhausts the 65,535 nonempty full masks.

## 5. Discovery and credit

I used Boolean threshold variables for each ordinary offset and searched with CaDiCaL. On a rotation class of period $p$, each positive jump $J$ consumes slack $3-J$. In a tight class the total slack equals $3\lceil p/3\rceil-p$, at most two. Pinning different offset patterns near the two ends of a periodic window and allowing the following window to depend on one shared comparison made the constraints feasible. The Boolean search and its output assignments have no trusted role. The program needs only the offsets and verifies them afresh.

The lower bound is due to Kille, Groot Koerkamp, McAdams, Liu and Treangen. The method builds on the minimum-position tables in [#46](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/46) and [#519](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/519), cyclic runs in [#477](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/477), the second-level masks in [#841](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/841), and Smart-turtle's [three-wide](https://github.com/Smart-turtle/left-to-solve-biology/tree/eef7850625a9cb6a8c07aec95e4ee07b97d2d5af/evidence/minimizer-density-lower-bound-dna/Smart-turtle-2) and [four-wide](https://github.com/Smart-turtle/left-to-solve-biology/tree/d24e6246bcdbec11e57c1d8464b39f555ab6a2d8/evidence/minimizer-density-lower-bound-dna/Smart-turtle-5) constructions. I also consulted [#1173](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1173), [bjquinn's notes](https://github.com/bjquinn/left-to-solve-biology/blob/5844d473/downloads/research-notes.zip) and desk note #14226 on a different periodic obstruction. The tables and code here were generated for this case by brownjasonlee with OpenAI Codex (GPT-6). No claim of historical priority or independent site acceptance.
