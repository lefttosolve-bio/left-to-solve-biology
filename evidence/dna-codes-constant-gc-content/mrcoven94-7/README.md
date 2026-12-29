# 1,840 ordinary constant-GC words at (18, 10, 9)

$$
1840 \le A_4^{\mathrm{GC}}(18,10,9) \le 19849.
$$

This doubles the 920 words listed in row 18, column 10 of the first
[Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html).
The superscript l denotes a lexicographic construction. This is the
ordinary GC table, with no reverse-complement constraint. The maximum
remains open. A separate exhaustive calculation below shows that 1,840
is optimal among independent letter permutations of the specific parent
code used here, followed by selection of weight-nine words.

Run `python3 -I run.py` under Python 3.12. The first output line gives
the table, parameters and all 1,840 words. The last line is
`{"interval": ["1840", "19849"]}`. The checks use standard-library
integer arithmetic and reject optimized Python. No network, search
software or data files are required.

## Construction and lower bound

Use T. A. Gulliver's quaternary [18,6,10] code from
[Grassl's code tables](https://www.codetables.de/BKLC/BKLC.php?q=4&n=18&k=6).
Write the four field elements as $0,1,t,t+1$ in that order, where
$t^2=t+1$. Their digit labels are 0 through 3, addition is XOR, and
the DNA letters in digit order are A, T, C, G.

Start with the row `200101 012222 331111`. Take the six simultaneous
cyclic right shifts by zero through five places within each block of
six. Generate all 4,096 linear combinations of those six rows. The
checker verifies distinctness and minimum nonzero weight ten.

For each resulting row $x$, replace digit $x_i$ by $a_i x_i + t b_i$
in the field. Read the following strings from left to right.

```text
a   112233 132132 311223
b   000000 000001 011101
```

Each position undergoes a permutation, so distances are unchanged.
Keep every word having exactly nine high bits set, which is precisely
the GC constraint. The checker independently verifies the length,
alphabet, weight and distinctness of the retained words and compares
all 1,691,880 unordered pairs directly.

| Hamming distance | 10 | 12 | 14 | 16 | 18 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Pairs | 155,280 | 491,664 | 669,840 | 364,824 | 10,272 |

## Unrestricted upper bound

Suppose we can select $m=19850$ words. All sums over word pairs in
this proof are ordered and include the diagonal. Write $K_j^{(q)}(d)$
for the coefficient of $z^j$ in
$(1+(q-1)z)^{18-d}(1-z)^d$. Use the following integer LP dual, with
$K_j=K_j^{(4)}$ and all terms evaluated at Hamming distance $d$.

$$
F(d)=15488\binom{18-d}{5}-90916
 +7000K_2+3990K_3+1127K_4+208K_5.
$$

The verifier evaluates every integer $10\le d\le18$ and finds
$F(d)\le0$. Hence the sum of $F$ is at most
$m F(0)=18{,}709{,}739{,}776{,}000$. We bound the same sum from below.

### Five-position counts

A cell specifies a set of five positions and the five letters there.
If its count is $u$, it contributes $u^2$ to the sum of
$\binom{18-d}{5}$ because it counts exactly the ordered pairs agreeing
on those five letters. Group the cells by their number $k$ of GC letters.
In group $k$ the number of cells and total count are respectively

$$
L_k=\binom{18}{5}\binom5k 2^5,\qquad
H_k=m\binom9k\binom9{5-k}.
$$

Every row has nine letters of each type, which gives the second identity.
Write $H_k=aL_k+r$ with $0\le r<L_k$. The integer inequality
$(u-a)(u-a-1)\ge0$ gives a sum of squares at least
$(L_k-r)a^2+r(a+1)^2$. Adding the six groups gives 3,414,468,960.

### Character sums and parity

Represent each letter by its two bits. A label $s$ assigns the sign
$(-1)^{s\cdot x}$ to letter $x$ using the binary dot product. For each
choice of $j$ positions with a nonzero label on each, multiply the
signs on those positions and sum over the $m$ rows. Let $S_j$ be the
sum of squares of all these sums. For two letters the sum of sign
products over the three nonzero labels is 3 if equal and $-1$ otherwise.
Expanding the squares therefore identifies $S_j$ with the sum of
$K_j(d)$ over all ordered word pairs.

There are $h=\binom{18}{j}$ products using label 2 everywhere. Its sign
is negative exactly on GC. Summing these $h$ character sums gives
$m K_j^{(2)}(9)$ by the weight constraint. Cauchy's inequality bounds
their contribution to $S_j$ below by $(m K_j^{(2)}(9))^2/h$.
The program rounds this lower bound down.

For the other labels, take the bitwise XOR of all rows, and let $v$
be the number of nonzero letters of this XOR. The product of a given
character over all rows equals that character on the XOR. Among the
$h3^j$ characters, the number with product $+1$ is
$(h3^j+K_j(v))/2$ by the same sign identity. Each has an even number
of negative signs, so its sum is 2 modulo 4 since $m$ is 2 modulo 4.
Thus its square is at least four. Minimize the count over $0\le v\le18$
and subtract $h$ to avoid double counting any all-label-2 characters.

| Degree | GC contribution, rounded down | Other contribution, lower bound |
| ---: | ---: | ---: |
| 2 | 208,600,147 | 2,088 |
| 3 | 0 | 39,168 |
| 4 | 166,880,117 | 481,920 |
| 5 | 0 | 4,112,640 |

Substituting these bounds, the five-position bound and the constant
term $-90916m^2$ gives at least 18,710,190,012,619. This exceeds the
cap by 450,236,619. Any larger code would contain such a subset, so
the upper endpoint is 19,849.

## Optimality within the parent code

This section explains how the letter permutations were found and
certifies a limited optimality result independent of the upper endpoint.

A permutation at a position selects two of the four symbols for GC.
All six choices are realized by taking the high bit after multiplication
by a nonzero field element and optionally flipping it. The checker
enumerates these partitions. Thus on a binary message $u$ of length
12 the GC indicators have the form $v_i\cdot u+b_i$, with three
choices of linear form $v_i$ at each position. The program computes
the forms on the twelve basis messages.

### When the sum of the forms is nonzero

The 54 possible forms are distinct and nonzero. The checker verifies
that the 1,377 sums of two forms from different positions are distinct,
nonzero and disjoint from the single forms. Consequently any four
chosen at different positions are independent. For a uniform message
the signs $s_i=(-1)^{v_i\cdot u+b_i}$ are four-wise independent.
Put $Y=\sum_i s_i=18-2W$ for GC count $W$. Expanding gives
$E[Y^2]=18$ and $E[Y^4]=18+6\binom{18}2=936$.

Let $P=\prod_i s_i$. Since the sum of the forms is nonzero, exactly
half the messages have $P=-1$, including all weight-nine messages.
In $E[P Y^2]$ the constant term vanishes and at most one pair of
forms sums to the total form. Hence $|E[P Y^2]|\le2$ and
$E[Y^2\mathbf{1}_{P=-1}]\ge8$. By Cauchy's inequality the fraction
with $P=-1$ and $Y\ne0$ is at least $8^2/936$. That leaves strictly
fewer than 1,840 weight-nine messages out of 4,096.

### When the sum of the forms is zero

Rescaling all messages by the same nonzero field element permutes
the parent code. Fix the first multiplier to one. Enumerating the two
halves and matching equal XORs gives 31,812 choices of forms.

For each choice, binary elimination constructs a basis of the space
$R$ of masks $r$ satisfying $\sum_i r_i v_i=0$. Each dependent column
produces a relation with a new highest bit, and the pivot columns
are independent. If $B(b)$ counts messages giving weight nine after
offset $b$, binary character orthogonality gives

$$
64 B(b)=\sum_{r\in R}(-1)^{r\cdot b}K_9^{(2)}(|r|).
$$

Indeed, expand the indicator of equality to each binary weight-nine
vector using all $2^{18}$ binary characters. Summing over the $2^{12}$
messages kills masks outside $R$ and leaves the factor $2^{12-18}$.
The sum over the weight-nine vectors gives the stated coefficient.

Every linear functional on $R$ extends to the full binary space,
so all offset effects occur in the Walsh transform on the relation
basis. The checker forms each transform by successive sums and
differences. The largest entry is 117,760, attained for 12 normalized
multiplier choices. Dividing by 64 gives 1,840, as in the witness.

## Sources and overlap check

The comparison uses Gaborit–King (2010) linked above and all 39 entries
in [owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
None reports this cell. The open problem PRs checked were #60, #98,
#302, #371, #396, #421, #443, #455, #475, #480, #552, #567, #579,
#581 and #583. Their claims cover other cells.

The construction follows the linear-code approach of Gaborit and King
(2005). [King's counting bounds](https://arxiv.org/abs/math/0306197)
and [#583 (mrcoven94-6)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/583)
informed the character and integer-count arguments. Earlier certificates
for related cells include
[#581 (mrcoven94-5)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/581),
[#579 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/579),
[#567 (mrcoven94-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/567),
[#552 (marko-vasic-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/552),
[#475 (mrcoven94-2)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/475)
and [#421 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/421).
