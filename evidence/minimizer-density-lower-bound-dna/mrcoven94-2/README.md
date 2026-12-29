# Tight DNA forward sampling at (11, 12) and (6, 13)

The primary claim is **573658240579/4398046511104** for $(w,k)=(11,12)$.
The same checker also certifies $(6,13)$. Both attain the exact necklace
bound of [Kille et al.](https://doi.org/10.1093/bioinformatics/btae736)
for the [DNA problem](https://lefttosolve.com/biology/p/minimizer-density-lower-bound-dna).

| $(w,k)$ | $n=w+k$ | Binary charges | DNA charges | DNA contexts | Exact density |
| --- | ---: | ---: | ---: | ---: | ---: |
| $(11,12)$ | 23 | 1,094,168 | 9,178,531,849,264 | 70,368,744,177,664 | 573658240579/4398046511104 |
| $(6,13)$ | 19 | 110,378 | 57,869,033,044 | 274,877,906,944 | 14467258261/68719476736 |

## Sampling a window

Run `python3 -I run.py` with Python 3.12. The program uses the standard
library, rejects optimized mode and prints the primary interval on its last
line. It needs no files besides the script.

For a DNA string of length $n-1$, `f(window)` determines the table by
length. Mark all occurrences of the window minimum under A < C < G < T.
Read the marks as a binary integer, first position most significant, and
return the corresponding byte as the zero-based start of the selected
$k$-mer. For example, a unique A at the right end of a 22-letter window
gives mask 1 and offset 10. Entry zero is used only for binary verification.

The two arrays in `TABLES` are XZ-compressed and Base85-encoded. Their
decompressed lengths and SHA-256 digests in increasing mask order are

| Window length | Bytes | SHA-256 |
| ---: | ---: | --- |
| 22 | 4,194,304 | `13a35b808be17f3d3371bfd3d7a42ad68e25d12cb28cb2370d7e65e5ed3747a9` |
| 18 | 262,144 | `3559b2039e11515e9a50a47d3d0cb33ad1b65fd254e7edfa517e9db26911c6d6` |

## Lower bound and binary certificates

Let $a,b$ be the prefix and suffix offsets of a context. The absolute
position advances by $J=1+b-a$. Forwardness requires $J\ge0$ and a
charge occurs exactly when $J>0$. Around a rotation class with $d$
distinct contexts, the offsets telescope and the jumps sum to $d$.
Since $J\le w$, every forward scheme charges at least $C(d)=\lceil d/w\rceil$
times on that class. Equality in the total requires equality on each class.

For alphabet size $q$, the number of primitive words of length $d$ is
$P_q(d)=q^d-\sum_{e\mid d,\ e<d}P_q(e)$ by partition into least periods.
Repeating a primitive word to length $n$ gives a context of period $d$
for each $d\mid n$. There are $P_q(d)/d$ classes of this period. Thus
`bound` independently computes the required charge count
$\sum_{d\mid n} (P_q(d)/d)C(d)$ using exact division.

For each table, `check_binary` checks its size, range and both singleton
entries. It traverses the rotation classes of all $2^n$ binary words,
using the high and low $n-1$ bits to look up the offsets. It checks
forwardness at every step, the jump sum and minimum charge count on
every class, complete coverage without repetition, and agreement with
`bound(2, n, w)`.

## When can the least-letter lift preserve equality?

Here is a criterion for the whole range $w\ge2$, $k\equiv1\pmod w$.
It concerns rules that use only the positions of the current least letter.

**Lift criterion.** Suppose a binary table is forward and tight on every
class, with offset 0 for a sole mark at the left end and $w-1$ for a
sole mark at the right end. Its least-letter lift is forward on any
finite ordered alphabet. For alphabet size at least three it attains the
necklace bound if and only if

* $n$ is prime, or
* $n=r^2$ for a prime $r$ and $w=r+1$.

The necessity holds for any rule based only on the least-letter mask.
The criterion does not guarantee existence of the binary table.

**Proof of sufficiency.** A constant circle has jump 1. Otherwise, mark
all occurrences of the least letter on the entire circle. If there is
just one mark, exactly one window misses it. The preceding window starts
with the mark and the following window ends with it. The two jumps
incident to the exceptional window are $1+t$ and $w-t$ for any offset
$t$ in that window. Both are positive, including when $t$ is the
binary zero-mask entry. Thus changing that entry to the local choice
leaves all charge indicators unchanged. A single mark has full period.

If at least two marks occur, every window sees the global minimum.
For word period $d$ and mask period $p$, we have $1<p\mid d\mid n$.
The jumps repeat those on the binary circle, giving $(d/p)C(p)$
charges in $d$ steps. For prime $n$, necessarily $p=d=n$. For the
stated square case the only unequal pair is $p=r,d=r^2$, and
$rC(r)=r=C(r^2)$. This proves forwardness and equality.
`check_lift` tests the equality for every possible divisor pair in
each certificate. In particular the two prime-length tables here work
over every finite ordered alphabet, including the binary alphabet.

**Proof of necessity.** Suppose $n$ is composite. For any prime divisor
$r$ of $n$, mark one position every $r$ letters. Put A on the marks and
C elsewhere. This has period $r$. Replacing just one C by G gives period
$n$ because G is unique. There are at least two A's, so the two words
give identical masks in every window. Tightness on both classes requires
$C(n)=(n/r)C(r)$ for each prime divisor $r$. Two distinct prime divisors
would force $n\mid C(n)$, impossible since $0<C(n)<n$. Thus $n=r^a$
with $a\ge2$. Put $h=n/r$. Then $h\mid C(n)$ and
$n-1=w(C(n)-1)$ by the congruence hypothesis. Reducing modulo $h$
gives $w\equiv1\pmod h$, so $w\ge h+1$. Hence
$n-1\ge(h+1)(h-1)=h^2-1$, forcing $a=2$ and $w=r+1$.

For example, at $(10,11)$ the period-three pattern repeated seven times
would force seven charges on the modified word, whose class requires
only three. This obstruction is specific to the mask rule.

## Direct DNA count

The independent DNA pass does not rely on transferring binary charge
counts. Write a context as a first letter, a middle of length $L=n-2$,
and a last letter. Fix the middle minimum $m\in\{0,1,2,3\}$ and its
nonempty occurrence mask $B$. Set $s=L-\operatorname{popcount}(B)$.
The marked letters are fixed. For the remaining sites the exact
recurrence is $D_m(0)=1$, $D_m(s+1)=(3-m)D_m(s)$, since each new site
must exceed $m$.

Each endpoint is below, equal to or above $m$, with counts
$v_m=(m,1,3-m)$. For each pair of categories $i,j$, `weights` computes
$\sum_m D_m(s)v_m[i]v_m[j]$. The offsets depend only on $B,i,j$.
With $H=2^L$ the masks are

| Endpoint | Below | Equal | Above |
| --- | ---: | ---: | ---: |
| Prefix, first letter | $H$ | $H+B$ | $B$ |
| Suffix, last letter | $1$ | $2B+1$ | $2B$ |

Every word has a unique middle minimum, mask and endpoint categories.
Conversely each choice counted by the recurrence realizes exactly that
case. Hence `dna_histogram` can check the jump for every positive-weight
case once and add its full integer weight to that bin. It verifies the
middle total $4^L$, full total $4^n$, first moment $4^n$ and exact
charge count against the divisor calculation. All densities use
`Fraction`.

The exact DNA jump counts are

| Jump | $(11,12)$ | $(6,13)$ |
| ---: | ---: | ---: |
| 0 | 61,190,212,328,400 | 217,008,873,900 |
| 1 | 334,200,920,010 | 2,049,615,870 |
| 2 | 279,716,798,014 | 4,733,219,976 |
| 3 | 277,012,333,156 | 6,058,060,860 |
| 4 | 407,036,606,034 | 8,185,983,984 |
| 5 | 717,878,198,398 | 8,609,181,518 |
| 6 | 932,189,996,280 | 28,232,970,836 |
| 7 | 1,145,246,129,694 | 0 |
| 8 | 1,089,406,089,498 | 0 |
| 9 | 980,133,176,188 | 0 |
| 10 | 892,602,563,094 | 0 |
| 11 | 2,123,109,038,898 | 0 |

As regression tests only, the program also checks $(3,4)$ and $(4,5)$
using small embedded tables. For each, a separate loop constructs every
DNA context, samples both windows directly and checks the entire
histogram against the partition. The second test exercises periods
1, 3 and 9.

## Discovery and credit

An offline search represented each nonconstant prime-length binary circle
by $C(n)$ runs. Within a run the offset decreases by one at each step,
so the absolute sample stays fixed. A run of length $b$ can start at any
offset from $b-1$ to $w-1$. Since $n=(C(n)-1)w+1$, adjacent lengths
sum to at least $w+1$. Thus any such choices make the boundary jump
positive. This lets the search score each run separately and combine
scores across partitions of a circle.

The initial preferences came from leftmost minimum binary $k$-mers with
the leading bit flipped for comparison. Each binary window is shared by
its two possible right extensions. The search resampled circles incident
to disagreements, favoring weighted agreement on those windows and
perturbing the weights to escape ties. Only the final tables are used
in the proof.

Related submissions include [#448 by Nyovelt-1](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/448)
for cyclic search and the length-19 lift,
[#423 by mrcoven94-1](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/423)
for the length-17 table and weighted DNA check,
[#407 by bjquinn-1](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/407)
for earlier binary certificates and cycle repairs, and
[#293 by bigdegenenergy-1](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/293).
The least-letter technique also appears in
[#46](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/46).
