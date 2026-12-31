# 11,844,096 reverse-complement representatives at (20, 6, 10)

$$
11{,}844{,}096 \le A_4^{\mathrm{GC,RC}}(20,6,10) \le 43{,}896{,}800.
$$

This improves the second-table lower bound by 37,856 representatives
(0.32064%). The code and its reverse complements give 23,688,192
distinct words, each with ten C or G letters. Their minimum distance
is six. The exact maximum remains open.

## Which cell improved

| GC,RC cell | Gaborit and King | Aboluion, Smith and Perkins | The Art of DNA Strings |
| --- | ---: | ---: | ---: |
| (20, 6, 10) | 11,806,240 | 11,806,240 | 11,806,240 |
| (20, 8, 10) | 184,756 | 184,756 | 368,504 |

The [Gaborit–King second table, June 2010](https://rambutan.umassmed.edu/king/dnacodes.html)
marks both entries with c for their linear constructions. Its x label
credits Smith, Aboluion, Montemanni and Perkins
[SAMP (2011)](https://doi.org/10.1016/j.disc.2010.03.005).
[Aboluion, Smith and Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
takes the best value across GC weights. The [accessible article text](https://www.academia.edu/98364935/Linear_and_nonlinear_constructions_of_DNA_codes_with_Hamming_distance_d_constant_GC_content_and_a_reverse_complement_constraint)
has the table heading but omits its numerical rows. I used
[Mikhail Levit's comparison of the transcription with King](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
It reports 137 ties, 33 increases and no decreases or missing cells.
Neither target is among the increases. In [Limbachiya, Rao and Gupta,
The Art of DNA Strings](https://arxiv.org/pdf/1607.00266#page=12),
Table XII covers both distances. Table XIII starts at ten.

I used the largest value in each row as the denominator for percentage
gain. Only distance six qualified among the constructions tested.
At distance eight I checked 96 binary graph codes of the form
$(x,xA)$ with two blocks of ten coordinates as in the trial in #677.
Each matrix has symmetric circulant diagonal blocks and mutually
transposed circulant off-diagonal blocks. I tested all $3^{10}$ choices
of a nonzero binary linear GC indicator on each pair of symbols related
by shifting five places within each block, using the same indicator
at both positions. For each of the 5,668,704 projections, let $U$ be
the orthogonal complement of its binary image. For any translation,
the representative count from this family is at most

$$
\frac12\sum_{u\in U}\left|[z^{10}](1-z)^{|u|}(1+z)^{20-|u|}\right|.
$$

Indeed, binary character orthogonality counts preimages of each mask by
summing the characters indexed by $U$. A translation only changes their
signs. Summing over weight ten and taking absolute values gave at most
193,856 after halving. This screen concerns only that search family.
The certificate below makes a claim only for distance six.

## Reproduction

Run `python -I run.py > result.txt` under Python 3.12. The first JSON
line includes the table, parameters, a dictionary-compressed explicit
list, self-distance counts indexed from zero and the integer dual.
The final line agrees with `claim.json`.

```json
{"interval": ["11844096", "43896800"]}
```

The following decoder reads the list from stdout alone. Each three-byte
little-endian integer is a 20-bit mask. A group stores a GC mask and a
base low mask. Its 256 offsets are shared by all groups. For a
palindromic GC mask the group keeps the smaller low mask of each pair.

```python
import base64
import json
import zlib

def decode(record):
    def raw(key):
        return zlib.decompress(base64.b64decode(record["words"][key], validate=True))

    def read(data, i):
        return int.from_bytes(data[i:i+3], "little")

    table, rows = raw("offsets"), raw("groups")
    assert len(table) == 3*256 and len(rows) == 6*46392
    offsets = [read(table, i) for i in range(0, len(table), 3)]
    for i in range(0, len(rows), 6):
        g, root = read(rows, i), read(rows, i+3)
        symmetric = g == int(f"{g:020b}"[::-1], 2)
        for offset in offsets:
            t = root ^ offset
            if symmetric and t > (((1 << 20)-1) ^ int(f"{t:020b}"[::-1], 2)):
                continue
            yield "".join("ATCG"[2*((g >> j) & 1) + ((t >> j) & 1)]
                          for j in range(20))

with open("result.txt") as f:
    for word in decode(json.loads(f.readline())):
        print(word)
```

## Construction and exhaustive distance check

The distance-six screen in #677 and #681 found a ceiling of 11,844,096
before accounting for reverse complements. Here a coordinate ordering
and a translation attain that count without losing a single word.

Start with [Grassl's stored generator matrix for the quaternary
linear code of length 20, dimension 13 and distance 6](https://www.codetables.de/BKLC/BKLC.php?q=4&n=20&k=13).
Its table credits Edel and Bierbrauer. Write $0,1,2,3$ for
$0,1,\omega,1+\omega$ with $\omega^2=1+\omega$. Multiply the original
coordinates by the first row below and then read them in the order
of the second row, numbering from zero.

```text
1 1  1  1  2 2 3 3  1  2  2  2  2 2  1 2  1  2  3  3
0 1  2  3  4 5 6 8 12 15 16 18 14 7 13 9 17 10 11 19
```

I searched full-support dual multipliers and fixed-point-free coordinate
involutions preserving the supports of small dual words. This order
realizes one such involution as reversal. Flip the low bit in the
first ten positions. Reversal then acts as Watson–Crick reverse
complementation on the translated words. Keep GC weight ten.

The verifier uses the equivalent binary checks directly. For columns
$B_i$, write $B(x)$ for the XOR of those selected by mask $x$.
At position $i$ the letter has index $2g_i+t_i$ in ATCG, with bit zero
on the left. Using the columns G and L in the script, keep exactly

$$
|g|=10,\qquad G(g)\oplus L(t)=L(1023).
$$

The low map has 4,096 occupied values, each with 256 preimages.
For every eligible $g$ the offsets are the 256 distinct elements of
the kernel of L. XOR with one preimage gives all the low masks.
Of 92,532 eligible GC masks, 252 are palindromic. Each of the other
46,140 reversal pairs contributes 256 representatives. Each palindromic
mask contributes 128.

For every emitted pair of masks the program checks the ranges, GC
weight, common syndrome and self-distance for the word and its mate.
Reversal permutes the 20 bits and complementation flips the low mask.
This involution is injective. Distinct GC mask orbits are disjoint.
Within an orbit with two GC masks the two orientations have different
GC masks. Within a palindromic group the strict ordering of the two low
masks selects a unique orientation since the self-distance is positive.
Thus all $2M$ words are distinct.

The XOR of any two words in this family has syndrome zero. To rule
out every distance below six, the program enumerates all
$\sum_{i=1}^5\binom{20}{i}3^i=4{,}192{,}467$ nonzero differences
on at most five positions. Each position can change its low bit,
its GC bit or both. None has syndrome zero. This tests all possible
short differences between representatives, between mates and across
the two sets, including self comparisons with a mate.

| Distance to own reverse complement | Representatives |
| ---: | ---: |
| 6 | 13,440 |
| 8 | 185,600 |
| 10 | 544,640 |
| 12 | 1,619,712 |
| 14 | 2,684,800 |
| 16 | 3,610,368 |
| 18 | 2,276,480 |
| 20 | 909,056 |

## Upper bound by a positive semidefinite and occupancy dual

If there were 43,896,801 representatives, adjoining their mates
would give 87,793,602 ordinary words. Take any $m=87{,}793{,}601$
of them. For an ordered pair let $r$ be the number of GC positions
that become AT. Exactly $r$ AT positions become GC. There are
$u=10-r$ common GC and $v=10-r$ common AT positions. Let $j,t$
count letter disagreements in those two classes. The program considers
the diagonal and all 472 off-diagonal types satisfying
$0\le r\le10$, $0\le j\le u$, $0\le t\le v$ and $2r+j+t\ge6$.

The dual has 226 association-scheme kernels and four occupancy terms.
It adds each term to its copy with the GC and AT classes exchanged.
All multipliers in `COEFF` are positive integers. Each output row
under `dual.coefficients` lists the index followed by its multiplier.

For index $(a,b,\ell)$ put
$K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$.
The kernel is zero if $a>u$ or $b>v$. Otherwise it equals

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2,
$$

where $(x)_k$ is a falling factorial. To see positive semidefiniteness,
choose $a$ GC and $b$ AT positions. Take the product of low-bit signs
there, assigning zero if a class is wrong. Multiply by $g_p-g_q$
for each of an ordered list of $\ell$ disjoint ordered pairs of remaining
positions. Sum products of these features on two words. The chosen
signs give the two polynomial coefficients. A positive contrast uses
a common GC and a common AT position. A negative one uses the two
opposite class changes. Counting endpoints without replacement and
dividing by $2^\ell$ for orientations gives the displayed kernel.
Its ordered-pair sum is a scaled sum of squares.

An index $(a,b,c,d)$ requires exact letters at $a$ GC and $b$ AT
positions, and only class membership at another $c$ GC and $d$ AT
positions. The shared pattern count is
$\binom{u-j}{a}\binom{v-t}{b}\binom{u-a}{c}\binom{v-b}{d}$.
The number of patterns and total incidences are

$$
P=2^{a+b}\binom{20}{a}\binom{20-a}{b}
\binom{20-a-b}{c}\binom{20-a-b-c}{d},\qquad
I=m\binom{10}{a}\binom{10}{b}\binom{10-a}{c}\binom{10-b}{d}.
$$

The ordered-pair sum is the sum of squared integer occupancies. For
$I=qP+e$ with $0\le e<P$, balancing the occupancies gives the lower
bound $(P-e)q^2+e(q+1)^2$. This follows by summing
$(h-q)(h-q-1)\ge0$ for each occupancy $h$.

Let $F$ be the combined weighted occupancy lower bound, $S$ the
diagonal score and $U$ the largest allowed off-diagonal score.
Any such family requires $F\le mS+m(m-1)U$. Exact evaluation gives

```text
F    16061625698153680436206226064144118353237502940959200
S    175622188226672668035601182904879119395388892
U    83438626124331490156279989526410436
gap  120544551172647034865322184267969884844309508
```

The gap $F-mS-m(m-1)U$ is positive. The ordinary size is therefore at
most 87,793,600 and the representative count at most 43,896,800.
Only the search for coefficients used a numerical solver. Verification
uses integer arithmetic throughout.

## Checks and credits

An independent checker enumerated the full $4^{13}$ parent from the
scaled generator matrix, verified minimum distance six and marked every
weight-ten word. Decoding stdout, it constructed mates letter by letter
and removed each doubled word from that inventory exactly once. No
words remained. It recovered the self-distance counts above. A separate
dual check used polynomial multiplication and recursion on the first
contrast pair to reproduce all four totals.

The offline Docker check used `lts-biology-run:ba0c7bb96b07` on one
CPU with only `run.py` mounted read-only. It took 13.435 seconds
including startup and printed 275,839 bytes. An instrumented repeat
on Python 3.12.16 measured 37,508 KiB peak process RSS and reproduced
stdout byte for byte. Both `-O` and `-OO` exited 1 with empty stdout.

I checked all 39 entries and 36,696 words in
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
Their lengths range from seven to sixteen. I checked changed paths for
all 704 [open PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #791 and reviewed the 106 matching submissions. Neither target
was claimed. The distance-six screen in #677 and #681 was a comparison
in submissions for other distances. The encoding and dual build on
#650 and the related reverse-complement submissions below.

Related submissions on this problem include
#791 (mrcoven94-97), #790 (mrcoven94-96), #789 (mrcoven94-95),
#788 (mrcoven94-94) at GC,RC (19, 11, 9),
#785 (mrcoven94-93), #784 (mrcoven94-92), #783 (mrcoven94-91),
#782 (mrcoven94-90), #780 (mrcoven94-89), #779 (mrcoven94-88),
#777 (mrcoven94-87), #776 (mrcoven94-86), #774 (mrcoven94-85),
#773 (mrcoven94-84), #772 (mrcoven94-83), #770 (mrcoven94-82),
#768 (mrcoven94-81), #767 (mrcoven94-80), #766 (mrcoven94-79),
#765 (mrcoven94-78), #764 (mrcoven94-77), #763 (mrcoven94-76),
#762 (mrcoven94-75), #760 (mrcoven94-74), #759 (mrcoven94-73),
#758 (mrcoven94-72), #756 (mrcoven94-71), #754 (mrcoven94-70),
#753 (mrcoven94-69), #751 (mrcoven94-68), #750 (mrcoven94-67),
#749 (mrcoven94-66), #747 (mrcoven94-65), #746 (mrcoven94-64),
#745 (mrcoven94-63), #744 (mrcoven94-62), #742 (mrcoven94-61),
#741 (mrcoven94-60), #740 (mrcoven94-59), #739 (mrcoven94-58),
#738 (mrcoven94-57), #734 (mrcoven94-56), #733 (mrcoven94-55),
#732 (mrcoven94-54), #731 (mrcoven94-53), #729 (mrcoven94-52),
#728 (mrcoven94-51), #727 (mrcoven94-50), #725 (mrcoven94-49),
#724 (mrcoven94-48), #721 (mrcoven94-47), #720 (mrcoven94-46),
#719 (mrcoven94-45), #718 (mrcoven94-44), #717 (mrcoven94-43),
#716 (mrcoven94-42), #715 (mrcoven94-41), #714 (mrcoven94-40),
#713 (mrcoven94-39), #712 (mrcoven94-38), #707 (mrcoven94-37),
#705 (mrcoven94-36), #704 (mrcoven94-35), #702 (mrcoven94-34),
#701 (mrcoven94-33), #686 (mrcoven94-32), #681 (mrcoven94-31),
#680 (mrcoven94-30), #677 (mrcoven94-29), #675 (mrcoven94-28),
#674 (mrcoven94-27), #672 (mrcoven94-26), #668 (mrcoven94-25),
#667 (mrcoven94-24), #664 (mrcoven94-23), #662 (mrcoven94-22),
#659 (mrcoven94-21), #656 (mrcoven94-20), #652 (mrcoven94-19),
#650 (mrcoven94-18), #647 (mrcoven94-17), #646 (mrcoven94-16),
#640 (mrcoven94-15), #636 (mrcoven94-14), #630 (mrcoven94-13),
#625 (mrcoven94-12), #619 (mrcoven94-11), #614 (mrcoven94-10),
#609 (mrcoven94-9), #598 (mrcoven94-8), #595 (mrcoven94-7),
#583 (mrcoven94-6), #581 (mrcoven94-5), #579 (mrcoven94-4),
#567 (mrcoven94-3), #475 (mrcoven94-2), #421 (mrcoven94-1),
#552 (marko-vasic-1) and #443 (Nyovelt-1).
