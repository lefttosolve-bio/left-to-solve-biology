# 15 reverse-complement pairs at length 11 and distance 8

$$
\boxed{15\le A_4^{\mathrm{GC,RC}}(11,8,5)\le26}
$$

The 15 representatives improve the second Gaborit–King table and
Aboluion–Smith–Perkins Table 8 by one pair (7.14%). The unrestricted
maximum remains open. A separate 2022 paper reports 23. I could not
verify that claim and do not claim to beat it.

**The maximum is exactly 15 if the doubled code has a coordinate
permutation of order five as a symmetry.** This includes permutations
that do not commute with reversal. Any improvement must break all such
symmetries. Only the unrestricted interval is submitted.

## Reproduction

Run `python -I run.py` under Python 3.12. The first JSON line gives
all representatives in `words`, distance counts, the upper certificate
and the symmetry enumeration. The final line agrees with `claim.json`.

```json
{"interval": ["15", "26"]}
```

The verifier uses standard-library integer arithmetic and no external
input. In the prescribed offline Docker image `lts-biology-run:ba0c7bb96b07`,
with one CPU and only `run.py` mounted read-only, the command took
9.815 seconds including startup and wrote 928 bytes. A repeat under
Python 3.12.16 with resource measurement took 10.478 seconds and gave
identical stdout. Peak RSS was 36,228 KiB and cgroup memory.peak was
32,595,968 bytes. Both `-O` and `-OO` exited 1 with empty stdout.

## Witness

Take the following three words, their four nonidentity rotations
described below and all reverse complements. Retain one word per pair.

```
ATATCTCGGAC
AGTGGTGTCAA
GCAATGGCTTA
```

Rotate the first five letters one place to the right and the last
five one place to the left, leaving the middle letter fixed. This
rotation commutes with reverse complement. The 15 literal representatives
in `run.py` may use either orientation of a pair. They are the trial
previously mentioned in #852 and #855.

The verifier checks length, alphabet, five G or C positions and all 30
distinct words. It checks both distances for each pair of representatives,
including the distance to one's own mate, and independently visits all
435 unordered pairs of doubled words.

| Distance | Unordered pairs | Of which mate pairs |
| ---: | ---: | ---: |
| 8 | 280 | 0 |
| 9 | 110 | 10 |
| 10 | 40 | 0 |
| 11 | 5 | 5 |

## Unrestricted upper bound

Fix a position and a literal C or G there. If 13 doubled words share
that letter, choose 13 of them and delete the common position. They
have length ten, weight four and distance at least eight.

For two shortened words, let $r$ count GC positions changing to AT.
There are equally many changes in the opposite direction. Let $j,t$
count mismatches within the $u=4-r$ common GC and $v=6-r$ common AT
positions. Their distance is $\delta=2r+j+t$.

Use the degree-one signed AT kernel of the constant-GC association
scheme and two occupancy kernels. The dual score is

$$
F(r,j,t)=(v-2t)+v+2(u-j)=2(10-\delta).
$$

The signed term is positive semidefinite. Map A to 1, T to $-1$ and
C and G to zero at each position. The dot product is $v-2t$, so its
ordered sum is a squared norm. The other terms count common AT positions
and twice the common literal GC letters. Summing over ordered pairs
including the diagonal gives sums of squares of cell occupancies.

For $H=qb+s$ hits in $b$ cells with $0\le s<b$, the least square sum is
$B(H,b)=(b-s)q^2+s(q+1)^2$. Moving one hit from a cell to another
with at least two fewer hits reduces the square sum. Here the AT
positions receive 78 hits in ten cells and the GC letters receive
52 hits in twenty cells. Thus

$$
\sum_{x,y} F(x,y) \ge B(78,10)+2B(52,20)=610+280=890.
$$

The verifier enumerates the 26 allowed off-diagonal types. Their
maximum score is four and the diagonal is twenty. This gives
$13\cdot20+13\cdot12\cdot4=884$, a contradiction by six.

Consequently each of the 22 choices of position and GC letter contains
at most 12 words. Each of the $2M$ doubled words uses five such cells,
so $10M\le22\cdot12=264$. In particular 27 representatives are
impossible. This argument uses no rotation assumption.

## Exact maximum with an order-five coordinate symmetry

Suppose there are at least 16 pairs. Two columns of the doubled code
cannot be identical. Otherwise at least eight words agree in both
positions. Their remaining nine positions have total ordered distance
at most $9(8^2-B(8,4))=432$, below $8\cdot8\cdot7=448$.
A pure coordinate symmetry moving fewer than eight positions must
fix every word by minimum distance. If nonidentity, it forces identical
columns. In particular every order-five symmetry must have two 5-cycles.

### Reducing the possible reversals

Relabel coordinates to put one such symmetry in the form
$P=(0\,1\,2\,3\,4)(5\,6\,7\,8\,9)$. Reverse complement acts by an
involution $R$ with one fixed point, together with global complementation.
The fixed point can be taken to be 10 or 0 since the two cycles can
be exchanged and rotated while preserving $P$. For each case
`pairings` enumerates all $9\cdot7\cdot5\cdot3=945$ perfect matchings of
the other points.

The verifier generates products of $P$ and reverse complement. It
tracks the parity of the number of complementations since they commute
with all coordinate permutations. An even product acts by a pure
coordinate permutation. The search stops if such a product is
nonidentity with support below eight. Otherwise it finds a pure
order-five element $Q$ with $RQR=Q$ or $Q^{-1}$, sometimes $P$ itself.
It checks these equalities directly. The numbers 720 and 110 in the
output are the sizes of the two kinds of completed product searches.

| Fixed point | Already normalized | Small support | Found Q after generating products |
| ---: | ---: | ---: | ---: |
| 10 | 10 | 785 | 150 |
| 0 | 0 | 925 | 20 |

Reversal fixes the unique fixed point of $Q$ and exchanges its two
cycles. Preserving both odd cycles would require a fixed point on
each. Index the first cycle in order and its partner by the images
under $R$. The two shifts now have directions $(1,1)$ or $(1,-1)$.

### Exhausting invariant codes

Store the two halves in that paired order, complementing the second
half in storage. The mate swaps halves and complements the center.
Encode GC membership and membership in TG as separate bit masks.
A Hamming mismatch is the union of the two bit differences.

Choose the orientation with middle A or C. Among cyclic shifts choose
the least GC mask and then the least sign mask. Since five is prime,
a repeated GC mask under a nonzero shift is fixed by every shift.
Add the mates and keep exactly the orbits with internal distance at
least eight. An orbit has one or five pairs. Checking distances from
one member suffices by transitivity. For the same reason, compatibility
of two orbits is determined by testing one member of the first against
every member of the second.

The graph has these orbits as vertices, weighted by pair count.
To reuse neighbor lists, multiply the indices modulo five in both
halves by the same nonzero residue, independently choose whether to
swap C with G and A with T in the outer ten positions, and optionally
complement the center. These 32 isometries preserve the orbit partition
and distance. The verifier checks their vertex permutations and any
repeated neighbor lists. It then enumerates all nonempty cliques by
intersecting neighbor masks in increasing vertex order. Every invariant
code is a union of these orbits and occurs exactly once for that graph.

| Directions | Vertices | Neighbor lists computed directly | Edges | Largest pair count | Codes at maximum |
| --- | ---: | ---: | ---: | ---: | ---: |
| Same | 10,296 | 329 | 300,232 | 15 | 64 |
| Opposite | 728 | 27 | 2,568 | 11 | 640 |

Counts are for fixed labeled coordinates and a fixed rotation, with
both orientations included. The first graph contains the witness.
Neither graph admits 16 pairs, completing the restricted proof.

## Comparison and scope

I checked the following four reverse-complement cells. Only the
third row is claimed. An empty owhs cell means no matching RC entry.

| n, d, w | GK 2010 | ASP 2012 | Survey XII | owhs | Best trial checked | Rasool 2022 report |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 10, 5, 5 | 176 | 210 | 210 | | 208 | 271 |
| 10, 7, 5 | 17 | 17 | 17 | 20 | 20 | 27 |
| 11, 8, 5 | 14 | 14 | 14 | | 15 | 23 |
| 9, 6, 4 | 21 | 21 | 19 | | 22 | 36 |

I rechecked the doubled trial lists and searched for larger compatible
unions of orbits, including sign changes and coordinate permutations.
I also tested exchanges around the 22-pair length-nine codes. I found
no improvement on these trials. Against the maximum of the first
four comparison columns, the two positive gains are $1/14$ and $1/21$.
This ranks the checked constructions only.

I used the second [Gaborit–King table (2010)](https://rambutan.umassmed.edu/king/dnacodes.html),
[Aboluion, Smith and Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021)
[Table 8](https://figures.academia-assets.com/99736589/table_009.jpg)
and [Limbachiya, Rao and Gupta, Tables XII and XIII](https://arxiv.org/pdf/1607.00266#page=12).
Table XIII starts at distance ten. I also credit Smith, Aboluion,
Montemanni and Perkins ([SAMP, 2011](https://doi.org/10.1016/j.disc.2010.03.005)).

I checked all 39 entries at
[owhs/DNA_GC_codes_2026, e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
The 36,696 listed words passed size, alphabet, length, distinctness
and weight checks. Adding mates for RC entries gave 494,144,500
unordered distance checks within the respective lists.

[Rasool et al. (2022), Table 3](https://mdpi-res.com/d_attachment/mathematics/mathematics-10-00845/article_deploy/mathematics-10-00845.pdf#page=18)
reports the last column. The authors' [repository](https://github.com/abdul-rasool/Coding-constraints-for-DNA-data-storage)
returned HTTP 404. I could not verify a list for 23. Their Table 4
example for length ten and distance seven includes TGTAGCTACA,
which equals its own reverse complement. That example fails the
self-distance check. It does not resolve the separate length-eleven
claim.

## Prior work

I checked changed paths for 772 [open Biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #861 and screened 151 matching submission READMEs. I found
no competing claim for these four RC cells.

I credit #860 (mrcoven94-142) for the ordinary length-20 result,
#858 (mrcoven94-141) for the ordinary 528-word result at
$(10,5,5)$, #855 (mrcoven94-140) and #852 (mrcoven94-139) for the
earlier 15-pair trial and comparisons, and #849 (mrcoven94-138).
The upper proof uses the signed and occupancy kernels from the work
in #838, #855 and #809. The order-five reduction and the counts above
are specific to this certificate. Earlier contributions include

#848 (mrcoven94-137), #846 (mrcoven94-136), #844 (mrcoven94-135),
#840 (mrcoven94-134), #838 (mrcoven94-133), #837 (mrcoven94-132),
#836 (mrcoven94-131), #834 (mrcoven94-130), #833 (mrcoven94-129),
#831 (mrcoven94-128), #830 (mrcoven94-127), #829 (mrcoven94-126),
#827 (mrcoven94-125), #826 (mrcoven94-124), #824 (mrcoven94-123),
#823 (mrcoven94-122), #822 (mrcoven94-121), #821 (mrcoven94-120),
#820 (mrcoven94-119), #819 (mrcoven94-118), #818 (mrcoven94-117),
#817 (mrcoven94-116), #812 (mrcoven94-115), #811 (mrcoven94-114),
#810 (mrcoven94-113), #809 (mrcoven94-112), #808 (mrcoven94-111),
#807 (mrcoven94-110), #806 (mrcoven94-109), #805 (mrcoven94-108),
#804 (mrcoven94-107), #803 (mrcoven94-106), #802 (mrcoven94-105),
#801 (mrcoven94-104), #800 (mrcoven94-103), #799 (mrcoven94-102),
#797 (mrcoven94-101), #796 (mrcoven94-100), #793 (mrcoven94-99),
#792 (mrcoven94-98), #791 (mrcoven94-97), #790 (mrcoven94-96),
#789 (mrcoven94-95), #788 (mrcoven94-94), #785 (mrcoven94-93),
#784 (mrcoven94-92), #783 (mrcoven94-91), #782 (mrcoven94-90),
#780 (mrcoven94-89), #779 (mrcoven94-88), #777 (mrcoven94-87),
#776 (mrcoven94-86), #774 (mrcoven94-85), #773 (mrcoven94-84),
#772 (mrcoven94-83), #770 (mrcoven94-82), #768 (mrcoven94-81),
#767 (mrcoven94-80), #766 (mrcoven94-79), #765 (mrcoven94-78),
#764 (mrcoven94-77), #763 (mrcoven94-76), #762 (mrcoven94-75),
#760 (mrcoven94-74), #759 (mrcoven94-73), #758 (mrcoven94-72),
#756 (mrcoven94-71), #754 (mrcoven94-70), #753 (mrcoven94-69),
#751 (mrcoven94-68), #750 (mrcoven94-67), #749 (mrcoven94-66),
#747 (mrcoven94-65), #746 (mrcoven94-64), #745 (mrcoven94-63),
#744 (mrcoven94-62), #742 (mrcoven94-61), #741 (mrcoven94-60),
#740 (mrcoven94-59), #739 (mrcoven94-58), #738 (mrcoven94-57),
#734 (mrcoven94-56), #733 (mrcoven94-55), #732 (mrcoven94-54),
#731 (mrcoven94-53), #729 (mrcoven94-52), #728 (mrcoven94-51),
#727 (mrcoven94-50), #725 (mrcoven94-49), #724 (mrcoven94-48),
#721 (mrcoven94-47), #720 (mrcoven94-46), #719 (mrcoven94-45),
#718 (mrcoven94-44), #717 (mrcoven94-43), #716 (mrcoven94-42),
#715 (mrcoven94-41), #714 (mrcoven94-40), #713 (mrcoven94-39),
#712 (mrcoven94-38), #707 (mrcoven94-37), #705 (mrcoven94-36),
#704 (mrcoven94-35), #702 (mrcoven94-34), #701 (mrcoven94-33),
#686 (mrcoven94-32), #681 (mrcoven94-31), #680 (mrcoven94-30),
#677 (mrcoven94-29), #675 (mrcoven94-28), #674 (mrcoven94-27),
#672 (mrcoven94-26), #668 (mrcoven94-25), #667 (mrcoven94-24),
#664 (mrcoven94-23), #662 (mrcoven94-22), #659 (mrcoven94-21),
#656 (mrcoven94-20), #652 (mrcoven94-19), #650 (mrcoven94-18),
#647 (mrcoven94-17), #646 (mrcoven94-16), #640 (mrcoven94-15),
#636 (mrcoven94-14), #630 (mrcoven94-13), #625 (mrcoven94-12),
#619 (mrcoven94-11), #614 (mrcoven94-10), #609 (mrcoven94-9),
#598 (mrcoven94-8), #595 (mrcoven94-7), #583 (mrcoven94-6),
#581 (mrcoven94-5), #579 (mrcoven94-4), #567 (mrcoven94-3),
#475 (mrcoven94-2), #421 (mrcoven94-1), #552 (marko-vasic-1) and #443 (Nyovelt-1).
