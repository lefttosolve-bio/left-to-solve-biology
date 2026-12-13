# The $(10,11)$ case on an arbitrary finite ordered alphabet

Computer-assisted construction, pending independent review. This is
an explicit selector on 20-letter windows. The proof combines a
transition argument with an exhaustive check of possible spacings.
It applies to any finite ordered alphabet. The reported interval
is for DNA. See [Kille et al.](https://doi.org/10.1093/bioinformatics/btae736)
for the bound. Appendix A below gives the base rule used here.

## Why the preceding rule needs to change

The earlier rule looks back at most two letters when the top token
has length two. Over the binary alphabet put $U_j=01$ followed by
$j-2$ zeroes. In any concatenation of the following types with length
21, the greatest pair is $(01,00)$ at the displayed starts. If all
occurring arc types have the same weight class, positive or nonpositive,
all starts are kept. These circles are primitive since the unique
exceptional gap or the unique largest gap fixes a start.

| Circle | Cost if both or all three types have the same weight class |
|---|---:|
| $U_4^4U_5$ | 5 |
| $U_5^3U_6$ | 4 |
| $U_{11}U_4U_6$ | 4 |
| $U_{11}U_5^2$ | 4 |

Thus 4 and 5 must be in opposite classes and so must 5 and 6.
Then 4 and 6 are in the same class, leaving no choice for 11.
This obstruction applies to the old keys even with arbitrary weights
on the full arc strings.

## Revised rule

Use the tokenization, height comparison, earliest tie convention and
offset correction of Section 1 of Appendix A. Make the following changes.

1. At a token $A$ of length two, let the backwards allowance be **three**
   letters. Keep taking whole strictly smaller tokens back to this limit.
   As before $B$ lists them from nearest to farthest. For equal first
   words of length two, compare the second words solely by the levels
   below, higher better. Other first lengths keep the old comparison.

| Lengths of backwards tokens in order visited | Level |
|---|---:|
| Empty | 0 |
| 1 | 1 |
| 1,2 | 1.5 |
| 2 or 1,1 | 2 |
| 2,1 or 1,1,1 | 3 |

2. At a first length of two and level 1, assign the following weights
   by distance $d$. All unlisted distances have weight zero.

| $d$ | 3 | 5 | 7 | 9 | 11 | 13 | 15 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Weight | 1 | −1 | −1 | −21 | 1 | 1 | −1 |

3. At all other keys use the two-valued choice below
   with $q=|A|+|B|$. Explicitly the weight is $21$ except for the following
   cases of weight $-1$, with $b=21-d$.
   * $d=q$.
   * $d>10$ and $2q<b<3q$.
   * $q+d>10$ and $3q<b<4q$.

Equal levels for a given first word have the same $L=|B|$. Extending
a backwards list by one more permissible token strictly increases its
level. For example when the nearest token has length one, adding a
two-letter word now ranks above the singleton and below two singletons.
This intermediate comparison is needed at a switch.

## Why the transition calculation still works

As in Appendix A, rank the full pairs around the circle. Let $K$ count
the greatest pairs including all ties in the table. Compute the kept
starts by testing sums on proper stretches of weights, as defined there.
Their cost is again the sum of the ceilings of successive kept distances
divided by ten.

Here is the verification of the changes to that argument. The support
of a greatest pair with first length $m$ is still the $L$ letters before
its start and the $m$ letters from the start. Supports are disjoint
since a backwards scan stops before another greatest first word.
Cutting off backwards tokens strictly lowers the score at each removal.
The ordering on the other full contenders is fixed as a hole crosses
one support. These facts suffice for the winning intervals in Section 2
of Appendix A, including ties by height. They also apply to a two-letter
runner when a longer first word is partially visible. That runner's
backwards scan cannot cross the longer first word.

The correction in Section 3 uses only first words. It is unchanged.
The only affected inequality is the bound on how far before a start
its influence can disappear. In the notation there $l$ for a singleton
or $L$ for several kept starts can now be 3 when $m=M=2$. This is still
less than $w=10$. In a switch requiring a free incoming step at a loss
of backwards information, the required correction was bounded by $l-1$
or $L-1$. It can now equal 2, beyond the allowed correction from a
two-letter opponent. The exceptional geometry would require the next
winner at distance **8**. Indeed for a singleton $b-10-1=2$ gives
$b=13$ and $P=8$. With several kept starts $10-D=2$ gives $D=8$.
All smaller required corrections still fit. No later step or switch
at completion of a first word used the old bound on backwards length.

### Excluding that geometry

For several kept starts the loss switch is used only for nonpositive
total weight. Two successive kept starts eight apart with $L=3$ have
no intervening greatest pair because $q=5$. The weight at distance
eight is $21$, making the total positive, a contradiction.

For a singleton put the outgoing start at 0 and the supposed incoming
one at 8. Compare the two holes $-4,-3$ relative to zero. Both first
words are fully visible. The key at 8 is unchanged, and that at zero
loses the last backwards token. The occurrence at zero precedes the
one at 8 in both windows. At $-4$ zero must win, and at $-3$ eight
must win.

If the level at 8 equals the full level at zero, both supports have
length five. There is no equal contender between them and the weight
$21$ already puts eight above zero at $-4$. A higher level also makes
zero's win impossible. Thus the level at 8 must be strictly below
the old level and at least the shortened level. The only possibilities
are the following.

* The level drops from 3 to 2 and eight has level 2. For this tie the
  equal contenders from zero to eight have spacings at least four.
  The possibilities are $8$ and $4+4$. Both have negative weight sum.
* The level drops from 1.5 to 1 and eight has level 1. The spacings are
  at least three. The possible partitions are $8$, $3+5$, $5+3$ and
  $4+4$. All have sum zero under the special table.

In both cases zero still beats eight at $-3$, using the earlier position
on equality. This excludes the sole missing correction. It proves
forwardness and the cost formula without a computer check.

## Counting the charges

The target in 21 shifts is 21 on constants, 7 at least period three,
and 3 at least period seven or 21. Constants have a single window value
and are immediate. For one or two kept starts the cost is three and
the repetition count divides the number kept, hence is one.
We may therefore assume at least three greatest pairs and a nonconstant
circle. If all first words coincide then the token tiles the circle
with least period its length. Every start is kept and the cost is exact.
Otherwise the greatest first word has a copy with a smaller predecessor,
so the winning backwards list is nonempty and $q\ge3$.

### Support length at least five

Since each gap is at least $q$, there are at most four greatest pairs.
With three, the only spacing with a gap above ten is $11,5,5$ in some
order. The two gaps of five are negative and the eleven is positive.
With four the only possible distances are $6,5,5,5$ in some order.
Again the larger gap alone is positive. When there are only three
and all distances are at most ten, no deletion is necessary. The lower
bound ensures cost at least three in each case.

### Support length four

A gap longer than four must be at least six. For first length two,
one extra letter would be a singleton token that fits in the three-letter
allowance, contradicting the full level. For first length three the
backwards length is one and a singleton would likewise fit.
Consequently five such gaps cannot sum to 21. With four starts the
only possibilities up to order are $4,4,4,9$ or $4,4,6,7$.
The nine or the six respectively is positive and all others negative.
With three starts an oversized gap requires $13,4,4$ or $11,6,4$.
Only the thirteen or the six respectively is positive. This settles
all cases where the unfiltered gaps might cost more than three.

### Support length three

This requires first length two and level 1. Every greatest first word
is preceded either by an equal first word or by a singleton, since a
smaller two-letter predecessor would give level 2. A singleton before
a greatest first word must itself be immediately preceded by a greatest
first word. Any smaller token would fit and increase the level. Thus
between consecutive greatest first words there is either nothing or
exactly one singleton. The level-1 starts are exactly the copies just
after singletons. The distances between those starts are all odd,
at least three, and sum to 21.

Seven starts force all gaps to be three, the same first word followed
by a singleton throughout. The period is three and all seven are kept.
For five starts the gap multiset must be $3,3,3,3,9$ or $3,3,3,5,7$
or $3,3,5,5,5$. For three we need only consider a gap over ten.
The following table lists every required order up to rotation.
It gives the kept **positions**, taking the first gap to start at zero.
The entries come from the sums of the listed weights over the proper
arcs ending at or starting from each candidate.

| Ordered gaps | Kept positions |
|---|---|
| 3,3,3,3,9 | 12 |
| 3,3,3,5,7 | 9 |
| 3,3,3,7,5 | 9 |
| 3,3,5,3,7 | 6 |
| 3,3,7,3,5 | 6 |
| 3,3,5,5,5 | 6,11 |
| 3,5,3,5,5 | 3,11,16 |
| 11,3,7 | 14 |
| 11,7,3 | 11 |
| 11,5,5 | 11,16 |
| 13,3,5 | 16 |
| 13,5,3 | 13 |
| 15,3,3 | 0 |

The only row with three kept positions has distances $8,5,8$.
Every row therefore gives three charges. This completes the proof.

## DNA count and checks

On four letters the numbers of rotation classes of least periods
$1,3,7,21$ are $4,20,2340,209430785460$, respectively, by subtracting
the counts for proper divisors and dividing by the period. The cost
per least period is one for each of the first three types and three
for the fourth. The resulting exact density is

$$\frac{628\,292\,358\,744}{4\,398\,046\,511\,104}
=\frac{78\,536\,544\,843}{549\,755\,813\,888}.$$

Run 'python -I run.py' with the standard library. The function f
takes 20 uppercase DNA letters and returns the zero-based offset.
The program rechecks 154 ordered spacing lists with three or more starts
and recomputes the total by least period. As a further consistency check
it runs the actual selector on all 99,880 binary rotation classes.
Only the spacing proof and the transition analysis justify the extension
to DNA. These require human review. All computations are exact.

# Appendix A. The base rule and the cost of its transitions

Let $n=2w+1$, $w\ge2$, and use any finite ordered
alphabet. The window after a hole contains $n-1$ letters. Write $[x]$
for the residue in $0,\dots,w-1$. A transition between offsets $x,y$
has advance $1+y-x$. A forward rule has nonnegative advances and pays
one charge for each positive advance. On a circle of least period $p$
the target for the full turn is $(n/p)\lceil p/w\rceil$, by the
[necklace bound](https://doi.org/10.1093/bioinformatics/btae736).

## 1. A window rule and a formula for its cost

Ignore letters before the first occurrence of the least visible letter.
Split the rest at every occurrence of that letter. Each token begins
with the least letter. Include the last token exactly as seen. Compare
words first by length, then lexicographically, larger better.

At each token $A$ of length $m$ walk backwards through preceding tokens.
Stop before the first one at least as good as $A$, before exceeding
$m$ letters of backwards text, or when the list runs out. Concatenate
the accepted tokens in the order visited, preserving the order of letters
within each. Call the result $B$. Compare the pairs $(A,B)$ by their
first and then second words. Write $L=|B|$ and $q=m+L$.

Among occurrences of the greatest pair, start the first at height zero.
From one to the next add an integer weight of the intervening text, from
the first start inclusive to the second exclusive. The weight can depend
on the pair and $n$. Use the same function throughout. Take the highest
occurrence with earliest ties. The main text specifies the weights and the modifications to this base rule.

Let its window index be $i$ starting at zero. Set $u=n-1-i$, the distance
from this start to the hole. Begin with $f=[i]=[-u]$. If $u\le w$, inspect
earlier tokens $C$ at indices $j<i$. Put $D=n-i+j$ and $z=D-w-1$.
Among those with $0\le z<|C|$ use the greatest **first word** $C$ with
earliest ties and add its $z$ to $f$. If there is none, add zero.
This is the only correction. It fits since $|C|\le m\le u$ and $f=w-u$
before correction.

### Prediction from the full circle

Use all tokens in circular order. Unless otherwise stated $A,B,m,L,q$
now refer to the greatest full pair. Its $K$ starts are spaced at least
$q$ apart when $K\ge2$. Indeed each preceding list stops before another
copy of $A$. Record the weights between successive greatest pairs,
including the wrap. Keep the following starts.

* For positive total weight, keep a start if every nonempty proper
  consecutive stretch of weights ending there has strictly positive sum.
* Otherwise keep it if every such stretch starting there has nonpositive sum.

Proper means fewer than $K$ arcs. A sole start is always kept. With
$D_j$ the positive distances between successive kept starts, using $n$
for a singleton, the exact cost for **any** choice of weights is

$$\sum_j\lceil D_j/w\rceil.$$

One or two kept starts therefore suffice for optimality. A period shift
preserves the set, and $n$ is odd, so the repetition count then equals one.
For two starts the two ceilings sum to three. Each deletion of a start
can only reduce or preserve the cost.

## 2. Who wins as the hole moves?

If the least letter occurs once, a visible copy wins without correction.
Just before and after the exceptional hole the offsets are $0,w-1$,
so any output in that hole works. The two incident charges and one
internal wrap give three. Henceforth there are at least two copies.
The least letter is always recovered. Only the token at the hole can
be missing or shortened. Other tokens may lose some of their preceding
list. No pair increases.

The support of a greatest pair starting at $a$ is the integer interval
$[a-L,a+m-1]$. It has full score exactly off this interval. The supports
of distinct greatest pairs are disjoint. If the hole is inside one, all
other greatest pairs occur in their circular order starting just after
the affected copy. Their connecting text is visible. The same order
holds when the hole is in the preceding list, since the list contains
no other greatest first word.

On the doubly infinite sequence of greatest pairs use cumulative heights.
Moving a full turn adds the total weight. For positive total, the kept
positions are the strict records over the whole past. They exist by
positive drift. A consecutive visible list containing a record chooses
its last record. For nonpositive total the kept positions are the maxima
over their respective future tails, allowing ties. They exist by periodicity
or negative drift, and a list containing one chooses its first such maximum.
These facts follow by comparing every earlier or later height and using
the earliest tie rule. In each case
one turn suffices for the record test.

**Several kept starts.** For positive total a kept start $a$ takes over
at hole $a+m$. For nonpositive total its successor takes over at hole
$a-L$. At least one kept start always has full score.

**One kept start among several greatest pairs.** Rotate it to zero. It wins
when complete. During holes $-L,\dots,m-1$ the same other winner $P$
is chosen, since the other greatest pairs and their connecting text are
fixed. Use $l=L$, $T=m$ below.

**A unique greatest pair.** Again rotate it to zero. There is a fixed
other winner $P$ while zero is unavailable. More precisely it wins from
hole $-l$ through $T-1$, for some $0\le l\le L$, $1\le T\le m$.
Here are details covering the possible partial ties.

* If another first word $A$ exists, only those other copies compete when
  zero is missing or has a shorter first word. On the entire support at
  zero their own preceding lists and mutual comparison text are fixed.
  Their scans stop before zero and the support's backwards part lies
  strictly after the last such competitor. At negative holes in the
  support, zero comes before all these competitors. Its preceding list
  shortens monotonically as the hole approaches zero. A tie with their
  greatest second word has a fixed comparison by height, since all
  intervening text from zero onwards is unchanged. Thus it loses once
  at $-l$, possibly only at zero, and returns at $T=m$.
* Otherwise $l=0$. Throughout holes $0,\dots,m-1$ every other full pair
  and their mutual order are unchanged. Their backwards scans stop
  before zero. Let $M$ be the length of their winner's first word.
  The growing prefix at zero can tie that length only at hole $M$.
  It wins from $T=M$ or $M+1$, with $T\le m$.

In either singleton case let $P$ also denote the other winner's positive
position, $b=n-P$, and $M$ its first length. Then $P\ge m\ge T$,
$b\ge M+l$, $M\le w$, $M\le T\le M+1$, and $0\le l\le M$.
If $l>0$, both first words coincide and $T=M=m$. In particular $l<w$
because $l=w$ would require at least $3w$ letters.

## 3. Paying exactly for the kept distances

While a start governs successive holes at distances $u$ from itself,
the offset is $[-u]$ plus a constant correction through $u=w$, and
$[-u]$ thereafter. Indeed the candidates at distances $D>w$ before
the next copy of that start are fixed full first words throughout
the first block. No backwards list is needed for the correction.
An internal wrap at $w$ costs one charge of size $w$ minus the
correction. All other internal advances are zero.

Two equal first lengths $M$ cannot both start in $w+1,\dots,w+M$,
since their starts are separated by at least $M$. Hence when a
greatest competing length $M$ is there, its $D-w-1$ is the correction.

### One kept start

Zero governs $T,\dots,2w-l$, using distances from zero. The other start
governs $-l,\dots,T-1$, using distances $b-l,\dots,b+T-1$ from $P$.
Both corrections $\alpha$ at zero and $\beta$ at $P$ are at most $M-1$
when used. For the latter, if zero has a strictly longer first word then
$l=0$ and $b\le w$ whenever a correction at $P$ is possible, excluding
zero from its distant candidates.

First let $T\le w$. Put $s=[P-1]=[-b]$. Zero's interval has one internal
wrap and ends at offset $l$. The other interval has

$$\mathbf 1\{s+l\ge w\}+\mathbf 1\{s<T-1\}$$

internal wraps, by counting multiples of $w$ among $b-l,\dots,b+T-2$.
In fact the first indicator counts a crossing before distance $b$ and
the second a crossing from $b$ onwards.

* At the switch to $P$, if $s+l\ge w$ then $b>w$ because $b\ge M+l$.
  Now $b-l\le w$ and the competitor zero lies at distance $b$ from
  $P$, with $0\le b-w-1\le l-1<M$. It has length $M$. Consequently
  the corrected offset is $w-b+l+(b-w-1)=l-1$, making this step free.
  Otherwise the raw incoming offset is $s+l\ge l$ and the step costs one.
* At the switch to zero, if $s<T-1$ then $P>w$ since $P\ge T$.
  At zero's start $P$ qualifies with $z=s<M$, so $\alpha=s$.
  The outgoing correction has expired since $b+T-1>w$.
  The offsets $w+s-T+1,w-T+s$ make this step free.
  Otherwise the previous offset is at most $s-T+1+\beta$, with
  $\beta=0$ if expired. The advance is at least $w-s-\beta>0$.
  Indeed if $\beta>0$ then $b\le w$, so $w-s=b\ge M>\beta$.

This totals three. If $T=w+1$, necessarily $M=w$, $P=w+1$, $b=w$
and $l=0$. Zero governs $w+1,\dots,2w$ with no wrap. The other start
uses distances $w,\dots,2w$ with one wrap. Both final offsets are zero
so both switches cost one, again giving three.

### Several kept starts with nonpositive total

For a gap $D$ ending at the winner the distances from that winner
are $n-D-L,\dots,2w-L$. Here $m\le n-D-L$ and $L<w$ by disjointness.
The last offset is $L$. Writing $s=[D-1]$, internal wraps number

$$\lfloor(D+L-1)/w\rfloor
=\lceil D/w\rceil-1+\mathbf 1\{s+L\ge w\}.$$

At the incoming step the preceding winner leaves offset $L$. If
$s+L<w$ the new offset is at least $s+L$, so the step costs one.
Otherwise $D\le w$ because $D\le n-m-L$. The preceding start is at
distance $n-D>w$ from the incoming start, with $z=w-D<L\le m$.
The correction applies at $n-D-L\le w$ and gives the new offset $L-1$.
This step is free. Counting the incoming step with the interval gives
$\lceil D/w\rceil$.

### Several kept starts with positive total

For a gap $D$ starting at the winner the distances are $m,\dots,D+m-1$.
Write $s=[-D]$. The internal wraps number

$$\lfloor(D+m-2)/w\rfloor
=\lceil D/w\rceil-1+\mathbf 1\{s<m-1\}.$$

If $s<m-1$ then $D\le w$ since $D\le n-m-L$. The outgoing correction
has expired at $D+m-1>w$. At the next winner the outgoing start is
at distance $n-D$ and supplies $z=s<m$. The offsets $w+s+1-m,w-m+s$
make this step free. Otherwise the outgoing offset is at most
$s+1-m+\beta$, where $\beta\le m-1$ is zero if expired. The new offset
is at least $w-m$, giving advance at least $w-s-\beta>0$. For positive
$\beta$ we have $D\le w$ and $w-s=D\ge m$. Counting the outgoing
step with this interval proves the asserted cost in the last case.
