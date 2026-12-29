# An exact four-letter rule at width 12 and k-mer length 13

Computer-assisted result, pending independent review. The goal here is exact
attainment for one parameter pair of the [Kille et al. bound](https://doi.org/10.1093/bioinformatics/btae736).

**Claim.** On an ordered alphabet of four letters the rule below always
moves forward and attains density

$$
\frac{135\,107\,988\,821\,200}{1\,125\,899\,906\,842\,624}
=\frac{8\,444\,249\,301\,325}{70\,368\,744\,177\,664}.
$$

## How to check it

Run 'python -I run.py' using only the standard library. The function
f takes 24 uppercase DNA letters and returns an offset. The table is
embedded in the source. Its original JSON has SHA-256
ed9d907ba2a030e1e0fcd6e89d20b0e0a4a9f81bce7ad2a01b5179fe5a5fd9ac.

The program checks the 308,684 boundary representatives, all 2,354
keys, the 200 odd lists and the 178 and 1,456 spacing tests below.
It computes an exact rational density by rotation classes. This is
a compressed verification. The human reviewer should check the
reduction to the listed cases, including when the maximum token changes.
There is no sampling error or floating-point computation.

## 1. Rule

Use the terminology and cost calculation of Appendix A.
Set $w=12$, $n=25$. For a circular word in 25 positions, the window
at hole $h$ reads positions $h+1,\ldots,h+24$. An offset $x_h$ in
$0,\ldots,11$ gives advance $1+x_{h+1}-x_h$. Each positive advance
costs one. The goal is nonnegative advances and $\lceil p/12\rceil$
charges per least period $p$.

Ignore text before the first visible minimum letter. Split the rest at
each occurrence of that letter. Each resulting token begins with the
minimum. Use the last token as written. Compare tokens by length then
lexicographically, larger better. For each token $A$ of length $m$,
collect the preceding whole tokens backwards, stopping before any token
at least as good as $A$, before exceeding the allowance, or at the end
of available tokens. Write $B$ for the concatenation in order visited,
retaining letter order within each token. The allowance is $m$ letters,
except it is three for $m=2$. Write $L=|B|$, $q=m+L$.

Compare by $A$, then by $B$. For $m\ne2$ use length then lexicographic
order for $B$. For $m=2$ write $S$ for the one-letter minimum and $C$
for any smaller two-letter token. Rank the second words in increasing
order as follows.

* Empty, then $S$, then every $SC$ tied as one level.
* For $D$ in increasing order through $SS$ and the possible $C$,
  put $D$ and immediately above it $DS$, before proceeding to the next
  $D$.

For example $SC$ means the singleton was visited **first** and $C$
second. All extensions strictly improve the score. Ties always have
the same $L$. The only rank that merges different texts is $SC$.
For a fixed $A$ in DNA there are at most two possible $C$.

### Table case

Let $J=(x_0,\ldots,x_{r-1})$ be the increasing window indices of the
greatest pairs, with indices starting at zero. When $m=2,L=1,r\ge2$
use the following rule in place of all the subsequent steps.
Write $a$ for the index of the first visible minimum. Form a bit mask
$M$ whose bit $i$ is set exactly when $x_i\ge12$ and there is a
two-letter token at index $x_i-11$. Equivalently the symbol there
is the minimum and the next one is larger, since all tokens have
length at most two. Look up

$$ (M,a,x_0,\ldots,x_{r-1}) $$

as decimal integers separated by commas. Return the stored offset
as is. Section 2 proves that every necessary entry exists.

### Other cases

Give the first greatest pair height zero. Between successive greatest
pairs add a weight depending on their distance $d$ and, for $q=5$,
their actual second words $B_0,B_1$ in this order. Use the highest
occurrence with earliest ties.

* For $q=4$ use the following table, zero elsewhere.

| $d$ | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 13 | 14 | 15 | 17 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| weight | −1 | −1 | −1 | 25 | 1 | 25 | −1 | 25 | 25 | 1 | 1 | 1 |

* For $q=5$ give distance ten weight 100. At all other distances
  give a rise $B_0<B_1$ weight 20 and a fall weight $-5$.
  With equal texts use 1 if $d\ge7$ and zero otherwise.
* Otherwise use 1 if $d>q$ and zero otherwise.

At the winning index $i$ use $i\bmod12$. When $i\ge12$ consider
earlier tokens at $j<i$ with $0\le z=12-i+j<|C_j|$, where $C_j$
denotes the token at $j$. Add the $z$ of the greatest such first word
with earliest ties, or add zero if there is none. This is precisely the
correction of Appendix A. In particular when $m=2$ the correction is
one exactly in the situation indicated by the corresponding mask bit.

## 2. Exhaustive reduction for the table case

If the circular minimum occurs just once, the rule can give any in-range
offset when it is hidden. Its two neighbors have offsets 0 and 11 by
the single-minimum argument of Appendix A. To see that even such a
window has a defined output, complete it with its own visible minimum
at the hole. That completion has at least two minima and the very same
window. Thus consider circles with at least two minima, so the minimum
is recovered at every hole.

Use the **full** circular tokens including all letters. With the hole
inside a token $X$, all other first words remain intact. They may lose
some backwards information. If $X$ is not missing, it appears as the
terminal prefix of $X$. In particular no full pair can improve at a hole.
For a token of length two $A$, say an occurrence is marked if its
backwards list is just $S$. When no token exceeds $A$, this means it
follows a singleton which itself follows $A$. Another smaller predecessor
would fit into the allowance.

### All greatest full pairs have first length two and list S

Every $A$ follows either another $A$ or a singleton immediately after
an $A$. Otherwise a strictly better list would occur. The circle is
tiled by $A$ and isolated $S$ tokens. Marked starts have successive
odd distances $d\ge3$. The word at a marked start through the letter
before the next is $A^{(d-1)/2} S$. This also describes a single mark.
The check enumerates every ordered composition of 25 into such distances,
with $A=02,S=0$. Increasing relabeling preserves every decision. There are
200 lists including the periodic one with five equal parts.

### A greater full pair exists and some window uses the table

Let $A$ be the two-letter first word of that window's highest pairs.
There are two possibilities.

1. Some full token exceeds $A$. It must be the token $X$ at the hole,
   and is unique. Every other token has length at most two. Backwards
   scans at other copies of $A$ stop before $X$. Their lists at this
   hole are the same as on the circle. Hence none scores above $S$.
   At most one of the visible tied starts comes from the prefix of $X$,
   so at least one other $A$ has list $S$.
2. The greatest full token is $A$ itself. Any occurrence of $A$ with
   list above $S$ must have lost information. The intervals of letters
   used by distinct occurrences of $A$ and their lists are disjoint,
   because the scan stops before another $A$. Thus there is a unique
   occurrence $X=A$ above $S$. All others score at most $S$ and at
   least one of them has list $S$. In this case the actual hole may
   be in the list immediately **before** $X$.

Rotate the circle to start at $X$ of length $m$. Read the remainder
as a linear sequence. Until the last $A$, each $A$ either appears
alone just after $X$ or an $A$, or follows a single $S$ just after
$X$ or an $A$. Even one intervening smaller two-letter predecessor
would give a list above $S$, as would a second singleton. After the
last $A$, only $S$ and smaller two-letter tokens $C$ can occur. Hence
the remainder has the form

$$ (A\ \text{or}\ SA)^*\, (S\ \text{or}\ C)^* $$

with at least one $SA$ in the first part. In particular $2\le m\le22$.

**Compression.** Keep $S=0,A=02$ and replace every $C$ by $01$.
For $m=2$ take $X=02$ or $03$ according as it is equal to or above
$A$. For $m>2$ keep the first letter zero and encode the second by
1, 2 or 3 according as it is below, equal to or above the second
letter of $A$. Put 1 in the remaining positions of $X$.

Here is why this preserves the required test over the entire circle.

* If $X>A$, it always wins when fully visible. While it is missing or
  truncated, all other $A$ lists are unchanged and there is at least
  one marked $A$. A prefix of $X$ competes with them only at length
  two, or beats them outright when longer. In a two-letter tie its
  list can be empty, $S$, or above $S$. This distinction uses only
  the retained token types.
* If $X=A$ with the unique better list, it wins off its support.
  On its support all other $A$ lists are intact. The only issue is
  whether $X$ still beats them, ties the marked starts, or loses.
  Again only the token types matter. In either case no competition
  between two different $C$ texts ever has to be resolved. When
  several marked starts tie the same indices, mask and first-minimum
  position are used. With a lone winner its index is preserved.
* For the ordinary correction all earlier candidates have length at
  most two. Indeed when $X$ has length above two it is the winner,
  absent, or a terminal prefix. Two length-two tokens cannot start
  at consecutive positions. Thus an eligible positive correction
  cannot depend on the order of the different smaller letters.
* The distinguished full $X$ remains unique either by its greater
  first word or by its strictly better list. The original and the
  representative therefore both have least period 25.

The verifiers generate the entire indicated family, allowing extra
cases, and evaluate the rule on every rotation through the least period.
They check range, nonnegative advances, and exact cost. This deals
also with the possible switch from an extended list to $S$, for
which a height comparison alone could be insufficient. The same
reduction to the two indicated word families works at any odd length
with the stated backwards allowance for two-letter tokens and the
corresponding correction, provided table decisions use only these
retained data. Existence of a suitable table at other lengths is a
separate question.

## 3. Height comparison on the other circles

We may now assume that no window uses the table and that the full
greatest pair does not have first length two with list $S$. For one
or two kept starts the cost is three unless the word is constant,
which is immediate. We justify use of the general calculation carefully.

Apply Sections 2 and 3 of Appendix A with one change in
the allowance, as in Appendix B. For clarity, if
there are $K$ greatest full pairs, put their weights on the $K$
successive gaps around the circle. For positive total keep the starts
at which every nonempty proper stretch of weights ending there has
strictly positive sum. Otherwise keep starts from which every such
stretch has nonpositive sum. A single start is kept. For successive
kept distances $D_i$ the calculation gives nonnegative advances and cost

$$ \sum_i \lceil D_i/12\rceil. $$

Here are all the changes needed to that calculation.

* As before, greatest supports are disjoint and each extension of a
  backwards list strictly increases its score. The support of a start
  $a$ runs from $a-L$ through $a+m-1$. All the tied occurrences have
  the same lengths. The order of the unaffected contenders stays
  fixed when one occurrence is hidden. Their actual second words
  are available at both ends of each comparison, so the new weight
  using both of them works for the same cumulative-height argument.
  If a unique full winner shortens its list to tie the other greatest
  candidates, its actual tied list is fixed throughout this tie.
  Subsequent shortening strictly lowers it. The same argument applies
  to the contenders when a longer unique first word is hidden.
* The offset correction still uses only the first words. As in
  Appendix B, the only exceptional bound is a backwards extent three
  with two-letter first words. With the outgoing winner at zero, the
  step from hole $-4$ to $-3$ can require correction two at the incoming
  winner. For a single kept start, $b-12-1=2$ with $b=25-P$ means the
  incoming start $P$ is at ten. For several kept starts and nonpositive
  total, $12-D=2$ gives the very same geometry. All smaller required
  corrections fit. The bound on a correction when returning at
  completion of a first word is unchanged.

It remains to exclude a switch from zero to ten on that step.
Both first words are identical and visible in order. The incoming
start's list is fixed. The old list at zero has length three. Removing
the last backwards token drops $DS$ to $D$ or $SC$ to $S$.
There is no intermediate rank. Consequently there are just two ties
to consider, since ten could neither have beaten zero strictly before
the step nor lose to it strictly after.

* If ten ties the **old** score, two consecutive tied starts at distance
  ten give a weight of 100, excluding zero's win. With an intervening tie
  there must be precisely two distances of five by disjointness.
  To beat the intermediate start after the change, ten must gain
  strictly positive weight on the second five because the intermediate
  start is earlier and remains visible. That gain is 20. The first
  weight is at least $-5$. Ten would already have beaten zero.
* If ten ties the **shortened** score $D$, the tied distances between
  zero and ten are at least four. The only partitions are $10$, $4+6$,
  $6+4$ and $5+5$. Each gives strictly negative sum under the weight
  table for four. Zero would still win against ten. A tie at shortened
  score $S$ that selects ten uses the table with at least two tied
  starts. This was included in Section 2.

This excludes the missing geometry directly even for multiple kept
starts. All remaining switches, wraps and their counts follow from
Appendix A.

## 4. Evaluating the formula

If all tokens are identical their common length divides 25 and is the
least period because each token starts with the minimum and has no
other copy of it. All starts are kept. This includes constants.
Otherwise a greatest first word has a strictly smaller predecessor
somewhere, so the best list is nonempty. Section 2 has covered $q=3$.
We have $q\ge4$ and all gaps between greatest starts are at least $q$.

A period shift preserves the kept set, so the repetition count divides
its size. With one or two kept starts the word is primitive and the
ceiling sum is three. With at least three greatest starts and $q\ge4$
there are at most six. A nonprimitive word now requires five greatest
starts, each five apart.

For $q\ge6$ there are at most four. With four the distances must
be $6,6,6,7$ in some order, so only the end of the seven survives.
With three only $6,6,13$ in some order could exceed cost three.
Only the end of the thirteen survives then. Deletion of starts cannot
increase the ceiling sum.

For $q=4$, a gap five is impossible. The extra letter would be a
singleton immediately before the backwards list, and would fit
the allowance both for $m=2,L=2$ and for $m=3,L=1$. This also excludes
repetition five. For $q=5$, give identical second words equal labels.
When texts differ but ranks coincide they are $SC$ with at most two
choices, so ordered binary labels suffice. For five gaps of five,
the supports tile the entire word. Equal labels make the word periodic
with least period five. Unequal labels preclude period five, as a shift
by five would have to preserve every letter of each support. This is
why a tie-breaker that ignores the letters here would be inadequate.

The finite check iterates over all ordered lists with at least three
parts, sum 25 and parts at least $q$, excluding five when $q=4$.
For four it uses one label assignment per list. For five it uses every
binary labeling of the starts. It applies the proper-stretch tests and
sums the ceilings over successive retained distances. The costs are
three throughout except for the specified equal-label tiling, where
they are five. This finishes the proof for every circle.

There are 4 constant classes, $(4^5-4)/5=204$ classes of period five
and $(4^{25}-4^5)/25$ of period 25. Each class contributes one charge
per least period in the first two cases and three in the third. Dividing
the resulting total by $4^{25}$ gives the claimed density.

## How the certificate was found

The original table search encodes window offsets by
thresholds. On each path it enforces forward advances and bounds how
many can be positive. It uses the full odd-spacing circles and short
paths straddling the disappearance of a superior token. At the latter
boundary the fixed surrounding offsets leave a budget of two charges.
A missing two-letter predecessor can disappear as a whole. Omitting
that path initially gave a false candidate detected by the boundary
check. Recording the index of the first visible minimum supplied extra
information for the corrected search. The search requires python-sat.
Its constraints and solver need not be trusted for the proof, since
the checker reads the stored table and tests the actual circular
representatives.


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



# Appendix B. The three-letter allowance at width ten for comparison

This is the width-ten argument referenced above. The width-twelve argument in the main text supplies its own exceptional-distance check.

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
