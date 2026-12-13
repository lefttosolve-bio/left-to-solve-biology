# Exact forward DNA sampling at width 13 and fragment length 14

This is a local computer-assisted proof, awaiting independent review. The proposed rule attains the [Kille et al. necklace lower bound](https://doi.org/10.1093/bioinformatics/btae736) at a single parameter pair. On uniform DNA its density is

$$
\frac{2\,001\,599\,834\,386\,904}{18\,014\,398\,509\,481\,984}
=\frac{250199979298363}{2251799813685248}.
$$

Run `python -I run.py` with Python 3.12. The two tables are included. The standard library suffices. Function f takes a string of 26 uppercase DNA letters and returns a starting offset in the range 0 through 12. The script checks finite families and counts by periods. It uses exact integers throughout. The reduction to these families is mathematical and needs human review. This is not a literal scan of the $4^{27}$ DNA strings.

The new ingredient is a choice among tied starts from their visible spacings. Earlier work on these parameters used a sum of weights between tied starts. A sum of this type need not express the new choice. A consistency condition when a final tied start appears allows the new rule to coexist with the old rule on other windows. The original height and transition argument is included as Appendix A.

## 1. The selector

Let $n=27$, $w=13$. On a circle, hole $h$ leaves the 26 symbols after it visible, in order. The advance from offset $x$ to $y$ is $1+y-x$. We need nonnegative advances and exactly $\lceil p/13\rceil$ positive advances in a least period $p$ of each circle.

Ignore letters before the first occurrence of the least visible letter. Split at each occurrence of that letter. Each token begins with a minimum. Use the last token as seen. Compare tokens by length then lexicographically, larger better. At each token $A$ of length $m$ walk backwards through strictly smaller whole tokens. Stop before a token at least as great as $A$, before exceeding $m$ letters or when the list runs out. The allowance is three instead when $m=2$. Concatenate these tokens in the order visited, retaining letter order inside each token, to get $B$. Put $L=|B|$, $q=m+L$.

Compare pairs first by $A$ and then by $B$. For $m\ne2$ use length then lexicographic order for $B$. For $m=2$ let $S$ be the singleton minimum and $C$ any strictly smaller two-letter token. Rank the lists from lowest to highest as follows. Different $C$ texts are tied in a given rank.

$$
\varnothing,\ S,\ SC,\ SS,\ SSS,\ C,\ CS .
$$

Extending a list strictly increases its rank. Tied lists have equal lengths. Write $J=(x_0,\ldots,x_{r-1})$ for the increasing zero-based window indices of the greatest pairs. Only maximum first words can win, so the program need only form lists for those.

### Direct table for $m=2,L=1,r\ge2$

Return the entry of the 6,579-entry direct table, without any further correction. Its key in order consists of the following integers.

1. A bit indicating that the last visible letter exceeds the minimum.
2. A bit mask with bit $j$ set exactly when $x_j\ge13$ and a two-letter token begins at $x_j-12$.
3. The index of the first visible minimum.
4. All entries of $J$ in order.

### Spacing table for $m=2,L=3$

Use the 185-entry table called ties. Its key is the list of the $r-1$ successive differences between entries of $J$, excluding any wraparound. The stored answer is an index into $J$. Use the indexed entry as the winner. The empty gap list selects the only entry. The correction below applies.

### Other winners

Give the first greatest pair height zero. Add the weight between successive greatest pairs according to the distance $d$ between their starts. Use the earliest greatest height. For the following two rows unlisted entries are zero.

| Support size | Pairs of distance and weight |
|---|---|
| $q=4$ | (4,1), (5,-27), (6,1), (7,-27), (8,1), (9,-27), (10,1), (11,-27), (12,1), (13,-1), (14,1), (15,-1), (16,1), (17,-1), (19,-1) |
| $q=5,m>2$ | (5,1), (7,-27), (8,1), (9,-1), (10,1), (12,-1), (14,-1), (15,1), (17,-1) |

Otherwise the weight is one for $d>q$ and zero for $d\le q$.

### Correction

For the chosen index $i$, start with $i\bmod 13$. If $i\ge13$ consider earlier tokens at $j<i$ for which $0\le z=13-i+j<\text{length of token at }j$. Add the $z$ from the greatest such first word, taking the earliest tie. Add zero if there is none. Since each earlier token has length at most $m\le26-i$, the answer stays in range.

When $m=2$ the correction is precisely the bit used in the direct mask. Only $j=i-12$ can have a positive correction. When its token has length two, a token at $i-13$ can only be a singleton. Hence the length-two token wins. This proves the equivalence between the direct test and the correction code.

## 2. Exhaustive reduction for the table case

If the circular minimum occurs just once, the rule can give any in-range
offset when it is hidden. Its two neighbors have offsets 0 and 12 by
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
The check enumerates every ordered composition of 27 into such distances,
with $A=02,S=0$. Increasing relabeling preserves every decision. There are
351 lists, including periodic ones.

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

with at least one $SA$ in the first part. In particular $2\le m\le24$.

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
  representative therefore both have least period 27.

The verifier generates the entire indicated family, allowing extra
cases, and evaluates the rule on every rotation through the least period.
It checks range, nonnegative advances, and exact cost. This deals
also with the possible switch from an extended list to $S$, for
which a height comparison alone could be insufficient. The same
reduction to the two indicated word families works at any odd length
with the stated backwards allowance for two-letter tokens and the
corresponding correction, provided table decisions use only these
retained data. Existence of a suitable table at other lengths is a
separate question.

The terminal bit in the key is also preserved since the compression preserves exactly the minimum positions. In these families a greatest list of length three at a two-letter token can occur on the superior token alone. The extra spacing table never needs to break such a tie here. On the 815,993 boundary representatives and 351 odd lists checked by the program, all 6,579 keys are reached.

## 3. Full ties with a three-letter backwards list

Consider full circular comparisons whose greatest pairs have $m=2,L=3$ and at least two starts. Each support at start $a$ is exactly $[a-3,a+1]$ modulo 27. The supports are disjoint because the backwards scan stops before an equal first word. Each contains the same sequence of token lengths, even when their texts differ. All tokens on the circle have length at most two.

Every maximal pair with its full support visible is intact. A maximal pair cut by the hole drops in rank or disappears. Lesser pairs cannot increase. At most one maximal support is affected, so there is always an intact maximum. Thus, if the window starts at $s$, the visible winners before tie breaking are exactly the full starts $a$ with $3\le x=(a-s)\bmod27\le24$. Consecutive visible indices are at least five apart and span at most 21. More generally this same spacing bound applies to any window using the spacing table, since its visible supports are disjoint and fit. All such gap tuples, including the empty tuple, give exactly 185 keys. The program verifies the key set and the range of every entry.

The correction bit at a given full start $a$, when applicable, records a two-letter token at $b=a-12$ modulo 27. All visible indices $x\ge13$ put this test strictly inside the window, so it has a single value for this start across all such windows. Place the known supports with their token boundaries.

- Every start $a$ begins a two-letter token. If the backwards list is $SSS$ there is no further two-letter token in that support. For $SC$ or $CS$ there is one additional such token at $a-3$ or $a-2$ respectively, since the backwards list is written in order of visit.
- Set the bit to one when $b$ is a known two-letter start. Otherwise it is zero when $b$ is in a support, because that location is a singleton or internal to a token. It is also zero if $b$ lies outside and $b+1$ is in a support. In that case $b+1$ begins the support and is a minimum.
- Allow either value elsewhere. This can only add test cases.

The routine check_ties enumerates every ordered composition of 27 into at least two parts of size at least five. These are all possible successive distances, with the first start at zero. It tries the three support forms and all allowed assignments of bits. Over the 1,629 resulting cases it computes the visible indices and actual table decisions at each of the 27 shifts, using the fixed bits exactly when $x\ge13$. It verifies nonnegative advances and exactly three charges per full turn. The only possible least periods are 9 and 27 since the repetition count divides both 27 and the number of full maxima, between two and five. Both have target three per full turn.

## 4. Why the other cases keep their cost

Exclude circles already covered by Sections 2 and 3. If several greatest full pairs exist, there is always an intact greatest pair. The ordinary height rule therefore applies whenever those maxima use heights. If there is a unique greatest full pair, place its start at zero. Appendix A uses a single fixed runner-up start while zero is unavailable. We verify this point for the modified choices.

- With another occurrence of the same greatest first word, the other lists and their relative order are fixed while zero is affected. The list at zero can shorten to a tie on the backwards side. A tie using the spacing table cannot first appear that way. Its first length would have to be two, and any actual shortening leaves at most two backwards letters. For a runner-up chosen by the spacing table, zero either still beats the runner-up or drops below its level. The fixed relative gaps give the same runner-up throughout its winning interval. Ordinary tied comparisons behave as in Appendix A.
- With a unique greatest first word, during the holes inside it the other pairs and their mutual order are fixed. The growing prefix at zero is last in the window. It can tie the other top first length only once. If this tie uses the spacing table, the new occurrence is appended to the existing tied list. For every nonempty gap tuple $G$ the program verifies that the chosen index is either the last index or the index chosen on the tuple with its last gap removed. Thus if the new occurrence loses, the old winner does not change. The ordinary height rule has the same property. This is the only one-sided consistency requirement on the spacing table outside Section 3.

Consequently the intervals in Appendix A still apply, including the one-start interval with $T=M$ or $M+1$. The correction uses first words only. The sole relaxed bound is $l$ or $L$ up to three when the competing first words have length two. These values are below 13. In a switch from zero due to loss of backwards information the required correction was at most $l-1$ or $L-1$. A required correction of two could exceed the allowance. For a singleton, $27-P-13-1=2$ requires the incoming winner at $P=11$. For a nonpositive total over several kept starts, $13-D=2$ gives the same distance. This requires the step from hole $-4$ to $-3$.

At these two holes both first words are visible, zero earlier, and the list at 11 is fixed. Removing the last token from a length-three list lowers its rank by exactly one level. The incoming rank must tie the old or shortened level. A tie at the old level gives two full greatest length-five supports, already handled in Section 3. A tie at the shortened singleton goes through the direct table in Section 2. For a shortened list of length two, the successive tied distances from zero to 11 are $11$, $4+7$, $7+4$, $5+6$ or $6+5$. All have strictly negative weight sum in the first row. Thus 11 cannot beat zero on this step. This excludes the only missing correction. All other switch bounds and the calculation of nonnegative advances in Appendix A use no change.

### Finite spacing check for the ordinary height rule

If all tokens are identical, each token start is kept, the token length is the least period and the ceiling sum is exact. Otherwise some greatest first word has a smaller predecessor. Its list is nonempty. Except for Section 2 the winning support has length at least four. Hence there are at most six greatest starts. A repetition count divides their number and 27, so the target in a full turn is three, whether the least period is 9 or 27. With one or two kept starts the ceiling sum is three.

It remains to check the ordinary weights when at least three greatest pairs exist. Their distances are at least $q$, so $4\le q\le9$. At $q=4$ distance five is impossible, since an extra singleton would fit the allowance for both $m=2,L=2$ and $m=3,L=1$. At $q=5,m>2$ the same argument excludes six. Any extra single letter between supports must be a whole singleton since both supports use whole tokens. The routine check_other tries all ordered spacing lists satisfying these necessary conditions. For each it tests the proper stretches of weights from Appendix A and sums the ceilings of the kept distances over 13. The counts of lists for $q=4$ through 9 are 331, 103, 75, 28, 10 and 1. All give three.

## 5. Counting and reproducibility

The least periods divide 27. The numbers of classes of periods 1, 3, 9 and 27 are $4,(4^3-4)/3,(4^9-4^3)/9,(4^{27}-4^9)/27$. Each contributes respectively 1, 1, 1 and 3 charges per least period. The count is therefore

$$4+(4^3-4)/3+(4^9-4^3)/9+3(4^{27}-4^9)/27=2\,001\,599\,834\,386\,904.$$

Both tables were obtained using Boolean satisfiability search. No solver runs during verification. The direct table was developed in the earlier near-optimal construction. The new table came from choosing one winner per relative spacing tuple, constraining every admissible correction pattern and requiring stability on appending a final candidate. Only the supplied tables and checks are needed. These results were developed with OpenAI Codex. No independent priority claim or formal verification is made.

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
