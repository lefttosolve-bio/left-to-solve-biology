# Extremal Tanglegrams: Classification and the Failure of Nested Extremality

**Ranbaixin · Research note for manual review · 21 December 2026**

[Problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number) · Computer-assisted proof with executable source below. The contribution concerns the incidence of maximizing classes. All numerical maxima are treated as replications. No claim of priority or resolution of the general asymptotic question is made.

The author used OpenAI Codex (GPT-6) for mathematical exploration, programming, checking and drafting. The independent checks below refer to different algorithms. They do not imply independent human review.

## Abstract

An extremal tanglegram need not extend a smaller extremal tanglegram, even when it contains many extremal restrictions two levels down. We compute all maximizing classes through twelve matched leaves, with and without exchange of sides. With exchange, the numbers at sizes 9–12 are 24, 7, 73 and 8. None of the seven ten-leaf classes can mediate a chain of maxima at sizes 9, 10 and 11. Yet 72 of the 73 eleven-leaf classes contain a nine-leaf maximizer. A three-by-three block calculation accounts for 198 of the 199 successful two-deletions. All eight twelve-leaf classes contain ten-leaf maximizers and none contains an eleven-leaf maximizer. We also give a second-moment identity for arbitrary induced decks and find that the multiset of two-deletion minima distinguishes all 73 eleven-leaf maximizing classes.

## 1. Objects and scope

A tanglegram is a pair of rooted full binary trees with a bijection of their leaves. Label both ends of each matched pair alike. A layout orders the two child subtrees at every internal node on each side. A pair of labels crosses when its relative orders disagree. Write $c(T)$ for the minimum number of crossings, $\gamma(n)$ for its maximum at size $n$, and $E_n$ for the maximizing classes. Unless specified, the equivalence relation admits simultaneous relabeling, rooted tree isomorphisms and exchange of the two trees. “Ordered” below fixes the sides but still ignores child order. A leaf means one matched pair throughout.

The numerical values serve as checks against earlier work, including [Czabarka, Liu and Székely](https://doi.org/10.37236/12194), [the size 9–11 computation](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/154) and [the size 12 computation](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/372). The questions here concern **all** maximizers and their incidence. Earlier exact computations include [#357](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/357), [#110](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/110), [#43](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/43), [#48](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/48) and [#128](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/128). See also [#310](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/310) for larger odd sizes. These PRs are cited as public reports.

For the two side conventions compare [Gessel](https://arxiv.org/abs/1509.03867) on counting the full universe. There is direct precedent for classifying maximizers and studying their layout distributions in [#542 at 33](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/542) and the [36-leaf catalogue](https://github.com/sturdy4days/left-to-solve-biology/blob/e6694bd051b18c4585b0b550c3a95f02dda72df6/notes/tanglegram-maximum-crossing-number/sturdy4days-17.md). Here we ask which classes occur inside each other and how much information survives when each restriction is replaced by a numerical invariant.

For nonempty $S$, trim both trees to $S$ and suppress vertices with one child, including at the root. The resulting object is $T[S]$. The rooted hierarchy of clusters (descendant leaf sets, including singletons) determines a tree, since the parent is the smallest strictly larger cluster. Trimming replaces every cluster $C$ by $C\cap S$, discarding empty sets and repetitions. Indeed, precisely the paths with identical nonempty intersections contract. Hence $T[S][U]\cong T[U]$ for $\varnothing\ne U\subseteq S$. This also proves that an isomorphism transports any nested sequence of subsets, including when it exchanges sides. Every layout restricts to a layout, so $c$ is monotone under containment.

Define $w(T,Q)$ as the number of subsets inducing a copy of $Q$ and $D_k(T)=\{Q\in E_k:w(T,Q)>0\}$. These weights count subsets of a single representative, without dividing by automorphisms or counting different isomorphisms. Put $M_k(T)=\max_{|S|=k}c(T[S])$ and $\delta_k(T)=\gamma(k)-M_k(T)$. Then $D_k(T)\ne\varnothing$ exactly when $\delta_k(T)=0$.

## 2. Finite classification theorem

**Theorem 1 (computational).** The following table gives the complete counts. A raw hit fixes the left unlabelled shape with natural labels, and records the right unordered tree on these labels. The column “fixed” counts ordered classes isomorphic to their exchanges.

| $n$ | $\gamma$ | raw | ordered | fixed | with exchange | unordered shape pairs |
|---:|---:|---:|---:|---:|---:|---:|
|1|0|1|1|1|1|1|
|2|0|1|1|1|1|1|
|3|0|3|2|2|2|1|
|4|1|4|2|2|2|2|
|5|2|6|2|2|2|2|
|6|4|12|2|0|1|1|
|7|5|222|30|2|16|7|
|8|9|16|1|1|1|1|
|9|11|628|40|8|24|3|
|10|15|820|14|0|7|4|
|11|18|2,560|146|0|73|5|
|12|24|3,616|15|1|8|2|

### Exhaustion and scores

Fix a canonical left display recursively by sorting children first by leaf count, then by shape string. Label its leaves in order. Any matching now amounts to the assignment of these labels to the other tree. Every right tree has a unique root bipartition with the least label on the designated side. Recursing on both blocks produces each unordered labelled tree once. There are $(2n-3)!!$ such trees by insertion of the largest label as sibling of any node, including the root, with deletion its unique inverse. The counts of left shapes for sizes 8–12 are 23, 46, 98, 207, 451. Prefix jobs split a root job again at its larger child whenever that child has at least ten leaves. Their cardinalities are products of the same double factorials. The ledger checks the exact multiset of prefixes and every job size, including jobs with zero hits. Only sizes up to five are cached. At 12 leaves the implementation uses 128-bit masks for 66 pairs.

For fixed left order $x$, each pair has exactly one right lowest common ancestor $v$. If it has $m_v$ pairs and $d_v$ disagree in a reference display, the two choices contribute $d_v$ and $m_v-d_v$. Choices at different nodes concern disjoint pairs. Thus the optimal score is
$$F(x)=\sum_v\min(d_v,m_v-d_v).$$
A cherry contributes zero. Reversing the whole left order preserves $F$. At threshold $g$ we reject only on $F(x)<g$. The natural order works for every left shape. Subsequently the decision tree tests common orders for subsets of shapes, then partitions them. The program checks each path against the full sorted set of non-natural orders modulo reversal. Scores passed down are minima over that path. Each split decreases the number of shapes and the right recursion decreases subtree sizes. A surviving path yields the exact minimum. Each run retains all ties and would print any larger score. There is a tie and no larger score in each run. The first two sizes are immediate.

| $n$ | right trees | pass natural order | raw pairs covered |
|---:|---:|---:|---:|
|9|2,027,025|449,009|93,243,150|
|10|34,459,425|4,259,315|3,377,023,650|
|11|654,729,075|100,604,461|135,528,918,525|
|12|13,749,310,575|673,234,684|6,200,939,069,325|

A separate eleven-leaf traversal inserts labels in increasing order into postfix words, builds literal left permutations, and uses both reversed orientations. It shares the mathematical LCA optimization, but neither the generation algorithm nor the decision tree. The complete hit lists agree. The twelve-leaf traversal uses the same 128-bit program as at sizes 3–11. We have no second unrestricted twelve-leaf search algorithm in this package.

### Quotient proof and checks

For a fixed choice of first tree, order its children canonically at unequal shapes and allow either order at equal shapes. By induction these choices are exactly all isomorphisms to its canonical display. For each, relabel by position and record the unordered second tree, putting the smaller minimum label first at every fork. Every output comes from an allowed relabeling. Conversely every isomorphism to that display has one of the enumerated first-side mappings, and equality of second-side encodings is equivalent to the second rooted isomorphism under the same labels. Intersecting output sets are therefore equal for the same orientation convention. Taking the union of the two orientations implements exchange. A least element under any fixed total order is a complete invariant. The program uses Python's lexicographic order on the string representation of the pair (left shape string, right nested tuple of integers). At each size it numbers these minima in ascending order starting at 001. Each leaf in a shape string is x, and a fork concatenates its children inside parentheses.

We remove entire orbits, checking containment in the remaining hits each time and finally emptiness. Independently, the verifier constructs all planar orders, filters by equality of cluster hierarchies with the canonical display and compares the other side's clusters. It checks the raw sizes, disjointness and coverage. Thus even when the two oriented contributions have different cardinalities they sum correctly, taking their union only once for a fixed class. On ordered classes exchange is an involution. The last class count is (ordered + fixed)/2. Every stored representative has a complete histogram of all $4^{n-1}$ layout pairs and an attaining pair of orders.

## 3. Non-nesting and recovery

**Theorem 2 (computational).** No induced chain of maximizing tanglegrams has consecutive sizes 9, 10 and 11. Nevertheless 72 of the 73 members of $E_{11}$ contain an element of $E_9$. Every member of $E_{12}$ contains elements of $E_{10}$ and $E_9$ and none contains a member of $E_{11}$.

The obstruction can be read off from the complete middle layer. IDs refer to the representatives generated in the appendix. Each arrow in this table deletes one matched pair.

| 10-leaf class | Incoming from size 11 | Outgoing to size 9 |
|---|---|---|
|10-001, 10-002 (each)|11-001, 11-002, 11-003|none|
|10-003|none|none|
|10-004, 10-005, 10-006 (each)|none|9-001|
|10-007|none|9-002 (twice)|

For every representative we tested all nonempty proper subsets. For each restriction a separate program enumerates both full lists of leaf orders and counts inversions via order-disagreement masks. A second verifier computes the minimum and number of minimizing layout pairs independently using LCA groups. It checks the full restricted cluster families and every positive isomorphism. Completeness of Theorem 1 forces every restriction with score $\gamma(k)$ to map to exactly one target class. The two-deletions at 11 also have an independent direct Python histogram check over $4,015\cdot65,536=263,127,040$ pairs. All coefficients agree.

| source → target | sources with hit | distinct targets | class pairs | successful subsets / tested |
|---|---:|---:|---:|---:|
|8 → 7|0|0|0|0 / 8|
|9 → 8|1|1|1|1 / 216|
|10 → 9|4|2|4|5 / 70|
|11 → 10|3|2|6|6 / 803|
|11 → 9|72|21|175|199 / 4,015|
|12 → 11|0|0|0|0 / 96|
|12 → 10|8|6|15|28 / 528|
|12 → 9|8|9|28|73 / 1,760|

The only 11 → 10 sources are 11-001 through 11-003. Each reaches 10-001 and 10-002 once each. Only 10-004, 10-005 and 10-006 reach 9-001, once each, and 10-007 reaches 9-002 twice. These middle sets are disjoint. A nested chain yields a path in the adjacent-level graph. Conversely, after realizing the first arc one transports the next subset along its isomorphism, and transitivity realizes the next arc inside the original representative. Induction realizes any path. This proves the chain obstruction regardless of labeling.

Counting vertices, through size 12 the maximum consecutive chain length is 7, realized from 7 down to 1. With skips the maximum is 10, realized by 12-001, 10-004, 9-001, 7-001, 6-001, 5-001, 4-001, 3-001, 2-001, 1-001. The missing adjacent arcs at 12 → 11 and 8 → 7 already force two omissions. The corresponding maximum with skips through size 11 is 9. No assertion concerns unbounded sizes.

The number of successful double deletions per member of $E_{11}$ has frequencies $0:1,1:14,2:13,3:21,4:24$. Counting distinct targets gives $0:1,1:17,2:14,3:34,4:7$. Missing targets are 9-002, 9-023 and 9-024. The joint values $(M_{10},M_9)$ have frequencies $(15,11):3,(14,11):4,(13,11):64,(12,11):1,(12,10):1$. Subtracting these coordinates from $(15,11)$ gives the gaps. In particular an algorithm restricted to single deletions of value at least 14 would miss 66 maximizing classes.

For a successful unordered double deletion $\{i,j\}$, sort the two scores obtained by deleting $i$ or $j$ first. Their frequencies are

| scores | (11,11) | (11,12) | (11,13) | (12,12) | (12,13) | (13,13) | (13,14) |
|---|---:|---:|---:|---:|---:|---:|---:|
| count |2|2|16|16|84|75|4|

Neither order attains 15. For the three classes admitting a 15 the intermediate scores on successful routes never exceed 12. Maximizing the first step can therefore prevent an optimal second step. Including the five best restrictions of 11-051, which have score 10, adds four pairs (12,12) and one (11,12). The file `data/paths.csv` retains both orders for all 4,015 pairs.

## 4. Structural explanation

### 4.1 Why the single step is rare

Every ten-leaf maximizer has a 5+5 root on at least one side. In 70 of the eleven-leaf classes the two root splits are 4+7 and 3+8. Neither root disappears after one deletion and neither can become 5+5. The remaining three have splits 5+6 and 4+7. The deletion must hit the six-block on the first side. On the second side it must hit the seven-block, since the other root of a ten-leaf maximizer has smaller part 2 or 4. The required six-block there consists of three cherries. The seven-block is a balanced four and a triple, forcing deletion in the triple. The intersection with the first side's six-block is precisely $\{6,10\}$ for each of the three displayed representatives. Both deletions work by the score checks. This explains why the shape test alone leaves exactly six candidates.

The unordered cherry counts for the seven ten-leaf classes are $(2,5)$ once and $(4,5)$ six times. The 73 eleven-leaf classes have $(3,4)$ 58 times, $(4,4)$ 12 times and $(4,5)$ three times. The last three are exactly the successful single-deletion sources. These statements use the complete finite catalogues. We do not propose a universal cherry-count test.

The coarser data can conceal substantial differences. Among the 51 classes of the most frequent shape pair the best ten-leaf score is 12 once, 13 in 46 cases and 14 in four. The number of successful double deletions ranges from zero to four even within this pair. Among the 40 classes with exactly 96 optimal layouts, all four best ten-leaf scores from 12 to 15 occur. Hence neither the shape pair nor the optimum count determines the gap. The two root intersection matrices in the stored orientations have rows (3,1), (5,2) for the 70 classes and (3,2), (4,2) for the three. These contingency tables do not on their own describe the matching inside blocks.

### 4.2 Transversal criterion

A block is a rooted subtree. Suppose each side is partitioned into three blocks and every row block meets every column block in a matched label. Choose **one** label from each of the nine intersections. Each block now induces a triple, with one singleton child and a cherry. Contracting the blocks on each side gives another triple. Call its two sibling blocks the eligible middle blocks. Mark in each row the column containing its singleton, and in each column the row containing its singleton. Let $a,b$ count row marks in the two eligible columns and $d,e$ count column marks in the two eligible rows.

**Lemma 3 (arbitrary ambient size).** The induced transversal has minimum
$$9+\min(a,b)+\min(d,e).$$
It is extremal on nine leaves exactly when all four counts are positive.

**Proof.** For a pair of distinct rows and a pair of distinct columns, exactly one of the two diagonal pairs crosses in any layout. This gives nine crossings. With the coarse column order fixed, each triple in a row can follow it perfectly unless its singleton belongs in the middle. In that case one adjacent interchange suffices and at least one is necessary. The only possible middle columns are the eligible two, and either can be obtained. Minimizing row costs therefore gives $\min(a,b)$. The other direction gives $\min(d,e)$, independently, since it uses the coarse row order and the local column orders. Each minimum is at most one. Apply Theorem 1. $\square$

The constant contribution and the separation into two directions specialize the complete-grid method (see [#233](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/233), [#394](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/394) and [#665](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/665)). The point here is to certify a restriction of a larger object just by its four mark counts.

**Independent count.** Number the blocks on each side $0,1,2$ with 0 the isolated block. The row and column marks are functions $f,g$ on three points each hitting both 1 and 2. There are $27-2\cdot8+1=12$ choices each. These functions determine every local triple. The size-three clusters are intrinsic. The remaining symmetries are the two independent swaps of 1 and 2 and possible exchange of sides. Row and column permutations $p,q$ act by $(qfp^{-1},pgq^{-1})$. Exchange interchanges the functions. Identity fixes 144 pairs. A single swap fixes none (one function would have image in the fixed point). Both swaps fix four, since each equivariant function sends 0 to 0 and permutes the other two. Exchange by itself fixes 12. Composing exchange with both swaps again fixes 12 since one function determines the other freely. With exactly one swap the first function must commute with the transposition and determines the second, giving two choices for each such group element. Burnside's lemma gives $148/4=37$ ordered and $176/8=22$ unordered classes. They account for 9-003 through 9-024. Exhaustion is still needed to rule out other shape pairs beyond the two exceptional classes.

**Application.** Cut both trees of every member of $E_{11}$ at the maximal subtrees of size at most five. Each side has three blocks. Seven cells have size one, two have size two. There are four transversal choices per class. Of these 292 choices, 198 score 11, 86 score 10 and eight score 9. They already give a nine-leaf maximum in 72 classes. Exactly one further successful restriction occurs, deleting $\{2,8\}$ in 11-002 to give 9-001. The computation checks all non-transversal pairs too.

**The exception.** For both 11-008 and 11-051, the double cells are $\{0,2\}$ and $\{7,10\}$. The following entries are $(a,b)$ and $(d,e)$, with eligible blocks ordered as in the stored display.

|deleted|11-008|11-051|
|---|---|---|
|0,7|(1,2) (1,2)|(0,2) (1,2)|
|0,10|(2,1) (0,2)|(1,1) (0,2)|
|2,7|(1,1) (0,3)|(1,1) (0,3)|
|2,10|(2,0) (1,2)|(2,0) (1,2)|

Only the first entry for 11-008 covers both middle choices in both directions. For 11-051 exactly one more deletion pair, $\{4,6\}$, has a shape pair occurring in $E_9$, and it scores 8. This gives a short certificate of failure once the nine-leaf shape list is known. Both sources have the same smaller root sizes $(3,4)$ and $M_{10}=12$. The unordered cherry counts differ, $(4,4)$ versus $(3,4)$, and their numbers of optimal layouts are 96 and 128. Their best nine-leaf minima are attained on one and five subsets respectively.

### 4.3 A second failure at twelve

For 12-007 and 12-008 both roots are 6+6. Deleting one leaf yields 5+6 on both sides, absent from $E_{11}$. The other six classes have four row triples grouped in balanced pairs and three column fours each with two cherries. Every cell contains one label. Two row singletons lie in each of the two sibling columns and none in the isolated column.

The last balance also follows from optimality **within this template**. The diagonal contribution is $\binom42\binom32=18$. The triple term is at most two by the middle-choice argument. For the column term, range uniformly over the eight coarse balanced row orders. A four-block pairing equal to the row pairing costs zero. For either other pairing the optimized costs are 1 and 2 equally often. Indeed in order $1234$ the pairing $13|24$ needs one adjacent swap, and $14|23$ needs two to make both blocks contiguous. Swapping one sibling pair exchanges the costs. Hence the minimum sum of three column costs is at most $\lfloor3\cdot1.5\rfloor=4$. Attaining 24 forces the triple term to equal two, forcing the stated $2,2,0$ distribution.

After a deletion the row root is 5+6, so any eleven-leaf maximum would have to be 11-001, 11-002 or 11-003 in this orientation. To obtain 4+7 on the column side the deletion must be in the eight-block. Cutting at maximal subtrees of size at most three on the row side and four on the column side gives three intact row triples, one row pair, and three surviving columns. In each of the three candidate representatives all three intact triple singletons are in the same column. This is impossible after deleting from a $2,2,0$ distribution. The cuts are intrinsic to the rooted trees. This proves the obstruction directly from the catalogues. Every twelve-leaf class has $M_{11}=17$ and $M_{10}=15$. The latter is witnessed by 28 subsets across eight classes.

## 5. A layout-moment identity for induced restrictions

Consider a reference display. For each unordered label pair $p$, write $\epsilon_p=1$ for agreement and $-1$ for disagreement. Set $h(p)$ equal to its ordered pair of LCAs, one in each tree. Define the signed matrix $A_{uv}=\sum_{p:h(p)=(u,v)}\epsilon_p$. Under independent uniform node signs $x,y$, the signed excess of agreements is
$$Z=\binom n2-2\,\mathrm{crossings}=x^\mathsf{T}Ay.$$
Orthogonality gives $H(T)=\mathbb E Z^2=\sum_{uv} A_{uv}^2$. These signs describe uniform layouts because the orientation of each internal vertex is visible in the leaf order.

**Theorem 4 (restriction identity).** Let $B$ count triples inducing the same labelled cherry on both sides. Let $C$ be the sum of $\epsilon_p\epsilon_q$ over unordered pairs of disjoint label pairs with $h(p)=h(q)$. For every $1\le k\le n$,
$$\sum_{|S|=k} H(T[S]) =
\binom nk\binom k2+2\binom{n-3}{k-3}B+2\binom{n-4}{k-4}C,$$
with terms of support larger than $k$ omitted. Thus for $n\ge4$ the sums at any two different sizes in $[3,n]$ recover $B,C$, and consequently the sums at every size.

**Proof.** Each LCA of retained leaves still has both children represented and survives suppression. Distinct surviving LCAs remain distinct. Thus restriction merely removes pair contributions and drops empty rows and columns, using the restricted reference display. In the expansion of the squared entries, diagonal terms count the retained pairs. Two distinct pairs sharing one label have equal LCAs on both sides exactly when the shared label is the isolated one in the induced triple on both sides. Their sign product is positive. Each agreeing triple supplies one such term before doubling. A disjoint pair of pairs contributes its signed product. A given support of size $i$ belongs to $\binom{n-i}{k-i}$ subsets. This proves the identity. The ratio of the two coefficients after removing the factor 2 is $(k-3)/(n-3)$ for the four-label coefficient divided by the three-label coefficient, strictly increasing with $k$. $\square$

The result is a mathematical identity independent of the extremal enumeration. `moments.py` tests it against every histogram layer of the catalogue. It concerns mean squares over layouts and does not determine the minimum from that moment alone.

## 6. Identification and criticality

For a restriction $U$ let $P_U(t)=\sum_{\ell}t^{c_\ell}$ count ordered layout pairs by crossing number. Record a multiset over deletions, without labels. The following are finite identifiability results **within** $E_{11}$.

| information retained per restriction | number of distinct multisets |
|---|---:|
|one deletion, minimum $m$|35|
|one deletion, $(m,[t^m]P)$|71|
|one deletion, $(m,[t^m]P,[t^{m+1}]P)$|73|
|one deletion, full polynomial|73|
|one deletion, minimum and unordered pair of shapes|73|
|two deletions, minimum alone|73|

At 71 the two collisions are 11-034 with 11-037 and 11-035 with 11-040. These pairs are counterexamples to identification by the first two quantities. Their full card multisets cannot coincide since already the numerical polynomial multisets differ. No reconstruction statement for arbitrary tanglegrams follows. Compare [Clifton et al.](https://arxiv.org/abs/2501.13670) on full isomorphism multidecks when at least one side is a caterpillar.

Under the [fixed-threshold definition](https://www.renyi.hu/en/events/szeminarium/szekely-laszlo-towards-characterizing-2-crossing-critical-tanglegrams), $T$ is $r$-crossing-critical if $c(T)\ge r$ and every proper nonempty restriction scores less than $r$. By monotonicity this is equivalent for $n\ge2$ to $M_{n-1}(T)<r\le c(T)$. Thus for a maximizer and $r=\gamma(n-1)>0$, criticality is exactly the absence of a maximizing predecessor. At size 11 precisely 70 classes are 15-critical. At size 12 all eight are 18-critical. Criticality at the higher threshold $\gamma(n)$ is automatic when $\gamma(n)>\gamma(n-1)$. See also [Helm’s code](https://github.com/Alec-Helm/Tanglegrams) and the [finite obstruction project](https://github.com/KONST3F/critical-tanglegram-finiteness). Finiteness at fixed threshold cannot by itself identify which classes occur here or how their two-step restrictions behave. The known sharp one-deletion loss bound $n-3$ is a separate result of [Anderson et al.](https://arxiv.org/abs/1709.08119).

## 7. Reproducibility and open directions

This is a finite, executable proof with conventional compiler and interpreter assumptions. No Lean certification or outside review is asserted. The supplied public references already include larger classifications and grid methods. Priority remains open. Natural questions are whether the frequency of recovery two levels down admits bounds for other families of block templates, and when numerical multidecks distinguish other maximizing classes. The zero successes at 8 → 7 and 12 → 11 and the exceptional 11-051 rule out unconditional inheritance claims.

## Reproduction appendix

This is a standalone research note for human review. The calculation is a local, multicore reproduction and makes no claim to pass the single-core certified-interval contract. No precomputed hit lists, network access or outside code downloads are required. Use a fresh directory containing only this Markdown file under its submitted name. Review the source before running it. The following extracts the sixteen named code blocks without overwriting existing files.

```bash
python3 - <<'PY'
import re
from pathlib import Path
s = Path("Ranbaixin-1.md").read_text(encoding="utf-8")
files = re.findall(r"^### ([a-z]+\.(?:py|cpp|sh))\n\n```(?:python|cpp|bash)\n(.*?)^```$", s, re.M | re.S)
assert len(files) == len(dict(files)) == 16
for name, text in files:
    with open(name, "x", encoding="utf-8") as f:
        f.write(text)
PY
bash check.sh
```

Use Linux, Bash, Python 3.10+ and a C++20 g++ with unsigned 128-bit integers. Keep assertions enabled. The script uses up to twelve workers and enables POPCNT only when advertised. The calculation was tested with Python 3.14 and GCC 16. Allow several minutes on a 12-core system, 4 GiB of available RAM and 300 MiB of free space. Interruptions of the search are recoverable by rerunning `bash check.sh` in the same directory with unchanged source. Start afresh after any source change.

* `runs/N/` contains the search manifests, coverage ledgers and raw hits. A job records the designated root child mask, the designated child of the second split (zero when absent), and the count. In each stats line the fields are size, threshold, total shards, shard ID, shape count, right count, natural survivors, pairs rejected at the natural, group and individual tests, hit count, best hit and witness. The sentinel -1 indicates no hit at the chosen threshold.
* `data/catalogue.json` contains the 138 representatives at sizes 1–12, with zero-based equal-label matchings, an optimal layout, the crossing histogram and the two oriented orbit sizes. `data/edges.csv` and `data/matrix.csv` give the class-level incidence weights. A successful run yields 2,508 positive entries summing to 47,411.
* `data/restrictions.jsonl.gz` stores the 203,938 nonempty proper restrictions. For each hit, map surviving labels in increasing order to the entries of `image`. When `swap` is 1 the source left tree maps to the target right tree. The separate `data/embeddings.jsonl.gz` stream records positive cases only. `data/profiles.json` gives the per-size gaps. `data/grid.json`, `data/moments.json` and `data/partitions.json` give the structural checks.
* The outputs use deterministic IDs. For review, the SHA-256 digests of the sorted UTF-8 raw hit lists, each with final LF, are as follows.

| n | `runs/N/hits.txt` |
|---:|---|
|9|`8d59bc728671779b012785d46abbe7e3c4acbee0e0bd2bcf09c27aacd0f4a791`|
|10|`f1332a96c528724408181f8493e328cc2cb3b67127e5c9847d11c16cc552bfd9`|
|11|`727605aec2eaa8dc094c207681bb29251ab81e14e2b422bad6e94c52f72cb353`|
|12|`6c84a361730cc295e86f84419ef59ce0beb860e64c7a4a8acef21bb561dfd72f`|

### check.sh

```bash
#!/bin/bash
set -euo pipefail
unset PYTHONOPTIMIZE
mkdir -p runs/{1,2}
echo 'hit 0 x 0' >runs/1/hits.txt
echo 'hit 0 (xx) (0,1)' >runs/2/hits.txt
flags=(-std=c++20 -O3)
if grep -qw popcnt /proc/cpuinfo; then flags+=(-mpopcnt); fi
for c in large spectra second; do g++ "${flags[@]}" "$c.cpp" -o "$c"; done
for n in {3..12}; do python3 run.py "$n" --workers 12; done
for p in second classes structure double induced grid moments stats audit tests blocks; do
    python3 "$p.py"
done
```

### large.cpp

```cpp
// C++20. Each process handles one deterministic shard.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <string>
#include <vector>
using namespace std;
using U=__uint128_t;
int popcount(U a){return std::popcount(uint64_t(a))+std::popcount(uint64_t(a>>64));}
ostream& operator<<(ostream& o,U a){assert((a>>64)==0);return o<<uint64_t(a);}
constexpr int N=12, CACHE=5;
int n, M, target;
U bitpair[N][N], full;
int size_of(int a){return popcount(unsigned(a));}
U trees(int a){
    U t=1;
    for(int i=3;i<=2*size_of(a)-3;i+=2)t*=i;
    return t;
}
struct Cut {U mask=0,inv=0; int pairs=0,base=0;};
Cut split(int a,int b){
    Cut c;
    for(int i=0;i<n;i++)if(a>>i&1)
        for(int j=0;j<n;j++)if(b>>j&1){
            c.mask|=bitpair[i][j];
            if(i>j)c.inv|=bitpair[i][j];
        }
    c.pairs=popcount(c.mask);
    c.base=min(popcount(c.inv),c.pairs-popcount(c.inv));
    return c;
}
// Left shapes and layouts, in the same shape convention as classify.cpp.
vector<string> shapes[N+1];
vector<vector<U>> layouts;
pair<int,vector<U>> parse(const string&s,int&i,int&leaf){
    if(s.at(i++)=='x')return {1<<leaf++,{0}};
    auto [a,u]=parse(s,i,leaf); auto [b,v]=parse(s,i,leaf);
    assert(s.at(i++)==')');
    U mask=split(a,b).mask;
    vector<U> w;
    for(U x:u)for(U y:v){w.push_back(x|y);w.push_back(x|y|mask);}
    return {a|b,w};
}
uint64_t mix(U w){
    uint64_t x=w^(w>>64);
    x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
    x=(x^(x>>27))*0x94d049bb133111ebULL;
    return x^(x>>31);
}
// Each path tests exactly the legal layouts modulo reversal, starting at zero.
// Store common tests once, then partition the remaining shapes by membership.
struct Node {vector<U> tests; int weight, left=-1,right=-1,shape=-1;};
vector<Node> nodes;
int build(vector<int> ids){
    int id=nodes.size();
    nodes.emplace_back();
    nodes[id].weight=ids.size();
    map<U,int> count;
    for(int j:ids)for(U x:layouts[j])++count[x];
    int best=0; U pivot=0;
    for(auto [x,c]:count){
        if(c==int(ids.size()))nodes[id].tests.push_back(x);
        else if(c>best){best=c;pivot=x;}
    }
    for(int j:ids)erase_if(layouts[j],[&](U x){return count.at(x)==int(ids.size());});
    auto &v=nodes[id].tests;
    sort(v.begin(),v.end(),[](U x,U y){return mix(x)<mix(y);});
    if(ids.size()==1)nodes[id].shape=ids.front();
    else {
        vector<int> a,b;
        for(int j:ids){
            auto &w=layouts[j];
            bool has=best?binary_search(w.begin(),w.end(),pivot):a.empty();
            (has?a:b).push_back(j);
        }
        assert(a.size()&&b.size());
        int l=build(a),r=build(b);
        nodes[id].left=l; nodes[id].right=r;
    }
    return id;
}
void check_path(int id, vector<U> path){
    auto &g=nodes[id];
    path.insert(path.end(),g.tests.begin(),g.tests.end());
    if(g.shape<0){check_path(g.left,path);check_path(g.right,path);return;}
    sort(path.begin(),path.end());
    assert(path==layouts[g.shape]);
}
void init(){
    M=(1<<n)-1; int p=0;
    for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)bitpair[i][j]=bitpair[j][i]=U(1)<<p++;
    full=(U(1)<<p)-1;
    shapes[1]={"x"};
    for(int k=2;k<=n;k++)for(int a=1;a<=k/2;a++)for(auto&s:shapes[a])for(auto&t:shapes[k-a])
        if(a!=k-a||s<=t)shapes[k].push_back("("+s+t+")");
    for(auto&s:shapes[n]){
        int i=0,l=0; auto [m,w]=parse(s,i,l);
        assert(i==int(s.size())&&m==M&&l==n);
        erase_if(w,[](U x){return !x||x>(full^x);});
        sort(w.begin(),w.end());
        assert(w.size()+1==(1u<<(n-2))&&adjacent_find(w.begin(),w.end())==w.end());
        layouts.push_back(move(w));
    }
    vector<int> ids(layouts.size());iota(ids.begin(),ids.end(),0);
    auto saved=layouts;build(ids);layouts=move(saved);check_path(0,{});
}
// Right DFS. Keep non-cherry LCA groups only in the hot scoring loop.
// 'first' records both children implicitly, even for cherries, for decoding.
struct Tree {
    U order=0,cut[N]={};
    int len[N]={},k=0,base=0;
    int first[1<<N]; // indexed by the full cluster; only current entries are read
    void add(int m,int a,Cut c){
        first[m]=a;
        order|=c.inv; base+=c.base;
        if(c.pairs>1){cut[k]=c.mask;len[k++]=c.pairs;}
    }
    int score(U x)const{
        U d=order^x; int v=0;
        for(int i=0;i<k;i++){
            int a=popcount(d&cut[i]);
            v+=min(a,len[i]-a);
        }
        return v;
    }
    string decode(int m)const{
        if(size_of(m)==1)return to_string(countr_zero(unsigned(m)));
        int a=first[m]; assert(a&&a!=m&&(m&a)==a&&(a&(m&-m)));
        return "("+decode(a)+","+decode(m^a)+")";
    }
} t;
U visited,passed,common_pruned,single_pruned,hits;
int high=-1; string witness="-";
void test(int id,int lo){
    const Node &g=nodes[id];
    for(U x:g.tests){
        lo=min(lo,t.score(x));
        if(lo<target){
            if(g.weight>1)common_pruned+=g.weight;
            else ++single_pruned;
            return;
        }
    }
    if(g.shape<0){test(g.left,lo);test(g.right,lo);return;}
    string pair=shapes[n][g.shape]+" "+t.decode(M);
    cout<<"hit "<<lo<<" "<<pair<<"\n";
    if(lo>high){high=lo;witness=pair;}
    ++hits;
}
struct Fragment {
    U inv=0,cut[CACHE]={};int len[CACHE]={},k=0,base=0;
    int m[CACHE]={},a[CACHE]={},r=0;
};
vector<Fragment> small[1<<N];
const vector<Fragment>& cache_for(int m){
    auto &out=small[m]; if(!out.empty())return out;
    assert(size_of(m)<=CACHE);
    if(size_of(m)==1){out.emplace_back();return out;}
    for(int a=(m-1)&m;a;a=(a-1)&m)if(a&(m&-m)){
        int b=m^a; Cut c=split(a,b);
        for(auto &x:cache_for(a))for(auto &y:cache_for(b)){
            Fragment f=x; f.inv|=y.inv|c.inv; f.base+=y.base+c.base;
            for(int i=0;i<y.r;i++){f.m[f.r]=y.m[i];f.a[f.r++]=y.a[i];}
            f.m[f.r]=m; f.a[f.r++]=a;
            for(int i=0;i<y.k;i++){f.cut[f.k]=y.cut[i];f.len[f.k++]=y.len[i];}
            if(c.pairs>1){f.cut[f.k]=c.mask;f.len[f.k++]=c.pairs;}
            out.push_back(f);
        }
    }
    assert(out.size()==trees(m));
    return out;
}
struct Stack{
    int data[N],len=0;
    void push(int a){if(size_of(a)>1)data[len++]=a;}
    void children(int a,int b){
        if(size_of(a)<size_of(b))swap(a,b);
        push(a);push(b);
    }
};
void walk(Stack s){
    if(!s.len){++visited;if(t.base>=target){++passed; test(0,t.base);}return;}
    int m=s.data[--s.len];
    int k=t.k,base=t.base; U order=t.order;
    if(size_of(m)<=CACHE){
        for(auto &f:cache_for(m)){
            if(!s.len&&base+f.base<target){++visited;continue;}
            for(int i=0;i<f.r;i++)t.first[f.m[i]]=f.a[i];
            for(int i=0;i<f.k;i++){t.cut[k+i]=f.cut[i];t.len[k+i]=f.len[i];}
            t.order=order|f.inv;t.base=base+f.base;t.k=k+f.k;
            walk(s);
        }
    }else{
        for(int a=(m-1)&m;a;a=(a-1)&m)if(a&(m&-m)){
            Stack u=s;u.children(a,m^a);
            t.add(m,a,split(a,m^a));walk(u);
            t.k=k;t.order=order;t.base=base;
        }
    }
    t.k=k;t.order=order;t.base=base;
}
// Split oversized root jobs once more at the larger child. Assign greedily.
struct Job {int a,b; U count;};
vector<Job> jobs(int parts,int index){
    vector<Job> v,res;
    for(int a=1;a<M;a+=2){
        int d=M^a,x=a,y=d;if(size_of(x)<size_of(y))swap(x,y);
        if(size_of(x)>=10){
            for(int b=(x-1)&x;b;b=(b-1)&x)if(b&(x&-x))
                v.push_back({a,b,trees(y)*trees(b)*trees(x^b)});
        }else v.push_back({a,0,trees(a)*trees(d)});
    }
    stable_sort(v.begin(),v.end(),[](Job x,Job y){return x.count>y.count;});
    vector<U> load(parts);
    for(auto j:v){
        int i=min_element(load.begin(),load.end())-load.begin();load[i]+=j.count;
        if(index==i)res.push_back(j);
    }
    assert(accumulate(load.begin(),load.end(),U(0))==trees(M));
    return res;
}
int main(int argc,char**argv){
    if(argc!=5)return 2;
    n=stoi(argv[1]);target=stoi(argv[2]);int parts=stoi(argv[3]),id=stoi(argv[4]);
    assert(3<=n&&n<=N&&0<=target&&parts>0&&0<=id&&id<parts);
    init();
    for(auto [a,b,c]:jobs(parts,id)){
        U start=visited; int x=a,y=M^a;
        t.k=0;t.base=0;t.order=0;t.add(M,a,split(a,M^a));
        Stack s{};
        if(b){
            if(size_of(x)<size_of(y))swap(x,y);
            s.children(b,x^b);s.push(y);
            t.add(x,b,split(b,x^b));
        }else s.children(x,y);
        walk(s);
        assert(visited-start==c);
        cout<<"job "<<a<<" "<<b<<" "<<c<<"\n";
    }
    U k=shapes[n].size();
    assert(passed*k==common_pruned+single_pruned+hits);
    cout<<"stats "<<n<<" "<<target<<" "<<parts<<" "<<id<<" "<<k<<" "<<visited<<" "<<passed
        <<" "<<(visited-passed)*k<<" "<<common_pruned<<" "<<single_pruned<<" "<<hits<<" "<<high<<" "<<witness<<"\n";
}
```

### run.py

```python
"""Deterministic shard manifest, resumable runner and independent coverage audit."""
import argparse, collections, hashlib, json, math, multiprocessing, os, subprocess, time
from pathlib import Path

def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def save(p,d):
    temp=p.with_suffix('.new')
    temp.write_text(json.dumps(d,indent=2,sort_keys=True)+'\n')
    temp.replace(p)
def tasks(n):
    def trees(m):
        return math.prod(range(1,2*m.bit_count()-2,2))
    M=2**n-1
    for a in range(1,M,2):
        d=M^a
        x,y=sorted([a,d],key=int.bit_count,reverse=True)
        if x.bit_count()<10:
            yield a,0,trees(x)*trees(y)
        else:
            for b in range(1,x):
                if b&x==b and b&(0-x & x):
                    yield a,b,trees(b)*trees(x^b)*trees(y)
def run_one(job):
    cmd,p=job
    out=p.with_suffix('.log')
    if p.exists() and out.exists():
        info=json.loads(p.read_text())
        if info['command']==cmd and info['exit']==0 and sha(out)==info['sha256']:
            return False
    start=time.monotonic()
    temp=out.with_suffix('.tmp')
    with temp.open('w') as stream:
        proc=subprocess.Popen(cmd,stdout=stream)
        _,status,r=os.wait4(proc.pid,0)
        proc.returncode=os.waitstatus_to_exitcode(status)
    elapsed=time.monotonic()-start
    temp.replace(out)
    stats=[l for l in out.read_text().splitlines() if l.startswith('stats ')]
    save(p,dict(command=cmd,wall_s=round(elapsed,5),rss_KiB=r.ru_maxrss,exit=proc.returncode,
                sha256=sha(out),stats=stats))
    if proc.returncode: raise RuntimeError(cmd)
    return True

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('n',type=int,choices=range(3,13))
    parser.add_argument('--workers',type=int,default=10)
    parser.add_argument('--audit',action='store_true')
    args=parser.parse_args()
    n=args.n
    goal,parts,K={3:(0,1,1),4:(1,1,2),5:(2,1,3),6:(4,1,6),7:(5,1,11),8:(9,1,23),9:(11,2,46),10:(15,12,98),11:(18,128,207),12:(24,384,451)}[n]
    root=Path('runs')/str(n)
    root.mkdir(parents=True,exist_ok=True)
    todo=[(['./large',str(n),str(goal),str(parts),str(i)],root/f'{i:03}.json') for i in range(parts)]
    manifest=dict(format=1,source=sha('large.cpp'),n=n,threshold=goal,parts=parts,
                  commands=[cmd for cmd,_ in todo])
    mp=root/'manifest.json'
    if mp.exists(): assert json.loads(mp.read_text())==manifest
    else: save(mp,manifest)
    if not args.audit:
        start=time.monotonic()
        with multiprocessing.get_context('fork').Pool(min(parts,args.workers)) as pool:
            done=sum(pool.map(run_one,todo,chunksize=1))
        print('n',n,'executed',done,'elapsed',round(time.monotonic()-start,4),flush=True)
    jobs=[];hits=[];totals=collections.Counter();mem=[];secs=[]
    for i,(cmd,p) in enumerate(todo):
        data=json.loads(p.read_text());out=p.with_suffix('.log')
        assert data['exit']==0 and data['command']==cmd and sha(out)==data['sha256']
        mem.append(data['rss_KiB']);secs.append(data['wall_s'])
        local=[];count=0;stats=[]
        for line in out.read_text().splitlines():
            tag,*v=line.split()
            if tag=='job':
                job=tuple(map(int,v));jobs.append(job);count+=job[2]
            elif tag=='hit':
                assert len(v)==3 and int(v[0])>=goal
                local.append(line)
            else:
                assert tag=='stats'
                stats.append(line)
        assert len(stats)==1 and stats==data['stats']
        v=stats[0].split()[1:]
        assert list(map(int,v[:5]))==[n,goal,parts,i,K]
        vis,passed,base,group,single,h,high=map(int,v[5:12])
        assert count==vis and 0<=passed<=vis and base==(vis-passed)*K
        assert base+group+single+h==vis*K and min(group,single)>=0 and h==len(local)
        assert high==max((int(l.split()[1]) for l in local),default=-1)
        if h: assert 'hit '+' '.join(v[11:]) in local
        else: assert v[12:]==['-']
        totals.update(right=vis,prescreen=passed,pairs=vis*K,base=base,shared=group,single=single,hits=h)
        hits+=local
    assert sorted(jobs)==sorted(tasks(n))
    assert totals['right']==math.prod(range(1,2*n-2,2))
    assert len(set(hits))==len(hits)>0
    maximum=max(int(l.split()[1]) for l in hits)
    report=dict(totals,n=n,shapes=K,jobs=len(jobs),parts=parts,maximum=maximum,
                max_worker_RSS_KiB=max(mem),sum_shard_wall_s=round(sum(secs),5))
    print(report,flush=True)
    save(root/'coverage.json',report)
    (root/'hits.txt').write_text(''.join(l+'\n' for l in sorted(hits)))
    assert maximum==goal, 'Inspect the new maximum independently'
if __name__=='__main__': main()
```

### classes.py

```python
"""Materialize both oriented orbits and verify exact closure of the raw hit set."""
import ast, collections, json
from functools import lru_cache
from pathlib import Path
from itertools import product

def tree(t):
    return t if isinstance(t,int) else tuple(map(tree,t))
def leaves(t):
    return (t,) if isinstance(t,int) else leaves(t[0])+leaves(t[1])
def parse(s):
    stream=iter(s);labels=iter(range(s.count('x')))
    def read():
        token=next(stream)
        if token=='x':return next(labels)
        assert token=='('
        v=(read(),read())
        assert next(stream)==')'
        return v
    t=read()
    assert next(stream,None) is None
    return t
@lru_cache(maxsize=20000)
def form(t):
    if isinstance(t,int):return 'x'
    a,b=sorted(map(form,t),key=lambda w:(w.count('x'),w))
    return '('+a+b+')'
def orders(t):
    if isinstance(t,int):return [(t,)]
    return [p for a,b in product(*map(orders,t)) for p in (a+b,b+a)]
def canonical_orders(t):
    if isinstance(t,int):return [(t,)]
    s,r=map(form,t)
    a,b=map(canonical_orders,t)
    if s==r:return [p for x,y in product(a,b) for p in (x+y,y+x)]
    if (s.count('x'),s)>(r.count('x'),r):a,b=b,a
    return [x+y for x,y in product(a,b)]
def relabel(t,m):
    if isinstance(t,int):return m[t],m[t]
    (x,a),(y,b)=[relabel(v,m) for v in t]
    return (x,(a,b)) if x<y else (y,(b,a))
def orbit(l,r):
    return {(form(a),relabel(b,dict(zip(p,range(len(p)))))[1])
            for a,b in ((l,r),(r,l)) for p in canonical_orders(a)}
def key(l,r):return min(orbit(l,r),key=repr)
def main(n):
    root=Path('runs')/str(n)
    hits=set()
    for row in (root/'hits.txt').read_text().splitlines():
        _,score,a,b=row.split()
        l,r=parse(a),ast.literal_eval(b)
        assert form(l)==a and int(score)=={1:0,2:0,3:0,4:1,5:2,6:4,7:5,8:9,9:11,10:15,11:18,12:24}[n]
        assert sorted(leaves(l))==sorted(leaves(r))==list(range(n))
        assert relabel(r,range(n))[1]==r and (a,r) not in hits
        hits.add((a,r))
    remaining=set(hits);reps=[];pairs=collections.Counter()
    while remaining:
        s,r=min(remaining,key=repr);l=parse(s)
        orb=orbit(l,r)
        assert (s,r)==min(orb,key=repr) and orb<=remaining
        remaining-=orb
        reps.append(dict(id=f'{n}-{len(reps)+1:03}',left=l,right=r,raw=len(orb)))
        pairs[tuple(sorted((s,form(r))))]+=1
    print(n,'raw',len(hits),'classes',len(reps),'shape pairs',len(pairs))
    for (a,b),c in sorted(pairs.items()): print(a,b,c)
    (root/'reps.json').write_text(json.dumps(reps,indent=1)+'\n')
if __name__=='__main__':
    for n in range(1,13):main(n)
```

### spectra.cpp

```cpp
// Exhaustive, explicit leaf orders. No LCA grouping, no pruning.
// Each whitespace-delimited input is a pair of prefix words, * internal, a..l leaves.
#include <bit>
#include <cstdint>
#include <cassert>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
using U=__uint128_t;
int count(U v){return popcount(uint64_t(v))+popcount(uint64_t(v>>64));}
vector<string> read(const string&s,int&i){
    char c=s.at(i++);
    if(c!='*')return {string(1,c)};
    auto a=read(s,i);auto b=read(s,i);
    vector<string> out;
    for(auto&x:a)for(auto&y:b){out.push_back(x+y);out.push_back(y+x);}
    return out;
}
vector<U> masks(const string&s){
    int i=0;vector<U> v;
    auto all=read(s,i);
    assert(i==int(s.size())&&all.size()==(1u<<(s.size()/2)));
    for(auto&w:all){
        U m=0;
        for(char x:w){
            for(char y:w){
                if(y==x)break;
                if(y>x)m|=U(1)<<((y-'a')*(y-'a'-1)/2+x-'a');
            }
        }
        v.push_back(m);
    }
    return v;
}
int main(){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    string l,r;
    while(cin>>l>>r){
        auto a=masks(l),b=masks(r);
        int k=l.size()/2+1;
        vector<int> h(k*(k-1)/2+1);
        for(U x:a)for(U y:b)++h[count(x^y)];
        for(int s:h)cout<<s<<" ";
        cout<<"\n";
    }
}
```

### structure.py

```python
"""Exhaust all pairs of explicit orders, including after each deletion."""
from classes import tree,leaves,orders,form,key
from collections import Counter
from itertools import combinations
from multiprocessing import Pool
from pathlib import Path
import json

def verify(l,r):
    labels=sorted(leaves(l));n=len(labels)
    assert sorted(leaves(r))==labels and n==len(set(labels))
    pairs=list(combinations(labels,2))
    def masks(t):
        out=[]
        for p in orders(t):
            pos={i:j for j,i in enumerate(p)}
            out.append((sum(1<<k for k,(a,b) in enumerate(pairs) if pos[a]>pos[b]),p))
        assert len({x for x,_ in out})==len(out)==2**(n-1)
        return out
    a=masks(l);b=masks(r)
    h=[0]*(len(pairs)+1)
    best=len(h)
    for x,p in a:
        for y,q in b:
            d=(x^y).bit_count()
            h[d]+=1
            if d<best:
                best=d
                sample=(p,q)
    assert h==h[::-1] and sum(h)==4**(n-1)
    p,q=sample
    assert sum(q.index(i)>q.index(j) for i,j in combinations(p,2))==best
    return dict(crt=best,layout=sample,optima=h[best],pairs=sum(h),hist=h)
def drop(t,x):
    if isinstance(t,int):return None if x==t else t
    a,b=[drop(u,x) for u in t]
    return b if a is None else a if b is None else (a,b)
def cherries(t):
    if isinstance(t,int):return []
    if all(isinstance(i,int) for i in t):return [sorted(t)]
    return cherries(t[0])+cherries(t[1])
def describe(z):
    l,r=tree((z['left'],z['right']))
    row=dict(z,**verify(l,r))
    n=len(leaves(l))
    assert row['crt']=={10:15,11:18}[n]
    row['forms']=[form(l),form(r)]
    row['roots']=[[len(leaves(i)) for i in t] for t in (l,r)]
    row['root_cells']=[[sorted(set(leaves(a))&set(leaves(b))) for b in r] for a in l]
    row['cherries']=[cherries(t) for t in (l,r)]
    row['matching']=[leaves(r).index(i) for i in leaves(l)]
    row['deletions']=[]
    for i in range(n):
        a,b=drop(l,i),drop(r,i)
        d=verify(a,b)
        assert d['crt']<={10:11,11:15}[n]
        parent=prev[n-1].get(key(a,b)) if d['crt']=={10:11,11:15}[n] else None
        if d['crt']=={10:11,11:15}[n]:assert parent
        row['deletions'].append(dict(leaf=i,crt=d['crt'],parent=parent,optima=d['optima']))
    return row
def reps(n):
    return json.loads(Path(f'runs/{n}/reps.json').read_text())
prev={n:{key(tree(z['left']),tree(z['right'])):z['id'] for z in reps(n)} for n in (9,10,11)}
def summarize(rows):
    n=len(rows[0]['deletions'])
    print(n,'reps',len(rows),'all pairs',sum(z['pairs'] for z in rows),'deletion pairs',len(rows)*n*4**(n-2))
    for name,f in [('root splits',lambda z:tuple(sorted(map(min,z['roots'])))),
                   ('cherries',lambda z:tuple(sorted(map(len,z['cherries'])))),
                   ('optimal layouts',lambda z:z['optima']),
                   ('largest deletion',lambda z:max(i['crt'] for i in z['deletions'])),
                   ('smallest deletion',lambda z:min(i['crt'] for i in z['deletions'])),
                   ('extremal deletions',lambda z:sum(bool(i['parent']) for i in z['deletions']))]:
        print(name,sorted(Counter(map(f,rows)).items()))
    print('deletions',sorted(Counter(i['crt'] for z in rows for i in z['deletions']).items()))
    print('parent classes',Counter(i['parent'] for z in rows for i in z['deletions']))
    Path(f'structure{n}.json').write_text(json.dumps(rows,indent=1)+'\n')
if __name__=='__main__':
    import multiprocessing
    with multiprocessing.get_context('fork').Pool(6) as pool:
        for n in (10,11):summarize(pool.map(describe,reps(n)))
```

### double.py

```python
from structure import reps,tree,drop,verify,prev,key
from collections import Counter
from itertools import combinations
from multiprocessing import get_context
from pathlib import Path
import json
def examine(z):
    l,r=tree((z['left'],z['right']))
    rows=[]
    for i,j in combinations(range(11),2):
        a,b=[drop(drop(t,i),j) for t in (l,r)]
        assert (a,b)==tuple(drop(drop(t,j),i) for t in (l,r))
        v=verify(a,b)
        dst=prev[9].get(key(a,b))
        assert (v['crt']==11)==bool(dst)
        rows.append(dict(source=z['id'],deleted=[i,j],target=dst,**v))
    return rows
if __name__=='__main__':
    with get_context('fork').Pool(9) as pool:
        data=pool.map(examine,reps(11))
    flat=sum(data,[])
    Path('double.jsonl').write_text(''.join(json.dumps(d)+'\n' for d in flat))
    print(len(flat),sum(d['pairs'] for d in flat),Counter(d['crt'] for d in flat))
    print(Counter(sum(bool(d['target']) for d in group) for group in data))
    print(Counter(d['target'] for d in flat))
    for group in data:
        if not any(d['target'] for d in group):print('exception',group[0]['source'])
```

### induced.py

```python
"""Database of all nonempty restrictions, with explicit isomorphisms for ties."""
from classes import tree,form,leaves,canonical_orders,relabel,orbit
from structure import verify,reps
from pathlib import Path
from itertools import combinations
from collections import Counter,defaultdict
import csv,gzip,subprocess,json
G=[None,0,0,0,1,2,4,5,9,11,15,18,24]
D=Path('data')
def write(name,data):
    (D/name).write_text(json.dumps(data,indent=1)+'\n')
def compact(x):return json.dumps(x,separators=(',',':'))
def word(t):
    return chr(97+t) if isinstance(t,int) else '*'+word(t[0])+word(t[1])
def restrict(t,S):
    if isinstance(t,int):return t if t in S else None
    u=tuple(x for v in t if (x:=restrict(v,S)) is not None)
    return u if len(u)==2 else next(iter(u),None)
def variants(l,r):
    for order in canonical_orders(l):
        m=dict(zip(order,range(len(order))))
        yield (form(l),relabel(r,m)[1]),order
def catalogue():
    lookup={};cat={}; bysize={}
    known={z['id']:z for i in (10,11) for z in json.load(open(f'structure{i}.json'))}
    for n in range(1,13):
        ids=[];raw=oriented=fixed=0
        for z in reps(n):
            sid=z['id'];ids.append(sid)
            a,b=tree((z['left'],z['right']))
            if n not in (10,11):z.update(verify(a,b))
            else:z.update(known[sid])
            assert z['crt']==G[n]
            variants_by_order=[]
            for flip,(l,r) in enumerate(((a,b),(b,a))):
                v=dict(variants(l,r))
                variants_by_order.append(set(v))
                for tag,p in v.items():
                    if tag in lookup:assert lookup[tag][0]==sid
                    else:lookup[tag]=(sid,flip,p)
            u,v=variants_by_order
            assert u==v or u.isdisjoint(v)
            assert len(u|v)==z['raw']
            z.update(self_dual=(u==v),oriented_raw=[len(u),len(v)],n=n)
            raw+=z['raw'];oriented+=1+(u!=v);fixed+=int(u==v)
            cat[sid]=z
        assert raw==len(Path(f'runs/{n}/hits.txt').read_text().splitlines())
        bysize[n]=ids
        print(n,'raw',raw,'ordered',oriented,'self dual',fixed,'unordered',len(ids),flush=True)
    write('catalogue.json',cat)
    return cat,lookup,bysize
def evaluate(sid,z,lookup):
    n=z['n'];l,r=tree((z['left'],z['right']))
    records=[];query=[]
    for k in range(1,n):
        for c in combinations(range(n),k):
            a,b=restrict(l,c),restrict(r,c)
            records.append((k,c,a,b))
            query.append(word(a)+' '+word(b))
    spectra=subprocess.run(['./spectra'],input='\n'.join(query),text=True,capture_output=True,check=True).stdout.splitlines()
    for (k,c,a,b),line in zip(records,spectra,strict=True):
        h=list(map(int,line.split()));assert sum(h)==4**(k-1) and h==h[::-1]
        s=next(i for i,x in enumerate(h) if x)
        tag,q=next(variants(a,b))
        hit=lookup.get(tag)
        assert bool(hit)==(G[k]==s) and s<=G[k]
        d=dict(source=sid,k=k,deleted=sorted(set(range(n))-set(c)),left=a,right=b,crt=s,optima=h[s],hist=h,target=None)
        if hit:
            dest,flip,p=hit
            mapping=dict(zip(q,p))
            d.update(target=dest,swap=flip,image=[mapping[x] for x in c])
        yield d
def main():
    D.mkdir(exist_ok=True)
    cat,lookup,layers=catalogue()
    mult=Counter();stats={};num=pairs=0
    with gzip.open(D/'restrictions.jsonl.gz','wt',compresslevel=4) as stream, gzip.open(D/'embeddings.jsonl.gz','wt',compresslevel=4) as emb:
        for sid,z in cat.items():
            rows=list(evaluate(sid,z,lookup))
            mult.update((sid,d['target']) for d in rows if d['target'])
            for d in rows:
                num+=1;pairs+=sum(d['hist'])
                if d['target']:
                    d.update(multiplicity=mult[sid,d['target']])
                    print(compact(d),file=emb)
                print(compact(d),file=stream)
            stats[sid]={}
            for k in range(1,z['n']):
                block=[d for d in rows if d['k']==k]
                m=max(d['crt'] for d in block)
                stats[sid][k]=dict(M=m,delta=G[k]-m,ways=sum(d['crt']==m for d in block),
                    D=dict(Counter(d['target'] for d in block if d['target'])),hist=dict(Counter(d['crt'] for d in block)))
    write('profiles.json',stats)
    print('proper restrictions',num,'layout pairs',pairs,'extremal subsets',sum(mult.values()),'edges',len(mult))
    with open(D/'matrix.csv','w') as f:
        w=csv.writer(f);w.writerow(['source']+list(cat))
        for s in cat:w.writerow([s]+[mult[s,t] for t in cat])
    with open(D/'edges.csv','w') as f:
        w=csv.writer(f);w.writerow(['source','target','multiplicity'])
        for key,m in sorted(mult.items()):w.writerow([*key,m])
    with open(D/'layers.csv','w') as f:
        w=csv.writer(f);w.writerow(['n','k','sources_with_hit','distinct_targets','relations','subsets'])
        for n in layers:
            for k in range(1,n):
                e=[(s,t) for s in layers[n] for t in layers[k] if mult[s,t]]
                w.writerow([n,k,len(set(s for s,t in e)),len(set(t for s,t in e)),len(e),sum(mult[x] for x in e)])
    for jump in (False,True):
        out={}
        for s,z in cat.items():
            via=[t for t in out if mult[s,t] and (jump or cat[t]['n']==z['n']-1)]
            above=[a for a in cat if mult[a,s] and (jump or cat[a]['n']==z['n']+1)]
            reach=set(via).union(*(out[t]['reach'] for t in via))
            assert all(mult[s,t] for t in reach)
            chain=max([out[t]['chain'] for t in via]+[[]],key=len)
            out[s]=dict(reach=sorted(reach),chain=[s]+chain,above=above,below=via)
        best=max((x['chain'] for x in out.values()),key=len)
        print('jump',jump,'max chain',best,'from 11',max((out[s]['chain']for s in layers[11]),key=len))
        write('jump.json' if jump else 'consecutive.json',out)
if __name__=='__main__':main()
```

### grid.py

```python
"""A transversal certificate for all 73 eleven-leaf classes. No layout optimization here."""
from classes import tree,leaves,form
from induced import restrict,write,D
from itertools import product
from collections import Counter
import json
def blocks(t):
    if len(leaves(t))<=5:return [t]
    return blocks(t[0])+blocks(t[1])
def test(a,b,S):
    # singleton in each row block, counted by its column; vice versa
    outside=next(i for i,x in enumerate(b) if x in b.top)
    counts=[0]*3
    for t in a:
        u=restrict(t,S)
        leaf=next(x for x in u if isinstance(x,int))
        counts[next(j for j,v in enumerate(b) if leaf in leaves(v))]+=1
    return [c for j,c in enumerate(counts) if j!=outside]
class Blocks(list):
    def __init__(self,t):
        super().__init__(blocks(t))
        self.top=t
        assert len(self)==3
def all_grids():
    cat=json.loads((D/'catalogue.json').read_text())
    ans={};result=Counter()
    direct={(x['source'],tuple(x['deleted'])):x for x in map(json.loads,open('double.jsonl'))}
    for sid,z in cat.items():
        if z['n']!=11:continue
        a,b=[Blocks(tree(z[side])) for side in ('left','right')]
        cells=[[sorted(set(leaves(x))&set(leaves(y)))for y in b] for x in a]
        assert sorted(len(c) for row in cells for c in row)==[1]*7+[2]*2
        cases=[]
        for pair in product(*(c for row in cells for c in row if len(c)>1)):
            S=set(range(11))-set(pair)
            x,y=test(a,b,S),test(b,a,S)
            m=9+min(x)+min(y)
            d=direct[sid,tuple(sorted(pair))]
            assert m==d['crt']
            cases.append(dict(deleted=sorted(pair),row_marks=x,column_marks=y,crt=m,target=d['target']))
            result[m]+=1
        ans[sid]=dict(cells=cells,transversals=cases)
    write('grid.json',ans)
    print('transversal scores',result)
    print('transversal maxima',Counter(max(c['crt'] for c in z['transversals']) for z in ans.values()))
    print('successful selections per class',Counter(sum(c['crt']==11 for c in z['transversals']) for z in ans.values()))
    print('outside transversals',[(s,d,x['target']) for (s,d),x in direct.items() if x['target'] and list(d) not in [q['deleted'] for q in ans[s]['transversals']]])
    for s in ['11-008','11-051']:print(s,ans[s])
if __name__=='__main__':all_grids()
```

### moments.py

```python
"""Independent checks of the restriction second-moment identity and the 3x3 orbit count."""
from stats import grouped
from induced import D,write
from itertools import product,combinations
from math import comb
from collections import Counter
import json
def burnside():
    V=[p for p in product(range(3),repeat=3) if 1 in p and 2 in p]
    P=[(0,1,2),(0,2,1)]
    fixed=[]
    for flip,a,b in product([0,1],P,P):
        h=0
        for f,g in product(V,repeat=2):
            u=tuple(b[f[a[i]]] for i in range(3))
            v=tuple(a[g[b[i]]] for i in range(3))
            if ((v,u) if flip else (u,v))==(f,g):h+=1
        fixed.append(h)
    assert fixed==[144,0,0,4,12,2,2,12]
    print('fixed points',fixed,'ordered',sum(fixed[:4])//4,'unordered',sum(fixed)//8)
def cells(t):
    if isinstance(t,int):return [t],{}
    a,x=cells(t[0]);b,y=cells(t[1])
    return a+b,x|y|{(min(i,j),max(i,j)):(tuple(sorted(a+b)),1 if i<j else -1) for i in a for j in b}
def terms(z):
    a,b=[cells(z[s])[1] for s in ('left','right')]
    v=Counter()
    for i,j in combinations(a,2):
        if a[i][0]==a[j][0] and b[i][0]==b[j][0]:
            v[len(set(i+j))]+=a[i][1]*a[j][1]*b[i][1]*b[j][1]
    return v[3],v[4]
def energy(h):
    den=sum(h)
    v=sum((len(h)-1-2*i)**2*x for i,x in enumerate(h))
    assert v%den==0
    return v//den
def check():
    cat=json.loads((D/'catalogue.json').read_text())
    report={'1-001':dict(triple_agreement=0,disjoint_signed=0,sums={1:energy(cat['1-001']['hist'])})}
    for s,rows in grouped():
        z=cat[s];n=z['n'];u,v=terms(z)
        totals=Counter({n:energy(z['hist'])})
        for d in rows:totals[d['k']]+=energy(d['hist'])
        for k in range(1,n+1):
            assert totals[k]==comb(n,k)*comb(k,2)+sum(2*x*comb(n-i,k-i)for i,x in ((3,u),(4,v)) if k>=i)
        report[s]=dict(triple_agreement=u,disjoint_signed=v,sums=totals)
    write('moments.json',report)
    print('verified',len(report),'moment profiles')
if __name__=='__main__':burnside();check()
```

### stats.py

```python
from collections import defaultdict,Counter
from induced import D,write,compact,form,tree,G
from itertools import groupby
import gzip,json,csv
def rows():
    with gzip.open(D/'restrictions.jsonl.gz','rt') as f:
        for line in f:yield json.loads(line)
def grouped():
    for s,v in groupby(rows(),lambda d:d['source']):yield s,list(v)
def main():
    cat=json.loads((D/'catalogue.json').read_text());profiles=json.loads((D/'profiles.json').read_text())
    groups=defaultdict(lambda:defaultdict(list));mid=Counter();bests=Counter();feasible=Counter()
    def shapes(x):return tuple(sorted([form(tree(x[i])) for i in ('left','right')]))
    with open(D/'paths.csv','w') as f, open(D/'features.csv','w') as a:
        w=csv.writer(f);w.writerow(['id','deleted_first','deleted_second','crt10','crt9','best10','best9','target9'])
        u=csv.writer(a);u.writerow(['id','shapes','root_min','cherries','root_cells','optima','M10','M9','delta10','delta9','ways10','ways9','hits9','targets9'])
        for s,b in grouped():
            z=cat[s]
            if z['n']!=11:continue
            p=profiles[s]
            h={d['deleted'][0]:d for d in b if d['k']==10}
            m={tuple(d['deleted']):d for d in b if d['k']==9}
            for (i,j),d in m.items():
                pair=tuple(sorted((h[i]['crt'],h[j]['crt'])))
                if d['target']:mid[pair]+=1
                if d['crt']==p['9']['M']:bests[pair]+=1
                for x,y in ((i,j),(j,i)):
                    w.writerow([s,x,y,h[x]['crt'],d['crt'],int(h[x]['crt']==p['10']['M']),int(d['crt']==p['9']['M']),d['target']])
            for k in (10,9):
                top={shapes(q) for q in cat.values() if q['n']==k}
                for d in (h if k==10 else m).values():
                    if shapes(d) in top:feasible[k,d['crt']]+=1
            u.writerow([s,compact(shapes(z)),sorted(map(min,z['roots'])),sorted(map(len,z['cherries'])),compact([[len(c)for c in row]for row in z['root_cells']]),z['optima'],*[p[str(k)][field] for field in ('M','delta','ways') for k in (10,9)],sum(p['9']['D'].values()),len(p['9']['D'])])
            for k,block in ((10,h),(9,m)):
                for label,fun in [('min',lambda d:d['crt']),('pair',lambda d:(d['crt'],d['optima'])),('poly',lambda d:tuple(d['hist'])),('min-shapes',lambda d:(d['crt'],shapes(d))),('pair-shapes',lambda d:(d['crt'],d['optima'],shapes(d)))]:
                    groups[f'{k}-{label}'][tuple(sorted(map(fun,block.values())))].append(s)
            groups['10-pair+9-min'][tuple(sorted((d['crt'],d['optima']) for d in h.values())),tuple(sorted(d['crt'] for d in m.values()))].append(s)
            groups['10-pair+9-pair'][tuple(sorted((d['crt'],d['optima']) for d in h.values())),tuple(sorted((d['crt'],d['optima']) for d in m.values()))].append(s)
            for degree in range(1,5):
                groups[f'10-leading-{degree}'][tuple(sorted((d['crt'],*d['hist'][d['crt']:d['crt']+degree]) for d in h.values()))].append(s)
    for name,a in groups.items():
        print(name,len(a),[v for v in a.values()if len(v)>1] if len(a)>=65 else '')
    write('partitions.json',{k:list(g.values()) for k,g in groups.items()})
    print('successful intermediates',mid,'all best',bests,'compatible shapes',feasible)
if __name__=='__main__':main()
```

### second.cpp

```cpp
// Independent enumeration for n=11: postfix insertion, no shape decision tree,
// explicit left leaf permutations and both reversals. Matches equal labels.
#include <algorithm>
#include <bit>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <random>
#include <string>
#include <vector>
using namespace std;
using Bits=uint64_t;
using Perm=vector<int>;
constexpr int n=11,T=18;
struct Left{string shape;int root;vector<Perm> perms;vector<Bits> trials;};
vector<Left> bank[n+1];
Bits edge(int a,int b){ if(a>b)swap(a,b);return Bits(1)<<(b*(b-1)/2+a); }
Bits encode(const Perm& p){
    Bits z=0;
    for(int i=0;i<n;i++)for(int j=0;j<i;j++)if(p[i]<p[j])z|=edge(p[i],p[j]);
    return z;
}
struct Cell{Bits mask=0,back=0;};
Cell table[1<<n][1<<n];
Bits common[6][3];
void prepare(){
    mt19937 gen(217);
    bank[1].push_back({"x",0,{{0}},{}});
    for(int k=2;k<=n;k++)for(int j=1;j*2<=k;j++)
        for(auto &a:bank[j])for(auto &b:bank[k-j]){
            if(2*j==k && b.shape<a.shape)continue;
            Left x{"("+a.shape+b.shape+")",j,{},{}};
            for(auto &u:a.perms)for(auto v:b.perms){
                for(int &i:v)i+=j;
                Perm w=u;w.insert(w.end(),v.begin(),v.end());x.perms.push_back(w);
                v.insert(v.end(),u.begin(),u.end());x.perms.push_back(v);
            }
            if(k==n){
                for(auto &p:x.perms)x.trials.push_back(encode(p));
                shuffle(x.trials.begin(),x.trials.end(),gen);
                assert(x.trials.size()==1024);
            }
            bank[k].push_back(move(x));
        }
    assert(bank[n].size()==207);
    for(int j=1;j<=5;j++){
        Perm p={0,1,2,3,4,5,6,7,8,9,10};
        reverse(p.begin()+j,p.end());common[j][0]=encode(p);
        reverse(p.begin(),p.begin()+j);common[j][1]=encode(p);
        reverse(p.begin()+j,p.end());common[j][2]=encode(p);
        for(auto &a:bank[n])if(a.root==j)for(auto z:common[j])
            assert(find(a.trials.begin(),a.trials.end(),z)!=a.trials.end());
    }
    for(int x=1;x<(1<<n);x++)for(int y=1;y<(1<<n);y++)if(!(x&y)){
        auto &c=table[x][y];
        for(int i=0;i<n;i++)if(x>>i&1)for(int j=0;j<n;j++)if(y>>j&1){
            c.mask|=edge(i,j); if(i>j)c.back|=edge(i,j);
        }
    }
}
using Word=vector<int>;
string print_right(const Word&w){
    vector<string> s;
    for(int i:w)if(i>=0)s.push_back(to_string(i));
    else{string r=s.back();s.pop_back();s.back()="("+s.back()+","+r+")";}
    return s.back();
}
long long seen,kept,found;
void visit(const Word&w){
    int stack[n],h=0,k=0;
    Bits mask[n],inv=0;
    for(int i:w)if(i>=0)stack[h++]=1<<i;
    else{
        int y=stack[--h],x=stack[h-1];
        auto &c=table[x][y];
        stack[h-1]=x|y;inv|=c.back;
        if(!has_single_bit(c.mask))mask[k++]=c.mask;
    }
    assert(h==1&&stack[0]==2047);
    auto score=[&](Bits p){
        Bits d=p^inv;
        int s=0;
        for(int i=0;i<k;i++)s+=min(popcount(mask[i]&d),popcount(mask[i]&~d));
        return s;
    };
    ++seen;
    if(score(0)<T)return;
    ++kept;
    bool ok[6]={};
    for(int j=1;j<=5;j++){
        ok[j]=true;
        for(auto z:common[j])if(score(z)<T){ok[j]=false;break;}
    }
    for(auto &x:bank[n])if(ok[x.root]){
        int s=55;
        for(auto p:x.trials)if((s=min(s,score(p)))<T)break;
        if(s>=T){++found; cout<<"hit "<<s<<" "<<x.shape<<" "<<print_right(w)<<"\n";}
    }
}
int id,parts,seed_index=0;
void extend(const Word &w,int leaf){
    if(leaf==7 && seed_index++%parts!=id)return;
    Word next;next.reserve(w.size()+2);
    for(int i=1;i<=int(w.size());i++){
        next.assign(w.begin(),w.begin()+i);
        next.push_back(leaf);next.push_back(-1);
        next.insert(next.end(),w.begin()+i,w.end());
        if(leaf==10)visit(next);else extend(next,leaf+1);
    }
}
int main(int argc,char**argv){
    assert(argc==3);id=stoi(argv[1]);parts=stoi(argv[2]);
    prepare(); extend({0},1);
    assert(seed_index==10395);
    cout<<"done "<<id<<" "<<seen<<" "<<kept<<" "<<found<<"\n";
}
```

### second.py

```python
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import subprocess,time,json,hashlib
start=time.monotonic()
folder=Path('crosscheck')
folder.mkdir(exist_ok=True)
parts=12
def task(i):
    cmd=['./second',str(i),str(parts)]
    t=time.monotonic()
    p=subprocess.run(cmd,capture_output=True,text=True,check=True)
    lines=p.stdout.splitlines()
    end=lines.pop().split()
    assert end[:2]==['done',str(i)]
    visits,passed,hits=map(int,end[2:])
    assert visits==len(range(i,10395,parts))*13*15*17*19 and hits==len(lines)
    (folder/f'{i:02}.log').write_text(p.stdout)
    print(i,visits,passed,hits,round(time.monotonic()-t,4),p.returncode,flush=True)
    return visits,passed,lines
with ThreadPoolExecutor(parts) as pool:
    v,p,h=zip(*pool.map(task,range(parts)))
expected=json.loads(Path('runs/11/coverage.json').read_text())
assert sum(v)==654729075 and sum(p)==expected['prescreen']
assert sorted(sum(h,[]))==Path('runs/11/hits.txt').read_text().splitlines()
print("all hits identical",sum(v),sum(p),len(sum(h,[])),"wall_s",round(time.monotonic()-start,4))
```

### audit.py

```python
"""Standalone verifier. Python stdlib only. No imports from search or catalogue builders."""
import ast,csv,gzip,json,math,multiprocessing
from collections import Counter,defaultdict
from itertools import groupby,combinations
from pathlib import Path
D=Path('data')
def read(name):return json.loads((D/name).read_text())
cat=read('catalogue.json')
gam=[None,0,0,0,1,2,4,5,9,11,15,18,24]
def clusters(t):
    if isinstance(t,int):return {frozenset([t])}
    u,v=map(clusters,t)
    a,b=map(lambda c:max(c,key=len),(u,v))
    assert a.isdisjoint(b)
    return u|v|{a|b}
def match(d,z):
    src=[clusters(d[k]) for k in ('left','right')]
    lbl=sorted(max(src[0],key=len))
    assert sorted(d['image'])==list(range(len(lbl))) and len(d['image'])==len(lbl)
    m=dict(zip(lbl,d['image']))
    target=[clusters(z[k]) for k in ('left','right')]
    assert d['swap'] in (0,1)
    if d['swap']:target.reverse()
    for a,b in zip(src,target):assert {frozenset(m[i] for i in x) for x in a}==b
def orders(t):
    if isinstance(t,int):yield (t,);return
    for a in orders(t[0]):
        for b in orders(t[1]):
            yield a+b;yield b+a
def family(t,order):
    m={x:1<<i for i,x in enumerate(order)}
    return tuple(sorted(sum(m[i] for i in c) for c in clusters(t)))
def orbit_check():
    # Fix every planar left order whose hierarchy is canonically sorted.
    def shape(t):
        if isinstance(t,int):return 'x'
        x,y=sorted(map(shape,t),key=lambda w:(len(w),w))
        return '('+x+y+')'
    def natural(s):
        leaves=iter(range(s.count('x')));stack=[]
        for c in s:
            if c=='x':stack.append(next(leaves))
            if c==')':
                b=stack.pop();a=stack.pop();stack.append([a,b])
        assert len(stack)==1
        return stack[0]
    for n in range(1,13):
        raw=set()
        for line in Path(f'runs/{n}/hits.txt').read_text().splitlines():
            _,score,s,r=line.split()
            assert int(score)==gam[n]
            p=s,family(ast.literal_eval(r),range(n))
            assert p not in raw
            raw.add(p)
        for z in cat.values():
            if z['n']!=n:continue
            l,r=z['left'],z['right']
            dirs=[]
            for a,b in ((l,r),(r,l)):
                s=shape(a);fam=family(natural(s),range(n))
                curr={(s,family(b,p)) for p in orders(a) if family(a,p)==fam}
                dirs.append(curr)
            x,y=dirs
            assert x and y and (x==y or not x&y)
            assert (x==y)==z['self_dual'] and [len(x),len(y)]==z['oriented_raw']
            assert len(x|y)==z['raw'] and (x|y)<=raw
            raw-=x|y
        assert not raw
    print('all raw hits partitioned independently via rooted cluster families',flush=True)
def masks(t,cuts):
    if isinstance(t,int):return [t],0
    a,x=masks(t[0],cuts);b,y=masks(t[1],cuts)
    k=0;v=x|y
    for i in a:
        for j in b:
            u=1<<(max(i,j)*(max(i,j)-1)//2+min(i,j))
            k|=u
            if i>j:v|=u
    cuts.append(k)
    return a+b,v
def optimum(d):
    a=[];b=[]
    _,x=masks(d['left'],a);_,y=masks(d['right'],b)
    layouts=[x^y]
    for mask in a:layouts += [p^mask for p in layouts]
    B=[(q,q.bit_count()) for q in b]
    best=100;freq=0
    for p in layouts:
        cost=ties=0
        for q,k in B:
            u=(q&p).bit_count();cost+=min(u,k-u);ties+=2*u==k
        if cost<best:best=cost;freq=0
        if cost==best:freq+=1<<ties
    return best,freq
def verify_source(job):
    s,lines=job
    z=cat[s];n=z['n'];allset=set(range(n))
    A,B=[clusters(z[k]) for k in ('left','right')]
    assert max(A,key=len)==max(B,key=len)==allset
    assert optimum(z)==(gam[n],z['optima']) and z['crt']==gam[n]
    p,q=z['layout']
    assert tuple(p) in orders(z['left']) and tuple(q) in orders(z['right'])
    assert sum(q.index(a)>q.index(b) for a,b in combinations(p,2))==gam[n]
    seen=set();m=Counter();tied=[];polys={}
    for line in lines:
        d=json.loads(line);label=tuple(d['deleted'])
        keep=allset-set(label);k=len(keep)
        assert d['source']==s and 0<k==d['k']<n and sorted(allset-keep)==list(label) and label not in seen
        seen.add(label)
        for key,fam in [('left',A),('right',B)]:
            assert clusters(d[key])=={x&keep for x in fam if x&keep}
        assert optimum(d)==(d['crt'],d['optima'])
        h=d['hist'];y=d['crt']
        assert len(h)==math.comb(k,2)+1 and sum(h)==4**(k-1) and h==h[::-1]
        assert not any(h[:y]) and h[y]==d['optima'] and y<=gam[k]
        assert bool(d['target'])==(y==gam[k])
        if d['target']:
            match(d,cat[d['target']])
            m[d['target']]+=1;tied.append(d)
        if n==11 and k==9:polys[label]=(d['target'],h)
    for d in tied:assert d['multiplicity']==m[d['target']]
    assert len(seen)==2**n-2
    return s,m,polys
def jobs():
    yield '1-001',[]
    with gzip.open(D/'restrictions.jsonl.gz','rt') as r,gzip.open(D/'embeddings.jsonl.gz','rt') as f:
        for s,lines in groupby(r,lambda line:json.loads(line)['source']):
            lines=list(lines)
            for line in lines:
                if json.loads(line)['target']:assert line==next(f)
            yield s,lines
        assert next(f,None) is None
def main():
    assert __debug__
    orbit_check()
    e={};d={}
    with multiprocessing.get_context('fork').Pool(9) as pool:
        for s,m,b in pool.imap(verify_source,jobs()):
            assert s not in e;e[s]=m
            d.update({(s,k):v for k,v in b.items()})
    assert set(e)==set(cat)
    assert len(d)==4015
    for line in open('double.jsonl'):
        row=json.loads(line)
        assert d.pop((row['source'],tuple(row['deleted'])))==(row['target'],row['hist'])
    assert not d
    with open(D/'matrix.csv') as f:
        matrix=list(csv.reader(f))
    assert matrix==[['source',*cat]]+[[s,*[str(e[s][t]) for t in cat]]for s in cat]
    print('all subsets, cluster restrictions, maps, minima, optimal counts, 4015 histograms and matrix OK')
if __name__=='__main__':main()
```

### tests.py

```python
"""Regression checks and explicit counterexamples."""
import json,subprocess,gzip,math
from collections import Counter
from itertools import combinations
from audit import read,cat,match,gam
from classes import key,tree,leaves,form
from structure import drop
p=read('profiles.json')
def D(s,k):return p[s][str(k)]['D']
def layer(n):return [s for s,z in cat.items()if z['n']==n]
assert [len(layer(n))for n in range(1,13)]==[1,1,2,2,2,1,16,1,24,7,73,8]
assert [sum(2-z['self_dual'] for z in cat.values() if z['n']==n) for n in range(8,13)]==[1,40,14,146,15]
assert {s: D(s,10) for s in layer(11) if D(s,10)}=={s:{'10-001':1,'10-002':1} for s in layer(11)[:3]}
assert [s for s in layer(10) if D(s,9)]==layer(10)[3:]
assert not any(D(t,9) for s in layer(11) for t in D(s,10))
assert Counter(sum(D(s,9).values())for s in layer(11))=={0:1,1:14,2:13,3:21,4:24}
assert not D('11-051',9) and D('11-008',9)=={'9-008':1}
assert len(set().union(*(D(s,9)for s in layer(11))))==21
assert all(not D(s,11) and D(s,10) and D(s,9) for s in layer(12))
assert all(p[s]['11']['M']==17 for s in layer(12))
assert all(p[s]['10']['M']==12 for s in ['11-051','11-008'])
assert len(read('partitions.json')['10-min'])==35
assert [a for a in read('partitions.json')['10-pair']if len(a)>1]==[['11-034','11-037'],['11-035','11-040']]
for a in ['10-leading-2','9-min','10-poly','10-min-shapes']:assert len(read('partitions.json')[a])==73
assert [max(len(x['chain']) for x in read(f).values())for f in ['consecutive.json','jump.json']]==[7,10]
# Ordered vs unordered conventions. Different matchings of the same
# shape pair need not be isomorphic, even with identical coarse deletion spectra.
def tag(s):return key(*tree([cat[s][i] for i in ['left','right']]))
for s,t in [('11-034','11-037'),('11-035','11-040')]:
    assert tag(s)!=tag(t)
    a,b=tree([cat[s][k] for k in ('left','right')])
    assert tag(s)==key(b[::-1],a)
# Reject corrupted positive certificates, including a bijective wrong map.
with gzip.open('data/embeddings.jsonl.gz','rt')as f:
    d=next(x for x in map(json.loads,f) if x['source']=='11-008' and x['k']==9)
match(d,cat[d['target']])
for img in [[0]*9,list(range(8,-1,-1))]:
    try:match(dict(d,image=img),cat[d['target']])
    except AssertionError:pass
    else:raise AssertionError('forged mapping accepted')
# Test the grouped threshold search at threshold 0 (no pruning), and above gamma.
for n in range(4,8):
    def hits(t):
        return {x for x in subprocess.check_output(['./large',str(n),str(t),'1','0'],text=True).splitlines()if x.startswith('hit ')}
    none=hits(0)
    assert len(none)==[2,3,6,11][n-4]*math.prod(range(1,2*n-2,2))
    assert {x for x in none if int(x.split()[1])>=gam[n]}==hits(gam[n])
    assert not hits(gam[n]+1)
# Exact shape obstruction for 11 -> 10, and the single additional candidate for 051.
def shapes(a,b):return tuple(sorted((form(a),form(b))))
allowed={k:{shapes(tree(cat[s]['left']),tree(cat[s]['right']))for s in layer(k)} for k in (9,10)}
for s in layer(11):
    a,b=tree([cat[s][k]for k in ('left','right')])
    possible=[i for i in range(11) if shapes(drop(a,i),drop(b,i))in allowed[10]]
    assert possible==[d['leaf'] for d in cat[s]['deletions'] if d['parent']]
    if s=='11-051':
        assert [(i,j)for i,j in combinations(range(11),2)if shapes(*[drop(drop(t,i),j) for t in (a,b)])in allowed[9]]==[(0,7),(0,10),(2,7),(2,10),(4,6)]
print('PASS counts, nesting, skips, collisions, forged maps, thresholds, shape filters')
```

### blocks.py

```python
"""Check the structural incompatibility at sizes 9--12, directly on certificates."""
import json
from itertools import permutations,product,combinations
from collections import Counter
z=json.load(open('data/catalogue.json'))
def leaves(t):return [t] if isinstance(t,int) else sum(map(leaves,t),[])
def split(t):return sorted(map(lambda u:len(leaves(u)),t))
def blocks(t,k):
    if len(leaves(t))<=k:return [t]
    return sum((blocks(u,k) for u in t),[])
def singleton(t):
    assert split(t)==[1,2]
    return next(i for i in t if isinstance(i,int))
def marks(a,b):
    assert all(len(set(leaves(u))&set(leaves(v)))==1 for u in a for v in b)
    return Counter(next(i for i,v in enumerate(b) if singleton(u) in leaves(v))for u in a)
def orders(t):
    if isinstance(t,int):return [(t,)]
    return [p for u,v in product(*map(orders,t))for p in (u+v,v+u)]
def distance(u,v):return sum(v.index(i)>v.index(j) for i,j in combinations(u,2))
top=orders([[0,1],[2,3]])
patterns=[orders(t)for t in ([[0,1],[2,3]],[[0,2],[1,3]],[[0,3],[1,2]])]
table=Counter(tuple(min(distance(u,v)for v in vs) for vs in patterns)for u in top)
assert table=={(0,1,2):4,(0,2,1):4}
print('balanced four-row costs',table)
for s,t in z.items():
    n=t['n'];l,r=t['left'],t['right']
    if n==10:assert [5,5] in (split(l),split(r))
    if n==11:
        if s in ('11-001','11-002','11-003'):
            assert (split(l),split(r))==([5,6],[4,7])
            a,b=blocks(l,3),blocks(r,4)
            assert sorted(len(leaves(x))for x in a)==[2,3,3,3]
            assert sorted(len(leaves(x))for x in b)==[3,4,4]
            assert sorted(marks([x for x in a if len(leaves(x))==3],b).values())==[3]
            assert set(leaves(l[1]))&set(leaves(next(v for v in b if len(leaves(v))==3)))=={6,10}
        else:assert (split(l),split(r))==([4,7],[3,8])
    if n==12:
        assert split(l)==[6,6]
        if s in ('12-007','12-008'):
            assert split(r)==[6,6]
            continue
        assert split(r)==[4,8]
        a,b=blocks(l,3),blocks(r,4)
        assert len(a)==4 and len(b)==3 and all(split(t)==[2,2]for t in b)
        assert sorted(marks(a,b).values())==[2,2]
        for i,v in enumerate(b):
            if v in r:assert i not in marks(a,b)
        print(s,'triple singleton counts by column',marks(a,b))
print('root obstruction, singleton obstruction and forced deletions OK')
```
