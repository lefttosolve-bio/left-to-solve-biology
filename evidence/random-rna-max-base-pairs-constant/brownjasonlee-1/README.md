# Two competing chains for the uniform random RNA matching constant

Let $M_n$ be the maximum size of a noncrossing matching on an iid uniform word in A, C, G, U. Each position may be used once. The allowed pairs are AU, CG and GU in either order and must enclose at least three intervening positions. Concatenation makes $\mathbb E M_n$ superadditive and $0\le M_n\le n/2$. The program certifies

$$
\frac{43}{125}\le\beta=\lim_n \frac{\mathbb E M_n}{n}<\frac{2302}{5719}.
$$

The new upper endpoint is about **0.402517922714**. It improves on the proposed $351/872$ in [#1337](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1337) by $25/4986968$. The change is small. The main idea is to charge the lighter of **two entire chains** of competing parses. Both chains use the same right endpoints, so their costs must be counted jointly. A disjointness argument makes this possible even when the original chain has already stopped.

The program also verifies a standalone lower bound of 0.344 by a six-letter buffer strategy on each side. [#1288](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1288) proposes a stronger lower bound of 0.3584 in separate work. The exact value remains open. All claims refer to the stated random-word model.

## Reproduction and provenance

Use Python 3.12 and the repository's pinned NumPy on Linux. Run `python3 -IB run.py`. The final line must be `{"interval": ["43/125", "2302/5719"]}`. All bounds use integers or rational numbers. Resource and clock reports have no role in the proof. Optimized Python mode is refused.

This program and parts of this exposition adapt [Moishepinto-1, fb0bff9e](https://github.com/lefttosolve-bio/left-to-solve-biology/tree/fb0bff9e5725066ce6b90368c95bdbdb7e51328c/evidence/random-rna-max-base-pairs-constant/Moishepinto-1) under Apache-2.0. I changed `graph`, `saving`, the endpoint validation and the entire lower-bound routine with OpenAI Codex (GPT-6). The upper proof keeps the grammar, filters, retention schedules, scalar rounding, matrix engine and compressed witness. These descend from [justinehler-1, cc42d0f2](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1313), [#1296](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1296), [#1276](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1276) and [#1254](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1254). See also the [problem](https://lefttosolve.com/biology/p/random-rna-max-base-pairs-constant) and desk notes 21218 and 20971.


For the inherited proof of the grammar's local exclusions, the filter argument and the matrix induction I use [mrcoven94-21, PR #966, pinned proof](https://github.com/mrcoven94/left-to-solve-biology/blob/f59dd4a3bc3efe4be154376321364067efa5cf32/evidence/random-rna-max-base-pairs-constant/mrcoven94-21/README.md), in particular its sections on the canonical word, reading the automaton and the entry inequalities. Later changes to the retention rules, active terms and horizons are as in the inherited program. Earlier contributors include kernl ([#139](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/139)). The limit problem goes back to [Clote, Kranakis, Krizanc and Stacho (2007)](https://www.sciencedirect.com/science/article/pii/S0166218X06003684).

### The inherited bound in the notation used here

Choose an optimal matching by breaking ties with the lexicographically greatest word of opening, closing and unpaired symbols, in that order. A complete paired subtree of this matching is itself canonical on its own substring. Replacing it by a better matching would improve the whole word. The grammar in `build` accepts these standalone parses. It can also accept extra parses. The estimate below allows for those extras.

A node is a pair together with its ordered contents. Immediate enclosed pairs are its children. Unpaired letters at this level are called dots. A **pure wrapper** has one child and no dots. Work in local letter coordinates, swapping A with C and G with U when the opener's low bit is set. This permutation preserves allowed pairs, high versus low letters and all discounts.

The following rules specify the finite index of a node and its incoming gap $b$. A missing child index, failed test or inapplicable rule leaves the node unindexed. Let $a$ be its direct dot count and $e$ the number of these dots in G or U.

* For a leaf with $3\le a\le5$, take $k=1$ and $b=7+3(a-3+e)$.
* For one child with index $i$ and output gap $d$, require $a\le3$ and take $k=i+1$ and $b=d+3(a+e)$.
* For two children with $a\le1$, let $k$ be the first of $8,16,25,36,49,66,86$ strictly larger than both indices. Take $b=d_1+d_2+2+3(a+e)$.

The output gap is $d=\max(0,b-2)$ on AU and CG in either direction, and $d=b$ on GU and UG. Require $k\le110$ and $d\le\min(28,2(110-k))$. An indexed pair has retention $r/10000$ from `RETAIN` or `RETAIN_GU` at index $k$, orientation group and incoming gap $b$. A missing rate or an unindexed node has retention one. For an occurrence $T$, let $w(T)$ be `cost(r)` for its outer pair, zero for retention one. In units $10^{-13}$ this integer bounds $-\log(r/10000)$ from above. The cost routine scales the argument by powers of two, then uses the positive odd-power series for twice the inverse hyperbolic tangent with a geometric upper tail.


## A disjoint set of unused parses

Fix a length-$n$ word. Let $\mathcal P$ consist of all indexed standalone paired parses accepted by the exterior grammar, with interval and matching part of the identity. Let $\mathcal A$ be the indexed paired subtrees of the canonical optimum. Write $w(E)=\sum_{T\in E}w(T)$.

A qualifying base $B\in\mathcal P$ has form $p\,D\,C\,q$ with paired endpoints $p,q$, one paired child $C$, one to three direct dots $D$ before it and no dots after it. Require the last dot $x$ to be compatible with $q$, the child's index $k$ to lie in $1,\ldots,100$ and its output gap $d$ to be at most 16. Require $x\,C\,q$ to be indexed by the above rules. For this finite word use only bases with at least nine positions available on both sides.

* The original chain $T(B)$ starts at $B$ and adds up to nine pure wrappers.
* The alternate chain $S(B)$ starts at $x\,C\,q$ and adds up to four pure wrappers.

Each wrapper uses the letters immediately on both sides of the current interval. Each chain independently stops at its first incompatible or unindexed step. Even the first alternative encloses a whole paired child, so its span is legal. Define $s(B)=\min(w(T(B)),w(S(B)))$.

Wrapping a standalone accepted paired parse with any compatible pair preserves acceptance. The checks in `graph` verify all six child labels at a fresh pair, entrance to the same child rows as at the exterior in local coordinates and permission to close immediately after every return report. Thus $T(B)\subseteq\mathcal P$. For $B\in\mathcal A$, the child $C$ is itself standalone canonical, so $S(B)\subseteq\mathcal P$ as well. For other bases it suffices to calculate formal prices for $S(B)$.

For each base select a set of unused occurrences. If $B\notin\mathcal A$, select $T(B)$. No member can be actual since its indexed subtree $B$ is absent. If $B\in\mathcal A$, select $S(B)$. Each member pairs $q$ with $x$ whereas the optimum pairs $q$ with $p$.

The selected sets are pairwise disjoint.

1. Stripping pure wrappers from an original chain member recovers its non-pure base.
2. From a selected alternate chain member descend to the first actual rooted subtree. This is exactly $C$, since all intervening roots contain the conflicting pair. Its unique actual parent recovers $B$, and the descent length identifies the layer.
3. A selected original member contains its nonactual non-pure base. Every non-pure subtree of a selected alternate is actual, being inside $C$. Thus members of the two kinds cannot coincide.

The set selected for each base has price at least $s(B)$. Consequently

$$
w(\mathcal A)\le w(\mathcal P)-\sum_B s(B).
$$

In particular this accounts for an alternate occurrence that could itself sit atop another pure chain.

## From the word to the arithmetic

A particular parse on $m$ given letters has probability $4^{-m}$ per valid start. Count gross prices at up to $n$ starts. Count savings at precisely $\max(n-m-17,0)$ interior starts per qualifying base word, averaging over the two flanks as well. Divide by $n$ and let $n$ tend to infinity. Both start factors divided by $n$ tend to one. There are finitely many indexed words since the index strictly increases up the tree, depth is at most 110, branching at most two and each node contributes at most seven letters of its own. Thus a gross upper estimate minus a saving lower estimate bounds $\limsup_n\mathbb E[w(\mathcal A)]/n$.

The two calls to `count` round up for gross prices and down for base child mass. `graph` enumerates all permitted dot prefixes and child reports allowing the close, with multiplicity. A fixed parse and letters determine one transition path. Recover each physical dot by XOR of the low two bits of its transition with the previous physical letter's low bit. The original incoming gap increment is $3(a+e)$. The alternate has none. Both chains are evaluated on the base event, which costs $4^{-(|D|+2)}$ beyond the child probability.

The queue `held` initially contains $p$ and all dots except $x$, from outside to inside. At each joint step expose one fresh left and one fresh right letter, each of 16 choices equally likely. The original uses both. The alternate uses the last queued letter and the same right letter. Remove the last queued letter and put the fresh left letter at the front. The length stays equal to $|D|$.

For cumulative prices $a,b$ on the original and alternate respectively, let $\delta=b-a$. Adding $u,v$ increases their minimum by

$$
\min(u+\max(-\delta,0),v+\max(\delta,0)).
$$

This follows by subtracting $\min(a,b)$ from both new totals. A failed extension adds zero. The program starts with the minimum of the root prices. `parallel` adds these increments while both chains continue, even when the current prices vanish. The original has at least as many remaining layers as the alternate. After either stops, the other can increase the minimum by at most its deficit. `surround` uses six compatible pairs out of sixteen when both flanks are fresh. `alternative` first exhausts any remaining known left letters by taking only a fresh right letter with four choices. The queue includes the left letter revealed at the very step the original failed. Once empty, the recursion switches to `surround`. All increments are nonnegative. Every average rounds down.


The scalar count uses scale $2^{61}$ with 138-bit digits for gaps. Leaf probabilities are exact. A unary step divides by $2^{4+2a}$, and a binary convolution divides by $2^{65+2a}$. At a binary checkpoint the new combined product minus the old product expands as the new left block times the full right block plus the old left block times the new right block. All terms are nonnegative. This proves both rounding directions without subtracting two unrelated approximations.

Grouped input coefficients are checked below $2^{66}$. A convolution plus its rounding offset is below $31\cdot2^{132}+2^{68}<2^{138}$. Unary quotients fit 66 bits and binary quotients fit $73-2a$ bits. The two families have fewer than $10^7$ occurrences each. Even $2\cdot10^7$ summands of 73 bits fit one digit. Sums of 110 layers, shifts through the gap reduction, and the prefix groups with fewer than $10^7$ terms also fit before masking. Final post-rise values are checked again. Counts of dots above the retained gap range cannot move down into a retained digit in the same step.

The exact totals, with common divisor $2^{61}10^{13}$, are

| Quantity | Numerator |
|---|---:|
| Gross price, rounded up | 67572424207147681395209934906 |
| Savings, rounded down | 1817461792782434085804046940 |
| Residual price, rounded up | 65754962414365247309405887966 |

In particular the limiting upper bound on expected charge per position in log units is

$$
\alpha=\frac{32877481207182623654702943983}{11529215046068469760000000000000}.
$$

## Completing the certificate

Only the uniform accounting changes. All original retentions remain in the weighted grammar, including those at the nodes used in the comparison. Take $z=170992489/10^9$ and $U=8124130363/10^8$. Each transition carries its adjacent-letter weight and the tensor product of two binary filters. The letter frequencies are uniform, and the product test on the eight transition weights gives nonnegative expected log contribution from those scalar weights. For each filter the expected log of future mass is concave in the initial mean sign because the mass of a fixed word is positive affine in that mean. Linear interpolation on the grid of 8193 points gives a lower estimate. The two grid inequalities telescope, losing at most a constant plus $(67029719753+38404190200)n/10^{14}$. Write $W_n$ for the combined input weight and $J_n$ for the total negative log retention in the canonical matching.

For completeness, the matrix argument of #966 bounds the series with coefficients $\mathbb E[W_n e^{-J_n}U^{M_n}]$. Each dot carries $z/4$ and each child opener pays $Uz^2/16$ for both endpoints, in addition to the transition matrices. The return step supplies the closing transition. The program bounds retained indexed mass from below by $H$, removed mass from below by $D$, and checks $H\le Y$ and $\Phi(Y)\le Y+D$ entrywise for the undiscounted update $\Phi$. The packed table supplies candidates for $Y$, never trusted answers. Initialize the indexed classes at their retained lower bounds. The update maintains these lower bounds by nonnegativity, removes at least $D$, and hence preserves the upper totals $Y$. Iteration from zero is dominated and includes all finite derivations in the limit. The exterior series is finite. Matrix arithmetic retains the 90-bit layout, active-gap guards and downward rounding of #1313. The increased scalar precision is separate.

The log cost of the optimum is bounded by its total integer price divided by $10^{13}$. Jensen's inequality applied at each length, followed by the limit using the limsup charge estimate, gives

$$
\beta\log U \le c-\log z,\qquad
c=\alpha+(67029719753+38404190200)/10^{14}.
$$

The degree-seven Taylor polynomial for $e^{-c}$ is a lower bound. Multiplying it by $z$ gives a positive rational $t$. The code checks $U^{2302}t^{5719}>1$ by cross multiplication, proving the strict upper endpoint.


## A standalone lower certificate

The strategy uses the stopped local folds and gap states of the lower-bound work of mrcoven94, tomduenas and tanaeem-moosa, in particular [#798](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/798), [#1039](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1039), [#1121](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1121) and [#1288](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1288). The short implementation here uses smaller tables, a single buffer shape and no symmetry compression. Set $D=100000$ and $m=34400$. A policy's surplus is $D$ per pair earned less $m$ per letter consumed. Unpaired consumed positions also incur that cost.

### Local folds

A table entry $J[k](u)$ is an achievable lower bound on expected surplus for consuming all $k$ exposed letters of $u$ plus a bounded, adaptively chosen extension of fresh letters. All letters revealed by this policy are handled when it returns. The arrays use base four in outside-to-inside order with first letter most significant. Set $K=12$.

1. The initial scores give the exact optimum on each word of length at most $K$. Either skip the first letter or pair it with a compatible position after $c\ge3$ intervening letters and solve the inside and remainder separately. Initialize $J$ with the resulting surplus.
2. Averaging the four possible values of the next letter offers a further action, observing that letter and following the corresponding longer policy. Its cost is counted in that policy. All averages floor.
3. In $F[c,t]$ the exposed pieces $X,Y$ of lengths $c,t$ are separated by an already settled interval of at least three positions. Its score is accounted for elsewhere. Eliminate $X,Y$ and possibly fresh letters after $Y$. For $c=0$ use $J[t]$. Otherwise discard the last letter of $X$, or match it across the gap to the first of $Y$ if possible, enlarging the settled interval. These use $F[c-1,t]$ and $F[c-1,t-1]$. When $c+t<K$ the policy can also read another letter via $F[c,t+1]$. Finally, when a preceding pass exists and $t>0$, consume $Y$ with $J[t]$ first and use the previous $F[c,0]$ on $X$ with the enlarged gap.
4. A known word of length $k$ can be split into a prefix of length $c$ and a suffix of length $k-c\ge3$. Consume the suffix first with $J[k-c]$. This gives the settled gap required to apply $F[c,0]$ to the prefix. Take the best available lower guarantee at every state.

The program makes nine passes and a final round of extension averages. All references are to completed policies, by increasing $c$ and decreasing $t$ within each gap computation and increasing $k$ in the splits. Thus there is a finite uniform bound $R$ on fresh reads by the resulting $J[1],\ldots,J[6]$. Explicitly, annotate fixed folds with zero, lookahead with one plus the largest branch bound, sequential compositions with sums and choices with maxima. Conditional on any terminal transcript, the unseen letters are still iid uniform, so each sequential composition has the stated expected surplus.

### Drift on the two buffers

Keep the outer six letters on each side exposed, both ordered towards the middle. Continue while the unseen center has at least $R+6$ letters. The potential $H$ is a symmetric integer table on all $4^{12}$ states, initialized at zero. At each turn one can

* discard one extreme letter and refill from that side,
* pair the two compatible extremes, enclose the entire remaining word and refill on both sides, or
* consume the innermost $r$ letters of either buffer by $J[r]$, for $1\le r\le6$, and refill those $r$ places after the policy finishes.

Every handled block between remaining letters is internally folded. Deleting it leaves a shorter ordered word, and restoring it cannot shorten any pair or create a crossing. A pair joining opposite extremes encloses the other ten buffer letters at least. The exposed letters still present at the next turn have yet to be charged.

The tensors `A` and `C` use four-way averages over the refill digits after removing the high digit on one or both sides. The maximum over the two orders of flooring the averages is valid by symmetry. `av[r]` averages over the last $r$ digits of the first buffer. It adds the local policy's guaranteed surplus for those removed digits. The transpose supplies the reflected actions. The new value $Z$ is the maximum of these lower estimates of expected one-step surplus plus next potential.

The program requires $Z\ge H$ entrywise for some iteration. Fix its potential and maximizing actions. Each step consumes at least one letter and reads at most $R+6$ new ones including refills. Stop after at most $n$ steps with fewer than $R+18$ unprocessed letters for sufficiently large $n$. Summing conditional drift bounds costs at most $2\|H\|_\infty$ at the endpoints. Hence $D\mathbb E M_n\ge m(n-R-18)-2\|H\|_\infty$, proving $\beta\ge43/125$.

### Signed integer safety

The exact block scores never exceed six and fit signed bytes. Their scaling uses signed 32-bit integers. Put $L=2^{22}$. `small` checks the initial short values, every new gap row and each updated split table against $\pm L$. A floored average stays within the input range. A split reads a shorter, already checked suffix table, with candidate magnitude at most $2L$. A gap update adds at most $D+2m$ in magnitude to a checked operand. Four-way sums are bounded by $4L$. These checks protect subsequent operations before any narrowing could matter.

By induction the absolute potential after $i$ iterations is at most $iL$. All at most 41 iterations use four-way sums of magnitude at most $4\cdot41L$ and differences bounded by $81L$, both below $2^{31}$. The test uses no floating point.
