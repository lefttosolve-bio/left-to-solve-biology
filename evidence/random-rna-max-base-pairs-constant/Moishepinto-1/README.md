# A tighter upper bound for the random RNA pairing constant

For an i.i.d. uniform word on A, C, G, U, use AU, CG and GU in either orientation, no shared endpoints, no crossings and at least three intervening positions per pair. Let $M_n$ be the maximum number of pairs. Concatenation makes its expectation superadditive, and $0\le M_n\le n/2$. For $\beta=\lim_n\mathbb E M_n/n$ the certificate gives

$$
\boxed{\frac{33}{100}\le\beta<\frac{351}{872}}.
$$

The upper endpoint is approximately **0.402522935780**. The improvement over [#1313](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1313) is exactly $3492/8675-351/872=99/7564600$. The change is in how we bound the expected cost of discounted subtrees. A single incompatible parse can cover a sequence of nested charges if its cost is allocated without reuse.

The lower endpoint is a short self-contained check. [#1288](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1288) reports a stronger lower bound of $224/625$. That computation is independent of this one. This submission makes no claim of optimality, and the model makes no predictions about the progression of a disease.

## Reproduce

Run `python3 -IB run.py` with Python 3.12 on Linux. Only standard-library modules are used. The program refuses optimized mode. The last line is `{"interval": ["33/100", "351/872"]}`. The comparison of endpoints uses integers, as does the numerical certificate. Clocks and memory reports are diagnostic.

## Dependencies and scope of the change

The starting verifier and its embedded data are from [justinehler-1 at cc42d0f2](https://github.com/justinehler/left-to-solve-biology/tree/cc42d0f2344011905e51993d70154333e54ad3f5/evidence/random-rna-max-base-pairs-constant/justinehler-1), [PR #1313](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1313), following [#1296](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1296), [#1276](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1276) and [#1254](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1254). I retain their grammar, filters, discount tables, matrix arithmetic, packed witness and method of checking the lower bound. I changed `graph` and `charges`, introduced `saving`, increased the scalar precision, tightened the four-letter-buffer drift parameter and replaced the comparison at the end. I used Python and Codex (GPT-6). See also desk note 20971 and the [original question](https://lefttosolve.com/biology/p/random-rna-max-base-pairs-constant).

For the inherited proof of the grammar's local exclusions, the filter argument and the matrix induction I use [mrcoven94-21, PR #966, pinned proof](https://github.com/mrcoven94/left-to-solve-biology/blob/f59dd4a3bc3efe4be154376321364067efa5cf32/evidence/random-rna-max-base-pairs-constant/mrcoven94-21/README.md), in particular its sections on the canonical word, reading the automaton and the entry inequalities. Later changes to the retention rules, active terms and horizons are as in the four PRs above. Earlier contributors include kernl ([#139](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/139)). The limit problem goes back to [Clote, Kranakis, Krizanc and Stacho (2007)](https://www.sciencedirect.com/science/article/pii/S0166218X06003684).

### The inherited bound in the notation used here

Choose an optimal matching by breaking ties with the lexicographically greatest word of opening, closing and unpaired symbols, in that order. A complete paired subtree of this matching is itself canonical on its own substring. Replacing it by a better matching would improve the whole word. The grammar in `build` accepts these standalone parses. It can also accept extra parses. The estimate below allows for those extras.

A node is a pair together with its ordered contents. Immediate enclosed pairs are its children. Unpaired letters at this level are called dots. A **pure wrapper** has one child and no dots. Work in local letter coordinates, swapping A with C and G with U when the opener's low bit is set. This permutation preserves allowed pairs, high versus low letters and all discounts.

The following rules specify the finite index of a node and its incoming gap $b$. A missing child index, failed test or inapplicable rule leaves the node unindexed. Let $a$ be its direct dot count and $e$ the number of these dots in G or U.

* For a leaf with $3\le a\le5$, take $k=1$ and $b=7+3(a-3+e)$.
* For one child with index $i$ and output gap $d$, require $a\le3$ and take $k=i+1$ and $b=d+3(a+e)$.
* For two children with $a\le1$, let $k$ be the first of $8,16,25,36,49,66,86$ strictly larger than both indices. Take $b=d_1+d_2+2+3(a+e)$.

The output gap is $d=\max(0,b-2)$ on AU and CG in either direction, and $d=b$ on GU and UG. Require $k\le110$ and $d\le\min(28,2(110-k))$. An indexed pair has retention $r/10000$ from `RETAIN` or `RETAIN_GU` at index $k$, orientation group and incoming gap $b$. A missing rate or an unindexed node has retention one. For an occurrence $T$, let $w(T)$ be `cost(r)` for its outer pair, zero for retention one. In units $10^{-13}$ this integer bounds $-\log(r/10000)$ from above. The cost routine scales the argument by powers of two, then uses the positive odd-power series for twice the inverse hyperbolic tangent with a geometric upper tail.

## New estimate for competing occurrences

Fix a word. Count every indexed, rooted standalone parse the exterior grammar accepts, with its interval and matching. Call the resulting set $\mathcal P$. Let $\mathcal A$ consist of the indexed paired subtrees of the chosen canonical matching. The inherited uniform count pays $w(T)$ for every $T\in\mathcal P$ to bound the cost of $\mathcal A$. We decrease this sum **before** taking expectations.

### A smaller alternative

Consider a parsed node $B$ of the form $p\,D\,C\,q$. Here $p,q$ are its paired endpoints, $D$ consists of one to three direct dots, $x$ is the **last** dot, $C$ is a single paired child, and there are no trailing dots. Require that $x,q$ can pair. The alternative $S(B)=x\,C\,q$ uses that dot instead of $p$ and keeps the whole child. It is a pure wrapper. Its span is legal since $C$ already contains a pair. When $B$ is in the actual matching, $S(B)$ is absent because the two partners of $q$ differ.

Use only $C$ with index $1\le k\le100$ and output gap $0\le d\le14$. Require both $B$ and $S(B)$ to be indexed. If $B$ is actual, $C$ has a standalone canonical parse. Placing any pure pair around such a parse is accepted by the exterior grammar. In `graph` the program verifies that the six child calls at each fresh pair enter the same rows as at the exterior and that every child report permits the immediate enclosing close. Thus $S(B)\in\mathcal P$ in this case. No claim that the alternative optimizes its substring is needed.

### Allocate the cost once

For any occurrence $T$ strip off at most eight pure wrappers to reach the first non-pure node $B$. If there is no qualifying $B$ as above, set $s(T)=0$. Otherwise start with budget $w(S(B))$. Visit $B$ and the pure wrappers leading out to $T$ in order. At each node take the smaller of its own price and the remaining budget, and subtract that amount from the budget. Define $s(T)$ to be **only the last payment**, at $T$. This depends on $T$ alone. In particular $0\le s(T)\le w(T)$ even for a noncanonical parse.

The pointwise inequality is

$$
\sum_{T\in\mathcal A} w(T)
\ \le\ \sum_{T\in\mathcal P}\bigl(w(T)-s(T)\bigr).
$$

To see why, augment $\mathcal A$ by the set $\mathcal S$ of alternatives $S(B)$ for **all** qualifying actual nodes $B$. Distinct such nodes close at different positions, so their alternatives are distinct. They are disjoint from $\mathcal A$. Every occurrence in the union with a positive payment has an actual base $B$. For an actual occurrence this is immediate. For an alternative its top is pure and its child belongs to the actual tree, so any base inside it is also actual.

Fix one actual base $B$. All the actual occurrences with this base form a single chain of pure wrappers starting at $B$, up to the depth cap. In the augmented set at most one extra occurrence can extend this chain. Indeed an alternative has an actual child, and that child's unique actual parent must be a qualifying **non-pure** node. This can happen only at the end of the chain. No alternative can have another alternative as its child. The payments along this one chain therefore add to at most $w(S(B))$, even when an alternative earns a payment of its own. Summing over the bases gives

$$
\sum_{T\in\mathcal A\cup\mathcal S}s(T)\le\sum_{S\in\mathcal S}w(S).
$$

Subtract and use $w-s\ge0$ on the remaining parses. This proves the claimed inequality without assuming independence between overlapping substrings.

### From the inequality to the program

Each particular parse of a length-$m$ word occurs with probability $4^{-m}$ at any valid start. Since every residual price is nonnegative, we can bound the expected aggregate by $n$ times the one-start sum of residuals, allowing all lengths. We use an upper estimate of the gross sum and a lower estimate of the payments in **this same one-start sum**. We never subtract a full-length expectation from a shorter finite-word count.

1. The two calls to `count` propagate identical scalar productions. The first rounds up and totals all root prices. The second rounds down and saves child counts for the restricted indices. All probabilities include the two endpoints of the counted node.
2. `graph` walks every possible prefix $D$ at a fresh pair and groups the child reports leading to an immediate close. It recovers each physical letter by XOR of the relative transition's low two bits with the previous physical letter's low bit. The qualified calls are counted with multiplicity. A fixed structure and its letters determine a unique path and report in the grammar.
3. `saving` counts the root $B$ with factor $4^{-(|D|+2)}$ times the child mass. The true gap contribution from $D$ is $3(a+e)$. The alternative has none. `surround` enumerates all six possible pure wrappers with probability $1/16$ each, reducing the budget along the path. The sum of increments at each depth is exactly the desired sum of last payments before floors. The first non-pure node is unique, so no occurrence receives two payments. Every division in this step rounds down.

The scalar count uses scale $2^{61}$ with 138-bit digits for gaps. Leaf probabilities are exact. A unary step divides by $2^{4+2a}$, and a binary convolution divides by $2^{65+2a}$. At a binary checkpoint the new combined product minus the old product expands as the new left block times the full right block plus the old left block times the new right block. All terms are nonnegative. This proves both rounding directions without subtracting two unrelated approximations.

Grouped input coefficients are checked below $2^{66}$. A convolution plus its rounding offset is below $31\cdot2^{132}+2^{68}<2^{138}$. Unary quotients fit 66 bits and binary quotients fit $73-2a$ bits. The two families have fewer than $10^7$ occurrences each. Even $2\cdot10^7$ summands of 73 bits fit one digit. Sums of 110 layers, shifts through the gap reduction, and the prefix groups with fewer than $10^7$ terms also fit before masking. Final post-rise values are checked again. Counts of dots above the retained gap range cannot move down into a retained digit in the same step.

The exact totals, with common divisor $2^{61}10^{13}$, are

| Quantity | Numerator |
|---|---:|
| Gross price, rounded up | 67572424207147681395209934906 |
| Payments, rounded down | 1307661870267848709829574736 |
| Residual price, rounded up | 66264762336879832685380360170 |

In particular the new upper bound on expected charge per position is

$$
\alpha=\frac{6626476233687983268538036017}{2305843009213693952000000000000}.
$$

## Completing the certificate

Only the uniform accounting changes. All original retentions remain in the weighted grammar, including those at the nodes used in the comparison. Take $z=170992489/10^9$ and $U=8124130363/10^8$. Each transition carries its adjacent-letter weight and the tensor product of two binary filters. The letter frequencies are uniform, and the product test on the eight transition weights gives nonnegative expected log contribution from those scalar weights. For each filter the expected log of future mass is concave in the initial mean sign because the mass of a fixed word is positive affine in that mean. Linear interpolation on the grid of 8193 points gives a lower estimate. The two grid inequalities telescope, losing at most a constant plus $(67029719753+38404190200)n/10^{14}$. Write $W_n$ for the combined input weight and $J_n$ for the total negative log retention in the canonical matching.

For completeness, the matrix argument of #966 bounds the series with coefficients $\mathbb E[W_n e^{-J_n}U^{M_n}]$. Each dot carries $z/4$ and each child opener pays $Uz^2/16$ for both endpoints, in addition to the transition matrices. The return step supplies the closing transition. The program bounds retained indexed mass from below by $H$, removed mass from below by $D$, and checks $H\le Y$ and $\Phi(Y)\le Y+D$ entrywise for the undiscounted update $\Phi$. The packed table supplies candidates for $Y$, never trusted answers. Initialize the indexed classes at their retained lower bounds. The update maintains these lower bounds by nonnegativity, removes at least $D$, and hence preserves the upper totals $Y$. Iteration from zero is dominated and includes all finite derivations in the limit. The exterior series is finite. Matrix arithmetic retains the 90-bit layout, active-gap guards and downward rounding of #1313. The increased scalar precision is separate.

Jensen's inequality applied at each length gives

$$
\beta\log U \le c-\log z,\qquad
c=\alpha+(67029719753+38404190200)/10^{14}.
$$

The degree-seven Taylor polynomial for $e^{-c}$ is a lower bound. Multiplying it by $z$ gives a positive rational $t$. The code checks $U^{351}t^{872}>1$ by cross multiplication, proving the strict upper endpoint.

For the lower bound keep four letters at either end of the remaining word, from outside to inside. With at least ten positions left, discard an end or match the two compatible extremes. Refill from fresh independent letters. Every pair encloses all subsequent ones and has enough intervening positions. The integer potential update in `lower` uses only downward-rounded averages. Symmetry allows either order of averaging on a match. It accepts a table $H$ only when each state has an action satisfying $\mathbb E[10000p-3300d+H_{\rm next}]\ge H$ for $d$ letters consumed and $p$ pairs made. The forbidden action's sentinel is below the discard bound throughout the 80 allowed iterations. Telescoping to at most nine letters remaining proves $\beta\ge33/100$.
