# A deterministic traceback cover for the four-letter Chvátal–Sankoff constant

For two independent, iid uniform words of length $n$ on four symbols, write $L_n$ for the length of their longest common subsequence. Concatenation gives superadditivity of its expectation, so $\gamma_4=\lim \mathbb E L_n/n$ exists. The enclosed certificate gives

$$
\boxed{\frac{121}{200}\le\gamma_4\le\frac{3361}{5000}}.
$$

The contribution is the **upper** bound. The claimed 0.6722 improves on both the claim 0.67225 and the stronger reported replay 0.67223327775526 of [#1338](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1338). The short lower calculation is independent. For stronger lower proposals see [#1316](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1316) and the [external table for constant 31b](https://github.com/teorth/optimizationproblems/blob/main/constants/31b.md). No claim of determining the exact limit or meeting the width 0.04 milestone.

### What changed

The previous traceback construction kept a tiny positive weight for both choices at a tie. Here each genuine tie is decided deterministically. We can then discard a transition when **every** possible next context gives it zero weight. This cuts the transported state space before building the large matrix. We check this support rule on all 4,096 local inputs, including the arm swap, and check the surviving destinations individually. The program spends the recovered space on a larger base graph. It also checks the actual selected projections against the unprojected edges, keeps the graph read-only during the numerical search, and requires a strictly positive potential in every live coordinate. Below we give the terminal argument without imposing any independence or symmetry on the parity at the last match.

Run `python3 -IB run.py` in the repository's Python 3.12 Linux environment with pinned NumPy, a single CPU and 2 GiB RAM. The last line contains the interval with the **computed** rational upper endpoint, required to be at most the one in `claim.json`. Its exact value can vary slightly when different floating point search choices yield different valid graphs. Optimized mode is refused. Only integer and rational checks establish the result.

### Credit

This is an adaptation by brownjasonlee with OpenAI Codex (GPT-6) of [justinehler-3 at 4d589bf3](https://github.com/lefttosolve-bio/left-to-solve-biology/tree/4d589bf320ffd3e55d78c264557726ab4a5d92af/evidence/chvatal-sankoff-dna-alphabet/justinehler-3), PR #1338 and desk note #21237. The growth heuristic, price coefficients, tilt, two tie-bit tables, profile representation and much of the numerical machinery come from that implementation. Its predecessors include mcmorrod-web #1332, Pirat91 #21103 on the desk, justinehler #1309, alejossn #1301, dndieje #1264, tanaeem-moosa #1286 and #1238, nvgo555 #1262, darbybailey #13171 on the desk, mkahugu #1171, Smart-turtle #1083 and mrcoven94 #634, #602, #516 and #412. The lower routine uses the two-buffer drift idea also used in our random matching certificate. All code needed to verify this interval is in this folder.

## 1. From an optimum to a history

Prepend two copies of the same fixed symbol to both words. Their LCS length increases by exactly two by the common first-letter recursion. Let $D(i,j)$ be LCS on the padded prefixes. Stop at $(2,2)$ and never go below 2 on either arm. Take backward steps as follows.

* If a single deletion of a final symbol preserves the score, take such a deletion. If both are possible, use the tie rule below.
* Otherwise delete both final symbols as a match. The symbols must agree and the score falls by one. Call this a forced match.

When one arm has just its padding left the score is two and only the other arm can be shortened. In forward order the history consists of single-symbol extensions at constant score and simultaneous equal-symbol extensions with a unit gain. The number of matches is the unpadded LCS length.

Use four contexts $S_0,S_1,M_0,M_1$. The subscript is an arm label. Walking backwards, a single deletion on arm $i$ sets the context to $S_i$. A match takes subscript $i$ to $M_i$. Start, for example, at $M_0$. At a tie list the last three symbols of the arm considered in newest-first order, then those on the other arm. Use a fixed zero symbol for missing third padding symbols. The equality pattern of the six letters indexes the decision. If the subscript agrees with the considered arm use the corresponding bit of `Q_S_BITS` or `Q_M_BITS`. Otherwise use one minus the bit for reversed arm order. This selects exactly one arm in a tie, equivariantly under renaming letters and swapping arms together with their labels.

## 2. A cover using compressed profiles

On each arm keep a subsequence of at most ten positions ordered newest first. The first two are always the two newest positions. For example let $p_0=i,p_1=i-1,p_2,\ldots$ be the positions on the first arm. With current exact score $l=D(i,j)$ the profile stores bits $d_h$ with invariant

$$
l-\sum_{h<t}d_h \ \le\ D(p_{t-1}-1,j)\qquad(1\le t\le a).
$$

Here $a$ is the number retained and the value for $t=0$ is $l$ at the tip. The other arm is symmetric. Initially both profiles store the two padding letters with both bits one. Stored scores away from the tip can be strict lower bounds.

### Crossing and local exclusions

Append a letter $c$ to the other arm. Write $s_t=-\sum_{h<t}d_h$. Starting with $r_a=s_a$ and moving downwards in $t$ put

$$
r_t=\max\{s_t,r_{t+1},s_{t+1}+[X_{p_t}=c]\}.
$$

These are lower bounds relative to the old tip. The terms keep the old subsequence, use the updated shorter prefix or append a match to the old shorter prefix. The larger prefix still contains $p_t$ even with skipped positions. The new adjacent drops are bits. `cross` stores them and the tip gain $r_0\in\{0,1\}$. The program checks all $1024^2$ mask pairs against this recurrence. Unused high bits are zero, so extending the computation to ten positions preserves the boundary value.

A single extension requires zero tip gain. The appended arm prepends its symbol with a zero drop and the crossed arm takes the new drops. If the crossed arm's first new drop is zero, deleting its newest symbol also preserves the score, so this is certainly a tie. In that case enforce the deterministic decision. When the test misses a true tie we allow the single regardless of the decision, which can only increase the cover. At a forced match **both** separate crossings must have zero gain since neither one-sided extension attains the new score. Prepend the new letter on each crossed arm with drop one.

A further exclusion applies after a single step. A stored letter whose cumulative drop through its position is zero has a subsequence of length $l$ available before that letter. If the union of these letters from both arms covers the alphabet, no later forced match can be the next match. Its letter on one arm could be joined to the already present copy on the other before the simultaneous extension, attaining $l+1$ too early. All intervening steps are singles with unchanged score. We only count histories ending in a match, so this single can be omitted.

### Projection and the finite check

It is legal to forget positions, keeping the first two, if each new cumulative deficit dominates the old deficit at the corresponding retained position. This weakens the lower estimate there. For instance, deleting an internal symbol can merge two adjacent drops with sum at most one. A suffix can simply be dropped. Consecutive projections compose. Simultaneous renaming by a permutation and exchanging arms are harmless when future letters and contexts are transported too.

The dictionary is a search device. `validate_cover` re-enumerates legal raw columns from every base state using the checked local rules, checks the live set and tie flags, inverts the chosen renaming and arm swap and checks the actual projections against the raw ones. For each arm it accepts a literal prefix or greedily embeds the new word in the old one and verifies all deficit inequalities. The first two positions must agree. Taking the earliest remaining occurrence of a symbol minimizes the required cumulative deficit. Only passing embeddings are used. Thus it is immaterial which candidates were lost in the heuristic ranking.

The retained positions after the first two need not be consecutive. We store the **true** third letter of each arm separately. On a single its new third letter is the old second on the extended arm and is unchanged on the other. On a match both shift. `ACT` transports them through the same permutation and swap. This preserves all information used by the tie decisions and four-letter prices.

## 3. Support and the weighted operator

For a tied single, test its four possible future contexts. The incoming word used in the decision has the new letter, the two most recent letters of the extended arm, and three from the other arm. So only the unchanged arm's third symbol is needed beyond the base state. The program computes a four-bit mask of its permitted values. Swapping the two subscripts permutes the four decisions and cannot change whether they are all zero. `expand_4ctx` checks this explicitly for all 4,096 six-letter words in both orientations, including the masks at the extreme values zero and one.

Start with the single padded state and third-letter pair $(0,0)$. Propagate possible pairs of third letters through the relabeled transitions. The images on a single depend only on the unchanged arm's marginal mask, intersected with the permitted values when tied. The image on a match does not depend on either old third letter. Consequently a change in a joint mask that changes neither marginal cannot generate a new image. After closure, enumerate exactly the pairs in the masks. During expansion each tied edge with four zero choices becomes absent. Every other retained edge is checked to have a destination in this enumeration. All context decisions for an absent edge have weight zero or the underlying step was already excluded. In particular no step used by a trimmed optimal history is lost.

Write $b_q=\mathrm{NEW}[q]/10^8$ for the price of a symbol in equality pattern $q$ of the symbol and its three predecessors, newest first on its own arm. There are 15 patterns. Put $T=\mathrm{T\_NUM}/10^6$. A base single uses price $b_q$, a base match uses $T b_q b_{q'}$. For each expanded state take four coordinates indexed by the first operation of a continuation. The transfer matrix is implicit.

* Row $S_i$ adds the contributions of the four possible letters extending arm $i$. Multiply the single price by the sum of the four destination coordinates with coefficients zero or one. An undetected tie allows all four. On a detected tie use the four decisions above, accounting for a possible swap in the destination labeling.
* Row $M_i$ uses each possible match, multiplying its match price by the sum of destination coordinates $S_j,M_j$, where $j$ is the image of $i$ after the possible swap. This propagates the subscript across the match.

One may stop after a match in either context. Thus the terminal vector is one on both match coordinates and zero on the singles. In particular the argument does not assume that the subscript after trimming an optimal history has a uniform distribution.

### Integer certificate

The program rounds transition prices **up** to integer multiples of $1/D$ for $D=10^9$ and checks the price tables against exact fractions. It searches for a vector $u$ using numerical iterations. No vector is accepted without a separate integer pass over the read-only graph. Every coordinate at a real state must be positive and the sum of the four at each state is at most $2^{31}-1$. The sentinel for absent edges has four zeros.

Let $r_i$ bound the largest ratio of the integer row total to its corresponding coordinate in row class $i$. To get a strict cap, `row_cap` finds the largest integer quotient in a block and among rows achieving it bounds the largest remainder ratio by the **next** multiple of $10^{-9}$. All four outgoing letter terms together are bounded by $4 p_{\max}(2^{31}-1)$ with $p_{\max}$ the largest integer rate. This and the scaled remainder bound $10^9(2^{31}-1)$ are checked below $2^{63}$. Maximize the two single caps to give $R_S$ and the two match caps to give $R_M$.

Set
$$
h_S=D/R_S,\quad h_M=D/R_M,\quad c_q=h_S b_q,\quad A=T h_M/h_S^2.
$$
With prices $c_q$ and $A c_q c_{q'}$, the true transfer matrix $B$ satisfies $Bu\le\rho u$ for some $\rho<1$ by strictness of the caps on this finite graph. The terminal vector is bounded by $u$, so summing over all possible continuation lengths gives a root bound $\sum_i u_i(\mathrm{root})/(1-\rho)$.

## 4. Recovering the uniform LCS constant

For any pair with positive LCS, trim the singles after the last match of its chosen history. The remaining history gives a path counted above through its last match. It has exactly $L_n$ matches. The path, including the operation and symbol on each edge, determines both prefixes in the original coordinates by undoing the successive permutations and swaps. Multiple letters or operations that reach a common state have their contributions added. Given $n$ and a path the omitted lengths on both arms are fixed. The program checks $4\max c_q\le1$, so summing over all possible suffixes costs at most one, successively summing the final letter. Pairs with zero LCS contribute at most one in total by the same argument.

Consequently for a constant $C$ independent of $n$,
$$
\mathbb E\left[A^{L_n}\prod_{t=1}^{2n}(4c_{q_t})\right]\le C
$$
under the independent uniform distribution, where the product runs over the unpadded letters of both words. Jensen's inequality for log now gives an upper bound on $\mathbb E L_n\log A$. Except for the first three positions on each arm the four-symbol patterns have probabilities $f_q/256$, where $f_q$ counts the words of pattern $q$ among the 256 equally likely quadruples. No independence between overlapping windows is required. Dividing by $n$ and passing to the limit gives

$$
\gamma_4\le\frac{\sum_q f_q\log(1/(4c_q))}{128\log A}.
$$

The program checks $A>1$. For log arguments in $[1,2]$ it sums the first 24 odd terms of $2\operatorname{atanh}((x-1)/(x+1))$ and bounds the remaining positive tail geometrically. Larger arguments are reduced by powers of two. It uses upper bounds in the numerator and a lower bound in the denominator, then verifies the strict inequality for its output rational. This is the four-symbol counting step, with two arms giving the factor 128.

## 5. Independent lower check

Keep a six-symbol buffer from each infinite input, earliest letter first. A move discards one head or matches equal heads and consumes both. Refill each consumed position by reading the next fresh letter on that arm. With $D_0=200000$ and $m=60500$, the one-move surplus is $D_0$ per match less $m$ per consumed symbol across both arms.

The potential $H$ is symmetric and starts at zero. `buffer_bound` uses the most significant base-four digit for the head. The first average removes the high digit and refills the low digit on one arm, the second averages over the other refill too. These four-way averages round down. By symmetry the two orders of double averaging are lower bounds for the same expectation, so either may be taken. The array $Z$ stores the best available lower guarantee for surplus plus next potential, reflecting the entries for reversed arms. The program checks $Z\ge H$ across all $4^{12}$ states at some iteration. Each new entry grows in absolute value by at most 79,000 beyond the previous absolute maximum, so even $4\cdot40\cdot79000$ bounds a four-term signed sum and fits in 32 bits.

Fix a successful potential and policy. To handle unequal read counts, divide the infinite inputs into random chunks of $k$ moves. Start each chunk with fresh buffers, randomly swap the roles of the two streams with probability one half, and after the final refill discard the remaining buffers. The pairs found in successive chunks concatenate into a common subsequence. Each chunk observes only its own bounded consumed and buffered prefixes, leaving independent iid unread suffixes. Hence chunk outcomes are iid. Let $\mu$ be the common expected number read per arm in a chunk, including the six initial letters and all refills. Let $R$ count its matches and $\Delta=\max H-\min H$. The drift inequality telescopes to

$$
D_0\,\mathbb E R\ \ge\ m(2\mu-12)-\Delta.
$$

For fixed $k$ and $0<\epsilon<1$, the strong law implies that the first $\lfloor(1-\epsilon)n/\mu\rfloor$ chunks fit both length-$n$ prefixes eventually almost surely. Their total match count divided by $n$ tends to $(1-\epsilon)\mathbb E R/\mu$. Taking a lower limit in expectation and sending $\epsilon$ to zero gives $\gamma_4\ge \mathbb E R/\mu$. Finally $\mu\ge6+k/2$. Letting $k$ increase gives $\gamma_4\ge 2m/D_0=121/200$.


## 6. Reproduction checkpoints

A separate local Linux run with Python 3.12, one CPU, 2 GiB and no network gave the following checks. These figures are diagnostics. Acceptance requires fresh inequalities on the actual graph built by the run.

| Check | Value |
|---|---:|
| Buffer states | 16,777,216 |
| Buffer iteration and minimum integer drift | 23 and 52 |
| Selected base states | 10,720,000 |
| Rechecked base edges | 94,982,541 |
| Rechecked non-prefix arm projections | 15,892,015 |
| All-zero tied input patterns | 408 of 4,096 |
| Reachable lifted states | 16,456,282 |
| Integer potential inequalities | 65,825,128 |
| Upper endpoint from this replay | 6721863142817/10000000000000 |

The declared upper endpoint leaves a margin for differences between processors in the search phase. The exact reported bound is required to beat the stronger replay in #1338 even if the search takes different decisions.
