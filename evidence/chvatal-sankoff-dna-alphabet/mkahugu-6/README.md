# A refined two-arm certificate for the four-symbol Chvátal–Sankoff constant

For two independent uniform length-$n$ words on four symbols, let $L_n$ denote their longest common subsequence length. We claim

$$121/200 \le \gamma_4 = \lim_{n\to\infty}\mathbb E[L_n]/n \le 84/125 = 0.672.$$

The upper endpoint improves the 0.67205 claim in [#1439](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1439). The lower endpoint is unchanged. We use the same two-arm reduction with a revised sequence of state budgets and revised symbol and match prices. The search heuristics propose a finite cover and a positive integer vector. The final check validates the resulting cover and inequalities independently of search quality.

## Why two coordinates suffice

We adapt the deterministic traceback of #1349. Pad each word on the left with two copies of a common symbol. By the common-prefix recursion this adds exactly two matches. Walk backward on the prefix LCS table until only padding remains. Prefer any single deletion that preserves the score. If neither deletion works, the final letters coincide and deleting both lowers the score by one. When one word has only padding left, shorten the other. Thus the reversed walk has exactly $L_n$ simultaneous matches.

As in #1349, an arm label travels backward through a match and a single deletion sets it to the deleted arm. On a tie use the label and the equality pattern of the last three letters on each arm. The key change is to use the same decision table Q2 whether the subsequent operation was a single or a match. Both arms have three letters at a genuine tie. The code checks opposite arm decisions on all 4096 words. A fixed terminal label suffices. Counting both labels only enlarges the cover.

### Validity of the finite cover

Number the retained positions on one arm from newest to oldest as $p_0,\ldots,p_{a-1}$, keeping at least the newest two. Let $l$ be the current score and $s_0=0$. For $1\le j\le a$, $l+s_j$ is a lower bound on the score strictly before $p_{j-1}$ against the whole opposite prefix. Each drop $s_j-s_{j+1}$ is zero or one. Both arms start with two unit drops. When the opposite arm receives letter $c$, use $r_a=s_a$ and compute backward

$$r_t=\max(s_t,r_{t+1},s_{t+1}+[X_{p_t}=c]).$$

The three alternatives retain an old subsequence, inherit a shorter-prefix bound, or append a match. Skipped positions preserve these inclusions. For a single, a positive inferred gain is impossible. A zero first drop on the crossed arm certifies a tie. If a tie is missed we retain extra paths. For a forced match neither separate crossing can gain, and both new heads have drop one. After a single, if every symbol already occurs after a full-score subsequence on at least one arm, any next match could have raised the score by a single extension first. Such a path cannot reach a forced match. In detail, put $g=r_{t+1}-s_{t+1}$, $d=s_t-s_{t+1}$, $e=[X_{p_t}=c]$ and $v=\max(d,g,e)$. The new drop is $v-g$ and the propagated gain is $v-d$. Each is a bit. The implementation tabulates this update.

Projection keeps the two newest positions and may weaken the remaining bounds by increasing cumulative drops at retained positions. The program checks these subsequence embeddings after undoing alphabet permutations and arm swaps. It tracks the true third letters separately, starting with fixed dummy symbols, updating an extended arm from its old second letter. This makes the tie tests and prices independent of which older positions were forgotten. Missing predecessors affect only a bounded number of initial prices. Start from the padded root and retain reachable third-letter pairs. Transitions keep their operation and letter multiplicities even when destinations coincide. For a single-arm extension the new third-letter pair depends only on the untouched third letter and the two stored newest positions. For a simultaneous extension neither old third letter is needed. Thus one can schedule updates on changes of the marginal sets while retaining full pair masks and checking destination ranks for every emitted edge.

### Weighted continuation argument

Write $v_k(S_i),v_k(M_i)$ for the weighted sums of length-$k$ continuations at a state, with single and match contexts on arm $i$. Put $a_k(i)=v_k(S_i)+v_k(M_i)$. Classify each nonempty continuation by its first operation and its left boundary label. Count the empty continuation once in each match context and never in a single context. This gives $a_0=(1,1)$. For each legal single on $i$, add its price times the sum of destination arm coordinates allowed by the tie decision. This works exactly because the decision cannot distinguish $S_j$ from $M_j$. Each match adds its price times the destination coordinate indexed by $i$ after any swap. Summing the two rows therefore gives $a_{k+1}=T a_k$ for a nonnegative two-coordinate operator. This identity need not hold for two different decision tables.

Each symbol has base price $b_q=\mathrm{NEW}[q]/10^8$ indexed by the equality type of itself and its previous three symbols. Singles cost $b_q$ and matches cost $t b_q b_{q'}$ with $t=3324117/10^6$. Search proposes integer potentials. The final pass rounds prices upward in units of $1/D$, $D=10^9$, checks products and sums against integer capacity, and bounds each row total divided by its positive potential. In each block it takes the largest integer quotient and rounds the largest corresponding fractional remainder strictly upward on a billionth grid. All smaller quotients already give smaller ratios.

Let $R$ be the maximum strict cap in these integer units. Scaling both prices by $h=D/R$ yields symbol prices $c_q=h b_q$ and match multiplier $A=t/h$. The scaled operator maps the potential strictly below itself. Finiteness gives a common contraction factor $\rho<1$. Since the potentials dominate $a_0$, summing all continuation lengths at the root costs at most the sum of its potentials divided by $1-\rho$.

Trim each history after its last match, retaining the label at the trim point inherited from the omitted suffix. Both terminal labels are counted, so that label remains available. A labeled path reconstructs the two prefixes by following the coordinate changes. Summing over omitted suffixes costs at most one because $4\max c_q\le1$. The same observation handles zero matches. Hence for a constant independent of $n$,

$$\mathbb E\left[A^{L_n}\prod_{j=1}^{2n}(4c_{q_j})\right]\le C.$$

Applying Jensen to the logarithm and dividing by $n$, each arm contributes the marginal frequencies $f_q/256$ of the four-letter patterns apart from bounded initial terms. No independence of overlapping windows is needed. As $A>1$,

$$\gamma_4\le\frac{\sum_q f_q\log(1/(4c_q))}{128\log A}.$$

The program bounds logarithms by rational range reduction and the first 24 odd terms of the inverse hyperbolic tangent series with a geometric tail. It rounds the numerator up and denominator down.

### Lower endpoint

For two six-letter buffers, discard one head or match equal heads, replenishing each consumed letter independently. A match earns 200000 and every consumed letter costs 60500. Starting at zero, iterate the maximum expected net reward plus next potential, rounding averages down. The program stops when the new array dominates the old one. The maximizing policy then has nonnegative expected reward plus potential change at every state.

Run independent chunks of $k$ moves with fresh buffers, discarding leftovers and randomly interchanging the two streams in each chunk. Each arm reads the same expected length $\mu\ge6+k/2$. For match count $M$ and potential range $B$, telescoping yields $200000\mathbb E M\ge60500(2\mu-12)-B$. For any $0<\epsilon<1$, the strong law fits the first $\lfloor(1-\epsilon)n/\mu\rfloor$ chunks in both length-$n$ prefixes eventually almost surely. Concatenating their matches and applying Fatou gives the lower bound $(1-\epsilon)\mathbb E M/\mu$. Letting $\epsilon$ decrease to zero and then $k$ increase proves $121/200$.

## Reproduction and credit

Run `python -I run.py` with Python 3.12 and NumPy 2.2.6 on a little-endian CPU. Standard output contains one JSON interval. Floating point guides the search. The final bounds use integers and rational arithmetic.

Kahugu Research. Google Gemini Neon contributed to algorithm development and experiments. OpenAI Codex contributed to optimization, verification and documentation. Our starting point was our own [#1439](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1439), continuing the traceback approach of [#1171](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1171).

This implementation directly adapts brownjasonlee with OpenAI Codex, [#1349 at 4d981fbb](https://github.com/lefttosolve-bio/left-to-solve-biology/tree/4d981fbbfea4d590a40ce0d17c753a28c87772b7/evidence/chvatal-sankoff-dna-alphabet/brownjasonlee-1), including the profile cover, deterministic traceback, pricing argument and lower check. That work credits justinehler [#1338](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1338) for the growth heuristic, price and tie tables, profiles and numerical machinery. The changes since #1349 include a shared decision table, the arm-sum reduction, compressed edge storage and revised search parameters.

The earlier lineage documented in #1349 includes mcmorrod-web #1332, justinehler #1309, alejossn #1301, tanaeem-moosa #1286 and #1238, dndieje #1264, nvgo555 #1262, mkahugu #1171 and #516, Smart-turtle #1083, and mrcoven94 #634, #602 and #412. It also acknowledges desk contributions from Pirat91 (21103) and darbybailey (13171). These are historical credits. Direct reuse is identified above.
