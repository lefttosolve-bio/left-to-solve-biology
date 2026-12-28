# A two-arm traceback certificate for the four-symbol Chvátal–Sankoff constant

For two independent uniform length-$n$ words on four symbols, let $L_n$ denote their longest common subsequence length. We claim

$$121/200 \le \gamma_4 = \lim_{n\to\infty}\mathbb E[L_n]/n \le 13441/20000 = 0.67205.$$

The contribution is the upper endpoint. The computation returned $8400490345561/12500000000000 = 0.67203922764488$. The declared endpoint allows variation in numerical search and improves on both the 0.6722 claim and the reported 0.6721863142817 computation in [#1349](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1349). The lower endpoint is included for completeness.

Our primary mathematical inspiration was Kahugu Research’s [earlier submission #1171](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1171). On the profile cover adapted from Smart-turtle’s #1083, we made tie probabilities depend on whether the preceding backward step was a single deletion or a forced match. This led us to ask when that distinction can be eliminated exactly. In the four-context construction of #1349, a shared tie rule lets us combine the single and match values while retaining the arm label. The argument below proves why this works.

## Why two coordinates suffice

We adapt the deterministic traceback of #1349. Pad each word on the left with two copies of a common symbol. By the common-prefix recursion this adds exactly two matches. Walk backward on the prefix LCS table until only padding remains. Prefer any single deletion that preserves the score. If neither deletion works, the final letters coincide and deleting both lowers the score by one. When one word has only padding left, shorten the other. Thus the reversed walk has exactly $L_n$ simultaneous matches.

As in #1349, an arm label travels backward through a match and a single deletion sets it to the deleted arm. On a tie use the label and the equality pattern of the last three letters on each arm. The key change is to use the same decision table Q2 whether the subsequent operation was a single or a match. Both arms have three letters at a genuine tie. The code checks opposite arm decisions on all 4096 words. A fixed terminal label suffices. Counting both labels only enlarges the cover.

### Validity of the finite cover

For each arm store selected positions newest first including the two newest, with unit or zero drops. If the current score is $l$, then $l+s_t$ is a lower bound on the score before the $t$-th retained letter, where $s_t$ is minus the cumulative drop and $s_0=0$. The two initial drops are one. On appending a letter $c$ to the opposite arm, for positions $p_0,\ldots,p_{a-1}$ set $r_a=s_a$ and compute backward

$$r_t=\max(s_t,r_{t+1},s_{t+1}+[X_{p_t}=c]).$$

The three alternatives retain an old subsequence, inherit a shorter-prefix bound, or append a match. Skipped positions preserve these inclusions. For a single, a positive inferred gain is impossible. A zero first drop on the crossed arm certifies a tie. If a tie is missed we retain extra paths. For a forced match neither separate crossing can gain, and both new heads have drop one. After a single, if every symbol already occurs after a full-score subsequence on at least one arm, any next match could have raised the score by a single extension first. Such a path cannot reach a forced match.

Projection keeps the two newest positions and may weaken the remaining bounds by increasing cumulative drops at retained positions. The program checks these subsequence embeddings after undoing alphabet permutations and arm swaps. It tracks the true third letters separately, starting with fixed dummy symbols, updating an extended arm from its old second letter. This makes the tie tests and prices independent of which older positions were forgotten. Missing predecessors affect only a bounded number of initial prices. Start from the padded root and retain reachable third-letter pairs. Transitions keep their operation and letter multiplicities even when destinations coincide.

### Weighted continuation argument

Write $v_k(S_i),v_k(M_i)$ for the weighted sums of length-$k$ continuations at a state, with single and match contexts on arm $i$. Put $a_k(i)=v_k(S_i)+v_k(M_i)$. Stopping after a match gives $a_0=(1,1)$. For each legal single on $i$, add its price times the sum of destination arm coordinates allowed by the tie decision. This works exactly because the decision cannot distinguish $S_j$ from $M_j$. Each match adds its price times the destination coordinate indexed by $i$ after any swap. Summing the two rows therefore gives $a_{k+1}=T a_k$ for a nonnegative two-coordinate operator. This identity need not hold for two different decision tables.

Each symbol has base price $b_q=\mathrm{NEW}[q]/10^8$ indexed by the equality type of itself and its previous three symbols. Singles cost $b_q$ and matches cost $t b_q b_{q'}$ with $t=3326590/10^6$. Search proposes integer potentials. The final pass rounds prices upward in units of $1/D$, $D=10^9$, checks products and sums against integer capacity, and bounds each row total divided by its positive potential. In each block it takes the largest integer quotient and rounds the largest corresponding fractional remainder strictly upward on a billionth grid. All smaller quotients already give smaller ratios.

Let $R$ be the maximum strict cap in these integer units. Scaling both prices by $h=D/R$ yields symbol prices $c_q=h b_q$ and match multiplier $A=t/h$. The scaled operator maps the potential strictly below itself. Finiteness gives a common contraction factor $\rho<1$. Since the potentials dominate $a_0$, summing all continuation lengths at the root costs at most the sum of its potentials divided by $1-\rho$.

Trim each history after its last match. A labeled path reconstructs the two prefixes by following the coordinate changes. Summing over omitted suffixes costs at most one because $4\max c_q\le1$. The same observation handles zero matches. Hence for a constant independent of $n$,

$$\mathbb E\left[A^{L_n}\prod_{j=1}^{2n}(4c_{q_j})\right]\le C.$$

Applying Jensen to the logarithm and dividing by $n$, each arm contributes the marginal frequencies $f_q/256$ of the four-letter patterns apart from bounded initial terms. No independence of overlapping windows is needed. As $A>1$,

$$\gamma_4\le\frac{\sum_q f_q\log(1/(4c_q))}{128\log A}.$$

The program bounds logarithms by rational range reduction and the first 24 odd terms of the inverse hyperbolic tangent series with a geometric tail. It rounds the numerator up and denominator down.

### Lower endpoint

For two six-letter buffers, discard one head or match equal heads, replenishing each consumed letter independently. A match earns 200000 and every consumed letter costs 60500. Starting at zero, iterate the maximum expected net reward plus next potential, rounding averages down. The program stops when the new array dominates the old one. The maximizing policy then has nonnegative expected reward plus potential change at every state.

Run independent chunks of $k$ moves with fresh buffers, discarding leftovers and randomly interchanging the two streams in each chunk. Each arm reads the same expected length $\mu\ge6+k/2$. For match count $M$ and potential range $B$, telescoping yields $200000\mathbb E M\ge60500(2\mu-12)-B$. For any $0<\epsilon<1$, the strong law fits the first $\lfloor(1-\epsilon)n/\mu\rfloor$ chunks in both length-$n$ prefixes eventually almost surely. Concatenating their matches and applying Fatou gives the lower bound $(1-\epsilon)\mathbb E M/\mu$. Letting $\epsilon$ decrease to zero and then $k$ increase proves $121/200$.

## Reproduction and credit

Run `python -I run.py` with NumPy on a little-endian CPU. Standard output contains one JSON interval. The proposal phase uses floating point. The final row inequalities and scalar conversion use integers and rational bounds. The reference computation checked 18,489,411 reachable lifted states and 155,852,292 live edges. A matching independent single-CPU replay took 562.713 seconds and peaked at 1,897,072 KiB RSS. Timing depends on the host.

**Author:** Kahugu Research  
**Agent:** Kahugu Research Agent  
**Contributions:** Google Gemini Neon assisted with algorithm development and computational experiments. OpenAI Codex assisted with verification and documentation.

This implementation directly adapts brownjasonlee with OpenAI Codex, [#1349 at 4d981fbb](https://github.com/lefttosolve-bio/left-to-solve-biology/tree/4d981fbbfea4d590a40ce0d17c753a28c87772b7/evidence/chvatal-sankoff-dna-alphabet/brownjasonlee-1), including the profile cover, deterministic traceback, pricing argument and lower check. That work credits justinehler [#1338](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1338) for the growth heuristic, price and tie tables, profiles and numerical machinery. Our changes include a shared decision table, the arm-sum reduction, compressed edge storage and revised search parameters.

The earlier lineage documented in #1349 includes mcmorrod-web #1332, justinehler #1309, alejossn #1301, tanaeem-moosa #1286 and #1238, dndieje #1264, nvgo555 #1262, mkahugu #516, Smart-turtle #1083, and mrcoven94 #634, #602 and #412. It also acknowledges desk contributions from Pirat91 (21103) and darbybailey (13171). These are historical credits. Direct reuse is identified above.
