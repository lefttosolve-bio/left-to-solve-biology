# A controlled corner process and a symmetric upper certificate for four-letter LCS

For two independent uniform four-letter words of length $n$, write $L_n$ for their longest common subsequence length. Concatenating subsequences in successive blocks proves superadditivity of $\mathbb E L_n$. The bound $0\le L_n\le n$ and Fekete's lemma therefore give $\gamma_4=\lim_n\mathbb E L_n/n$.

We obtain

$$\frac{309}{500}\le \gamma_4 < \frac{401}{596}.$$

The lower endpoint is $0.618$. The upper endpoint is about $0.672818792$. The JSON encloses the strict upper bound in a closed interval. Relative to #602 the lower improvement is $7/2500$, and the upper improvement is $1/(379\cdot596)$ since $255\cdot596-401\cdot379=1$. The lower method replaces the fixed buffers by a controlled process on partial LCS tables. The upper calculation extends the symmetric certificate of #602 to 11,800,000 rows, stores the price classes in the destination array during projection search, and changes the iteration schedule. All numerical acceptance tests use integer arithmetic.

## Lower certificate

Read the two independent infinite streams adaptively. At each step choose a stream before seeing the next symbol and append its next symbol to its read prefix. That symbol is conditionally uniform even after all past choices and any relabeling of the alphabet based on the past. We track a guaranteed score $k$ at the corner $(i,j)$ of the rectangle of read prefixes. It can be less than the exact LCS score $F(i,j)$. Start at $(0,0)$ with score zero.

An arm for the first prefix stores symbols at positions $i\ge t_0>\cdots>t_{a-1}\ge1$ and bits $d_r$. Put $S_0=k$, $S_{r+1}=S_r-d_r$. The invariant is

$$S_0\le F(i,j),\qquad S_{r+1}\le F(t_r-1,j).$$

There is an analogous arm for the second prefix. An empty arm has no conditions beyond the corner bound. Only letters and drops are stored. The retained positions need not be consecutive or include the newest letter.

Suppose the next symbol $c$ comes from the first stream. Cross the second arm with it. With $x_r$ the stored letters of that arm, calculate $T_a=S_a$ and, from old to new,

$$T_r=\max\{S_r,T_{r+1},S_{r+1}+[c=x_r]\}.$$

For $r>0$ this bounds the new LCS at the prefix ending just before $t_{r-1}$ of the second stream. For $r=0$ it bounds the new corner. Indeed we may ignore the new symbol, use a shorter prefix, or append the match at $t_r$ to a subsequence ending before it. For $g=T_{r+1}-S_{r+1}$ put $z=\max(d_r,g,[c=x_r])$. Then $T_r-T_{r+1}=z-g$ and $T_r-S_r=z-d_r$ are bits by induction. Thus the new corner score is $k+r_*$, where $r_*=T_0-k$ is zero or one. On the second arm replace the drops by $T_r-T_{r+1}$. On the first arm prepend $c$ with drop $r_*$, which restores the old corner bound just before the new letter. The other action exchanges the two roles. This is an LCS lower bound at every step, even if the witnessing subsequence changes at the next step.

Either arm can be shortened at its older end. To remove an interior entry we can combine its drop with the next older drop when their sum is at most one. This preserves the cumulative drop through every surviving entry. These operations also allow removal of the newest entry. Renaming both arms together and exchanging the two arms preserve the invariant when we carry those coordinate changes forward to the physical streams.

### Finite construction and exact drift

The lower state uses up to seven entries per arm. As in the upper calculation below, words have a leading base-four 1 and newest letter in the least significant digit. Bit position zero stores the newest drop. Here $H=7$, $K=0$ and $F$ in the program is the bit mask threshold $2^H$. The table `cross` implements the recurrence just given. Extra high positions have zero drops and no matches, so the entering gain is zero. `lower_primary` truncates to the cap and strips trailing ones at the older end, then canonicalizes both arms jointly. Only the lower computation permits zero-length arms.

`lower_keys` proposes a dictionary from the empty pair by sixteen rounds of expansion. It favors reading the arm with fewer zero drops and limits the frontier to 300,000 before expansion. A propagated integer mass with a penalty for drops ranks the final candidates. The search includes an unchanged copy in each round. The empty state is explicitly included and checked. These search scores are only for selection. Before rounding, the total mass grows by at most $5/4$ per round from $10^{14}$, so even the sums before shifting fit signed 64 bits.

`compute` constructs both actions for every state and all four possible letters. The gain is recorded before pruning. For a missing destination, the fallback removes older entries until the lookup succeeds, which at worst happens at the empty pair. The `opts` loop also tries removing one letter and combining adjacent drops as above. If the removed letter is last, its drop is zero since trailing ones have already been stripped. Word and drop shifts implement exactly the deletion described for the upper certificate below, now allowing all indices starting at zero. A full key comparison validates each replacement. Every alternative is tied to its original batch, stream and letter slot. An offset is at most $4\cdot16384-1=65535$, so it fits an unsigned 16-bit index. Switching the destination with an alternative preserves legality. After iteration 15 the destinations are fixed.

Let $V$ be a vector of integers indexed by this dictionary, $U=10^7$ and $t(s,a,c)$ the chosen destination. The integer update is

$$W(s)=\max_{a\in\{1,2\}}\left\lfloor\frac{2U\sum_c r_*(s,a,c)+\sum_c V(t(s,a,c))}{4}\right\rfloor.$$

The two action values average over the four unseen symbols separately. The maximum is outside both averages. Picking projections after seeing $c$ is legal. The iterations starting from zero, with a common offset subtracted each time, merely propose a vector. For the last update the code checks that the minimum of $W-V$ is at least $U\cdot309/500$. Every value entering an update has magnitude at most $300000000$ by an explicit check, so the full sum has magnitude at most $4\cdot300000000+8U$, below $2^{31}$. The shift rounds down and all differences fit as well.

For the maximizing choice, conditional on the past,

$$\mathbb E[2U r_*+V(s')-V(s)]\ge U\cdot309/500.$$

### Equal lengths

Run exactly $t$ steps from scratch. Let $A,B$ be the read lengths and $M$ the final guaranteed score. Then $A+B=t$, $M\le F(A,B)$ and telescoping yields

$$2\mathbb E M\ge t\cdot309/500-(\max V-\min V)/U.$$

Conditional on any transcript, the unread tails remain independent uniform streams because all reveals were of successive prefix letters. Start a second independent block with initial physical roles reversed. A pair of blocks has mean read length $t$ on each side and mean guaranteed score $2\mathbb E M$. Repeat such pairs independently. For $b$ pairs take $n=\lceil b(t+\epsilon)\rceil$ with $\epsilon>0$. By the law of large numbers the probability of exceeding $n$ on either side vanishes as $b$ grows. If neither side overruns, concatenate the witnessing subsequences. On an overrun the discarded score is at most $2bt$. Dividing expected scores by $n$ and taking $b\to\infty$ gives $\gamma_4\ge 2\mathbb E M/(t+\epsilon)$. Let $\epsilon$ decrease to zero and then let $t$ increase without bound. This proves the lower endpoint without a stationary-distribution hypothesis.

## Why the upper prices are shared

The #573 implementation splits ties equally and takes the minimum over the two arm orders in `key`. Its separate price arrays therefore attach to current slots. The slot of a physical word can change. For example, start at the 00 anchor and append 1 to the first word only. The normalized two-letter arms have word codes 16 and 17 with drops 3 and 2. They have exchanged roles. On a subsequent match of 2 the physical patterns are 012 and 011, whereas the charged patterns in slot order are 011 and 012. With #573's price numerators the latter product is $18427601\cdot14298801=263492599606401$, smaller than $18965083\cdot14404901=273190143071783$. This prefix occurs for the input words 12 and 20 after dropping the final unmatched 0 in backtracking.

Thus the fixed-word product used in that Jensen argument does not follow from the slot prices. This observation concerns the proof and does not disprove the numerical endpoint. The following certificate uses an exchange-invariant price for each triple.

## Counting one unit of mass per input

Prepend two copies of the letter 0 to each word. Let $F(i,j)$ be the exact LCS score of the padded prefixes. A common first letter can be used in an optimum. If the first match uses that symbol we can move it to the two first positions. Otherwise both positions are unused and we can prepend another match. This proves $F(n+2,n+2)=L_n+2$. Similarly equal last letters permit a final match. Removing a last letter loses at most one match. Thus the coordinate increments are bits, scores on either axis vanish, and

$$F(i,j)=\max(F(i-1,j),F(i,j-1),F(i-1,j-1)+[X_i=Y_j]).$$

Go backwards to $(2,2)$. Whenever a single deletion preserves the score, use one, splitting the mass equally if both do. Otherwise both letters agree and the diagonal loses exactly one point, as do both singles. At a coordinate 2 the score is 2, so only the longer side can be shortened until the anchor. In forward order the path has exactly $L_n$ matches. Retain it through its last match, or take the empty path if there is none. Every retained single step therefore has a later match.

## Lower bounds at retained letters

At a true path cell of score $k$, store in each arm letters $x_r$ at decreasing positions $t_0>\dots>t_{a-1}$. For the first arm $t_0=i,t_1=i-1$, and for the second use $j,j-1$. The bits $d_r$ give $S_0=k$ and $S_{r+1}=S_r-d_r$. The invariant is $S_{r+1}\le F(t_r-1,j)$ on the first arm, with the transposed condition on the second. It holds with equality at the anchor with words 00 and drops 11.

Appending $c$ to the opposite word crosses an arm. Set $T_a=S_a$ and in decreasing order of $r$ compute

$$T_r=\max(S_r,T_{r+1},S_{r+1}+[x_r=c]).$$

The old bound remains available, the older crossed bound extends by ignoring letters, and a match at $t_r$ can follow the bound for its preceding prefix. Thus $T_0$ bounds the new cell from below and $T_r$ for $r>0$ bounds the score just before $t_{r-1}$. Gaps do not affect these arguments. For incoming gain $g=T_{r+1}-S_{r+1}$ put $z=\max(d_r,g,[x_r=c])$. The crossed drop is $z-g$ and the outgoing gain is $z-d_r$. Both are bits by induction. Unused high bits carry neither matches nor gains.

For a single step reject positive gain on the crossed arm. Otherwise its crossed top is $k$. Prepend the new letter with drop zero to the growing arm. If the first crossed drop is zero, the score just before the opposite newest letter is at least $k$, forcing a tie by monotonicity. At the padding boundary deleting into the padding cannot reach the current score, so this test cannot force an inadmissible tie. Charge half for a detected tie and full price otherwise. This upper bounds the true choice probability, including when the lower bounds fail to detect a tie.

After a single step take the union of letters in the two initial runs of zero drops. A prefix before any such letter already achieves $k$ against the current opposite prefix. Until the next match the true score stays $k$. Using that letter with the new opposite symbol at the next match would give score $k+1$ without the new same-side symbol. A forced match cannot have that property. If the union covers all four symbols, discard the step.

For a match of letter $c$, cross both arms with $c$. Reject either positive gain since each of the two off-diagonal cells must still have score $k$. Prepend $c$ on both arms with drop one. Their new top score is $k+1$. For each older position in the first arm the new bound uses the opposite extension and ignores the new same-side letter. The same holds with the arms exchanged. These constructions preserve the invariant before every retained letter.

## Witnesses and quotient

Truncating the older end preserves the inequalities. To omit an internal letter at index $j\ge2$, assign its drop plus the next older drop to the next older letter, requiring the sum to be at most one. Every cumulative drop at a surviving position is unchanged. Each internal omission keeps the next older letter in that operation. The proof permits any composition of these operations, including further truncations. The two exact newest physical positions stay available. Arm lengths after projection are between two and nine.

The normalized pair takes the lesser of the two encodings obtained by ordering the arms either way and renaming the shared alphabet in order of first occurrence. Each word is stored as a base-four integer with leading 1 and newest digit last. Append nine drop bits and pack two 32-bit lanes. Equality of normalized encodings witnesses a common permutation and a possible exchange. Both preserve costs and the splitting rule. Each row has twelve distinct label slots, four letters for each of three operations. Even coincident destinations keep their separate charges.

Fix witnesses for each edge. A true retained history follows these labels in the current coordinates by the invariant. Conversely, undoing the accumulated coordinate changes recovers both consumed prefixes and their history from the labeled path. No orbit multiplicity is needed. A normalization uses the same renaming on both arms, even when only one of them determines the permutation. Arbitrary choices of witnesses may be fixed once and for all. In particular, the verifier need not store cumulative permutations along unbounded paths.

## From the matrix to the limit

Write $c_r$ for the letter prices, indexed by the equality pattern of the new letter and the previous two, newest first. The pattern order is 000, 001, 010, 011, 012. Singles pay their price times the charge above. A match pays $A$ times both letter prices. Let $B$ sum prices over the labeled edges between each pair of states. The verified positive integer vector satisfies $Bv<v$. Nonnegativity gives $B^t v\le v$, so at any fixed step count the total path weight from the anchor is at most $C=v_{\rm anchor}/\min v$.

For fixed input words the backwards path probabilities sum to one. Group the paths by their retained labeled history. For a fixed history and completion, discarded singles are initial backwards histories stopping at the first forced match or the anchor. Their probabilities sum to at most one, since the stopping histories are disjoint. The retained choice probabilities are bounded by the charged factors. For a fixed labeled path, the input prefixes are determined, the number of retained matches equals $L_n$ for each compatible completion, and every retained backtracking factor is bounded by its edge charge. Hence the contribution from that group is bounded by the path weight times the missing letter prices. Each missing suffix of length $b$ has total letter price at most $(4\max c_r)^b\le1$ summed over all completions. This also covers the empty retained path. Summing over at most $2n+1$ step counts and cancelling the uniform input probabilities gives

$$E\left[A^{L_n}\prod_{W=X,Y}\prod_{i=3}^{n+2} (4c_{r(W,i)})\right]\le (2n+1)C.$$

The two products are separate even for identical words. Take expected logarithms using concavity. Only two windows per arm involve the padding. Every other triple has frequencies $(4,12,12,12,24)/64$. Linearity of expectation suffices for overlapping triples. Divide by $n$ and let $n$ tend to infinity. With $P=\prod_r (4c_r)^{f_r}$ and $f=(1,3,3,3,6)$ we obtain

$$8\gamma_4\log A+\log P\le0.$$

For a proposed endpoint $p/q$, the program checks $A>1$ and $A^{8p}P^q>1$ by cross multiplication of unbounded integers. These imply $\gamma_4<p/q$.

## Building the upper certificate

The construction itself verifies coverage. In particular the argument includes the code that generates edges and switches destinations. No assertion of completeness of the search for better destinations is needed.

1. The initial state set includes the padded anchor and all two-letter pairs passing the two necessary tests used in `seed`. A live single has a zero first drop on the growing side and passes the free-letter test even after trimming. A match has equal new letters and initial drops one. Thus repeated trimming can always end at a seed. The final graph checks the anchor explicitly. Other states are collected only from normalized, trimmed live successors, so induction gives valid letter and bit encodings throughout.
2. For each state `outgoing` runs all twelve labels once. It evaluates the gain, free-letter and tie tests above before any projection. `make_graph` writes the live slots and their price indices. It first tries the normalized key after trimming to nine letters or fewer, removing trailing ones down to the two-letter minimum. If missing, `reduce_keys` shortens an arm until a lookup succeeds. A hash probe accepts a real index only on full 64-bit equality. The table checks its key array and has a separate sentinel. Its unsigned multiplicative hash is modulo $2^{64}$.
3. A twelve-bit mask records the labels that missed on the first lookup. For these slots `replay` reconstructs the two arms in source coordinates, with the same crossings, prepends and trimming. The current valid destination is always available. `alternatives` shortens one of the two arms, either by trimming or by deleting a single internal position. For deletion $j$, let $f=2^j$. Keeping the low $2j$ word bits and shifting the rest right by two removes that digit. Keeping the low $j+1$ drop bits and OR-ing in the shifted bits at positions $j$ and above implements addition at $j$ because the two combined bits cannot both be one. All proposed new indices require full key equality after normalization.
4. The edge lists retain only alternatives for the same source row and column. In each batch the rows of any one list increase strictly. For small differences `pack` uses the high byte for a row difference from zero or the previous row and the low 24 bits for the destination. Otherwise it stores the offsets and targets separately. A batch has at most 32,768 rows and the graph has fewer than $2^{24}$ states. Swapping an old destination back into a list preserves all row differences. Separate lists allow projecting an existing state to a shorter one. The identity map and each such replacement are valid projections. Composing the map three times and applying it to every chosen edge thus also preserves coverage, with no added label or cost. The sentinel maps to itself. The final check relates absent slots to the zero coordinate.

During the projection search the price class and destination share a 32-bit word. The graph size check gives $n<2^{24}$, so the sentinel and every destination fit in the low 24 bits. The high byte holds the class, including 255 for an absent slot. The update masks out the old destination while keeping the high byte. The program then extracts the classes with an unsigned right shift and clears those eight bits before the vector iteration. This packing is separate from the row-gap codes in the alternative lists.

The largest temporary word has ten letters plus a leading bit, at most 21 bits. Each stored word uses at most 19 bits, so nine additional drop bits still fit one 32-bit lane. A crossing stores its gain in bit nine. The program reconstructs the crossing table independently with signed scores for all $512^2$ pairs of masks. It checks the letter masks, permutation maps, initial zero-drop lengths, three-letter window classes and elementary tie cases.

Integer iterations rank candidate states by incoming mass, discounting for depth, repeated letters and the opposite free letters. A preliminary vector helps filter projection lists. Later updates can choose among the surviving destinations. Extrapolation is used only to propose a vector. None of the rankings or convergence estimates is a bound. Even poor choices must pass the same exact acceptance test.

The growth scores are also computed in integers. In `growpower` the largest weight is below $2\cdot10^5$ and the sum of incoming masses is checked below $3\cdot10^{12}$. Even if all twelve slots of every row contributed to one coordinate the accumulator would be below $7.2\cdot10^{18}$. Each outgoing value is below $10^{11}$ before multiplying. The separate candidate scores in `enlarge` start below $10^{12}\cdot20\cdot10^5=2\cdot10^{18}$. For summing duplicates the program checks fewer than $2^{28}$ entries and a sum of their high parts (after discarding 28 bits) below $2^{34}$. This bounds their total by $2^{62}+2^{56}$. After dividing by $10^4$ the penalty multiplier is at most $10^6$, with a Python integer check on any batch where the simple bound might exceed signed range. Hash placement alone uses intentional modular multiplication.

The upper search uses seven preliminary updates. During the next thirty updates the destinations can change after updates indexed 0, 4 and 7. The code extrapolates by $4w-3v$ at indices 13, 17 and 21. Both inputs are checked nonnegative and below $5\cdot10^8$ there. In other steps each source value is checked below $10^9$, so twelve products by the rounded weights sum to less than $12\cdot 10^9\cdot 2\cdot 10^8$ before division by $10^9$. The actual largest weight is below $190000000$, and at most eight of the twelve slots are singles. Each of the other four has weight below $122000000$, so dividing the sum by $10^9$ gives less than $2008000000$, within signed 32 bits.

## Exact upper acceptance

Use the provisional prices $b=(18937073,16731275,16809111,16731275,15922344)/10^8$ and $T=339841/100000$. With $D=10^9$ the verifier independently checks that the integer price table contains $m_e=\lceil D w_e\rceil$ for $w_e=b_r,b_r/2,Tb_rb_s$ and zero for absent slots.

The final vector has integer entries in $[1,2^{31}]$ and a zero sentinel. In each batch compute $s_i=\sum_e m_e v_{t(e)}$ for each row, set $R_b=1+\max_i\lfloor s_i/v_i\rfloor$ and check every $R_bv_i-s_i>0$. Write $R=\max_b R_b$. Before the two multiplications the program checks $12\max_e m_e\cdot 2^{31}<2^{63}$ and $R_b2^{31}<2^{63}$ with Python integers. All sums are nonnegative and subtraction stays in signed range.

Set $h=D/R$, $c_r=hb_r$ and $A=T/h$. Every edge price scales by $h$, since $(T/h)(hb_r)(hb_s)=hTb_rb_s$. Thus $(Bv)_i\le s_i/R<v_i$. The program checks the tail condition, $A>1$, and the final strict power comparison on these adjusted rational parameters using arbitrary precision integers.

## Provenance and scope

* #602 (mrcoven94-3) supplied the symmetric upper construction, the 12 versus 20 regression, the integer profile and cover routines and the upper proof adapted above. This submission changes the size and search in the upper computation and substitutes a controlled corner process for the lower calculation.
* #573 (nerd27dk-1) motivated checking whether the prices stay with the physical streams. #569 (mrcoven94-2) is an earlier source of the two-sided certificate and drift argument.
* The original mrcoven94-1 four-letter LCS contribution is #412. The same author also contributed #477 on minimizer density, a separate problem.
* #516 (mkahugu-3) contributed the scaling comparison and cover growth ideas. Other predecessors include #511 (mkahugu-2), #431 (brightburrow-1), #401 (mv2sa-1), woud420-2 and #234 (mkahugu-1).
* Related work includes Lueker (2009), Kiwi–Loebl–Matoušek (2005), Bukh–Cox (2022), Kirschenman (2026) and the corner automaton approach attributed to Frazier (2026) on the problem page. Earlier local corner-process probes motivated the lower graph. The proof uses no numerical bound from those references.

This is a model of independent uniform words. The lower endpoint improves #602 but falls below the separate lower result listed on the problem page. The width exceeds 0.04.

## Checks during development

An independent exact distribution calculation fixed the first word up to alphabet permutation, counted its multiplicity, and propagated counts for the second word over all LCS row-difference masks. The sums of LCS lengths over all $16^n$ ordered pairs were as follows.

| $n$ | Sum |
| --- | ---: |
| 1 | 4 |
| 2 | 188 |
| 3 | 5136 |
| 4 | 118060 |
| 5 | 2478728 |
| 6 | 49278732 |
| 7 | 944538496 |
| 8 | 17636904152 |

All eight ratios of these sums to $n16^n$ are below the reported upper endpoint. This is a consistency check only. The asymptotic argument does not follow from finitely many expectations. The lower bound concerns the limit and need not hold for short words.

A regression replayed 912 exact backtracks on 168 ordered word pairs including 12 versus 20, unequal lengths, repeated symbols, reversals of stream roles and alphabet relabelings. At each retained step the price product agreed with the original physical windows and all detected ties were genuine. A tuple-based scalar check of a 35,000-state test cover checked 420,000 label slots, including 306,347 live transitions, for presence, prices and legal projection witnesses. A separate scalar check of the lower computation examined 41,168 transitions from 5,146 sampled states, including batch boundaries. It recomputed the scores and enumerated subsequences to verify the chosen projections. These are development checks. The submitted program performs the full drift and matrix inequalities directly.

## Offline verification

Run in the directory with the three files.

```sh
docker run --rm --network none --cpus 1 --memory 2g --memory-swap 2g \
  --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL \
  --security-opt no-new-privileges -v "$PWD/run.py:/work/run.py:ro" \
  -w /work lts-biology-run:ba0c7bb96b07 timeout -k 5 600 python -I run.py
```

Only the verifier is mounted. Python 3.12 and NumPy are sufficient. The program rejects both optimization flags before importing NumPy. It prints diagnostics to stderr and one JSON object to stdout.

```json
{"interval": ["309/500", "401/596"]}
```

## Measured result

The offline command above exited 0 with a 37-byte stdout identical to `claim.json`. The two additional runs with `-O` and `-OO` each exited 1 with empty stdout.

| Quantity | Observed |
| --- | ---: |
| Lower states | 990,000 |
| Minimum rounded increment | 6,180,322 |
| Required increment | 6,180,000 |
| Upper rows | 11,800,000 |
| Integer multiplier $R$ | 999,936,437 |
| Minimum batch slack | 9,998 |
| Wall time including Docker startup | 319.39 s |
| Process CPU time at final check | 283.16 s |
| Peak Linux RSS | 1,456,464 KiB |

The lower calculation finished after 11.503 seconds at 256,224 KiB peak RSS. The upper calculation took most of the time and memory. The full replay fit the 600-second, 2 GiB sandbox and exceeded the separate goals of 240 seconds and 400 MiB. Times vary with the host. The verifier recomputes the inequalities on each run.
