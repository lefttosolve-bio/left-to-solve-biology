# A larger controlled corner process for four-letter LCS

Let $X,Y$ be independent infinite streams of independent uniform symbols in $\{0,1,2,3\}$. Write $L_n$ for the LCS length of their first $n$ letters. Concatenation across deterministic block boundaries makes $\mathbb E L_n$ superadditive. It is bounded by $n$, so Fekete's lemma gives $\gamma_4=\lim_n \mathbb E L_n/n$.

The verifier proves

$$\frac{62301}{100000}\le\gamma_4<\frac{61}{90}.$$

The lower endpoint 0.62301 improves 0.6210265 in [#658 (mrcoven94-5)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/658) by 0.0019835. The main change is how to spend memory on choices. When the two arms have equal numbers of zero drops, keep both ways of reading. When they differ, store just one new action and reuse the choices at a shorter balanced state. The program can then evaluate 9,200,000 states, up from 3,900,000. It checks the strict upper comparison separately. The JSON interval is closed.

The [problem statement](https://lefttosolve.com/biology/p/chvatal-sankoff-dna-alphabet) reports a higher lower benchmark of 0.625620068. The upper endpoint here satisfies its strict upper threshold 0.678861544257. [#634 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/634) supplies the sharper upper bound 401/596 in a separate submission.

## Corner scores and the lower process

Read the two independent infinite streams adaptively. At each step choose a stream before seeing the next symbol and append its next symbol to its read prefix. That symbol is conditionally uniform even after all past choices and any relabeling of the alphabet based on the past. Write $F(i,j)$ for the true LCS of the two read prefixes. We track a guaranteed score $k$ at the corner $(i,j)$ of the rectangle of read prefixes. It can be less than the exact LCS score $F(i,j)$. Start at $(0,0)$ with score zero.

An arm for the first prefix stores symbols at positions $i\ge t_0>\cdots>t_{a-1}\ge1$ and bits $d_r$. Put $S_0=k$, $S_{r+1}=S_r-d_r$. The invariant is

$$S_0\le F(i,j),\qquad S_{r+1}\le F(t_r-1,j).$$

There is an analogous arm for the second prefix. An empty arm has no conditions beyond the corner bound. Only letters and drops are stored. The retained positions need not be consecutive or include the newest letter.

Suppose the next symbol $c$ comes from the first stream. Cross the second arm with it. With $x_r$ the stored letters of that arm, calculate $T_a=S_a$ and, from old to new,

$$T_r=\max\{S_r,T_{r+1},S_{r+1}+[c=x_r]\}.$$

For $r>0$ this bounds the new LCS at the prefix ending just before $t_{r-1}$ of the second stream. For $r=0$ it bounds the new corner. Indeed we may ignore the new symbol, use a shorter prefix, or append the match at $t_r$ to a subsequence ending before it. For $g=T_{r+1}-S_{r+1}$ put $z=\max(d_r,g,[c=x_r])$. Then $T_r-T_{r+1}=z-g$ and $T_r-S_r=z-d_r$ are bits by induction. Thus the new corner score is $k+r_*$, where $r_*=T_0-k$ is zero or one. On the second arm replace the drops by $T_r-T_{r+1}$. On the first arm prepend $c$ with drop $r_*$, which restores the old corner bound just before the new letter. The other action exchanges the two roles. Inductively each bound is witnessed by a genuine common subsequence of at least the claimed length. It may change from step to step. The policy commits only to the final witness of a block, obtainable by tracing the maximizing choices in the recurrence.

Either arm can be shortened at its older end. To remove an interior entry we can combine its drop with the next older drop when their sum is at most one. This preserves the cumulative drop through every surviving entry. These operations also allow removal of the newest entry. Renaming both arms together and exchanging the two arms preserve the invariant when we carry those coordinate changes forward to the physical streams.

### Encoding and legal projections

Each arm has at most $H=8$ entries. Its word code is $4^a+\sum_{r<a}x_r4^r$, with the newest stored symbol in the low digit. The drop mask is $\sum_{r<a}d_r2^r$. A lane consists of the word code shifted by eight bits, followed by the drop mask. Two lanes form an unsigned 64-bit key. The empty lane is 256. Temporary words after a prepend need at most 19 bits and drops need at most nine. Stored lanes need at most 25 bits.

For a given ordering, scan the first word newest to oldest and then the second. Assign distinct names 0 through 3 in order of first occurrence, completing unused names in increasing order of the old letters. The table `order` stores the distinct letters of one arm in encounter order. The table `fuse` combines the lists by keeping first occurrences, and `transform` applies the resulting inverse permutation to both words. The function `key` takes the smaller packed value for the two arm orders. Each normalization has a witness consisting of a single permutation and possibly a swap. Equal keys therefore permit an actual change of coordinates. Fix witnesses consistently even in a tie. The physical stream identities and alphabet map may be tracked in the proof by composing witnesses. They do not enter the score.

The table `pm` marks letters equal to the proposed symbol. For each drop mask and match mask, `cross` stores the crossed drops in its low eight bits and the gain in bit eight. Bitwise OR of bits realizes the maximum defining $z$. Positions above the actual length start with zero incoming gain, no drops and no matches. The verifier independently rebuilds all $256^2$ crossings from signed scores and checks the letter masks, permutations, presence masks, trimming lengths and initial zero-drop runs. The table `tail` caps an arm at eight and then strips older-end ones, possibly leaving it empty. The upper construction protects two positions with `upper_tail`.

To omit entry $j$ put $f=2^j$. Keep the low $2j$ word bits and take the remaining bits from the word shifted right by two, including the leading marker. Keep the low $j+1$ drop bits and OR them with the bits at positions $j$ and above from the mask shifted right by one. At the overlapping bit this adds the drops at $j$ and $j+1$ because the code excludes the pair $(1,1)$. Older cumulative sums are preserved. Removing the last entry simply truncates, with the outgoing bit discarded. Removing further entries after this operation remains legal.

### Building a dictionary

Call a row balanced when its arms have the same number of zeros. Beginning at the empty pair, generate candidates by reading into the arm with fewer zeros. At a tie use both orders for rounds 1 through 17 and the first order in round 18. Take all four outcomes, cap and strip as above, and include the old row itself. This is a search procedure. The final certificate checks every row even when the policy would never reach it.

A crossing increases the total of the crossed drops by exactly the gain $r_*$ by telescoping, so the crossed arm loses $r_*$ zeros. The growing arm gains $1-r_*$ zeros before truncation. Capping can remove at most one zero, and stripping ones removes none. Thus the difference, growing minus crossed, changes by zero or one before reordering. Induction gives an absolute difference at most one. The program also checks this on the final dictionary.

The following details specify the search for reproducibility. Give the root mass $2^{27}$. Each parent contributes half its mass rounded down to itself and its full mass to each letter outcome, splitting the latter between the two orders when both are used. The second order gets the floor of half. For sorting, concatenate two 25-bit lanes and a 14-bit mass index. Index $i$ represents $i$ below 2048 and $(1024+(i\bmod1024))2^{\lfloor i/1024\rfloor-1}$ thereafter. The encoding and decoding are entirely integer operations. Use the greatest represented value no larger than the contribution. Sum like keys, shift right two bits through round 10 and one bit afterwards, and cap at the largest table entry. The low 14 bits of each packed sort key are removed before grouping. Even the sum of all decoded contributions fits in 64 bits since each is below $2^{25}$ and there are fewer than $2^{26}$ per round.

Retain at most 2,150,000 rows through round 16, 3,250,000 at round 17, and 9,200,000 at round 18. For arm drop totals $a,b$, total repeated letters within arms $r$ (length minus number of distinct letters, summed), and total distinct letters in the two initial runs of zeros $u$ (counts summed), use penalty $p=5(a+b)+4|a-b|+2r+2u$. Rank by the mass capped at 500,000, multiplied by entry $p\bmod4$ of $(8192,6889,5793,4871)$, then shifted right $\lfloor p/4\rfloor$ bits. The product fits in unsigned 32 bits. Break cutoff ties by increasing key. Masses only select states, so no distributional approximation enters the proof.

### Choosing a legal transition

Rows start with the empty pair. The first 3,997,445 are balanced. For them construct both orders, storing the first action at row $i$ and the second at $n+i$ for dictionary size $n$. For each remaining row construct only the action reading the arm with fewer zeros. As a second option, before seeing the next letter, truncate the arm with more zeros by one oldest entry and strip trailing ones. A nonempty stripped arm always ends in a zero. This gives a balanced pair. If absent, discard both arms instead. The array `proj` points into the balanced rows, and using either action there consumes exactly one letter. The score at the corner is unchanged by these preliminary deletions.

For each stored action and each possible symbol, record the gain before truncating. Look up the resulting capped, stripped pair. The hash product wraps modulo $2^{64}$ only for placement. Probe the hash table of size $M$ (a power of two) at triangular offsets $j(j+1)/2$ modulo $M$ and compare both complete lanes. These offsets for $0\le j<M$ are distinct. Otherwise for $0\le i<j<M$, the product $(j-i)(j+i+1)$ would be divisible by $2M$, yet its factors have opposite parity and the even factor is less than $2M$. A collision at insertion keeps one winner and requeues every loser. Lookup follows the same sequence until a match or an empty slot. Missing keys return the sentinel $n$. For misses, `options` tries deleting the oldest entry and selected omissions among the preceding two entries, on each eligible arm. It uses the bit operation above only if the two drops have sum at most one. Additional filters just limit the search. If none hits, shorten one nonempty arm at a time, stripping trailing ones after each step. This terminates because total length strictly decreases and the empty pair is present.

The verifier records 13,197,445 actions with 52,789,780 symbol outcomes. During construction each destination uses the low three little-endian bytes of its checked index below $2^{24}$. Unpack batches from the end backwards, copying the current batch before writing any of its expanded four-byte entries. A write starting at byte $4i$ cannot touch any unread bytes below $3i$. A separate byte per action holds the sum of its four gains.

Each list of alternative targets belongs to one action batch. The positions $4i+c$ within it are checked strictly increasing. Store each target in 24 low bits, and the gap from the previous position (initially zero) in eight high bits with a side array for gaps of at least 256. The low 24 bits suffice because all targets are checked dictionary indices below $2^{24}$. Restoring these gaps and summing them recovers exactly the same slots. A swap leaves the high bits intact. No list can move a candidate between symbols or actions. The slot indices, including batch offsets, are below $2^{28}$.

The function `check_sample` also decodes the first and last source of each batch, computes the four gains by signed score recurrence, and tests all necessary subsequence choices against the initial destinations up to permutation and swap. The proof of legality for all slots, including later alternatives, follows from construction.

### Exact drift and equal lengths

Let $U=10^7$. For an action, including any preliminary projection, let $t_c$ be its selected successor and $r_c$ its gain for symbol $c$. Define

$$Q(s,a)=2U\sum_c r_c+\sum_c V(t_c).$$

Starting at zero, use 40 updates $W(s)=\lfloor\max_a Q(s,a)/4\rfloor$ and $V_{\rm next}(s)=W(s)-W(\varnothing)$. Balanced rows are evaluated first, so a projected action uses the same input potential as any other action. At updates 7 and 17 (zero based) exchange a destination with a legal alternative for its own slot when the latter has higher potential. Freeze the result after the second pass. Updates only propose a potential. No linear solve, stationarity or convergence estimate is required.

The program checks $|V|\le300000000$ at entry to each pass. Each four-term sum including its gain term has magnitude at most $4\cdot300000000+8U<2^{31}$. Signed right shift by two rounds down. Both the result and its centered version fit signed 32 bits. The final pass computes each sum in signed 64 bits, stores it exactly in signed 32 bits by the same bound, then widens again before subtracting $4V(s)$ in signed 64 bits. No rounding is used on this pass. Its exact minimum is 24,921,068, and it checks by integer cross multiplication that

$$\min_s\left(\max_a Q(s,a)-4V(s)\right)\ge4U\ell,\qquad \ell=62301/100000.$$

Here the action maximum is outside the sum over the unseen letter. The maximizing choice, including the option to shorten first and the choice of order after shortening, is made using the present state alone. The policy can then select the corresponding projection for the observed letter. Conditional on the past the next symbol in these coordinates is uniform, so $\mathbb E[2U r_*+V(s')-V(s)\mid\text{past}]\ge U\ell$.

Run exactly $t$ steps from scratch. Let $A,B$ be the read lengths and $M$ the final guaranteed score. Then $A+B=t$, $M\le F(A,B)$ and telescoping yields

$$2\mathbb E M\ge t\cdot\ell-(\max V-\min V)/U.$$

Conditional on any transcript, the unread tails remain independent uniform streams because all reveals were of successive prefix letters. Start a second independent block with initial physical roles reversed. A pair of blocks has mean read length $t$ on each side and mean guaranteed score $2\mathbb E M$. Repeat such pairs independently. For $b$ pairs take $n=\lceil b(t+\epsilon)\rceil$ with $\epsilon>0$. By the law of large numbers the probability of exceeding $n$ on either side vanishes as $b$ grows. If neither side overruns, concatenate the witnessing subsequences. On an overrun the discarded score is at most $2bt$. Dividing expected scores by $n$ and taking $b\to\infty$ gives $\gamma_4\ge 2\mathbb E M/(t+\epsilon)$. Let $\epsilon$ decrease to zero and then let $t$ increase without bound. This proves the lower endpoint without a stationary-distribution hypothesis.

## Upper certificate by weighted backtracking

The upper proof adapts the symmetric profile cover of #634. A single triple price table is shared by both physical streams. A swap can change which slot a stream occupies, so assigning different prices to slots could lose the fixed product for an input.

### Counting one unit of mass per input

Prepend two copies of the letter 0 to each word. Let $F(i,j)$ be the exact LCS score of the padded prefixes. A common first letter can be used in an optimum. If the first match uses that symbol we can move it to the two first positions. Otherwise both positions are unused and we can prepend another match. This proves $F(n+2,n+2)=L_n+2$. Similarly equal last letters permit a final match. Removing a last letter loses at most one match. Thus the coordinate increments are bits, scores on either axis vanish, and

$$F(i,j)=\max(F(i-1,j),F(i,j-1),F(i-1,j-1)+[X_i=Y_j]).$$

Go backwards to $(2,2)$. Whenever a single deletion preserves the score, use one, splitting the mass equally if both do. Otherwise both letters agree and the diagonal loses exactly one point, as do both singles. At a coordinate 2 the score is 2, so only the longer side can be shortened until the anchor. In forward order the path has exactly $L_n$ matches. Retain it through its last match, or take the empty path if there is none. Every retained single step therefore has a later match.

### Lower bounds at retained letters

At a true path cell of score $k$, store in each arm letters $x_r$ at decreasing positions $t_0>\dots>t_{a-1}$. For the first arm $t_0=i,t_1=i-1$, and for the second use $j,j-1$. The bits $d_r$ give $S_0=k$ and $S_{r+1}=S_r-d_r$. The invariant is $S_{r+1}\le F(t_r-1,j)$ on the first arm, with the transposed condition on the second. It holds with equality at the anchor with words 00 and drops 11.

Appending $c$ to the opposite word crosses an arm. Set $T_a=S_a$ and in decreasing order of $r$ compute

$$T_r=\max(S_r,T_{r+1},S_{r+1}+[x_r=c]).$$

The old bound remains available, the older crossed bound extends by ignoring letters, and a match at $t_r$ can follow the bound for its preceding prefix. Thus $T_0$ bounds the new cell from below and $T_r$ for $r>0$ bounds the score just before $t_{r-1}$. Gaps do not affect these arguments. For incoming gain $g=T_{r+1}-S_{r+1}$ put $z=\max(d_r,g,[x_r=c])$. The crossed drop is $z-g$ and the outgoing gain is $z-d_r$. Both are bits by induction. Unused high bits carry neither matches nor gains.

For a single step reject positive gain on the crossed arm. Otherwise its crossed top is $k$. Prepend the new letter with drop zero to the growing arm. If the first crossed drop is zero, the score just before the opposite newest letter is at least $k$, forcing a tie by monotonicity. At the padding boundary deleting into the padding cannot reach the current score, so this test cannot force an inadmissible tie. Charge half for a detected tie and full price otherwise. This upper bounds the true choice probability, including when the lower bounds fail to detect a tie.

After a single step take the union of letters in the two initial runs of zero drops. A prefix before any such letter already achieves $k$ against the current opposite prefix. Until the next match the true score stays $k$. Using that letter with the new opposite symbol at the next match would give score $k+1$ without the new same-side symbol. A forced match cannot have that property. If the union covers all four symbols, discard the step.

For a match of letter $c$, cross both arms with $c$. Reject either positive gain since each of the two off-diagonal cells must still have score $k$. Prepend $c$ on both arms with drop one. Their new top score is $k+1$. For each older position in the first arm the new bound uses the opposite extension and ignores the new same-side letter. The same holds with the arms exchanged. These constructions preserve the invariant before every retained letter.

### Witnesses and quotient

Truncating the older end preserves the inequalities. To omit an internal letter at index $j\ge2$, assign its drop plus the next older drop to the next older letter, requiring the sum to be at most one. Every cumulative drop at a surviving position is unchanged. Each internal omission keeps the next older letter in that operation. The proof permits any composition of these operations, including further truncations. The two exact newest physical positions stay available. Arm lengths after projection are between two and eight.

The normalized pair takes the lesser of the two encodings obtained by ordering the arms either way and renaming the shared alphabet in order of first occurrence. Each word is stored as a base-four integer with leading 1 and newest digit last. Append eight drop bits and pack two 32-bit lanes. Equality of normalized encodings witnesses a common permutation and a possible exchange. Both preserve costs and the splitting rule. Each row has twelve distinct label slots, four letters for each of three operations. Even coincident destinations keep their separate charges.

Fix witnesses for each edge. A true retained history follows these labels in the current coordinates by the invariant. Conversely, undoing the accumulated coordinate changes recovers both consumed prefixes and their history from the labeled path. No orbit multiplicity is needed. A normalization uses the same renaming on both arms, even when only one of them determines the permutation. Arbitrary choices of witnesses may be fixed once and for all. In particular, the verifier need not store cumulative permutations along unbounded paths.

### From the matrix to the limit

Write $c_r$ for the letter prices, indexed by the equality pattern of the new letter and the previous two, newest first. The pattern order is 000, 001, 010, 011, 012. Singles pay their price times the charge above. A match pays $A$ times both letter prices. Let $B$ sum prices over the labeled edges between each pair of states. The verified positive integer vector satisfies $Bv<v$. Nonnegativity gives $B^t v\le v$, so at any fixed step count the total path weight from the anchor is at most $C=v_{\rm anchor}/\min v$.

For fixed input words the backwards path probabilities sum to one. Group the paths by their retained labeled history. For a fixed history and completion, discarded singles are initial backwards histories stopping at the first forced match or the anchor. Their probabilities sum to at most one, since the stopping histories are disjoint. The retained choice probabilities are bounded by the charged factors. For a fixed labeled path, the input prefixes are determined, the number of retained matches equals $L_n$ for each compatible completion, and every retained backtracking factor is bounded by its edge charge. Hence the contribution from that group is bounded by the path weight times the missing letter prices. Each missing suffix of length $b$ has total letter price at most $(4\max c_r)^b\le1$ summed over all completions. This also covers the empty retained path. Summing over at most $2n+1$ step counts and cancelling the uniform input probabilities gives

$$E\left[A^{L_n}\prod_{W=X,Y}\prod_{i=3}^{n+2} (4c_{r(W,i)})\right]\le (2n+1)C.$$

The two products are separate even for identical words. The factors of four cancel the input probability $4^{-2n}$. Take expected logarithms using concavity. Only two windows per arm involve the padding. Every other triple has frequencies $(4,12,12,12,24)/64$. Linearity of expectation suffices for overlapping triples. Divide by $n$ and let $n$ tend to infinity. With $P=\prod_r (4c_r)^{f_r}$ and $f=(1,3,3,3,6)$ we obtain

$$8\gamma_4\log A+\log P\le0.$$

For a proposed endpoint $p/q$, the program checks $A>1$ and $A^{8p}P^q>1$ by cross multiplication of unbounded integers. These imply $\gamma_4<p/q$.

### Verifying the upper cover

The upper graph was prepared from the 100,000-row search of #658 by retaining the part reachable from the anchor under the chosen transitions. This preparation is dispensable to the proof. The verifier reconstructs the entire cover from candidate states and deletion masks and checks it independently.

The base64 string `COVER` decodes to an XZ stream. The first 90,061 little-endian unsigned 64-bit entries after decompression are differences of increasing keys, starting at zero. The verifier checks their cumulative sums for strict increase, valid word and drop lengths and presence of the anchor $(4099,4099)$, whose lanes both encode word 00 with drops 11. The remaining 807,406 little-endian unsigned 16-bit entries are one per live slot, ordered by column $3c+\mathrm{op}$ and then increasing row. There are 12 possible labels per row. The verifier computes liveness and price classes before consulting a mask.

After each live step, cap the two arms at eight, strip trailing ones while preserving the first two positions, and normalize. A zero mask retains this pair. Otherwise the low and high bytes specify retained positions of its first and second arms. The verifier checks that each byte selects only existing positions and keeps both newest entries. It sums drops from the previous retained position (exclusive) through the next one (inclusive), checking each new drop is at most one. This preserves every retained cumulative sum. Renormalize and require an exact dictionary hit. Thus no data entry can suppress a live label. The verifier checks the number of masks consumed and both directions of the correspondence between missing labels, zero weight and sentinel destination.

To propose a vector, use 39 integer power steps from $10^8$ with a zero sentinel. Each step takes the weighted sum with provisional integer prices, divides by $10^9$ rounding down, and at indices 20, 24 and 28 replaces this update $w$ by $4w-3v$. At entry, all values are checked to be in $[0,10^9)$. The bound $12\max m_e\cdot10^9<2^{63}$ is checked and $\max m_e<2\cdot10^8$ also bounds the extrapolations well within signed range.

### Exact upper acceptance

Use the provisional prices $b=(18937073,16731275,16809111,16731275,15922344)/10^8$ and $T=339841/100000$. With $D=10^9$ the verifier independently checks that the integer price table contains $m_e=\lceil D w_e\rceil$ for $w_e=b_r,b_r/2,Tb_rb_s$ and zero for absent slots.

The final vector has integer entries in $[1,2^{31}]$ and the index of a zero sentinel. In each batch compute $s_i=\sum_e m_e v_{t(e)}$ for each row, set $R_b=1+\max_i\lfloor s_i/v_i\rfloor$ and check every $R_bv_i-s_i>0$. Write $R=\max_b R_b$. Before the two multiplications the program checks $12\max_e m_e\cdot 2^{31}<2^{63}$ and $R_b2^{31}<2^{63}$ with Python integers. All sums are nonnegative and subtraction stays in signed range.

Set $h=D/R$, $c_r=hb_r$ and $A=T/h$. Every edge price scales by $h$, since $(T/h)(hb_r)(hb_s)=hTb_rb_s$. Thus $(Bv)_i\le s_i/R<v_i$. The program checks the tail condition, $A>1$, and the final strict power comparison on these adjusted rational parameters using arbitrary precision integers.

## Sources and credit

The lower invariant, paired-block argument, upper path proof, price table, and parts of the verifier and exposition come from [#658 (mrcoven94-5)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/658) and [#634 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/634). Earlier versions of the corner and pricing arguments are [#602 (mrcoven94-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/602), [#569 (mrcoven94-2)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/569), and [#412 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/412). The alternate labels #556 (mrcoven94-3), #514 (mrcoven94-2), and #424 (mrcoven94-1) refer to unrelated problems under those PR numbers in this repository.

Background includes Chvátal–Sankoff (1975), Dancík–Paterson (1995), Kiwi–Loebl–Matoušek (2005), and Lueker (2009). For clarity about the date, the reference supplied as Frazier (2024) corresponds to the corner automaton benchmark attributed to Frazier in 2026 by the [problem statement](https://lefttosolve.com/biology/p/chvatal-sankoff-dna-alphabet). The 2024 paper it lists is by [Heineman et al.](https://arxiv.org/abs/2407.10925). Neither comparison is needed for the certificate.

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
{"interval": ["62301/100000", "61/90"]}
```
## Offline replay measurements

The Docker command above, mounting only `run.py`, exited 0 in 123.10 seconds including startup. Linux reported peak RSS of 460,328 KiB. The upper graph passed with row multiplier 1,004,540,208 and minimum batch slack 156,995. Its check took 975 milliseconds of CPU time after the shared tables and local checks. The lower minimum of 24,921,068 exceeds the required 24,920,400. The verifier wrote 40 bytes to stdout, identical to `claim.json`. Both `python -I -O run.py` and `python -I -OO run.py` exited 1 with empty stdout. Wall time varies with host load.
