# A 26-bit state index and two-stage omission search for four-letter LCS

Let $X,Y$ be independent infinite streams of independent uniform symbols in $\{0,1,2,3\}$. Write $L_n$ for the LCS length of their first $n$ letters. Concatenation across deterministic block boundaries makes $\mathbb E L_n$ superadditive. It is bounded by $n$, so Fekete's lemma gives $\gamma_4=\lim_n \mathbb E L_n/n$.

The verifier proves

$$\frac{6256371}{10000000}\le\gamma_4<\frac{61}{90}.$$

The lower endpoint $0.6256371$ improves [#857 (mrcoven94-10)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/857) by $0.0002831$. It exceeds the [problem threshold](https://lefttosolve.com/biology/p/chvatal-sankoff-dna-alphabet) $0.625620068$ by $0.000017032$. The upper endpoint is unchanged. The JSON interval encloses the strict upper bound.

The improvement also holds against the full rational in [Frazier, Theorem 8.2](https://hexagonmath.org/pdf/2612.00653v1#page=21), which uses a balanced corner automaton. In exact arithmetic,

$$\frac{6256371}{10000000}-\frac{671754434}{2^{30}}=\frac{714332659}{41943040000000}>0.$$

These comparisons supply context. The verifier proves both bounds independently.

We store four 26-bit destinations in 13 bytes per action during the search. Compared with #857, we expand the state set from 32,944,760 to 41,426,310, and choose projections for both read orders. At a state with equally many zeros on the two arms, there are eight outcomes, four for each choice of stream. If a successor falls outside the dictionary, we keep several valid projections separately for that outcome. We compare them twice using updated potentials before choosing between the two complete read orders. This keeps the information in the observed letter available for projection, while the choice of stream always precedes observation. The frozen final pass checks the resulting policy on every state.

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

For a given ordering, scan the first word newest to oldest and then the second. Assign distinct names 0 through 3 in order of first occurrence, completing unused names in increasing order of the old letters. The table `order` stores the distinct letters of one arm in encounter order. The table `fuse` combines the lists by keeping first occurrences, and `transform` applies the resulting inverse permutation to both words. For the first word of either ordering, the names of its letters are already fixed by that word alone. The verifier checks the cached first lane against every possible second encounter list. The function `key` takes the smaller packed value for the two arm orders. Each normalization has a witness consisting of a single permutation and possibly a swap. Equal keys therefore permit an actual change of coordinates. Fix witnesses consistently even in a tie. The physical stream identities and alphabet map may be tracked in the proof by composing witnesses. They do not enter the score.

The word transformation keeps its low 16 bits and restores bit 16 from the input word, since a permutation preserves word length. The table `pm` marks letters equal to the proposed symbol. For each drop mask and match mask, `cross` stores the crossed drops in its low eight bits and the gain in bit eight. Bitwise OR of bits realizes the maximum defining $z$. Positions above the actual length start with zero incoming gain, no drops and no matches. The verifier independently rebuilds all $256^2$ crossings from signed scores and checks the letter masks, permutations, presence masks, trimming lengths and initial zero-drop runs. The table `tail` caps an arm at eight and then strips older-end ones, possibly leaving it empty. The upper construction protects two positions with `upper_tail`.

To omit entry $j$ put $f=2^j$. Keep the low $2j$ word bits and take the remaining bits from the word shifted right by two, including the leading marker. Keep the low $j+1$ drop bits and OR them with the bits at positions $j$ and above from the mask shifted right by one. At the overlapping bit this adds the drops at $j$ and $j+1$ because the code excludes the pair $(1,1)$. Older cumulative sums are preserved. Removing the last entry simply truncates, with the outgoing bit discarded. Removing further entries after this operation remains legal.

### Dictionary and read choices

Call a state balanced if both arms have the same number of zeros. From the empty pair, generate successors by growing the arm with fewer zeros. At equality use both orders through round 18. In round 19 retain every parent, expand only balanced parents, and grow the arm with the smaller length plus number of repeated entries (length minus distinct letters), preferring the first in a tie. Each crossing increases the sum of the crossed drops by the gain by telescoping, so the crossed arm loses exactly that many zeros. Before trimming, the growing arm gains one minus that gain in zeros. Trimming costs it at most one zero. Thus the difference in counts, growing minus crossed, increases by zero or one before reordering. Induction bounds the absolute difference by one. The program checks this and the presence of the empty pair.

Rounds 1 to 18 use integer weights to prune the dictionary. Start with $2^{27}$. A parent contributes a quarter of its weight rounded down to itself and its weight to each letter, splitting the latter between the orders when tied. The second gets the floor of half. Entries are sorted by the two 25-bit lanes with a 14-bit weight index appended. Index $i$ represents $i$ below 2048 and $(1024+(i\bmod1024))2^{\lfloor i/1024\rfloor-1}$ thereafter. Take the greatest represented weight no larger than the contribution. Group by the lanes, sum decoded weights, divide by four through round 8 and by two later, round down and cap at the largest representable value. Fewer than $2^{27}$ contributions per round, each below $2^{25}$, fit even if all are summed in one unsigned 64-bit integer.

Retain up to 5,200,000 rows through round 16, 8,100,000 in round 17 and 16,650,000 in round 18. For each arm write $l$ for its length, $d$ for its number of drops equal to one, $r$ for length minus distinct letters and $f$ for distinct letters in the initial run of zeros. Write $B$ for the indicator of balance. Put $h=3$ through round 17 and $h=7$ in round 18. The penalty is

$$p=\max(0,5(d_1+d_2)+5|d_1-d_2|+2(r_1+r_2)+2(f_1+f_2)+3(l_1+l_2)-hB+|r_1-r_2|-28).$$

Rank by weight capped at 500,000 times entry $p\bmod4$ of $(8192,6889,5793,4871)$, shifted right $\lfloor p/4\rfloor$. The product fits unsigned 32 bits. Favor higher ranks and break cutoff ties by increasing key. The final round keeps all distinct candidates. The weights and ranks have no role in acceptance.

Of 41,426,310 states, the first 8,371,116 are balanced, including the empty pair. Store both action orders for those rows. Store only the action growing the arm with fewer zeros for the remaining rows. Each such row may also truncate the other arm by one oldest entry and strip trailing ones before reading. That entry is a zero, so the result is balanced. Use the empty pair if this shortened pair is absent. The array `proj` indexes this choice. All preliminary deletions preserve the corner score.

### Exact dictionary lookup

Sort the dictionary by the first word and a tag, with balanced rows first. The group is the 17-bit first word with the parity of the difference in zero counts above it. Because the absolute difference is at most one, this groups all balanced states before all unbalanced ones. The first drop mask needs only seven bits because all trailing ones have been removed. This also holds for every lookup after an omission or truncation. Concatenate it above the 25-bit second lane and multiply by the odd constant 2654435761 modulo $2^{32}$ to get the tag. This is invertible. Group and tag identify the entire key. Inverting the multiplication restores both lanes after sorting.

For a group of size $s$ use $w=1+\lfloor s/4\rfloor$ consecutive buckets, assigned by cumulative counts. Pack the group start in the low 32 bits and its width in the high 32 bits of a 64-bit word. Within the group the bucket number is $\lfloor tw/2^{32}\rfloor$ for tag $t$, evaluated with unsigned 64-bit multiplication. The bucket indices are nondecreasing in sorted order. For each bucket write its exclusive end at the next pointer, overwriting the partial end when a batch boundary splits a bucket. Prefix maxima fill empty buckets with the preceding end. Thus two consecutive pointers delimit exactly one bucket.

Replace each start by a packed word with the same start in the low 26 bits and the difference to the next pointer in bits 26 through 31. Each difference is checked to lie in $[0,64)$. The next pointer is still unpacked when used. The verifier checks the boundary between the two parity classes.

For the search, skip a block of eight if it lies in the bucket and its last tag is strictly less than the target. Repeat while possible. At most seven more tags can be strictly less than the target. Test and skip blocks of four, two, then one by the same rule. These steps recover the number of smaller tags by its binary digits. Each test has a range check, and eight extra entries make the vector reads safe even for empty buckets. Require the result to lie within the bucket and match the tag. Since the bucket fixes the group, every hit tests the entire key.

The parity of the difference in zero counts equals the exclusive OR of the length and drop count parities of both words. A read toggles this parity unless the growing arm already has length eight. At length eight the cap necessarily removes its oldest zero, cancelling the toggle. Stripping ones has no effect on zero counts. In a one-entry omission, one arm loses exactly one zero, since the merged drop preserves the sum of drops and stripping older ones removes no zeros. This is also true for deletion of the oldest entry, which has drop zero. Thus the verifier can supply the toggled parity directly on these lookups, including parity zero for the preliminary truncation of an unbalanced row.

### Choosing projections

On a direct hit the read retains the normalized state. Otherwise try deleting from either arm with at least as many zeros as the other and at least one zero. Try the oldest letter and eligible interior positions counted from the old end. The second-oldest position is considered when its drop is zero. Interior trials skip pairs with identical letters. Omitting a possible action affects only the search. If no single deletion reaches the dictionary, delete the oldest letter on the arm with more zeros, breaking ties by length then first arm. Strip trailing ones and repeat the search on this shorter pair. The intermediate state is itself a miss because the first search tried that truncation. If this second search also fails, the program repeatedly truncates a nonempty arm and strips trailing ones until reaching the dictionary. Each truncation decreases total length, and the dictionary contains the empty pair. All these choices keep the gain from the same crossing.

The first successful destination fills a slot of the transition array. If there is another successful choice, its 26-bit destination is stored together with a gap to its slot. Unbalanced actions come first. Their local slots are $4i+c$. For the interleaved balanced actions $a=0,1$ the local slots are $8i+4a+c$. Equivalently, double the original slot and subtract its two low bits, then add $4a$. The batch offset is in units of slots. Each list has strictly increasing indices. The upper six bits store gaps below 64, with larger gaps explicitly restored before taking cumulative sums. All offsets and cumulative slot indices fit in signed 32 bits. Comparing two destinations and exchanging them retains both as legal choices for that specific slot.

### Storage during the search

All state indices are below $2^{26}$. Write $t_0,t_1,t_2,t_3$ for the destinations in one row. For $i=0,1,2$ the packed word is

$$u_i=t_i+2^{26}(\lfloor t_3/2^{6i}\rfloor\bmod64).$$

Unsigned 32-bit shifts discard the excess high bits. A final byte holds $\lfloor t_3/2^{18}\rfloor$. Recover each of the first three indices by masking, and concatenate the three upper fields and the last byte, low to high, to recover the fourth. No two retained bits share a position. The word triples occupy the first three quarters of the buffer reserved for four-word rows. We unpack a batch to compare projections, change only legal destinations, and repack. Before the high precision sweeps, release the alternatives and expand all triples to four words, working backwards. The output for rows starting at $i$ begins at word $4i$, beyond the unread words below $3i$. Each batch is decoded before the write and the expanded indices are checked.

To build the preliminary projection at an unbalanced row, first decode its arms from the sorted tags. All such queries seek only balanced rows. Consequently the program can overwrite each decoded batch of unbalanced tags with the resulting indices. The bucket bounds prevent any probe outside the balanced group from contributing to a hit. Shift this result to the front of the tag array in nonoverlapping chunks of size at most the balanced count, and shrink it to obtain the projection array.

### Exact drift and equal lengths

Put $U=10^7$. For a legal action with successor $t_c$ and gain $r_c$ for each possible symbol, define

$$Q(s,a)=2U\sum_c r_c+\sum_c V(t_c).$$

NumPy's `take` uses the fast clip mode on arrays with in-range indices. In particular the crossing table has $256^2$ entries, the order table has 65 possible lists, and a permutation index below 24 and a word below $2^{17}$ index the flattened transform table. The bucket and tag searches use the extra end entries described above. Destinations and projection indices are checked against the corresponding state counts. No boundary clipping is needed for any proof step. There are at most $2^{18}+\lfloor n/4\rfloor$ buckets for $n<2^{26}$ states, so bucket offsets fit in 32 bits and the tag times the bucket count fits in 64 bits.

The function `estimate` uses lengths, drop counts, old drop bits and initial zero runs to propose a five-bit potential. It shares one byte with the three-bit sum of gains. Extract the fields and check that all gain sums are at most four. Use 31 in-place sweeps numbered from zero, updating balanced batches first. The first 9 sweeps use signed 16-bit storage with unit 5,000. Multiply the initial estimate by 800, giving at most 24,800. Accumulate each four-symbol sum with reward in signed 32 bits, divide by four rounding down and subtract 3,125. The absolute numerator is at most $4\cdot32768+8\cdot5000$. Check every update before storing it in 16 bits. After the second comparison of alternative destinations, discard the alternatives and widen the potential to signed 32 bits. The warm vector occupies the first half of a buffer reserved for the final vector. The conversion takes batches in decreasing index order. It reads each whole batch into a separate 32-bit temporary before writing back, so writing from byte $4i$ onward cannot damage unread entries below byte $2i$. Multiplying by 2,000 has absolute result at most 65,536,000. The new unit is $10^7$ and the subtracted charge is 6,256,400 initially. Before sweep 26, add half the last change at the empty state, rounded down, giving 6,256,371. These two stages propose the actions and potential for the same final check.

Unbalanced rows also take the maximum with the updated potential at their projection. Before sweeps 4 and 9, numbered from zero, replace a destination by a legal alternative if the current potential is higher there. There are 66,558,246 saved alternatives. During sweep 13 keep the better read order for each balanced row, breaking ties in favor of the first. Copy both its four destinations and its gain sum into a single row. The output for balanced rows up to index $j$ exclusive occupies $j$ rows, so it cannot overwrite unread input starting at $2j$. The program shrinks the row and gain arrays after this sweep. Subsequent sweeps use the retained actions. These operations only propose the potential and actions.

At the start of each sweep and after each batch update the potential is bounded in magnitude by 300,000,000. Thus even with mixed old and new values the four-term sum with reward has magnitude at most $4\cdot300000000+8U<2^{31}$. Right shift by two and subtraction of the charge also fit signed 32 bits. On the separate acceptance pass freeze the whole potential. Compute sums in signed 64 bits. Store balanced action sums exactly in signed 32 bits by the same bound, and reuse them as additional choices on unbalanced rows. Widen before subtraction. The minimum divided by $4U$ is reduced with Fraction and compared exactly with the claimed lower endpoint. The test is

$$\min_s(\max_a Q(s,a)-4V(s))\ge 4U\ell,\qquad \ell=6256371/10000000.$$

Here the action maximum is outside the sum over the unseen letter. The maximizing choice, including the option to shorten first and the choice of order after shortening, is made using the present state alone. The policy can then select the corresponding projection for the observed letter. Conditional on the past the next symbol in these coordinates is uniform, so $\mathbb E[2U r_*+V(s')-V(s)\mid\text{past}]\ge U\ell$.

Run exactly $t$ steps from scratch. Let $A,B$ be the read lengths and $M$ the final guaranteed score. Then $A+B=t$, $M\le F(A,B)$ and telescoping yields

$$2\mathbb E M\ge t\cdot\ell-(\max V-\min V)/U.$$

Conditional on any transcript, the unread tails remain independent uniform streams because all reveals were of successive prefix letters. Start a second independent block with initial physical roles reversed. A pair of blocks has mean read length $t$ on each side and mean guaranteed score $2\mathbb E M$. Repeat such pairs independently. For $b$ pairs take $n=\lceil b(t+\epsilon)\rceil$ with $\epsilon>0$. By the law of large numbers the probability of exceeding $n$ on either side vanishes as $b$ grows. If neither side overruns, concatenate the witnessing subsequences. On an overrun the discarded score is at most $2bt$. Dividing expected scores by $n$ and taking $b\to\infty$ gives $\gamma_4\ge 2\mathbb E M/(t+\epsilon)$. Let $\epsilon$ decrease to zero and then let $t$ increase without bound. This proves the lower endpoint without a stationary-distribution hypothesis.

### Frozen check

The graph has 49,797,426 actions before the balanced choice is fixed. The final numerator ranges from 25,025,484 to 25,026,089 over 40,000,000. The reported fraction is exactly the minimum reduced to lowest terms. The endpoint from #857 would require 25,014,160 at this scale. The code requires a strict improvement before proceeding to the independent upper certificate.

For this final set of actions even a different potential cannot reach $0.62570$. In fact, for any replacement $W$ choose a row $s$ maximizing $W(s)-V(s)$. The four successor increments sum to at most $4(W(s)-V(s))$ for every available action there. Thus the minimum drift for $W$ is bounded by the observed maximum drift for $V$, namely $25026089/40000000=0.625652225$. This argument is specific to the retained actions and destinations.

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

The Base85 string `COVER` decodes to an XZ stream. The first 90,061 little-endian unsigned 64-bit entries after decompression are differences of increasing keys, starting at zero. The verifier checks their cumulative sums for strict increase, valid word and drop lengths and presence of the anchor $(4099,4099)$, whose lanes both encode word 00 with drops 11. The remaining 807,406 little-endian unsigned 16-bit entries are one per live slot, ordered by column $3c+\mathrm{op}$ and then increasing row. There are 12 possible labels per row. The verifier computes liveness and price classes before consulting a mask.

After each live step, cap the two arms at eight, strip trailing ones while preserving the first two positions, and normalize. A zero mask retains this pair. Otherwise the low and high bytes specify retained positions of its first and second arms. The verifier checks that each byte selects only existing positions and keeps both newest entries. It sums drops from the previous retained position (exclusive) through the next one (inclusive), checking each new drop is at most one. This preserves every retained cumulative sum. Renormalize and require an exact dictionary hit. Thus no data entry can suppress a live label. The verifier checks the number of masks consumed and both directions of the correspondence between missing labels, zero weight and sentinel destination.

To propose a vector, use 39 integer power steps from $10^8$ with a zero sentinel. Each step takes the weighted sum with provisional integer prices, divides by $10^9$ rounding down, and at indices 20, 24 and 28 replaces this update $w$ by $4w-3v$. At entry, all values are checked to be in $[0,10^9)$. The bound $12\max m_e\cdot10^9<2^{63}$ is checked and $\max m_e<2\cdot10^8$ also bounds the extrapolations well within signed range.

### Exact upper acceptance

Use the provisional prices $b=(18937073,16731275,16809111,16731275,15922344)/10^8$ and $T=339841/100000$. With $D=10^9$ the verifier independently checks that the integer price table contains $m_e=\lceil D w_e\rceil$ for $w_e=b_r,b_r/2,Tb_rb_s$ and zero for absent slots.

The final vector has integer entries in $[1,2^{31}]$ and the index of a zero sentinel. In each batch compute $s_i=\sum_e m_e v_{t(e)}$ for each row, set $R_b=1+\max_i\lfloor s_i/v_i\rfloor$ and check every $R_bv_i-s_i>0$. Write $R=\max_b R_b$. Before the two multiplications the program checks $12\max_e m_e\cdot 2^{31}<2^{63}$ and $R_b2^{31}<2^{63}$ with Python integers. All sums are nonnegative and subtraction stays in signed range.

Set $h=D/R$, $c_r=hb_r$ and $A=T/h$. Every edge price scales by $h$, since $(T/h)(hb_r)(hb_s)=hTb_rb_s$. Thus $(Bv)_i\le s_i/R<v_i$. The program checks the tail condition, $A>1$, and the final strict power comparison on these adjusted rational parameters using arbitrary precision integers.

## Sources and credit

This submission is mrcoven94-11. The implementation and exposition adapt #857 (mrcoven94-10) and #723 (mrcoven94-9), including the integer frontier, canonical tables, projection rules, packed alternative list and drift test. For clarity about the reference #846 (mrcoven94-9), the repository lists [#846](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/846) under dna-codes-constant-gc-content and [#723](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/723) as the ninth submission for this problem.

The controlled corner invariant, paired blocks, and symmetric upper path argument trace to #634 (mrcoven94-4) and surrounding work. Credit also goes to #706, #700, #694, #658, #602, #569 and #412 by mrcoven94, and the earlier versions cited as #556, #514 and #424. The other open contributions found in the problem search were #573 (nerd27dk), #516, #511 and #234 (mkahugu), #431 (brightburrow) and #401 (mv2sa). The upper cover and price data are reused from #857 and verified from scratch.

## Independent development checks

On a 54,401-state dictionary, an independent scalar recurrence and enumeration of omissions matched every gain sum and every destination set for 260,716 outcomes, including 94,952 alternative entries. A separate packing test round-tripped 1,000,012 indices including zero and the extrema around the 25-bit and 26-bit boundaries. On a 539,792-state dictionary, packed and unpacked implementations gave identical logged iteration values and final drift extrema. These tests aid implementation review. The proof uses the full standalone run.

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
{"interval": ["6256371/10000000", "61/90"]}
```

### Local replays

The single 44-byte line matched `claim.json` byte for byte. The same command with either `-O` or `-OO` exited 1 with empty stdout and stderr. The upper multiplier was 1,004,540,208 with minimum batch slack 156,995.

Wall time varies with other work on the host. All runs below used the same verifier and sandbox limits. The command time comes from the host shell. CPU time and peak RSS come from the Linux process.

| Run | Docker command (s) | CPU (s) | Peak RSS (KiB) |
| --- | ---: | ---: | ---: |
| 1 | 441.511 | 196.935 | 1,231,400 |
| 2 | 365.560 | 220.929 | 1,230,500 |
| 3 | 221.954 | 168.332 | 1,230,196 |
| 4 | 313.618 | 281.604 | 1,231,400 |
