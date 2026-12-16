# Reconstructing gains for the four-letter LCS lower bound

Let $X,Y$ be independent infinite streams of independent uniform symbols in $\{0,1,2,3\}$. Write $L_n$ for the LCS length of their first $n$ letters. Concatenation across deterministic block boundaries makes $\mathbb E L_n$ superadditive. It is bounded by $n$, so Fekete's lemma gives $\gamma_4=\lim_n \mathbb E L_n/n$.

For mrcoven94-18 the certified interval is

$$\frac{5007203}{8000000}\le\gamma_4<\frac{1354254751}{2000000000}.$$

The lower endpoint $0.625900375$ exceeds $0.62590$ by $3/8000000$. It improves on mrcoven94-17 by $77/5000000$. The upper endpoint $0.6771273755$ decreases by $1/2000000000$. Other submissions including #634 and #573 report smaller upper bounds.

We retain 17,910,000 parents in round 20, up from 17,560,000. When a successor appears in the dictionary the policy can preserve both arms without further deletions. To make room for more states, we defer storing the four gain bits for each action until the verifier reuses the lookup table. The gain depends only on which letters precede the first drop on the arm crossed by the draw. We check this identity for all drop and match masks and use it to reconstruct the gains. The upper verifier checks a stricter rational inequality on the same cover and integer vector as mrcoven94-17.

## Corner scores and the lower process

Read the two independent infinite streams adaptively. At each step choose a stream before seeing the next symbol and append its next symbol to its read prefix. That symbol is conditionally uniform even after all past choices and any relabeling of the alphabet based on the past. Write $F(i,j)$ for the true LCS of the two read prefixes. We track a guaranteed score $k$ at the corner $(i,j)$ of the rectangle of read prefixes. It can be less than the exact LCS score $F(i,j)$. Start at $(0,0)$ with score zero.

An arm for the first prefix stores symbols at positions $i\ge t_0>\cdots>t_{a-1}\ge1$ and bits $d_r$. Put $S_0=k$, $S_{r+1}=S_r-d_r$. The invariant is

$$S_0\le F(i,j),\qquad S_{r+1}\le F(t_r-1,j).$$

There is an analogous arm for the second prefix. An empty arm has no conditions beyond the corner bound. Only letters and drops are stored. The retained positions need not be consecutive or include the newest letter.

Suppose the next symbol $c$ comes from the first stream. Cross the second arm with it. With $x_r$ the stored letters of that arm, calculate $T_a=S_a$ and, from old to new,

$$T_r=\max\{S_r,T_{r+1},S_{r+1}+[c=x_r]\}.$$

For $r>0$ this bounds the new LCS at the prefix ending just before $t_{r-1}$ of the second stream. For $r=0$ it bounds the new corner. Indeed we may ignore the new symbol, use a shorter prefix, or append the match at $t_r$ to a subsequence ending before it. For $g=T_{r+1}-S_{r+1}$ put $z=\max(d_r,g,[c=x_r])$. Then $T_r-T_{r+1}=z-g$ and $T_r-S_r=z-d_r$ are bits by induction. Thus the new corner score is $k+r_*$, where $r_*=T_0-k$ is zero or one. On the second arm replace the drops by $T_r-T_{r+1}$. On the first arm prepend $c$ with drop $r_*$, which restores the old corner bound just before the new letter. The other action exchanges the two roles. Inductively each bound is witnessed by a genuine common subsequence of at least the claimed length. It may change from step to step. The policy commits only to the final witness of a block, obtainable by tracing the maximizing choices in the recurrence.

There is also an option to consume a letter without updating either arm when the gain is zero. The true LCS is nondecreasing in each prefix length. This applies to the corner and to every prefix ending just before a retained position. In the arm that grew, all retained positions still refer to exactly the same letters. On the opposite arm each lower bound holds against a longer prefix. Thus the old state remains valid with the old score. The new letter has been read and cannot be read again. The policy can make this decision after observing it because the read direction was already fixed.

Either arm can be shortened at its older end. To remove an interior entry we can combine its drop with the next older drop when their sum is at most one. This preserves the cumulative drop through every surviving entry. These operations also allow removal of the newest entry. Renaming both arms together and exchanging the two arms preserve the invariant when we carry those coordinate changes forward to the physical streams.

### Encoding and legal projections

Each arm has at most $H=8$ entries. Its word code is $4^a+\sum_{r<a}x_r4^r$, with the newest stored symbol in the low digit. The drop mask is $\sum_{r<a}d_r2^r$. A lane consists of the word code shifted by eight bits, followed by the drop mask. Two lanes form an unsigned 64-bit key. The empty lane is 256. Temporary words after a prepend need at most 19 bits and drops need at most nine. Stored lanes need at most 25 bits.

For a given ordering, scan the first word newest to oldest and then the second. Assign distinct names 0 through 3 in order of first occurrence, completing unused names in increasing order of the old letters. The table `order` stores the distinct letters of one arm in encounter order. The table `fuse` combines the lists by keeping first occurrences, and `transform` applies the resulting inverse permutation to both words. For the first word of either ordering, the names of its letters are already fixed by that word alone. The verifier checks the cached first lane against every possible second encounter list. The function `key` takes the smaller packed value for the two arm orders. Each normalization has a witness consisting of a single permutation and possibly a swap. Equal keys therefore permit an actual change of coordinates. Fix witnesses consistently even in a tie. The physical stream identities and alphabet map may be tracked in the proof by composing witnesses. They do not enter the score.

The word transformation keeps its low 16 bits and restores bit 16 from the input word, since a permutation preserves word length. The table `pm` marks letters equal to the proposed symbol. For each drop mask and match mask, `cross` stores the crossed drops in its low eight bits and the gain in bit eight. Bitwise OR of bits realizes the maximum defining $z$. Positions above the actual length start with zero incoming gain, no drops and no matches. The verifier independently rebuilds all $256^2$ crossings from signed scores and checks the letter masks, permutations, presence masks, trimming lengths and initial zero-drop runs. The table `tail` caps an arm at eight and then strips older-end ones, possibly leaving it empty. The upper construction protects two positions with `upper_tail`.

In the lower search omit a position $j$ only if all drops from $j$ to the oldest end are zero. This includes truncation of the oldest letter. For $m=4^j$ retain word bits below $2j$ and take the higher bits from the original word shifted right by two, including its leading marker. The drop mask stays unchanged. Strip any ones now at the older end using the same tail table. The arm loses exactly one zero.

### Dictionary and read choices

Call a state balanced if both arms have the same number of zeros. From the empty pair, generate successors by growing the arm with fewer zeros. At equality use both orders through round 20. In round 21 retain every parent, expand only balanced parents, and grow the arm with the smaller length plus number of repeated entries (length minus distinct letters), preferring the first in a tie. Each crossing increases the sum of the crossed drops by the gain by telescoping, so the crossed arm loses exactly that many zeros. Before trimming, the growing arm gains one minus that gain in zeros. Trimming costs it at most one zero. Thus the difference in counts, growing minus crossed, increases by zero or one before reordering. Induction bounds the absolute difference by one. The program checks this and the presence of the empty pair.

Rounds 1 to 20 use integer weights to prune the dictionary. Start with $2^{27}$. A parent contributes a quarter of its weight rounded down to itself and its weight to each letter, splitting the latter between the orders when tied. The second gets the floor of half. Entries are sorted by the two 25-bit lanes with a 14-bit weight index appended. Index $i$ represents $i$ below 2048 and $(1024+(i\bmod1024))2^{\lfloor i/1024\rfloor-1}$ thereafter. Take the greatest represented weight no larger than the contribution. Group by the lanes, sum decoded weights, divide by four through round 8 and by two later, round down and cap at the largest representable value. Fewer than $2^{27}$ contributions per round, each below $2^{25}$, fit even if all are summed in one unsigned 64-bit integer.

Retain up to 5,150,000 rows through round 18, 8,550,000 in round 19 and 17,910,000 in round 20. For each arm write $l$ for its length, $d$ for its number of drops equal to one, $r$ for length minus distinct letters and $f$ for distinct letters in the initial run of zeros. Write $B$ for the indicator of balance. Put $h=3$ through round 19 and $h=7$ in round 20. The penalty is

$$p=\max(0,5(d_1+d_2)+5|d_1-d_2|+2(r_1+r_2)+2(f_1+f_2)+3(l_1+l_2)-hB+|r_1-r_2|-28).$$

Rank by weight capped at 500,000 times entry $p\bmod4$ of $(8192,6889,5793,4871)$, shifted right $\lfloor p/4\rfloor$. The product fits unsigned 32 bits. Favor higher ranks and break cutoff ties by increasing key. The final round sorts directly by group and tag and keeps one copy of every distinct candidate. The weights and ranks have no role in acceptance.

Of 44,550,173 states, the first 9,013,138 are balanced, including the empty pair. Store both action orders for those rows. Store only the action growing the arm with fewer zeros for the remaining rows. Before reading, each unbalanced row may also omit one entry on the other arm by the rule below. This yields a balanced pair. Try the highest ranked omission first and then the oldest letter if necessary. If neither gives a hit, the preliminary projection is the empty pair. All preliminary deletions preserve the corner score.

### Exact dictionary lookup

Sort the dictionary by the first word and a tag, with balanced rows first. The group is the 17-bit first word with the parity of the difference in zero counts above it. Because the absolute difference is at most one, this groups all balanced states before all unbalanced ones. The first drop mask needs only seven bits because all trailing ones have been removed. This also holds for every lookup after an omission or truncation. Concatenate it above the 25-bit second lane and multiply by the odd constant 2654435761 modulo $2^{32}$ to get the tag. This is invertible. Group and tag identify the entire key. Inverting the multiplication restores both lanes after sorting.

For a group of size $s$ use $w=1+\lfloor s/12\rfloor$ consecutive buckets, assigned by cumulative counts. Pack the group start in the low 32 bits and its width in the high 32 bits of a 64-bit word. Within the group the bucket number is $\lfloor tw/2^{32}\rfloor$ for tag $t$, evaluated with unsigned 64-bit multiplication. The bucket indices are nondecreasing in sorted order. For each bucket write its exclusive end at the next pointer, overwriting the partial end when a batch boundary splits a bucket. Prefix maxima fill empty buckets with the preceding end. Thus two consecutive pointers delimit exactly one bucket.

Replace each start by a packed word with the same start in the low 26 bits and the difference to the next pointer in bits 26 through 31. Each difference is checked to lie in $[0,64)$. The next pointer is still unpacked when used. The verifier checks the boundary between the two parity classes.

For the search, skip a block of sixteen if it lies in the bucket and its last tag is strictly less than the target. Repeat while possible. At most fifteen more tags can be strictly less than the target. Test and skip blocks of eight, four, two, then one by the same rule. These steps recover the number of smaller tags by its binary digits. Each test has a range check, and eight extra entries make the vector reads safe even for empty buckets. Require the result to lie within the bucket and match the tag. Since the bucket fixes the group, every hit tests the entire key.

The parity of the difference in zero counts equals the exclusive OR of the length and drop count parities of both words. A read toggles this parity unless the growing arm already has length eight. At length eight the cap necessarily removes its oldest zero, cancelling the toggle. Stripping ones has no effect on zero counts. An omission within the run of oldest zeros costs exactly one zero, since stripping older ones removes no zeros. This is also true for deletion of the oldest entry, which has drop zero. Thus the verifier can supply the toggled parity directly on these lookups, including parity zero for the preliminary projection of an unbalanced row.

### Choosing projections

For an arm word $x$ and drop mask $d$ let $G_h(x,d)$ be the sum of corner gains over the $4^h$ strings of length $h$ crossed against this fixed word. Keep every letter during this auxiliary evaluation. If crossing $c$ gives gain $r_c$ and mask $d_c$, then $G_0=0$ and

$$G_{h+1}(x,d)=\sum_c(4^h r_c + G_h(x,d_c)).$$

The table is computed through $h=5$ in signed 32-bit integers. The maximum possible sum is $5\cdot 4^5$. Renaming the word simply permutes the set of continuations, so one table per canonical word suffices. All 256 masks for a word belong to the same 32,768-entry batch, and the transitions keep the same word. Only masks with no bits beyond the word length matter for the policy.

For an eligible omission at depth $b$ from the oldest end (the oldest has depth one), evaluate the shortened word before stripping older ones. The score is $8G_5+9-b$. Thus an older omission wins ties. Skip duplicates when the next older symbol is identical and deleting it gives the same word. The oldest position is always a candidate on a nonempty stored arm. Store the positions in decreasing order of score, each as a four-bit field $j+1$, where $j$ is the zero-based position from the newest end. The best candidate occupies the low field and unused fields are zero. All eight fields fit in a 32-bit unsigned integer. A common permutation preserves equality of neighboring symbols, the drop mask and the order of all candidates.

A direct dictionary hit retains the normalized state. Otherwise consider each nonempty arm with at least as many zeros as the other. Take the first successful omission in its list. If neither arm gives a hit, remove the oldest letter from the arm with more zeros, breaking ties by length then first arm, and strip trailing ones. This intermediate pair was among the failed attempts. Repeat the ranked search once on this shorter pair. If it also fails, repeatedly truncate the arm with larger length plus twice the number of ones, preferring the first arm on ties. Strip trailing ones and normalize after each truncation. Total length decreases and the dictionary contains the empty pair. The gain remains the one from the original crossing.

If both arms yield different destinations, give each original arm priority

$$5l-2(l-r+f)+3b_2+3b_3+2b_4,$$

where $b_i$ is the drop of the $i$th oldest entry, zero for absent positions. First omit from the higher priority arm, breaking ties in favor of the first arm in the normalized pair. Save the other destination if the absolute priority difference is below 12 for an originally balanced source or below 6 for an originally unbalanced source. When the second omission wins initially, the saved index is the original first destination. These small integer coefficients were chosen to predict which omission would give higher potential on a pilot dictionary. Errors in the prediction can only weaken the policy. No prediction is used in the drift inequality.

The first destination fills a slot in the transition array. Store a saved alternative as its 26-bit index together with a gap to its slot. Unbalanced actions come first. Their local slots are $4i+c$. For the interleaved balanced actions $a=0,1$ the local slots are $8i+4a+c$. Equivalently, double the original slot and subtract its two low bits, then add $4a$. The batch offset is in units of slots. Each list has strictly increasing indices. The upper six bits store gaps below 64, with larger gaps explicitly restored before taking cumulative sums. The verifier checks each list has at most 65,536 entries, so the zero-based positions of larger gaps fit in unsigned 16 bits. It stores their values in 16 bits if the largest fits and in 32 bits otherwise. All offsets and cumulative slot indices fit in signed 32 bits. Comparing two destinations and exchanging them retains both as legal choices for that specific slot.

### Storage during the search

All state indices are below $2^{26}$. Write $t_0,t_1,t_2,t_3$ for the destinations in one row. For $i=0,1,2$ the packed word is

$$u_i=t_i+2^{26}(\lfloor t_3/2^{6i}\rfloor\bmod64).$$

Unsigned 32-bit shifts discard the excess high bits. A final byte holds $\lfloor t_3/2^{18}\rfloor$. Recover each of the first three indices by masking, and concatenate the three upper fields and the last byte, low to high, to recover the fourth. No two retained bits share a position. The word triples occupy the first three quarters of the buffer reserved for four-word rows. We unpack a batch to compare projections, change only legal destinations, and repack. Before the high precision sweeps, release the alternatives and expand all triples to four words, working backwards. The output for rows starting at $i$ begins at word $4i$, beyond the unread words below $3i$. Each batch is decoded before the write and the expanded indices are checked.

For a crossed arm, let $k$ be the first index with a one drop or the length if there is none. At a one drop the outgoing gain is zero since $z-d_r=1-1=0$. At a zero drop the outgoing gain is the OR of the incoming gain and the local match. The incoming gain at the oldest end starts at zero. Therefore the gain for symbol $c$ is exactly its presence among indices $0,\ldots,k-1$. The check compares this rule to the signed recurrence for every eight-bit mask pair. The special case of a shorter arm follows by padding with zeros in both masks. The checked tables `common` and `prefix` in `occupied` extract the low $k$ letters and return their four-bit presence mask $M=\sum_{c=0}^3 2^c r_c$.

The verifier reserves gain storage but writes it only after building the edges. Store two masks per byte, the first in the low four bits. The unbalanced section takes $u=\lceil(n-m)/2\rceil$ bytes and the balanced section takes $m$ bytes for $2m$ actions. In unbalanced rows the arm with more zeros is crossed. In balanced rows the first action crosses the second arm, and the second crosses the first. Pack each balanced pair into one byte. Each batch of unbalanced masks starts at an even action offset. Pad an odd final batch with a zero mask.

Through sweep 9 a table turns byte $z$ into a 16-bit word whose low byte counts set bits in $z\bmod16$ and whose high byte counts set bits in $\lfloor z/16\rfloor$. On a checked little-endian system the two bytes are the gain sums in action order. Skip any padding. At sweep 10 release the alternatives and expand each four-bit mask to one byte. Copy the balanced batches backwards first. Byte $u+j$ yields outputs $n-m+2j$ and $n-m+2j+1$, both at or above the source index. Then copy the unbalanced batches backwards, expanding byte $j$ to outputs $2j$ and $2j+1$ and skipping any padding. Each batch is copied before writing and the masks are checked again. Sweeps 10 and 11 count their bits directly.

Each unbalanced projection word holds the balanced destination in bits 0 through 23, the gain mask in bits 24 through 27 and a four-bit initial estimate in bits 28 through 31. All fields are range checked. After building these words, release the bucket tables and decode the intact balanced tags to generate their gain masks and five-bit estimates. When compacting the unbalanced projection words, extract the estimates and pack the gain masks before discarding the high byte.

To build the preliminary projection at an unbalanced row, first decode its arms from the sorted tags. All such queries seek only balanced rows. Consequently the program can overwrite each decoded batch of unbalanced tags with the resulting indices, gain masks and estimates. The bucket bounds prevent any probe outside the balanced group from contributing to a hit. The balanced count is checked below $2^{24}$. Move the unbalanced words forward by $m$ entries in increasing batches, copying each batch before writing. Extract the estimates into the initial potential buffer and compact each projection index to its three low bytes on a checked little-endian system. Copy a batch of indices before writing. The verifier encodes batches of at most 32,768 rows. Consider a batch of $k$ indices, with $r$ resets to the empty row. Let $h$ count appearances of the most frequent high byte (bits 16 through 23), taking the smallest byte in a tie. A bitmap costs $b$ bytes, where $b$ is $k/8$ rounded up.

* If $h-b>3r$ and $h>k/4$, record this high byte in a side table. Write a bitmap marking exceptions, the low 16 bits of each index as unsigned halfwords, then the exceptional high bytes in order. To decode, fill with the common byte, replace the exceptions in bitmap order, then shift left by 16 bits and combine with the low halfwords. The size is $3k+b-h$ bytes.
* Otherwise record $-1$ in the side table. If $r>k/16$, write a bitmap marking indices other than the empty row and then just those indices, in order, three bytes each. The size is $3k+b-3r<3k$ because $b$ is at most $2r$. The decoder fills with the empty row and replaces the marked indices. With fewer resets, including equality, write all $3k$ bytes directly. The decoder distinguishes these last two cases by the size from consecutive offsets. It combines bytes shifted left by 0, 8 and 16 bits.

The verifier checks that each encoded batch occupies at most $3k$ bytes. The output therefore stays behind unread four-byte words. Packing and unpacking use the same bit order and exclude padding. The byte buffer uses 100,831,465 bytes instead of 106,611,105, apart from final alignment and the separate offsets and high-byte table.

### Exact drift and equal lengths

Put $U=10^7$. For a legal action with successor $t_c$ and gain $r_c$ for each possible symbol, define

$$Q(s,a)=2U\sum_c r_c+\sum_c V(t_c).$$

NumPy's `take` uses the fast clip mode on arrays with in-range indices. In particular the crossing table has $256^2$ entries, the order table has 65 possible lists, and a permutation index below 24 and a word below $2^{17}$ index the flattened transform table. The bucket and tag searches use the extra end entries described above. Destinations and projection indices are checked against the corresponding state counts. No boundary clipping is needed for any proof step. There are at most $2^{18}+\lfloor n/12\rfloor$ buckets for $n<2^{26}$ states, so bucket offsets fit in 32 bits and the tag times the bucket count fits in 64 bits.

Initialization uses lengths, drop counts, old drop bits and initial zero runs to propose a five-bit potential. Keep this estimate $e$ for balanced states. Use $2\lfloor e/2\rfloor+1$ for unbalanced states, so storing just $\lfloor e/2\rfloor$ takes four bits. The verifier checks the gain masks before packing them. Store the initial estimates in bytes. Widen them to signed 16-bit values in reverse batches, multiplying by 800. Each copied batch starting at index $i$ writes from byte $2i$, clear of the unread bytes below $i$. The first 13 sweeps use a unit of 5,000 with checked signed 16-bit storage. A four-symbol sum including rewards has magnitude at most $4\cdot32768+8\cdot5000$, so signed 32-bit accumulation suffices. For each action take the floor of its sum divided by four and subtract 3130. Update in batches with balanced rows first, maximizing over both read orders. Unbalanced rows can also take the updated value of their balanced projection. Before sweeps 6 and 10, numbered from zero, compare each saved alternative with the current destination using the current potential. Exchange them if the alternative is better. Release the alternative storage after the second comparison.

In sweeps 0 through 11, mask the three contiguous words to gather and sum the first three successor values. Reassemble the fourth index separately and add its value. This computes the same sum without writing a four-column index array. During sweep 12 unpack each action. For each column $c$ where bit $c$ of the mask is zero and $V(s)>V(t_c)$, replace the destination with $s$ and use its value in the sum. This is the option to consume and ignore a letter justified above. It leaves the gain unchanged. Replace each mask by its bit count. Repack modified unbalanced actions. For the balanced actions keep the better read order on each balanced row, breaking ties in favor of the first. Read a batch of pairs before copying the selected four destinations and gain sum to the front of that section. The output for the first $j$ rows ends before unread pairs at $2j$. Then, on unbalanced rows where preliminary shortening wins, copy the entire selected action of the balanced projection. This is legal because the preliminary deletion, including a possible reset to the empty state, has zero score cost and occurs before any draw. Take the action in the new coordinates. Its four outcomes are equiprobable. This freezes all actions and allows the projections to be freed.

Expand the packed rows in reverse as described above, check destinations and gains again, and widen the potential in reverse batches, multiplying by 2,000. A batch at index $i$ is copied before writing from byte $4i$, leaving unread halfwords below $2i$ intact. The unit is now $U=10^7$. The initial charge is 6259050. At sweeps 27, 31, 34, 36 and 37 the verifier adds half the last change at the empty state rounded down and checks the result is strictly between 6,000,000 and 6,500,000. These steps reduce the effect of updating batches in place.

The verifier checks the vector magnitude against 300,000,000 at initialization, after widening and for the frozen pass. Every intervening write is range checked. For a batch this gives numerator magnitude at most $4\cdot300000000+8U<2^{31}$. To keep that estimate valid within sweeps the code checks each update before storing it. This also covers the right shift and subtraction. After 38 updating sweeps the verifier freezes the potential and computes all four-term sums and differences in signed 64 bits. With $a_s$ the one retained action in each state, acceptance requires

$$\min_s(Q(s,a_s)-4V(s))\ge 4U\ell,\qquad \ell=25036015/40000000.$$

The stream is chosen before the next letter, while the projection can depend on the letter. Conditional on the past, that letter in the current coordinates is uniform. Thus $\mathbb E[2U r_*+V(s')-V(s)\mid\text{past}]\ge U\ell$.

Run exactly $t$ steps from scratch. Let $A,B$ be the read lengths and $M$ the final guaranteed score. Then $A+B=t$, $M\le F(A,B)$ and telescoping yields

$$2\mathbb E M\ge t\cdot\ell-(\max V-\min V)/U.$$

Conditional on any transcript, the unread tails remain independent uniform streams because all reveals were of successive prefix letters. Start a second independent block with initial physical roles reversed. A pair of blocks has mean read length $t$ on each side and mean guaranteed score $2\mathbb E M$. Repeat such pairs independently. For $b$ pairs take $n=\lceil b(t+\epsilon)\rceil$ with $\epsilon>0$. By the law of large numbers the probability of exceeding $n$ on either side vanishes as $b$ grows. If neither side overruns, concatenate the witnessing subsequences. On an overrun the discarded score is at most $2bt$. Dividing expected scores by $n$ and taking $b\to\infty$ gives $\gamma_4\ge 2\mathbb E M/(t+\epsilon)$. Let $\epsilon$ decrease to zero and then let $t$ increase without bound. This proves the lower endpoint without a stationary-distribution hypothesis.

### Frozen check

The verifier builds 53,563,311 actions and saves 22,841,523 alternative destinations. Before selecting the read order and preliminary projections, the verifier chose to ignore 422,103 individual action outcomes. The final drift numerators range from 25,036,015 to 25,036,145 over 40,000,000. The mrcoven94-17 endpoint has numerator 25,035,399 on this scale. The minimum over all states gives the new lower endpoint.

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

For a proposed endpoint $p/q$, the program checks $A>1$ and $A^{8p}P^q>1$ using a certified lower bound computed with integers. These imply $\gamma_4<p/q$.

### Verifying the upper cover

The upper graph was prepared from the 100,000-row search of #658 by retaining the part reachable from the anchor under the chosen transitions. This preparation is dispensable to the proof. The verifier reconstructs the entire cover from candidate states and deletion masks and checks it independently.

The Base85 string `COVER` decodes to an XZ stream. The first 90,061 little-endian unsigned 64-bit entries after decompression are differences of increasing keys, starting at zero. The verifier checks their cumulative sums for strict increase, valid word and drop lengths and presence of the anchor $(4099,4099)$, whose lanes both encode word 00 with drops 11. The remaining 807,406 little-endian unsigned 16-bit entries are one per live slot, ordered by column $3c+\mathrm{op}$ and then increasing row. There are 12 possible labels per row. The verifier computes liveness and price classes before consulting a mask.

After each live step, cap the two arms at eight, strip trailing ones while preserving the first two positions, and normalize. A zero mask retains this pair. Otherwise the low and high bytes specify retained positions of its first and second arms. The verifier checks that each byte selects only existing positions and keeps both newest entries. It sums drops from the previous retained position (exclusive) through the next one (inclusive), checking each new drop is at most one. This preserves every retained cumulative sum. Renormalize and require an exact dictionary hit. Thus no data entry can suppress a live label. The verifier checks the number of masks consumed and both directions of the correspondence between missing labels, zero weight and sentinel destination.

To propose a vector, use 46 integer power steps from $3\cdot 10^8$ with a zero sentinel. Each step takes the weighted sum with provisional integer prices, divides by $1{,}052{,}500{,}000$ rounding down, and at indices 20, 24 and 28 replaces this update $w$ by $4w-3v$. At entry, all values are checked to be in $[0,10^9)$. The bound $12\max m_e\cdot10^9<2^{63}$ is checked and $\max m_e<2\cdot10^8$ also bounds the extrapolations well within signed range.

Then apply twelve simultaneous updates to the live rows, leaving the sentinel zero. For the integer outgoing sum $s_i$ defined below, set

$$v_i\gets\max(v_i,1+\lfloor s_i/1052502695\rfloor).$$

The same bounds are checked before each update. The number of steps only affects the proposed vector. The final test computes its actual row multiplier independently.

### Exact upper acceptance

Use the provisional prices $b=(18937073,16731275,16809111,16731275,15922344)/10^8$ and $T=372700/100000$. With $D=10^9$ the verifier independently checks that the integer price table contains $m_e=\lceil D w_e\rceil$ for $w_e=b_r,b_r/2,Tb_rb_s$ and zero for absent slots.

The final vector has integer entries in $[1,2^{31}]$ and the index of a zero sentinel. In each batch compute $s_i=\sum_e m_e v_{t(e)}$ for each row, set $R_b=1+\max_i\lfloor s_i/v_i\rfloor$ and check every $R_bv_i-s_i>0$. Write $R=\max_b R_b$. Before the two multiplications the program checks $12\max_e m_e\cdot 2^{31}<2^{63}$ and $R_b2^{31}<2^{63}$ with Python integers. All sums are nonnegative and subtraction stays in signed range.

Set $h=D/R$, $c_r=hb_r$ and $A=T/h$. Every edge price scales by $h$, since $(T/h)(hb_r)(hb_s)=hTb_rb_s$. Thus $(Bv)_i\le s_i/R<v_i$. The program checks the tail condition, $A>1$, and the final strict power comparison on these adjusted rational parameters using arbitrary precision integers.

For the power comparison let $S=2^{128}$. We need a lower bound on $SA^aP^b$ at $(a,b)=(8p,q)$. At $b=1$ take the integer part of $SPA^a$ using an exact positive fraction. Otherwise split $(a,b)$ into $(\lfloor a/2\rfloor,\lfloor b/2\rfloor)$ and the complementary pair. Recursively multiply the two returned integers, divide by $S$ and round down. Both child values are nonnegative and their exponents add to the parent exponents, so induction proves the lower bound. The test requires a result strictly above $S$. Caching by the two exponents only avoids repeated operations.

## Sources and credit

This verifier adapts the code, proof, dictionary construction and compressed cover of mrcoven94-17 (25035399/40000000, upper 42320461/62500000) and mrcoven94-16 (12517543/20000000, upper 33856369/50000000). It also builds on #948 (mrcoven94-15, 5006981/8000000, upper 2395/3537). It builds on #942 (mrcoven94-14) (3129191/5000000, upper 1273/1880), its Worker #334 ver4 variant (25034667/40000000) and #935 (mrcoven94-13) (25032509/40000000, upper 2179/3218), including their dictionary, storage, action freezing, proof text and upper certificate. Credit goes to #924 (mrcoven94-12), #910 (mrcoven94-11), #857 (mrcoven94-10) and #723 (mrcoven94-9) for the preceding versions of the corner policy and verification methods.

The controlled corner invariant, paired blocks, and symmetric upper path argument trace to #634 (mrcoven94-4) and surrounding work. Credit also goes to #706, #700, #694, #658, #602, #569 and #412 by mrcoven94, and the earlier versions cited as #556, #514 and #424. The other open contributions found in the problem search were #573 (nerd27dk), #516, #511 and #234 (mkahugu), #431 (brightburrow) and #401 (mv2sa). The upper cover and price data are reused from #857 and verified from scratch.

## Development check

A separate scalar implementation checked a smaller dictionary with 54,401 states, including 10,778 balanced states. It enumerated the allowed projections and verified all selected destinations and 31,476 alternatives across 260,716 one-letter outcomes. All four gain bits agreed on every action. An additional check unpacked the frozen policy and verified that every row was a legal action, including any ignored draws or preliminary projections. It also checked the preliminary omission lists for the 43,623 unbalanced rows. The full run reconstructs its own graph and checks the final inequality at every state.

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
{"interval": ["5007203/8000000", "1354254751/2000000000"]}
```

### Local Docker replays

Four runs of this exact file on the shared VM exited with status 0 and returned the same interval. Each run mounted only run.py. Standard output was 59 bytes and matched claim.json exactly. The row multiplier was 1,052,502,695 and the minimum batch slack was 104,070. Separate runs with `-O` and `-OO` each exited with status 1 and empty stdout and stderr.

The timing requirement remains open. All four runs stayed below 1,048,576 KiB peak RSS. Runs 1 and 3 met the 300-second wall limit. No run met the 195-second process CPU limit.

| Run | Host wall seconds | Internal wall seconds | Process CPU seconds | Peak Linux RSS in KiB |
| --- | ---: | ---: | ---: | ---: |
| 1 | 286.509 | 286.034 | 272.846 | 1,041,796 |
| 2 | 317.346 | 316.579 | 210.152 | 1,042,820 |
| 3 | 267.472 | 266.804 | 243.871 | 1,042,680 |
| 4 | 541.068 | 540.231 | 273.256 | 1,042,560 |
