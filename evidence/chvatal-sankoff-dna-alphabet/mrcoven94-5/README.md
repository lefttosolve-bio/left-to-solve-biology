# Four-letter LCS above 0.621 by a controlled corner process

For independent uniform four-letter words of length $n$, let $L_n$ denote the length of a longest common subsequence. Concatenating common subsequences in successive blocks proves superadditivity of $\mathbb E L_n$. Since $0\le L_n\le n$, Fekete's lemma gives $\gamma_4=\lim_n \mathbb E L_n/n$. The two certificates in this submission give

$$\frac{1242053}{2000000}\le\gamma_4 < \frac{61}{90}.$$

The lower endpoint 0.6210265 improves on $309/500=0.618$ in [PR #634 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/634) by 0.0030265. This is the first lower endpoint above 0.620 in the mrcoven94 series and the highest of its first five submissions. PR #634 retains the sharper upper endpoint $401/596\approx0.672819$. Here a smaller cover certifies $61/90=0.67777\ldots$ independently and keeps the replay short. The JSON interval is closed.

The [problem statement](https://lefttosolve.com/biology/p/chvatal-sankoff-dna-alphabet) reports a larger lower bound of 0.625620068 by Frazier. The site asks for improvement at either end. Our upper endpoint clears its 0.678861544257 threshold. Its width exceeds 0.04. The ranking below compares submitted endpoints. Both proofs concern the uniform independent model.

## Corner scores and the lower process

Read the two independent infinite streams adaptively. At each step choose a stream before seeing the next symbol and append its next symbol to its read prefix. That symbol is conditionally uniform even after all past choices and any relabeling of the alphabet based on the past. Write $F(i,j)$ for the true LCS of the two read prefixes. We track a guaranteed score $k$ at the corner $(i,j)$ of the rectangle of read prefixes. It can be less than the exact LCS score $F(i,j)$. Start at $(0,0)$ with score zero.

An arm for the first prefix stores symbols at positions $i\ge t_0>\cdots>t_{a-1}\ge1$ and bits $d_r$. Put $S_0=k$, $S_{r+1}=S_r-d_r$. The invariant is

$$S_0\le F(i,j),\qquad S_{r+1}\le F(t_r-1,j).$$

There is an analogous arm for the second prefix. An empty arm has no conditions beyond the corner bound. Only letters and drops are stored. The retained positions need not be consecutive or include the newest letter.

Suppose the next symbol $c$ comes from the first stream. Cross the second arm with it. With $x_r$ the stored letters of that arm, calculate $T_a=S_a$ and, from old to new,

$$T_r=\max\{S_r,T_{r+1},S_{r+1}+[c=x_r]\}.$$

For $r>0$ this bounds the new LCS at the prefix ending just before $t_{r-1}$ of the second stream. For $r=0$ it bounds the new corner. Indeed we may ignore the new symbol, use a shorter prefix, or append the match at $t_r$ to a subsequence ending before it. For $g=T_{r+1}-S_{r+1}$ put $z=\max(d_r,g,[c=x_r])$. Then $T_r-T_{r+1}=z-g$ and $T_r-S_r=z-d_r$ are bits by induction. Thus the new corner score is $k+r_*$, where $r_*=T_0-k$ is zero or one. On the second arm replace the drops by $T_r-T_{r+1}$. On the first arm prepend $c$ with drop $r_*$, which restores the old corner bound just before the new letter. The other action exchanges the two roles. This is an LCS lower bound at every step, even if the witnessing subsequence changes at the next step.

Either arm can be shortened at its older end. To remove an interior entry we can combine its drop with the next older drop when their sum is at most one. This preserves the cumulative drop through every surviving entry. These operations also allow removal of the newest entry. Renaming both arms together and exchanging the two arms preserve the invariant when we carry those coordinate changes forward to the physical streams.

### Encoding and legal projections

Each arm has at most $H=8$ entries. Its word code is $4^a+\sum_{r<a}x_r4^r$, with the newest stored symbol in the low digit. The drop mask is $\sum_{r<a}d_r2^r$. A lane consists of the word code shifted by eight bits, followed by the drop mask. Two lanes form an unsigned 64-bit key. The empty lane is 256. Temporary words after a prepend need at most 19 bits and drops need at most nine. Stored lanes need at most 25 bits.

For a given ordering, scan the first word newest to oldest and then the second. Assign distinct names 0 through 3 in order of first occurrence, completing unused names in increasing order of the old letters. The table `order` stores the distinct letters of one arm in encounter order. The table `fuse` combines the lists by keeping first occurrences, and `transform` applies the resulting inverse permutation to both words. The function `key` takes the smaller packed value for the two arm orders. Each normalization has a witness consisting of a single permutation and possibly a swap. Equal keys therefore permit an actual change of coordinates. Fix witnesses consistently even in a tie. The physical stream identities and alphabet map may be tracked in the proof by composing witnesses. They do not enter the score.

The table `pm` marks letters equal to the proposed symbol. For each drop mask and match mask, `cross` stores the crossed drops in its low eight bits and the gain in bit eight. Bitwise OR of bits realizes the maximum defining $z$. Positions above the actual length start with zero incoming gain, no drops and no matches. The verifier independently rebuilds all $256^2$ crossings from signed scores and checks the letter masks, permutations, presence masks, trimming lengths and initial zero-drop runs. The table `tail` caps an arm at eight and then strips older-end ones, possibly leaving it empty. The upper construction protects two positions with `upper_tail`.

To omit entry $j$ put $f=2^j$. Keep the low $2j$ word bits and take the remaining bits from the word shifted right by two, including the leading marker. Keep the low $j+1$ drop bits and OR them with the bits at positions $j$ and above from the mask shifted right by one. At the overlapping bit this adds the drops at $j$ and $j+1$ because the code excludes the pair $(1,1)$. Older cumulative sums are preserved. Removing the last entry simply truncates, with the outgoing bit discarded. Removing further entries after this operation remains legal.

### Ranked dictionary and actions

Starting from the empty pair with integer mass $10^{14}$, `lower_keys` runs 18 rounds. Before each expansion it retains up to 1,650,000 largest masses. Each state contributes a copy of its mass to itself and to each of four successors, reading the arm with fewer zero drops, first arm on ties. Sum contributions at identical keys, divide by four and round down. Even before division the total is at most $5(5/4)^{17}10^{14}<2^{63}$. For the last ranking let $a,b$ count one bits, $r$ count repeated letters beyond their first occurrences within each arm, and $u$ sum the numbers of distinct letters in the two initial runs of zero drops. Right shift the mass by

$$\left\lfloor(4(a+b)+2|a-b|+r+3u)/4\right\rfloor.$$

The top 3,900,000 candidates and the empty state form the dictionary. Ties at the cutoff use increasing key order. These integers select rows only. No step assumes that mass estimates the law of the controlled process.

For every row, `compute` builds both actions and all four symbol outcomes per action. It records gains before any truncation. A lookup requires full key equality. The multiplicative hash wraps modulo $2^{64}$ only for placement, with linear probing to a match or an empty slot. When a primary successor is missing, the fallback removes at least one older entry per attempt. The checked empty pair guarantees termination. For misses where the read arm had no more zero drops than the opposite arm, `opts` also tries deleting one letter on either arm of the primary pair, using the legal operations above. Every returned candidate belongs to the same original outcome.

The dictionary has a useful restriction. Write $z_x,z_y$ for the numbers of zero drops. A crossing of gain $r_*$ increases the sum of the crossed drops by $r_*$, by telescoping to the unchanged oldest bound. Hence the crossed arm loses $r_*$ zeros. The growing arm gains $1-r_*$ zeros before capping. Capping removes at most one zero, and stripping older ones removes none. During dictionary generation we grow a side with $z_x\le z_y$, so $z_x-z_y$ changes by zero or one before any exchange. Starting from the empty state this proves $|z_x-z_y|\le1$ in every dictionary row. A single deletion from a primary pair loses exactly one zero on that arm, even at the older end because its last drop was zero. Thus deleting from the arm with strictly fewer zeros cannot yield a dictionary hit. The search skips these attempts. Restricting the projection search in any case leaves the valid fallback intact.

A list of alternatives fixes a batch, action and deletion. Within a batch of 16,384 rows, the slot $4i+c$ fixes both the local row and letter. The code checks strictly increasing slots in $[0,65535]$. It stores gaps from zero or the preceding slot in ten high bits, restoring any gap at least 1024 from a side array before summation. The other 22 bits hold a target below $2^{22}$. At updates 6 and 15, a candidate of higher current value exchanges targets with the same slot, preserving all gap bits. Transposing the array preserves row, action and letter indices. After the second pass the destinations stay fixed. The verifier also independently recomputes sampled outcomes with tuples and enumerates subsequences of the raw arms, checking cumulative drops and joint equality patterns up to exchange. Soundness for all slots follows from their construction.

### Exact drift and equal lengths

Put $U=10^7$. For each chosen destination $t(s,a,c)$ and corner increment $r_*(s,a,c)$ define

$$Q(s,a)=2U\sum_c r_*(s,a,c)+\sum_c V(t(s,a,c)).$$

Beginning with zero potential, compute $W(s)=\lfloor\max_a Q(s,a)/4\rfloor$ and subtract the common offset $W(\varnothing)$ to propose the next $V$. The code checks $|V|\le 300000000$ at entry. Every partial sum has magnitude at most $4\cdot300000000+8U<2^{31}$. The signed shift rounds down. The update, its centered version and $W-V$ fit signed 32-bit integers. Gains are bits and the four-symbol totals are at most four.

On the fortieth update the program checks destination ranges and recomputes both sums in signed 64-bit arithmetic, verifying

$$\min_s\{\max_a Q(s,a)-4V(s)\}\ \ge\ 4U\ell,\qquad \ell=1242053/2000000.$$

The final comparison uses integer cross multiplication. No convergence assumption is needed. The maximum is outside the sum over the unseen uniform letter. Choose a maximizing action from the current state before revealing the letter, then project according to its observed outcome. In the current coordinates the next letter remains uniform conditional on the past. Thus $\mathbb E[2U r_*+V(s')-V(s)\mid\text{past}]\ge U\ell$.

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

### Verifying coverage

The anchor consists of two copies of word 00, drops 11, so both packed lanes equal $16\cdot256+3=4099$. The code checks its presence. The initial set `seed` contains all normalized pairs of two-letter arms for which either a newest drop is zero or the newest letters agree, and for which the initial zero-run union omits a letter. Every live single has a zero newest drop on the growing side and passed the union test. Trimming the older end can only shrink the union. Every match has equal newest letters and both first drops one. Thus both operations can always fall back to a seed.

The graph is grown from normalized live successors to 100,000 rows. On the final dictionary `outgoing` executes each of the twelve labels once per state, computing the price and survival tests before trimming. Columns $3c,3c+1,3c+2$ correspond to the two singles and the match. An absent slot has class 255 and destination $n$, the index of a zero sentinel. The program verifies these conditions in both directions. A live slot starts at the capped pair with older ones stripped to a minimum length of two. For a missing key, `make_graph` saves the pair and its flat slot index before further trimming to a present key. All lookups check both packed lanes.

For each saved pair, `alternatives` tries shortening one arm by truncation or by merging a drop at $j\ge2$ with the next older drop as proved above. It returns only exact hits. A given list has distinct original slots and can exchange each target only with its own slot. Prices stay fixed. Separate lists supply projections of dictionary rows to shorter rows. At each of four selection passes the row map starts as the identity. Each replacement is a valid projection of that very row. Its threefold composition is therefore valid too. On the last pass the composed map is applied to all destinations, fixing the sentinel. This verifies coverage by construction, independently of whether any choice is optimal.

### Arithmetic of the search

The growth ranking and trial potentials affect only which valid witnesses are tried. During each of 15 growth updates, weights are at most $200000$, forward total mass is below $3\cdot10^{12}$ and backward values are below $10^{11}$ at entry. Even if all twelve labels led to one row, incoming mass before rescaling would be at most $12\cdot200000\cdot3\cdot10^{12}<2^{63}$. Each backward sum is at most $12\cdot200000\cdot10^{11}$. Division by $10^6$ keeps the next total in signed range.

In `enlarge`, checked limits bound each initial score by $(10^{12}\cdot20000/1000)(10^9/10000)=2\cdot10^{18}$. There are fewer than $2^{28}$ entries. The sum of the high parts after shifting by 28 is below $2^{34}$, so the sum of all scores is below $2^{62}+2^{56}$. After merging, each score is checked below $9\cdot10^{17}$ before division by $10^5$ and multiplication by at most $10^6$. The discount table uses rational powers and exact rounding. All ranking ties are resolved by key.

The final graph uses 37 trial vector updates in signed 64 bits. Each input lies in $[0,10^9)$ and the verifier checks $12\max m_e\cdot10^9<2^{63}$. After dividing by $10^9$ the sum is below $12\cdot 2\cdot10^8$, so even the trial extrapolations $4w-3v$ at indices 20, 24 and 28 fit. Projection passes follow updates 6, 8, 11 and 14. Only the following acceptance test establishes the matrix inequality.

### Exact upper acceptance

Use the provisional prices $b=(18937073,16731275,16809111,16731275,15922344)/10^8$ and $T=339841/100000$. With $D=10^9$ the verifier independently checks that the integer price table contains $m_e=\lceil D w_e\rceil$ for $w_e=b_r,b_r/2,Tb_rb_s$ and zero for absent slots.

The final vector has integer entries in $[1,2^{31}]$ and the index of a zero sentinel. In each batch compute $s_i=\sum_e m_e v_{t(e)}$ for each row, set $R_b=1+\max_i\lfloor s_i/v_i\rfloor$ and check every $R_bv_i-s_i>0$. Write $R=\max_b R_b$. Before the two multiplications the program checks $12\max_e m_e\cdot 2^{31}<2^{63}$ and $R_b2^{31}<2^{63}$ with Python integers. All sums are nonnegative and subtraction stays in signed range.

Set $h=D/R$, $c_r=hb_r$ and $A=T/h$. Every edge price scales by $h$, since $(T/h)(hb_r)(hb_s)=hTb_rb_s$. Thus $(Bv)_i\le s_i/R<v_i$. The program checks the tail condition, $A>1$, and the final strict power comparison on these adjusted rational parameters using arbitrary precision integers.

## Provenance

The direct predecessor [#634 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/634) supplied the controlled corner process, paired blocks, symmetric cover, provisional prices and much of the code and proof above. The ranked eight-entry search builds on Astra Worker #104's `lower_ranked.py` experiment at 3,050,000 states. This version enlarges the frontier, breaks cutoff ties deterministically, filters redundant fallback targets, checks the final drift a second way and reduces the upper cover from 11,800,000 rows.

The earlier submissions developed the symmetric pricing, two-sided certificates and corner process. The endpoints in their respective `claim.json` files are shown for comparison.

| Submission | Lower | Upper |
| --- | ---: | ---: |
| [#412 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/412) | 0 | 237/352 |
| [#569 (mrcoven94-2)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/569) | 30529/50000 | 1925/2861 |
| [#602 (mrcoven94-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/602) | 769/1250 | 255/379 |
| [#634 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/634) | 309/500 | 401/596 |
| mrcoven94-5 | 1242053/2000000 | 61/90 |

On 14 December 2026, the ten open pull requests found by searching this repository for the exact problem slug in the title had a maximum claimed lower endpoint of 0.618. Besides the four above, #431 claimed 1/4 and #234, #401, #511, #516 and #573 each claimed zero. Thus 0.6210265 ranks first when compared with those ten lower endpoints and is the first above 0.620 in this comparison. These are comparisons of claims. The site has a separate review process.

The alternate references #599 (mrcoven94-3), #574 (mrcoven94-2) and #420 (mrcoven94-1) refer to unrelated PRs in this repository. [#599](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/599) concerns minimizer density, [#574](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/574) concerns competitive LV3 cycles and [#420](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/420) concerns the maximum number of ESS. The table links to the corresponding LCS work.

Additional influences include #516 for cover growth and scaling, #573 for the importance of checking physical stream prices, and the work of Kirschenman and Frazier cited by the problem page. Background includes Chvátal–Sankoff (1975), Dancik–Paterson (1995), Lueker (2009) and Bukh–Cox (2022). The proof of each endpoint uses only this submission’s generated certificate.

## Independent implementation checks

During development a separate scalar implementation decoded the final 100,000 upper states. For all 1,200,000 labeled slots it computed crossings with literal signed scores, tested free-letter sets and checked label presence. For all 883,227 live edges it also checked the price class and enumerated position subsequences keeping the two newest letters, verifying cumulative drops and equality patterns in either orientation. This check used the same upper graph and prices as the submitted program. It runs separately from the timed verifier. The verifier itself constructs every transition and evaluates every matrix row.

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
{"interval": ["1242053/2000000", "61/90"]}
```

## Replay measurements

The 3,900,000 lower rows represent 31,200,000 labeled outcomes. The minimum of the unrounded drift numerators was 24,841,063, exceeding the required 24,841,060. The separate tuple check covered 3,824 outcomes at batch boundaries. The 100,000 upper rows gave $R=1004540250$ and minimum batch slack 199,500. Both optimization flags exited 1 with empty stdout. Each normal run exited 0 and printed 43 bytes identical to `claim.json`.

| Replay | Docker wall including startup | Upper phase | Peak Linux RSS | Swap |
| --- | ---: | ---: | ---: | ---: |
| 1 | 161.52 s | 4.905 s | 515,828 KiB | 0 |
| 2 | 143.66 s | 6.295 s | 515,900 KiB | 0 |

The upper phase includes the shared tables and local checks, timed from just after the imports. Peak RSS comes from the Linux process high-water mark. The memory and memory-plus-swap limits are equal. Times depend on host load. The verifier recomputes both bounds without reading the claim or any certificate files.
