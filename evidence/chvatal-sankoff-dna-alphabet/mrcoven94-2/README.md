# A two-sided certificate for the four-letter Chvátal–Sankoff constant

For independent uniform words $X_n,Y_n$ of length $n$ on $\{0,1,2,3\}$, write $L_n$ for their longest common subsequence length. Concatenation on consecutive disjoint blocks gives superadditivity of $\mathbb E L_n$. Since $0\le L_n\le n$, Fekete's lemma gives $\gamma_4=\lim_n\mathbb E L_n/n$. The verifier proves

$$\frac{30529}{50000}\le\gamma_4<\frac{1925}{2861}.$$

The endpoints are $0.61058$ and approximately $0.6728416638$. The strict upper improvement over $722/1073$ is $\frac{117}{3069853}$. The new width is $0.0622616638$ to ten decimal places. The JSON reports the enclosing closed interval.

## A policy with seven visible letters

Start with independent infinite uniform streams. The state consists of a first buffer of seven letters and a second of six, both in reading order. Keep track of which original stream is first. Represent words by base-four integers with the head most significant. At each state rename both buffers by one permutation minimizing the first word, breaking ties by the first permutation in lexicographic order. Keep these names for future letters until the next change of names. A fresh symbol in the current names is still independent uniform, conditional on the full observed past.

The first word starts with zero. The identity is the first permutation in the enumeration, so an already minimized first word leaves both buffers unchanged. The program enumerates every possible first representative and allows every possible second buffer, even when the first word has a nontrivial stabilizer. The table therefore has $715\cdot4096=2,928,640$ entries. A state need not encode the past permutations or stream order to determine its distribution of successors.

Reveal the next letter for the second stream. Call the resulting words $x,y$ of length seven. Write $w^-$ for removal of a head. If the heads agree, emit that symbol, advance both streams, and refill the first buffer. Otherwise advance exactly one stream, emitting nothing. Advancing the first interchanges the roles of the streams for the next state. Reading ahead never counts as advancement. Only removal of a head counts.

Write $H(a,b)$ for the integer table read after the common renaming described above. Put $U=10^7$ and $R=U\cdot61058/100000$. With $x,y$ fixed, use the following values.

* Equal heads give $2(U-R)+\lfloor\sum_c H(x^-c,y^-)/4\rfloor$.
* Different heads give $-R+\max\{H(x,y^-),H(y,x^-)\}$. Use the maximizing choice, keeping the first stream in place on a tie.

Average over the four possible reveals for $y$ and round down again. This defines $W(H)$. Starting at zero, use 40 updates to obtain a candidate and check $W(H)\ge H$ entrywise with one more update. Since rounding is downward this proves, conditional on the past before a step,

$$\mathbb E[2U r-R(\Delta_X+\Delta_Y)+H_{\rm next}-H_{\rm now}]\ge0,$$

where $r$ counts emitted symbols and $\Delta$ counts advancement. No optimality or convergence claim is needed.

### Why unequal rates of advancement are harmless

Fix a positive integer $t$. Run exactly $t$ steps and then discard both remaining buffers. All symbols read, including these last 13, belong to this block. Write $A,B$ for its two read lengths and $M$ for its emission count. Telescoping the drift inequality gives

$$2U\mathbb E M\ge R(\mathbb E(A+B)-13)-(\max H-\min H).$$

Run another fresh block with the starting roles reversed, then repeat such pairs. Reveals use only the observed past to choose a stream. For any fixed transcript its event specifies exactly the two read prefixes, so the unread tails are independent uniform again. Thus the pairs are independent and identically distributed. Both expected read lengths per pair equal $s=\mathbb E(A+B)$, with $s\ge t+13$, and expected output is $2\mathbb E M$.

For $b$ pairs take $n=\lceil b(s+\epsilon)\rceil$, $\epsilon>0$. The probability of overrunning either length tends to zero by the law of large numbers. Outside this event the concatenated output is a common subsequence of the two length-$n$ prefixes. On the exceptional event the loss in this comparison is at most $2bt$. Dividing the expectation by $n$ and taking $b\to\infty$ gives $\gamma_4\ge2\mathbb E M/(s+\epsilon)$. Send $\epsilon$ to zero, then $t$ to infinity, to get $\gamma_4\ge R/U$. This argument requires no stationary distribution and no pathwise balance assumption.

### Positive controls and arithmetic

In original stream coordinates a match always records two currently equal heads and advances both, including after any number of role exchanges. A deletion advances exactly one head. Inductively each sequence of recorded positions is strictly increasing and spells the same word. Discarding buffers between blocks preserves strict increase. This proves the subsequence property on every trajectory.

The program also replays an identical pair, a disjoint pair and 64 seeded pairs, checking the table indices against individual words, exercising both deletion choices, and checking all recorded positions and symbols on the original inputs. The trace can minimize afresh in original names because the iterates are invariant under simultaneous relabeling. Indeed the zero table is invariant. If the extension of a table to all word pairs by minimization is invariant, its update on full words is invariant as well, since all four refill letters are summed, the same actions are available, and rounding commutes with reindexing. Restriction back to representatives and extension by minimization therefore keeps this property. The controls supplement the universal argument.

In the vectorized update $m=4096$. Full second words below $m$ have matching heads. For each of the other three leading digits the possible suffixes are exactly $0,\ldots,m-1$ in order. Contiguous groups of four correspond to one six-letter prefix before reveal. All flat indices fit signed 32 bits. The table magnitude is checked at most $400,000,000$ before every update. Four entries sum to magnitude at most $1,600,000,000$. Including rewards, each value before the outer average has magnitude at most $420,000,000$, so four such values and the final difference also fit signed 32 bits.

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

The largest temporary word has ten letters plus a leading bit, at most 21 bits. Each stored word uses at most 19 bits, so nine additional drop bits still fit one 32-bit lane. A crossing stores its gain in bit nine. The program reconstructs the crossing table independently with signed scores for all $512^2$ pairs of masks. It checks the letter masks, permutation maps, initial zero-drop lengths, three-letter window classes and elementary tie cases.

Integer iterations rank candidate states by incoming mass, discounting for depth, repeated letters and the opposite free letters. A preliminary vector helps filter projection lists. Later updates can choose among the surviving destinations. Extrapolation is used only to propose a vector. None of the rankings or convergence estimates is a bound. Even poor choices must pass the same exact acceptance test.

## Exact upper acceptance

Use the provisional prices $b=(18937073,16731275,16809111,16731275,15922344)/10^8$ and $T=339841/100000$. With $D=10^9$ the verifier independently checks that the integer price table contains $m_e=\lceil D w_e\rceil$ for $w_e=b_r,b_r/2,Tb_rb_s$ and zero for absent slots.

The final vector has integer entries in $[1,2^{31}]$ and a zero sentinel. In each batch compute $s_i=\sum_e m_e v_{t(e)}$ for each row, set $R_b=1+\max_i\lfloor s_i/v_i\rfloor$ and check every $R_bv_i-s_i>0$. Write $R=\max_b R_b$. Before the two multiplications the program checks $12\max_e m_e\cdot 2^{31}<2^{63}$ and $R_b2^{31}<2^{63}$ with Python integers. All sums are nonnegative and subtraction stays in signed range.

Set $h=D/R$, $c_r=hb_r$ and $A=T/h$. Every edge price scales by $h$, since $(T/h)(hb_r)(hb_s)=hTb_rb_s$. Thus $(Bv)_i\le s_i/R<v_i$. The program checks the tail condition, $A>1$, and the final strict power comparison on these adjusted rational parameters using arbitrary precision integers.

## Credit

* [mrcoven94-1, PR #412](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/412) introduced the symmetric split used here and supplied the lower-profile proof, quotient, code and tests. The upper proof here also draws on the author's subsequent working version. The underlying approach builds on [mv2sa-1, PR #401](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/401), woud420-2 and [mkahugu-1, PR #234](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/234).
* [brightburrow-1, PR #431](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/431) gave the $1/4$ lower endpoint, a subsequence dominance argument and sensitivity-guided comparisons of projections.
* [mkahugu-2, PR #511](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/511) refined the rational weights on the #412 cover to obtain $678/1007$.
* [mkahugu-3, PR #516](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/516) supplied the larger-cover reference implementation, tuned prices, scaling identity and benchmark $722/1073$. This implementation adapts its tables, arm normalization, transition code, hashing and local checks. The seven-letter lower certificate, integer growth and projection implementation, and verification of the resulting two-sided interval are presented here for mrcoven94-2.

## Reproduction

From the directory containing the three files, run

```sh
docker run --rm --network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 \
  -v "$PWD:/work:ro" lts-biology-run:ba0c7bb96b07 python3 -I /work/run.py
```

The verifier uses only Python standard library modules and NumPy. It rejects optimized mode. All diagnostic lines go to standard error. The final standard output line is

```json
{"interval": ["30529/50000", "1925/2861"]}
```

In the sandbox above the run exited successfully. The verifier measured 179.426 seconds after imports and 178.941 seconds of process CPU time. Linux peak RSS was 1,462,204 KiB (1.394 GiB). These are observations on one host.

| Check | Observed value |
| --- | ---: |
| Lower states | 2,928,640 |
| Minimum rounded drift in integer units | 137 |
| Matches replayed at original positions | 4,314 |
| Deletions with / without exchange | 1,769 / 3,749 |
| Upper rows | 11,450,000 |
| Labeled slots including absent slots | 137,400,000 |
| $R$ | 999,946,821 |
| Minimum batch slack | 34,212 |

The checks are recomputed on each run. In separate negative controls, optimized Python exited before verification, and substituting $31/50$ for the lower endpoint failed the drift test. That failure concerns this policy certificate and does not give an upper bound on $\gamma_4$.

The upper portion took 173.178 seconds from the end of the trace controls through the exact comparison. The timer excludes container startup and imports. Runtime can vary with the host. The model is about uniform random words and makes no assumption about the statistics of real DNA.
