# Adaptive reveals and a weighted cover for four-letter LCS

For independent uniform words $X_n,Y_n$ of length $n$ on $\{0,1,2,3\}$, let $L_n$ be their longest common subsequence length. Concatenating optimal subsequences from consecutive disjoint blocks gives superadditivity of $\mathbb E L_n$. Since $0\le L_n\le n$, Fekete's lemma gives $\gamma_4=\lim_n \mathbb E L_n/n$.

The certified interval is

$$\frac{769}{1250}\le\gamma_4<\frac{255}{379}.$$

The endpoints are 0.6152 and approximately 0.672823219. The JSON reports the enclosing closed interval. The new lower construction sometimes uses nine letters on each side while keeping only eight and seven in the state. The upper construction retains the symmetric prices of the earlier certificate, with further integer iteration and a tighter rational comparison. It does not reach 267/400.

## A finite policy with extra reveals

Start with independent infinite streams and two buffers $x=x_0\ldots x_7$ and $y=y_0\ldots y_6$. The order of the streams may change. Every new reveal is independent uniform given the transcript so far. A deletion removes a head. A match emits a common head and removes both heads. At the end of a decision the buffers have lengths eight and seven again. An exchange of roles changes no physical positions.

Write $H(x,y)$ for the integer potential. Use $U=10^6$, $R=615200$ and $G=2(U-R)$. A deletion scores $-R$ and a match scores $G$. Values below include the continuation potential. Average over fresh letters where they occur. Rounding any average down gives a valid lower estimate. The symbol $s^-$ drops the first letter of $s$, and $s^{--}$ drops the first two. Juxtaposition denotes concatenation.

First compute the ordinary value $B(x,y)$.

* If $x_0=y_0$, take the match and refill with independent $a,b$. The value is $G+\mathbb E H(x^-a,y^-b)$.
* Otherwise reveal $b$ and put $v=yb$. The value is
  $$-R+\mathbb E_b\max\{H(x,v^-),H(v,x^-)\}.$$
  Delete the head giving the better result after seeing $b$. The second choice exchanges roles.

For different heads let $P$ mean $x_0=y_1$ and $Q$ mean $x_1=y_0$. Compare $B$ with the applicable option below before making any new reveal. A reference to $B$ inside an option always uses the original calculation without the upgrades. Each maximum inside an expectation is taken only after its conditioning letters are known.

### Both P and Q

Use the value

$$G+\mathbb E_{a,b} B(x^-a,y^-b).$$

This formula does not require matching unequal heads. In the shifted buffers the heads are different, so the ordinary calculation reveals one more letter of the second stream and selects a deletion. If it deletes the shifted first head, delete $x_0$ and match $x_1$ to $y_0$ in the original buffers. If it deletes the shifted second head, delete $y_0$ and match $x_0$ to $y_1$. The resulting buffers agree exactly with the shifted calculation, including any exchange. Each action scores $G-R$. The revealed letters occupy ordinary buffer positions whichever choice wins.

### Only P

Reveal the ninth letter $a$ of the first stream, set $u=x^-a$ and use

$$-R+\mathbb E_a\max\{B(u,y),\ G+\mathbb E_{b,c}H(u,y^{--}bc)\}.$$

The first choice deletes $x_0$ and runs the ordinary decision, which starts with a mismatch. The second deletes $y_0$ and matches $x_0$ to $y_1$. Its two refills $b,c$ are unseen when choosing between branches.

### Only Q

Reveal two letters $b,c$ of the second stream, putting $v=y^-bc$. Use

$$-R+\mathbb E_{b,c}\max\{G+\mathbb E_a H(v,x^{--}a),\ -R+\max\{H(x,v^-),H(v,x^-)\}\}.$$

The first choice deletes $x_0$, matches $x_1$ to $y_0$, exchanges roles and refills. The second deletes $y_0$ and then deletes either head of $x,v$. The two already observed new letters remain in the buffers in both cases.

With neither condition use $B$ alone. These options never forget a letter in order to sample its replacement. A step emits at most one match and advances by at least one and at most three letters in total. Matched positions strictly increase in both original streams, including through role exchanges.

### Integer layout and checks

Read base-four digits with the head most significant. Minimize the first seven digits of the eight-letter buffer over all 24 permutations, breaking ties by permutation enumeration order. Relabel all visible letters by that same permutation. Future uniform letters can be sampled directly in these names. The code keeps every eighth letter and every second buffer, including redundant representatives when some symbols do not occur in the first seven. There are $715\cdot4\cdot 16384=46,858,240$ states. Their first head is zero and their next digit is zero or one.

For seven-digit $u,v$, the function $\mathrm{loc}(u,v)$ encodes the minimized prefix index and the relabeled second word as $m i+v'$ with $m=4^7$. Inserting the transformed eighth digit $e$ changes this to $(4i+e)m+v'$. The identity permutation comes first, so representatives can keep their names. When roles change the code applies the new permutation to both streams. If a refill digit is averaged over all four choices it can equivalently be enumerated after this permutation.

* Write $d=m/4$. Columns below $d$ have matching heads. The table indexed by `mat` sums over the four adjacent first rows and four adjacent last digits of the second word, then divides by 16. These are the two match refills.
* For mismatches `swap` inserts the observed eighth digit of $yb$ after renaming. Each row has three groups of $m$ full words $yb$, in increasing order. The two arguments of `maximum` implement the two possible single deletions. Summing groups of four and dividing by four averages over $b$.
* For only $Q$, the same $3m$ words represent $v$ starting with a nonzero digit. This applies to rows with $x_1=1$ and second words starting with 1 followed by a nonzero digit. Index `ix` replaces the second buffer of `swap` by its six-digit suffix in a table averaged over the last digit. Indeed for $s=im+t$ it gives $id+(t\bmod d)$. The other branch uses the existing two-way maximum. Summing 16 adjacent entries averages over $b,c$.
* For only $P$, the second word starts with a nonzero $j$ followed by zero and $x_1\ne j$. The two index arrays in `peek` refer to the ordinary table and a potential averaged over the last two digits of the second word. The row offset enumerates $a$ in the new names. The nested downward rounding is conservative.
* For both conditions the relevant rows have $x_1=1$, and the second word begins with 10. Its six-digit suffix is the first quarter of the possible suffix codes used by `mat`. The match averaging calculation now acts on $B$. All upgrades read the original ordinary values before any replacement.

Starting from zero, 41 updates propose $H$. The 42nd computes $W$ and checks $W-H\ge0$ everywhere. Signed right shifts implement division by powers of two rounded toward minus infinity. Before each update all potential magnitudes are checked at most $10^8$. Every individual continuation with charges has magnitude at most $10^8+3U$. Even a sum of 16 such terms fits signed 32 bits, as does the final difference. Indices and permutation codes also fit. This is a finite drift certificate, with no stationarity or convergence assumption. For the selected actions, conditional on the past just before a decision,

$$\mathbb E[2U r-R(\Delta_X+\Delta_Y)+H_{\rm next}-H_{\rm now}]\ge0,$$

where $r$ counts emitted symbols and $\Delta$ counts head advances in the original streams.

## Passing from the policy to equal word lengths

Fix $t$ and run exactly $t$ decisions. Discard the final buffers and include all 15 remaining letters in the block's read lengths $A,B$. For the emission count $M$, telescoping gives

$$2U\mathbb E M\ge R(\mathbb E(A+B)-15)-(\max H-\min H).$$

Every transcript fixes only prefixes of the two streams. Its unread tails remain independent uniform. Run a second fresh block with starting roles reversed, then repeat such pairs independently. Both expected read lengths per pair are $s=\mathbb E(A+B)\ge t+15$, and the expected emission count per pair is $2\mathbb E M$.

For $b$ pairs take $n=\lceil b(s+\epsilon)\rceil$ with $\epsilon>0$. By the law of large numbers the probability of overrunning either length tends to zero. Otherwise the concatenated output is a common subsequence of the length-$n$ prefixes. On the exceptional event the loss in this comparison is at most $2bt$. Divide the expectation by $n$ and let $b$ grow to get $\gamma_4\ge 2\mathbb E M/(s+\epsilon)$. Send $\epsilon$ to zero and then $t$ to infinity. The fixed buffer cost and potential range vanish after division by $s$, giving the lower endpoint $R/U$.

## Why the upper prices are shared

The supplied #573 implementation splits ties equally and takes the minimum over the two arm orders in `key`. Its separate price arrays therefore attach to current slots. The slot of a physical word can change. For example, start at the 00 anchor and append 1 to the first word only. The normalized two-letter arms have word codes 16 and 17 with drops 3 and 2. They have exchanged roles. On a subsequent match of 2 the physical patterns are 012 and 011, whereas the charged patterns in slot order are 011 and 012. With #573's price numerators the latter product is $18427601\cdot14298801=263492599606401$, smaller than $18965083\cdot14404901=273190143071783$. This prefix occurs for the input words 12 and 20 after dropping the final unmatched 0 in backtracking.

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

The largest temporary word has ten letters plus a leading bit, at most 21 bits. Each stored word uses at most 19 bits, so nine additional drop bits still fit one 32-bit lane. A crossing stores its gain in bit nine. The program reconstructs the crossing table independently with signed scores for all $512^2$ pairs of masks. It checks the letter masks, permutation maps, initial zero-drop lengths, three-letter window classes and elementary tie cases.

Integer iterations rank candidate states by incoming mass, discounting for depth, repeated letters and the opposite free letters. A preliminary vector helps filter projection lists. Later updates can choose among the surviving destinations. Extrapolation is used only to propose a vector. None of the rankings or convergence estimates is a bound. Even poor choices must pass the same exact acceptance test.

## Exact upper acceptance

Use the provisional prices $b=(18937073,16731275,16809111,16731275,15922344)/10^8$ and $T=339841/100000$. With $D=10^9$ the verifier independently checks that the integer price table contains $m_e=\lceil D w_e\rceil$ for $w_e=b_r,b_r/2,Tb_rb_s$ and zero for absent slots.

The final vector has integer entries in $[1,2^{31}]$ and a zero sentinel. In each batch compute $s_i=\sum_e m_e v_{t(e)}$ for each row, set $R_b=1+\max_i\lfloor s_i/v_i\rfloor$ and check every $R_bv_i-s_i>0$. Write $R=\max_b R_b$. Before the two multiplications the program checks $12\max_e m_e\cdot 2^{31}<2^{63}$ and $R_b2^{31}<2^{63}$ with Python integers. All sums are nonnegative and subtraction stays in signed range.

Set $h=D/R$, $c_r=hb_r$ and $A=T/h$. Every edge price scales by $h$, since $(T/h)(hb_r)(hb_s)=hTb_rb_s$. Thus $(Bv)_i\le s_i/R<v_i$. The program checks the tail condition, $A>1$, and the final strict power comparison on these adjusted rational parameters using arbitrary precision integers.

## Credit and scope

* #573 (nerd27dk-1) motivated checking the identity of the two arms when tuning separate prices. The example above explains the decision to retain equal prices.
* #569 (mrcoven94-2) and the associated local seven-letter implementation supplied the starting point for the drift argument, integer cover, verification code and much of the upper proof. The adaptive options, larger state representation and lower computation here extend that work.
* #412 (mrcoven94-1) supplied symmetric splitting, the quotient and the profile argument. The local #516 reference (identified in its files as mkahugu-3) supplied larger-cover methods, price tuning and the scaling identity. Earlier contributions include #511 (mkahugu-2), #431 (brightburrow-1), #401 (mv2sa-1), woud420-2 and #234 (mkahugu-1).
* Additional acknowledgments from the problem history include #516 (brandon-p-davis-2), #241 (chambersmason-1), #160 (brandon-p-davis-1) and #72 (sobrien032-9). The supplied materials use different attributions for #516, so both are recorded here.
* Related work includes Kirschenman (2026), Lueker (2009) and Kiwi–Loebl–Matoušek (2005). The verification above does not assume any numerical bound from those works.

The model concerns two independent uniform random words. It does not model the statistics of biological sequences.

## Reproduction

Run from the directory containing just the three submission files.

```sh
docker run --rm --network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 \
  -v "$PWD:/work:ro" -w /work lts-biology-run:ba0c7bb96b07 python3 -I run.py
```

The verifier uses Python 3.12 standard library modules and NumPy. It performs no floating-point search or floating-point acceptance tests. The optimizer flags `-O` and `-OO` both exit with status 1. The last stdout line on success is

```json
{"interval": ["769/1250", "255/379"]}
```

## Additional checks during development

A separate implementation with tuples and explicit enumeration of fresh letters checked the update at buffer lengths five and four on all 15,360 states after eight iterations. It used one floor for the 16-way average of the last two second-stream digits in the option for $P$ alone. The vectorized version rounds down twice there. The vectorized values were equal to or one unit below the enumerated values. In a 35,000-row upper test a scalar implementation checked 61,098 live edges among 84,060 slots for presence, prices and valid projected destinations. These small tests supplement the argument. The full drift and row inequalities are recomputed by the submitted verifier.

## Full offline run

The full command above exited 0. Wall time including startup was 414.32 seconds, above the 380-second target. The internal timer from just after imports measured 413.470 seconds, with 389.763 seconds of process CPU time and peak Linux RSS of 1,460,192 KiB (about 1.39 GiB). The container had zero swap allowance and reported zero swap usage. Runtime depends on the host.

| Quantity | Result |
| --- | ---: |
| Lower states | 46,858,240 |
| Minimum integer drift | 116 |
| Upper rows | 11,450,000 |
| Upper slots including absent edges | 137,400,000 |
| Maximum row multiplier $R$ | 999,943,932 |
| Minimum batch slack | 1,961 |

These values describe the observed run. Each execution recomputes the two tests.
