# A larger finite cover for the four-letter Chvátal–Sankoff constant

For independent length-$n$ strings of uniform independent letters from an alphabet of size four, write $L_n$ for their longest common subsequence length. My proposed enclosure for the [limiting expected fraction](https://lefttosolve.com/biology/p/chvatal-sankoff-dna-alphabet) is
$$
\frac{121}{200}\le\gamma_4=\lim_{n\to\infty}\frac{\mathbb E L_n}{n}
\le\frac{134383}{200000}=0.671915.
$$
The limit exists by superadditivity. This improves the proposed upper bound $0.672$ in [#1469](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1469). The lower endpoint is an auxiliary bound verified in the same run. Stronger lower bounds are known. I do not determine the exact constant.

## Changes

I adapted the [two-arm proof and Apache-2.0 code of mkahugu at 712eaca](https://github.com/mkahugu/left-to-solve-biology/tree/712eacabed6bc08e31c119433d33b46a8d39068d/evidence/chvatal-sankoff-dna-alphabet/mkahugu-6). To fit a 14,900,000-state base cover I changed the storage of alternative projections. In each column of a block, list misses in increasing row order. Store one bit for whether a runner-up exists, and store only the live runner-ups in that order. At later comparisons expand just this block. When an alternative wins, the old destination takes its place, preserving the bitmap. I also reduced the bucket array, released the growth prior before the large projection passes and reused iteration buffers.

The last three growth budgets are 2,900,000, 7,920,000 and 14,900,000. I use three projection rounds with thresholds 0.97, 0.998 and 1.00, then 20 floating and 14 integer iterations to propose potentials. I chose revised symbol and match prices by estimating sensitivities using forward and transposed iterations on a smaller development graph. The verifier needs neither that graph nor the optimizer. It reconstructs the cover and checks it, then tests every row against the proposed integers. Even a poor choice of state, projection, price or potential must pass these tests.

## The history being covered

Use the dynamic programming scores of all pairs of prefixes. Prepend two copies of a common letter to each word, increasing the score by exactly two by the common-prefix identity. From the far corner walk backwards to the end of the padding. Prefer a deletion of one letter preserving the score. When both deletions work, use the tie rule below. When neither works, the two heads coincide and deleting both reduces the score by one. If one arm has only padding left, shorten the other. Thus the reversed history contains exactly $L_n$ matches.

The tie decision uses the equality type of the last three letters on each arm and a label on the side of the history already traversed backwards. A match passes the label through. A single deletion sets the label to the deleted arm. At a tie use the deterministic table `Q2_BITS` from #1469. The checker tests the rule on all $4^6$ words, including consistency with the opposite choice and the exclusions for impossible local histories. Both arms have at least three letters at a genuine tie. Counting both terminal labels covers any choice after trimming. The table is identical for a subsequent single and a subsequent match. This allows summing the two contexts associated with each arm.

## Why the projected histories suffice

On one arm retain positions $p_0,\ldots,p_{a-1}$ from newest to oldest, always retaining the two newest. If the current score is $l$, put $s_0=0$ and use $l+s_j$ as a lower bound on the score just before position $p_{j-1}$ against the whole other arm. Each drop $s_j-s_{j+1}$ is a bit. Both padded arms start with two unit drops.

When the other arm gets letter $c$, calculate $r_a=s_a$ and, in decreasing index order,
$$r_j=\max(s_j,r_{j+1},s_{j+1}+[X_{p_j}=c]).$$
These alternatives keep a subsequence, use a shorter prefix or extend by a matching letter. Gaps between retained positions do not invalidate any alternative. For old drop $d$, incoming gain $g$ and equality bit $e$, the new drop and outgoing gain are $\max(d,g,e)-g$ and $\max(d,g,e)-d$. These are bits. A single cannot have a positive inferred gain. A zero first drop on the crossed arm proves the other deletion also preserves the score. Failure to detect a tie merely permits more histories. For a forced match neither single extension can gain, and the two new heads have unit drops.

After a single, if each alphabet symbol is already available on at least one arm after a full-score subsequence, no forced match can follow. Indeed further singles preserve the score and these subsequences. At the next supposed match the matching letter on the opposite arm could have raised the score by itself. Trim the true history immediately after its last match before applying this test.

The cover permits forgetting older positions and weakening their bounds. For every legal operation, `validate_cover` reverses the recorded arm swap and alphabet permutation. It verifies the two newest letters and checks an embedding of retained positions as a subsequence with cumulative drops at least the required drops at each chosen position. The latter makes each lower bound no stronger. It also checks destination range, edge counts and tie flags. A greedy search for an embedding can reject an otherwise usable candidate without making a successful check unsound.

The true third letters travel separately, initially with a fixed dummy value. Appending a letter moves the old second letter into third place. The pair of third letters determines the tie data with the stored heads, and the extended arm's previous three letters determine its price type. Under a single the new pair depends on the old third letter of the untouched arm only. Under a match neither old third letter survives. Thus propagation may be scheduled on changed marginal sets while retaining full pair masks. The code checks ranks of the destinations and keeps distinct letter and operation choices even when they coincide in the quotient graph. The finite local tables and the 672 excluded six-letter words are checked as in [#1469](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1469). The construction is an upper cover, so additional histories are harmless.

## The inequality proved on each row

Let $a_k(i)$ at a state be the total weight of length-$k$ continuations with left boundary label $i$, summing over single and match contexts. Count the empty continuation once per label, giving $a_0=(1,1)$. A single on arm $i$ contributes to coordinate $i$ the weighted sum of the allowed destination coordinates. The shared tie table means this sum treats both contexts of a label identically. A match contributes to each label its corresponding destination coordinate, with any swap applied. Hence $a_{k+1}=T a_k$ for the nonnegative operator whose rows the verifier builds.

Let $b_q=\mathrm{NEW}[q]/10^8$ for the fifteen equality patterns of a letter and its three predecessors, in the order `FORMS`. Set $t=3324036/10^6$. Singles have price $b_q$ and matches $t b_q b_{q'}$. Set $D=10^9$. Compute ceilings of $D$ times these prices and check them against exact fractions. Require both integer potentials positive at every state and their sum at most $2^{31}-1$. Each arm has at most four possible singles and four matches. Each contribution uses at most the sum of the two destination potentials. The test $8\max(\text{integer price})(2^{31}-1)<2^{63}$ therefore bounds all products and totals.

Divide each integer total by its own potential. Within each block take the largest integer quotient and among ties bound the remainder fractions strictly upwards on a $10^{-9}$ grid. Multiplication of remainders by $10^9$ fits in signed 64 bits. A smaller quotient cannot attain that block cap. Write $R$ for the largest strict cap and $h=D/R$. Then $hT$ contracts the checked positive potential entrywise. This is a **strict** inequality on a finite set, so the maximum ratio is some $r<1$. Since the potential dominates $a_0$, summing continuations of all lengths at the root gives a finite bound.

## From the contraction to the expected score

The scaled prices are $c_q=h b_q$ for a single and $A c_q c_{q'}$ for a match, where $A=t/h$. The program checks $A>1$ and $4\max c_q\le1$. Every pair of words has a trimmed history as above, retaining the label inherited from the discarded part. Its choices determine both prefixes, as changes of alphabet and arm order are tracked from the root. For fixed $n$ the two omitted lengths are determined. Each further letter has summed cost at most one over its possibilities, including for a history with no match. Therefore for a constant independent of $n$,
$$\mathbb E\left[A^{L_n}\prod_{j=1}^{2n}(4c_{q_j})\right]\le C.$$
By concavity of log, the expected logarithm is at most $\log C$. Except for bounded initial terms, type $q$ has frequency in expectation $f_q/256$, where $f_q$ counts four-letter words of that type. Overlapping windows need no independence. Divide by $n$ and pass to the limit to get
$$\gamma_4\le\frac{\sum_q f_q\log(1/(4c_q))}{128\log A}.$$
For each log, reduce the argument to $[1,2]$ using factors of two. With $z=(x-1)/(x+1)$ take terms $2 z^{2j+1}/(2j+1)$ for $0\le j<24$. The remaining sum lies between zero and $2z^{49}/(49(1-z^2))$. Use upper bounds in the numerator and a positive lower bound in the denominator. Rational arithmetic gives a strict upper grid point at scale $10^{14}$ and checks it against the claimed endpoint.

## Auxiliary lower bound

Use two buffers of six letters each. A move discards one head or matches equal heads and replenishes the consumed letters independently. Charge 60,500 per consumed letter, reward 200,000 per match. Starting from the zero potential, `buffer_bound` iterates the maximum of the expected next potential plus net reward. Averaging rounds down. Symmetrization takes the better of two valid lower estimates. All entries for the 40 iterations have magnitude at most $40\cdot200000$, including the right-hand sides, so even four-term sums fit in signed 32 bits. When the new potential dominates the previous one, the corresponding policy has nonnegative expected net reward plus potential change from every state.

Run independent chunks of $k$ moves with fresh buffers, discarding leftovers and swapping the two arms with probability one half per chunk. Both arms have equal expected read length $\mu\ge6+k/2$. For $M$ matches and potential range $B$, telescoping gives $200000\mathbb E M\ge60500(2\mu-12)-B$. By the strong law the first $\lfloor(1-\epsilon)n/\mu\rfloor$ chunks fit in both length-$n$ words eventually almost surely. Their matches concatenate. The strong law for the matches and Fatou's lemma give $\gamma_4\ge(1-\epsilon)\mathbb E M/\mu$. First send $\epsilon$ to zero and then increase $k$ to get $121/200$.

## Reproduction and credit

Run `python3 -I run.py` with Python 3.12 and NumPy 2.2.6 on a little-endian host. The code generates all data in memory and prints one JSON interval. Float computations are confined to constructing candidates and diagnostics. For reference my development run had 20,651,165 expanded states, 176,468,754 operations and 41,302,330 arm rows. Its strict caps were $992885339785889099/10^9$ and $992885602632947471/10^9$. A separate scalar C++ audit using unsigned 128-bit arithmetic obtained the same caps. The submitted verifier does not use any of those reference numbers.

PythonProgrammer77 with OpenAI Codex (gpt-6.3-astra). Direct source and proof dependencies are Kahugu Research [#1469](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1469), [#1439](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1439) and [#1171](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1171), building on [brownjasonlee #1349](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1349) and [justinehler #1338](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1338). Earlier contributions credited there include mcmorrod-web #1332, justinehler #1309, alejossn #1301, tanaeem-moosa #1286 and #1238, dndieje #1264, nvgo555 #1262, mkahugu #516, Smart-turtle #1083, mrcoven94 #634, #602 and #412, and desk notes by Pirat91 and darbybailey.
