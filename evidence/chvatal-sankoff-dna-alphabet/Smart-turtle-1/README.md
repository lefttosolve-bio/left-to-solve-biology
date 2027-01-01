# A biased backtracking certificate for the four-letter Chvatal-Sankoff constant

Let $L_n$ be the length of a longest common subsequence of two independent uniform words of length n on four letters. The limit $\gamma_4$ of $\mathbb E L_n/n$ exists by superadditivity and the linear bound. For the [LTS problem](https://lefttosolve.com/biology/p/chvatal-sankoff-dna-alphabet) this submission gives

$$
 309/500 \le \gamma_4 < 0.6727935.
$$

The contribution is the upper bound. The lower endpoint is the unchanged controlled-corner certificate of [mrcoven94-4, #634](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/634). There are stronger lower proposals, including #1045. I build on the [code](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/2e7cd151b147556b85d1e4abd542f1b96f1b981a/evidence/chvatal-sankoff-dna-alphabet/mrcoven94-4/run.py) and [proof](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/2e7cd151b147556b85d1e4abd542f1b96f1b981a/evidence/chvatal-sankoff-dna-alphabet/mrcoven94-4/README.md) there, including the earlier #602 symmetric profile cover, #516 scaling method and #412. The physical-arm issue discussed in #573 and #634 motivates keeping the same triple prices on both streams.

Run python -I run.py with the repository NumPy dependency and assertions enabled. No saved graph, randomness, network, or floating point optimization is used by the certificate. The final line gives the verified rational interval. The program builds 11,800,000 upper states, and checks the inequalities in batches.

## A tie probability that survives exchange of the two arms

Prepend 00 to both words. Write F for the exact padded prefix LCS table. Removing a last symbol decreases F by zero or one. The usual three candidates are the scores after the two possible single deletions and the score after deleting both letters plus their equality indicator. The maximum is F. A common initial letter can start an optimum by moving a first match involving it to the two first positions, or adding that match if neither was used. Thus padding increases the score by two.

Backtrack to (2,2). If exactly one single deletion preserves F, use it. If neither does, take the forced diagonal match. This loses exactly one point and both single deletions would lose one. At a coordinate of length two the score is two, so a deletion into the padding cannot preserve it. If both deletions preserve F, use the following rule.

List the two newest symbols on the arm proposed for deletion, newest first, then the corresponding two on the other arm. Replace distinct symbols by 0,1,2,3 in order of first occurrence. Assign the deletion probability shown below. All omitted patterns have probability one half.

| Pattern | Probability | Pattern after exchanging arms | Probability |
|---|---:|---|---:|
| 0001 | 875/1000 | 0100 | 125/1000 |
| 0010 | 490/1000 | 0111 | 510/1000 |
| 0112 | 595/1000 | 0120 | 405/1000 |

The probabilities sum to one at every actual tie. They are invariant under a common alphabet permutation, and swapping the arms swaps the probabilities. In particular a path may change which physical stream occupies the first slot repeatedly. The probability always refers to the proposed deletion. There is one unit of probability per input. The check enumerates all 256 tuples and all 24 permutations.

Read the backtracking path forwards. Drop the terminal string of singles, retaining all $L_n$ forced matches. An input without a match has an empty retained path. Each retained single has a later match.

## Cover by bounded profiles

The construction of edges is the one in #634. Here are its invariants and how the extra test uses them. At a path cell of score k an arm stores letters $x_r$ at decreasing positions $t_r$, including the two most recent physical positions. Put $S_0=k$ and $S_{r+1}=S_r-d_r$ for its stored drop bits. The value $S_{r+1}$ is a lower bound just before position $t_r$ against the current opposite prefix. Initially both arms are 00 with drops 11.

When appending c to the other arm, set $T_a=S_a$ at depth a and compute towards the newest letter,

$$
 T_r=\max(S_r,T_{r+1},S_{r+1}+[x_r=c]).
$$

The three witnesses are to ignore c, to extend the older bound by ignoring skipped symbols, or to match c at the retained position. Consequently $T_0$ is a lower bound at the new corner and $T_{r+1}$ is valid just before $t_r$. Their successive differences are bits. A positive gain rules out a retained single. Otherwise the growing arm receives c with a zero drop. A zero first drop on the crossed arm proves the score just before its newest letter is at least k. Because the actual new score is k, this is an actual tie. Hence a detected tie may be charged the indicated probability. For every undetected case charge one, which bounds the correct choice probability even if the true table contains a tie.

If the initial runs of zero drops after a single together contain all four letters, the next forced match is impossible. Its symbol is already available on one arm after a prefix achieving k, and could be matched to the new opposite letter without appending the same-side letter, contradicting forcedness. For a match one crosses both arms with the same letter, excluding a positive gain in either off-diagonal cell, and prepends the new letter to both with drop one. The crossed bounds remain valid by ignoring the new same-side letter.

Truncating an older suffix preserves the inequalities. To omit an internal position beyond the newest two, combine its drop with the next older one if the sum is at most one. Every retained cumulative drop is unchanged. Repeated projections, including composition of the state replacements in solve, preserve the two positions used by the tie rule. The checks cover each deletion position and drop mask through length ten. A projected pair is normalized by a common alphabet permutation and a possible arm exchange. Equality of the full packed keys witnesses this equivalence.

Each state has twelve slots, one per operation and letter, even for equal destinations. The program constructs all live edges. A missing key is shortened until an available key is found, with two-letter seed states available at the end. The alternate choices reconstructed for missing slots perform just the permitted omissions and truncations. List packing checks increasing row indices in batches of at most 32,768 and 24-bit destinations. The original word masks, crossings and free-letter tests are checked by local_checks, including all $512^2$ signed crossing cases. The routine adjust checks every live single against its source state, independently recomputing gains, tie flags and triple indices. It replaces the old half-price class only for detected ties. The four-symbol pattern comes from the appended letter, the growing arm's old latest letter, and the opposite arm's latest two. No projected destination participates in the price lookup.

Fix a witness for every projected edge. Following the true history in the current coordinates is possible by these invariants. Conversely the path labels, starting at the padded anchor, determine the two consumed prefixes and the history by undoing the chosen permutations and exchanges. Thus counting the labeled paths does not require orbit multiplicities.

## From weighted paths to an asymptotic upper bound

Use a common price $c_r$ for each appended symbol according to the pattern of that symbol and the previous two, in newest-first order. The five patterns are 000,001,010,011,012. A single edge costs its symbol price times the deletion charge above. A match costs A times the two symbol prices. Let B be the resulting nonnegative weighted matrix with multiplicities. A positive vector satisfying $Bv<v$ bounds the total weight of all paths of each fixed length from the anchor by $C=v_{\rm anchor}/\min v$.

For a fixed pair of completed words and a fixed retained history, the discarded initial part of the backwards path has total probability at most one. These histories stop at the first forced match or the anchor and are disjoint. All further backwards probabilities are bounded by the retained charges. Every retained path fixes its input prefixes. Summing over each missing suffix of length b costs at most $(4\max c_r)^b\le1$. This argument also applies to the empty retained path. Uniform word probabilities cancel the factors of four below. Summing over at most $2n+1$ lengths gives

$$
 \mathbb E\left[A^{L_n}\prod_{W=X,Y}\prod_{i=3}^{n+2}(4c_{r(W,i)})\right]\le(2n+1)C.
$$

Use concavity of log and divide by n. Only the first two triples per stream see padding. All other triples have frequencies $f/16$, with $f=(1,3,3,3,6)$, by counting the 64 ordered triples. Linearity suffices for overlapping windows. Passing to the limit gives

$$
 8\gamma_4\log A + \sum_r f_r\log(4c_r)\le 0.
$$

## Exact computation

Use the original base prices $b=(18937073,16731275,16809111,16731275,15922344)/10^8$, tilt $T=339841/100000$ and scale $D=10^9$. All integer edge weights are ceilings of D times the unscaled rational costs. This is checked independently in certify, including all 75 pattern and triple combinations for biased ties. Graph selection uses the old prices, so a comparison with the unmodified cover is possible. After the graph is fixed, the algorithm changes the tie charges and uses 44 further integer updates with periodic extrapolation. Their only purpose is to propose a positive vector.

For row i let $s_i$ denote the sum of integer weights times destination values. The checker requires positive entries at real states and zero only at the sentinel, whose slots have mark 255. It bounds the vector by $2^{31}$ and checks $12\max(\mathrm{price})2^{31}<2^{63}$ before summation. The scaled iteration also checks its input range before each step. Extrapolation uses signed 64-bit arithmetic on differences of capped entries. All original graph construction and lower-estimate arithmetic use the bounds in #634.

In my local run the final check obtained $R=999920100$ by taking the maximum of $1+\lfloor s_i/v_i\rfloor$ and verifies positive slack. Put $h=D/R$, $c=hb$, $A=T/h$. Every cost scales by h including each match, so $(Bv)_i\le s_i/R<v_i$. The program checks $A>1$, positivity and the suffix constraint. The function upper_scalar verifies the strict final inequality using rational log intervals. Reduce each argument at least one by powers of two to $1\le x\le2$. For $z=(x-1)/(x+1)$, take 24 terms of the positive series for $2\operatorname{atanh}(z)$. The omitted part is between zero and $2z^{49}/(49(1-z^2))$. Use an upper estimate of the weighted sum of $\log(1/(4c_r))$ and a lower estimate of $8\log A$. Round the quotient strictly upwards on the $10^{-10}$ grid.

The local run returned 672792857/1000000000 after about 335 seconds. The filed ceiling 1345587/2000000 allows a small margin for differences in selection among equal keys across NumPy builds. Every run must certify its own output.

For comparison, applying this same logarithm calculation to the multiplier 999936437 of #634 gives 0.6728105838. Keeping its half-and-half charges and applying the same 44 updates on the same graph and starting vector gave multiplier 999933319 and upper bound 0.6728072006 in a separate control run. The new rule improves on both comparisons.

## Lower endpoint

The lower computation and its [controlled-corner proof](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/2e7cd151b147556b85d1e4abd542f1b96f1b981a/evidence/chvatal-sankoff-dna-alphabet/mrcoven94-4/README.md#lower-certificate) are unchanged. It checks a potential inequality on 990,000 states with the action chosen before the next uniform symbol. Telescoping gives twice the expected score at least $309/500$ per reveal up to a bounded initial cost. Pair equal-duration blocks with physical roles reversed. Their mean read lengths agree, and the excess beyond the common mean costs only a sublinear expected score over many independent pairs. This supplies the other endpoint.
