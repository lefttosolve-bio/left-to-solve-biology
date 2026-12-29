# A fractional backtracking bound for the four-letter LCS constant

For independent uniform words of length $n$ on a four-letter alphabet, write $L_n$ for the length of their longest common subsequence. The verified bound for the limiting mean per letter is $0 \le \gamma_4 < 237/352$, with upper endpoint approximately 0.6732954545. The program reports the closed interval. The upper inequality is strict. The comparison with $456/677$ follows from $160449 < 160512$ after cross multiplication.

This builds on mv2sa-1 (PR #401), mkahugu-1 (PR #234), woud420-2 (candidate #3266) and earlier lower-profile covers. The change is to count a probability distribution on backtracks. Splitting ties permits exchanging the words at every projection. The two newest letters per arm give exact triple costs, leaving room for up to seven older letters per arm. The search revisits projection choices and allows a return to ordinary truncation even if it scored poorly during the initial search.

The exact parameters are $A=349/100$ and $c=(18751844, 17575320, 16649308, 15653565, 15772518)/10^8$ in the pattern order given below.

## A symmetric distribution on optimal paths

Prepend `00` to each word and write $F(i,j)$ for the LCS length of the resulting prefixes of lengths $i,j$. A common initial symbol adds one to the LCS. Indeed, a common subsequence beginning with that symbol can use the two initial positions for its first match, and one beginning differently skips both positions. Thus $F(n+2,n+2)=2+L_n$. By the analogous argument at the end, or by considering the last match, the interior recurrence is

$$F(i,j)=\max\{F(i-1,j),F(i,j-1),F(i-1,j-1)+[X_i=Y_j]\}.$$

Here and below the letter indices refer to the padded words. Boundary values on the axes are zero. In each coordinate a one-step increment belongs to $\{0,1\}$, since deleting the final letter destroys at most one match.

Run the following canonical backtracking rule from $(n+2,n+2)$ until $(2,2)$. If one of the two single deletions preserves the score, use a preserving deletion. When both preserve it, split the path mass equally between them. Otherwise use the diagonal M. In this last case the letters agree and both single predecessors and the diagonal predecessor have score one less. At coordinate 2 with the other coordinate larger, the score is 2 and only deletion in the longer word can preserve it. Thus the path never crosses the anchor. Its forward order has exactly $L_n$ matches. Stop this forward path immediately after its last M, keeping just the empty path if there is no match. Every retained single step has a later M.

The split is important. A deterministic Y-first tie rule would distinguish the roles of the words. Here a single step whose other deletion is proved possible needs only half the usual weight. This permits dividing the state space by exchange of arms while preserving labeled path multiplicities. The proof below accounts for the mass of both the retained and discarded pieces.

## What the two stored profiles mean

At the current cell let $k=F(i,j)$. An arm contains letters $x_0,\ldots,x_{a-1}$ of the first word, newest first, at physical positions $i\ge t_0>\cdots>t_{a-1}\ge1$. The first two are at $i,i-1$. The length is between 2 and 9. With its binary drops $d_0,\ldots,d_{a-1}$ define $S_0=k$ and

$$S_{r+1}=S_r-d_r\le F(t_r-1,j).$$

This inequality at each retained letter, together with $S_0=k$, is the invariant. The other arm uses the analogous bounds with the coordinates interchanged. The anchor has two zeros and drops $(1,1)$ on each arm, so the bounds there are exact. At each step a common alphabet permutation and an exchange of the two arms are allowed. These change only how the same data are named.

To cross this arm by appending $c$ to the other word, set $T_a=S_a$, then, for $r=a-1,\ldots,0$, set

$$T_r=\max\{S_r,T_{r+1},S_{r+1}+[x_r=c]\}.$$

For $r>0$, $T_r$ lower bounds $F(t_{r-1}-1,j+1)$, and $T_0$ lower bounds $F(i,j+1)$. Indeed the old score bound is still available, the next older bound extends by ignoring positions, and a match at $t_r$ after the prefix of length $t_r-1$ is available if $x_r=c$. This works across every gap. Writing $g=T_{r+1}-S_{r+1}$ and $z=\max(d_r,g,[x_r=c])$, the new drop is $z-g$ and the gain is $z-d_r$, both bits by induction from gain zero. The table stores the new drops and the top gain. Padding unused high positions with zero drops and no matches leaves their gain zero.

For each label the verifier tests the following necessary conditions and forms the unprojected successor.

* A single X step crosses the Y arm. Its gain must be zero because the actual score stays $k$. Replace the Y drops by the crossed ones and prepend the new X letter with drop zero. Use the symmetric rule for Y. If the newest crossed drop is zero then deleting that newest letter of the opposite word also preserves $k$, by its physical position and the lower bound. The single step receives factor $1/2$ in this case and 1 otherwise. This factor is always at least the actual backward choice probability.
* An M with symbol $c$ crosses both arms using $c$. Both gains must be zero since neither single predecessor of the new cell has score above $k$. Use the crossed drops and prepend $c$ on each side with drop one, giving top score $k+1$.
* After a single step collect the letters in the initial zero-drop run of each updated arm. Reject if their union is the whole alphabet. For a letter in this union, the prefix just before its occurrence already achieves the current score against the other current prefix. At the next M the pre-match score is still the same. If its symbol was collected, matching the earlier occurrence to the new opposite letter gives an extra unit even with the new same-side letter deleted. That contradicts the forced diagonal.

All these tests precede projection. The prepend operations preserve the invariant because the old cell or crossed single predecessor is the bound just before the new letter.

## Projection witnesses and symmetry

Truncating an arm at any width at least two preserves the bounds before all letters kept. More generally keep a subsequence with indices $r_0=0,r_1=1,r_2,\ldots$ increasing. Put $r_{-1}=-1$ and give letter $r_s$ the drop

$$d'_s=\sum_{h=r_{s-1}+1}^{r_s} d_h.$$

Require each sum to be 0 or 1. The cumulative drops through $s$ now equal the old cumulative drops through $r_s$. Thus the very same bound applies at the same physical letter. The present witnesses allow one internal omission, plus arbitrary truncation. In particular if the omitted bit is one, the next retained bit must have been zero and receives that one.

A stored word is a base-four integer with leading sentinel 1 and newest letter in the low two bits. Its arm code appends nine drop bits. Two such codes occupy separate 32-bit lanes. For normalization, scan one arm and then the other in recency order, naming distinct letters by order of first appearance. Take the smaller of the two codes obtained by trying both arm orders. Equality of normalized keys witnesses an exchange if needed and a single common bijection of letters. Each word fits in 19 bits in storage and 21 bits before trimming. The 9-bit drop fields are packed only after trimming. Search hashes intentionally use arithmetic modulo $2^{64}$ and play no role in verification.

There are twelve separate label slots, even when different labels reach the same state. Starting with a fixed naming at the root, fix one valid projection, exchange and renaming witness for each edge. Given a labeled path, undo its accumulated changes of coordinates at each step. This recovers the original two consumed prefixes and their sequence of operations uniquely. Conversely, any true retained path can be followed from the root by encoding each operation in the current coordinates. The invariant and the checks above guarantee that its slot is present. The exchange symmetry is valid because both arms have identical costs and the backtracking distribution treats them identically. No orbit-size factors are needed.

## From path mass to a strict bound

For each consumed letter let $s$ be the equality pattern of that letter and its preceding two physical letters, in that order from newest to oldest. The two mandatory positions make this exact even after projection. Give the letter cost $c_s$. An M costs $A$ times the product of the two letter costs. A single costs its letter cost times the factor 1 or $1/2$ above. Let $B_{ij}$ sum these weights over the slots from $i$ to $j$.

The verified positive integer vector satisfies $Bv<v$. By nonnegativity $B^\ell v\le v$, so the weight of paths of any given length from the root is at most $C=v_{\rm root}/\min_i v_i$. This argument requires no irreducibility assumption.

For fixed input words, sum over the random backward choices, whose probabilities add to one. In a particular branch, the product of choice probabilities for steps through the last forward M is bounded by the product of the corresponding single-step factors. All discarded steps are singles. For a fixed retained labeled path and fixed completion of its two prefixes to length $n$, the discarded parts are distinct initial histories of the backward random walk stopping at the first forced diagonal, or at the anchor if there is none. Their probability sum is at most one. This also handles an empty retained path. Consequently the contribution of that path to the sum of $A^{L_n}$ times all letter costs, with probabilities of backward choices included, is bounded by its weight times the summed suffix costs. For $b$ letters still to supply, the latter sum is at most $(4\max_s c_s)^b\le1$. The two suffix lengths are fixed by the path.

Under independent uniform words the $4^{-2n}$ probability cancels the factors of 4 in the following expectation. Summing over path lengths therefore gives

$$\mathbb E\left[A^{L_n}\prod_{W\in\{X,Y\}}\prod_{t=3}^{n+2} (4c_{s(W,t)})\right]\le(2n+1)C,$$

where the two products over words are taken separately even when the words coincide. Apply concavity of log. In each arm only the first two windows involve padding. Their expected log contributions are bounded independently of $n$, since all costs are fixed and positive. Every other triple is uniform on 64 words. The patterns $000,001,010,011,012$ occur with counts $f=(4,12,12,12,24)$. Overlap does not matter by linearity of expectation. After division by $n$, the four boundary contributions vanish, as does $\log((2n+1)C)$. The limit exists since concatenating common subsequences gives superadditivity of the expectations and they are bounded above by $n$ (partition into fixed-size blocks and a remainder to get the supremum as the limit). Hence

$$\gamma_4\log A+2\sum_s\frac{f_s}{64}\log(4c_s)\le 0.$$

For $P=\prod_s (4c_s)^{f_s/4}$ this reads $8\gamma_4\log A+\log P\le0$. The final strict comparison is $A^{8p}P^q>1$ using integer cross multiplication. Since $A>1$, it implies $\gamma_4<p/q$. Nonnegativity supplies the lower endpoint.

## Construction and exact checks

The search begins with a short-arm cover. It grows by grouping missing successors by key and estimating their flow from left and right power iterates, with a penalty depending on arm lengths, drops, repetitions and the opposite free prefix. Candidate lookups start with ordinary truncations. A second search tries deleting an internal letter from one arm while retaining the other trimmed arm. Candidates must keep the two newest physical letters on each side. For each slot the search caches alternatives with estimated right-vector coordinate at most $1.002$ times the smallest found. It always keeps the initial truncation available for these slots, even when that estimate is much higher. Four rounds of power iteration and re-selection let a slot switch back. A cached target uses 24 bits for the index and four for the omission code. The source row is stored as a difference from the previous row in its batch, using one or two bytes. After reachability traversal the surviving rows are copied in place in increasing order. The destination of each copy is no later than its source, so no future source is overwritten. Choosing smaller successor coordinates decreases the row sum for that fixed vector. No claim of global optimality or convergence is needed.

The following checks are performed anew in each run.

1. `local_checks()` checks all binary unit cells and tie charges, all $512^2$ crossing inputs against the signed score recurrence, free-prefix lengths and masks, letter match masks, all 24 permutation actions on stored words and the 64 pattern inputs. `backtrack_tests()` computes full LCS tables for all $341^2=116281$ ordered pairs of words of lengths zero through four, tracing every score-preserving tie branch, then samples paths for 25,000 seeded pairs of lengths 10 through 42. These tests supplement the induction.
2. `verify_cover()` checks the anchor, word and drop ranges and all twelve slots of every surviving row. It constructs the required transitions separately from the search enumerator. It checks edge categories, including the half factors, and presence or absence exactly. It uses neither the hash table nor the search's subset lists. For an omission at position $j$, `retained()` sets $b=2^j$, checks that the two bits are not both one, transfers their sum into bit $j$, and shifts the older part by one. The lower word mask $b^2-1$ preserves the newer letters. The permitted widths ensure the next older letter survives. Both assignments of the target widths are tested against normalized keys. This verifies a concrete allowed projection for every edge.
3. `certify()` uses only the proposed vector from floating point. After rounding, it checks every actual coordinate is an integer from 1 through $2^{31}$ and the extra coordinate for missing slots is zero. With $D=10^9$, it sets $m_e=\lceil D w_e\rceil$ for each rational weight, giving absent edges price zero. The check is

$$D v_i-\sum_{e\text{ from }i} m_e v_{t(e)}>0$$

in every row. Before the signed 64-bit products, Python integers check $12\max_e m_e\,2^{31}<2^{63}$ and $D\,2^{31}<2^{63}$. Nonnegativity then bounds each product, partial sum and the magnitude of the subtraction. All label and witness computations fit in their indicated fields. The maximum integer price is 187,518,440. The row-sum bound is 4,832,313,403,181,629,440. The final Jensen test uses exact fractions and unbounded integers. No floating-point tolerance participates in acceptance.

## Observed verification on 12 December 2026

The official `tools/oma.sh check chvatal-sankoff-dna-alphabet` run used the offline, read-only Docker sandbox with one CPU, 2 GiB of memory, Python 3.12 and NumPy 2.2.6. It exited 0 and certified the output `{"interval": ["0", "237/352"]}`. Running `biology_claim.py` on that captured output, the claim and the catalog problem JSON also exited 0 and established the upper target.

| Measurement | Result |
| --- | ---: |
| Sandbox wall time | 350 s |
| Python peak resident memory from Linux getrusage | 1,464,664 KiB (1.397 GiB) |
| Candidate states | 6,100,000 |
| Reachable rows verified | 4,912,508 |
| Present labeled edges | 44,664,265 |
| Edges charged half a single cost | 13,182,318 |
| Edges with an internal omission | 6,158,506 |
| Smallest positive vector coordinate | 28,871,699 |
| Smallest integer row slack | 285,078,716,726 |

The timing, memory and search counts describe this run. A run accepts only after checking its own cover, integer inequalities and strict rational comparison.
