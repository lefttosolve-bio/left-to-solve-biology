# An integer dual certificate for the square lattice at 0.3965

For the nearest-neighbor contact process on the square lattice with rate one for a reset and rate λ per occupied neighbor for occupying a vacant vertex, I get

    793/2000 ≤ λc(ℤ²) ≤ 1.

The new endpoint is the lower one. The upper bound is the published 2/d bound of Holley and Liggett, as recorded in [Liggett's survey, p. 10](https://projecteuclid.org/journals/annals-of-probability/volume-25/issue-1/Stochastic-models-of-interacting-systems/10.1214/aop/1024404276.pdf#page=10).

Run `python3 -I run.py` with NumPy 2.2.6 and assertions enabled. The first stdout line is the certificate in a compact, deterministic recurrence encoding. It gives the window, rational test point, initial nonzero entry, the two repetition counts, step, verification conventions, digest and final integer inequality. For a literal list of the 789,184 stationarity coordinates including a zero placeholder, run `python3 -I run.py --expand` outside the project's output cap. The final line in either case is the interval.

## 1. Linear constraints

Suppose λ = p/q = 793/2000 exceeds the critical rate. Use the nontrivial upper invariant measure ν. It is invariant under lattice symmetries, as is the process started from all ones. Let ρ be its positive one-site density. This standard supercritical implication is the only stochastic existence result used for the lower endpoint. See [Cho, section 1.2](https://arxiv.org/pdf/2505.13609#page=7). Equivalently, without dividing by ρ, the linear argument below forces the density of any symmetric stationary measure to vanish.

Write v(A) for the probability that a finite set A contains an occupied site divided by ρ. Then v(∅)=0, v({0})=1 and

    1 ≤ v(A) ≤ |A|   for nonempty A.

These inequalities follow by containment and the union bound. For A nonempty stationarity gives the equality

    E(A) = q ∑_{x∈A} [v(A−x)−v(A)]
         + p ∑_{x∈A} ∑_{y∼x, y∉A} [v(A+y)−v(A)] = 0.

Here minus and plus mean deletion and insertion of a single site. A reset at x changes the indicator only if x is the only occupied member. For the second term the indicator increases when A is empty of occupied sites and y is occupied. Each incident edge counts separately. Multiplying the generator identity by q/ρ gives exactly E(A).

The finite window consists of one equality for each nonempty subset of any connected set of at most eleven lattice cells, up to translation and the eight symmetries of the square. Use one layer of exterior neighbors for the images under the generator. Each supported set may be translated into the same 13 by 13 window including this padding. This defines a finite cylinder LP. Identifying equal translates and reflected or rotated copies just eliminates equality rows.

## 2. Elimination of all exterior variables

Let F be the family of equality indices, together with ∅ for array indexing. Choose signed integers h(A) and form the sum of h(A) E(A), which must be zero. Collect all coefficients of each distinct exterior set D before applying inequalities. For every such D the program finds distinct i,j in D with

    a = D−i,    b = D−j,    c = D−{i,j}

in F. The choices maximize squared Euclidean separation among all such pairs, breaking ties by keeping the first in increasing lexicographic order of row-index pairs, with sites listed in increasing bit position. This heuristic only affects the quality of the bound. Existence is checked for every D.

Write z for the coefficient of v(D). Use

    z v(D) ≤ z v(a) + max(z,0) [v(b)−v(c)].

For z negative this follows by monotonicity. For z positive the slack divided by z is the probability that both i and j are occupied and c has no occupied site, divided by ρ. In particular these are positivity inequalities of the original cylinder LP. Grouping before choosing the sign allows contributions from different equality rows to cancel.

Denote the resulting coefficient vector on F by R(h), setting its empty coordinate to zero. The final certificate checks the strict inequality

    U = ∑_{A≠∅} max(R(h)_A, |A| R(h)_A) = −1,009,883,698,048 < 0.

Indeed 0 = ∑ h(A) E(A) ≤ ∑ R(h)_A v(A) ≤ U, a contradiction. Thus λ cannot exceed λc. Nothing depends on a claim about criticality at equality.

This gives the full dual vector. The equality multipliers are h(A). The exterior positivity multipliers are |z| on the indicated row for each D. The box multipliers are |R(h)_A| on the upper constraint for positive coefficients and on the lower one for negative coefficients. Other multipliers are zero. With unnormalized probabilities the right side is Uρ.

## 3. Enumeration and exact verification

A translation-normalized set of width w has one bit per site at x + wy. Its code has w shifted left by 56 bits, plus this mask. Use the least code over reflections and interchange of axes. The sum of the two tight side lengths is at most 13, since each new neighboring cell adds at most one to that sum, and taking a subset cannot increase either length. Thus the area is at most 42. The mask fits, and coordinates and squared distances fit signed 16 bits. Decoding repeatedly takes the low set bit. The program checks the re-encoding.

Start with one cell. To get the next level, try every neighbor of each current cell, keeping distinct codes. Every connected set has an ordering with connected prefixes, for example by traversing a spanning tree. Closing the levels downwards by every one-cell deletion now gives the desired F. These construction steps are equivariant under all the identified symmetries. In the generator matrix all individual transitions are retained, including repeated destinations.

| Item | Count |
| --- | ---: |
| Free connected sets of size eleven | 17,073 |
| Nonempty equality rows | 789,183 |
| Deletions including the step to ∅ | 6,302,723 |
| Directed boundary edges over the rows | 17,994,626 |
| Distinct exterior variables | 3,279,786 |
| Positive exterior coefficients | 3,279,594 |
| Negative exterior coefficients | 192 |

The final function `integer` starts again from zero and adds the signed terms of every equality by integer indexed accumulation, including repetitions. It applies the sign rule and computes U in unbounded Python integers. With S = ∑|h(A)| = 1,616,521,056,406 the program checks

    11 (2q + 16p) S < 2^63.

Each row has at most eleven deletions and forty-four neighbor additions. Each deletion contributes at most two q terms and each addition contributes one negative p term and at most three redistributed p terms. This bounds the absolute sum of all increments, including partial sums at one index. All scaled coefficients fit signed 64 bits. The SHA-256 is a reproducibility check and never replaces checking the inequalities.

## 4. Lossless dual encoding

Order the coordinates by the integer codes in section 3, including the empty set at zero. Let e be the singleton coordinate vector. Start at h = 2^45 e. Put d(A) = q |A| + p times the number of directed boundary edges of A, using 1 at the empty placeholder. On each of 400 iterations, compute R(h) by section 2. The first 225 times take u=R(h). The remaining 175 times take

    u = R(h) − e ∑_A R(h)_A.

For every coordinate simultaneously replace

    h(A) ← h(A) + floor((17 u(A) + 10 d(A)) / (20 d(A))).

The empty coordinate remains zero. This recurrence is a compact description of a particular integer vector, not a convergence assumption. It was obtained by trying to balance the coefficients of the interior variables, then moving the remaining imbalance toward the singleton.

The decoder uses NumPy weighted counts for speed. Their inputs and all partial sums are integers. The total magnitude of the grouped birth contributions, even with the three exterior terms, is at most 12·11·S at each step. The program checks that this is less than 2^53, so binary64 additions are exact. The running norm is summed in sixteen blocks, each with fewer than 50,000 entries of magnitude at most 2^46, then combined as Python integers. The same signed 64-bit bound as above is checked at each iteration, the singleton subtraction uses Python integers, and the update tests |u(A)| < 2^58 before multiplying by 17. The final check uses the expanded integers directly.

## Prior work

The approach builds on [Cho's invariant-measure bootstrap](https://arxiv.org/abs/2505.13609), [PR #66](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/66), [PR #74](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/74), [SpicyTrading's PR #108 and board note #464](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/108), and especially [tugayabdulla's PR #194](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/194) and [PR #235](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/235). The latter uses the same union probabilities and subsets of ten-cell polyominoes for 0.393. The changes here are the signed recurrence, direct elimination of every exterior coefficient using two deletions, and an eleven-cell computation regenerated during verification. I also checked [PR #198](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/198) for overlap.
