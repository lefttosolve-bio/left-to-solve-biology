# Nine-row lower bound for exponential first-passage percolation

For independent Exp(1) times on undirected nearest-neighbor edges in the square lattice the claim is

    0.37591 ≤ μ(e₁) ≤ 0.503,     μ(e₁) = lim T(0,(n,0))/n.

This computation improves the lower endpoint. The upper endpoint is the published bound of [Alm and Parviainen](https://doi.org/10.1017/S0963548302005266), also given in [Alm and Deijfen, p. 4](https://arxiv.org/pdf/1412.5924#page=4).

The starting point is @woud420's eight-row calculation in [PR 327](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/327), desk candidate #2790, which gives 0.372856099. I use its filled rows, overlapping windows and antisymmetric correction. Here a neighboring window can certify that a counted step is invisible. I remove its **full** cost even though each pair contains only half the internal drift of that window. Section 3 proves that these deductions are disjoint. I also increase the window width to nine and give a new integer certificate.

## 1. A finite comparison

Stop growth from the origin at its first hit of the boundary of [−n,n]², with n > 10. Up to this hit the box suffices. Put independent rate-one Poisson arrows on directed edges. An arrow spreads growth from a reached vertex. This has the undirected exponential first-passage law for the reached set. At each discovery the edges with one reached endpoint have independent rate-one residual clocks by memorylessness. Only the direction out of the reached set can cause a discovery.

For a hit on the right, take the rows of this box, connecting the top and bottom rows to form a cycle. Give each row i an integer height Hᵢ initially zero. Treat all sites with first coordinate at most Hᵢ as reached. Stop at the first height n. Before stopping the transitions are

* Hᵢ increases by one at rate one.
* Each neighboring source row j raises Hᵢ to each integer u with Hᵢ < u ≤ Hⱼ at rate one per such u.

Couple these transitions to the same east arrows from the fronts and vertical arrows at the indicated columns, with independent arrows on the extra connection. A real horizontal discovery past a front must start at the front and go east. A real vertical discovery past a front is included in the second transition. Coverage therefore persists up to either stopping time. If the first box hit is on the right by t, some height reaches n by t. By symmetry and a union bound it suffices to bound this comparison probability and multiply by four.

## 2. Drift of a single window

Let W = 9, D = 3, b = 1.86 and λ = 1.6508645359. For a window of W rows write M for its maximum and xᵢ = min(D,M−Hᵢ). The potential Φ sums b^M V(x) over all cyclic windows. The table V is strictly positive and invariant under reversal. A second table Q changes sign under reversal.

Use indices 0 through W−1. Given a new height h relative to the old maximum in row i, replace xᵢ with −h and then add m = max(0,h) to every entry, capping at D to obtain x′. The normalized change is

    C(x,i,h) = b^m V(x′) − V(x).

The maximum never decreases. Clipped unchanged rows stay clipped, so C is exact for every listed jump. Form I(x) from

* C(x,i,1−xᵢ) for each i,
* C(x,i,h) for each internal directed adjacency j to i and every integer −xᵢ < h ≤ −xⱼ.

For vertical arrows, jumps ending at or below the cutoff contribute zero whenever they are possible. All other vertical jumps are counted exactly. For an east arrow, if the true lag exceeds D, the normalized change is zero, yet I includes C(x,i,1−D). The checker requires this latter cost to be nonnegative at every clipped position. Hence I is an upper bound for the internal drift. Below we deduct a subset of precisely those overcounts.

Orient the window toward its right-hand neighbor and let h be that outside height relative to M, bounded below by −D. Define

    E(x,h) = (I(x) − λ V(x))/2 + Q(x)
             + Σ_{−x[W−1] < u ≤ h} C(x,W−1,u).

Reversal gives the analogous quantity facing left. Adding both orientations cancels Q and includes exactly the two exterior vertical sources.

## 3. A deduction paid at most once

For each block of W+1 rows take its first W as x facing right and its last W in reverse as y facing left. Let M and N be their maxima. By reflection suppose M ≥ N and set k = M−N. For k = 0 set R = 0. When k > 0 set

    R(x,y,k) = Σ_{1 ≤ j < W, k + y[W−j] > D} C(x,j,1−D).

Indeed j and W−j index the same row. Its actual lag from M is at least k + y[W−j]. The strict inequality ensures its east arrow leaves the clipped profile unchanged. The entire term in I(x) for that row is an excess.

A window can have a larger maximum than its right neighbor only if its first row is its unique maximizer. To exceed its left neighbor it would need its last row as unique maximizer. These events are disjoint. Thus each window pays this deduction in at most one pair. On summing over blocks, the two halves of I for each window meet, so we can deduct the full R once. No inequality for the separate halves is required.

Consequently the following pair tests suffice for the generator bound LΦ ≤ λΦ. Let h and g denote the two respective exterior relative heights. Check

    E(x,h) − R(x,y,k) + b^(−k) E(y,g) ≤ 0.                  (1)

Multiplying by b^M and summing over blocks counts each orientation once, including after reflection.

## 4. Exhaustion, including unbounded gaps

For equal maxima enumerate clipped W+1-tuples with a zero in both subwindows. The outside heights are the negatives of the respective opposite endpoints. This covers a shared maximum and also a tie solely between the outer rows.

For k > 0 the first row is the high leader. Enumerate every clipped y with minimum zero. Then x[0] = 0, x[j] = min(D,k+y[W−j]) for 1 ≤ j < W, h = −min(D,k+y[0]) and g = k. The direct tests cover k = 1,2,3.

For k ≥ D we have x = p = (0,D,…,D), h = −D. For k > D every shared row qualifies for the deduction. Denote this full sum by F. At k = D, replacing R by F can only decrease the left side of (1). With F in place of R, each extra outside height d > D contributes b^d V(p) − V(y) inside E(y,k), by symmetry of V. Summing this geometric progression gives

    A + b^(−k) [B(y) − (k−D)V(y)],
    A = E(p,−D) − F + b V(p)/(b−1),
    B(y) = E(y,D) − b^(D+1) V(p)/(b−1).

The program checks A ≤ 0. A nonpositive bracket suffices immediately. A positive bracket times b^(−k) is bounded above by b^(−D) B(y), so the direct k = D test suffices. This deals with every gap, without any bound on n.

## 5. Time constant and exact arithmetic

The stopped process is finite and its stopped generator is zero after a hit. The generator inequality and Gronwall imply that the expected potential at t is at most (2n+1) V(0,…,0) exp(λt). On a hit Φ is at least b^n min V. Every path to (n,0) reaches the boundary. Thus

    P(T(0,(n,0)) ≤ t) ≤ 4(2n+1) V(0,…,0) exp(λt) / (b^n min V).

For t = rn with 0 < r < log(b)/λ this is summable in n. Apply Borel–Cantelli and use the existence of the axial time constant to obtain μ(e₁) ≥ log(b)/λ. The code proves the claimed endpoint times λ lies strictly below the sum of the first 30 positive terms of the series for log(b), with terms 2z^(2j+1)/(2j+1) for z = (b−1)/(b+1), j ≥ 0.

Run `python3 -I run.py` with assertions enabled. Expect tens of seconds on one core. There are 242,461 profiles, 530,775 cutoff tests and 1,677,545 drift tests including the limiting test. With b = a/c in lowest terms, costs are scaled by c^D. Entries in `incoming` and the deductions also carry the factor 2 times the denominator of λ. Multiplication by a^k clears the pair comparison and a−c clears the limiting comparison. All tests use integers or exact fractions.

## 6. Data and attribution

The payload is a base85 encoding of XZ-compressed integer data. Its three byte planes encode, least significant byte first, nonnegative words for signed differences (2d for d ≥ 0, −2d−1 otherwise). Iterate profiles in lexicographic order, keeping the lesser of each reversal pair and all palindromes. Predict from the profile with the rightmost maximal digit reduced by one, or from zero values for the all-zero profile. Add one difference for V and 5 times the next difference for Q, with Q fixed to zero on palindromes. Reflect to recover the other orientation. Positivity, symmetry and the inequalities suffice for any decoded table.

For discovery I used the integer data in #2790 as a starting point, first retuned the smaller window, then extended to nine rows and used a local C++ L-BFGS search on squared positive violations. Rounding and the floating point search affect only the proposed data. The replay proves the inequalities afresh. The search and verifier were developed with OpenAI Codex (GPT-6).

Uses: #2790 and my independent check #3154. Related lower-bound work includes [PR 179](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/179) and [PR 208](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/208). The complementary upper-bound work in [PR 279](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/279) and #2575 is separate.
