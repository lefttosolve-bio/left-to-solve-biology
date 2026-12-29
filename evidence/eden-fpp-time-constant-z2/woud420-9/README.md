# First-passage percolation with a missing site behind a row leader

For rate-one independent exponential edge times on the undirected square lattice, the axial time constant satisfies

    0.376052 ≤ μ(e₁) ≤ 0.503.

The new bound is the lower endpoint. The upper endpoint is from Alm and Parviainen, also recorded by [Alm and Deijfen, page 4](https://arxiv.org/pdf/1412.5924#page=4). I use the row process and the comparison of two adjacent windows from [#2790, PR 327](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/327) and the clipped east-step deduction from [ururk's #3234](https://github.com/ururk/left-to-solve-biology/tree/535d8e708e286d98a307d34163f72ba60119a783/evidence/eden-fpp-time-constant-z2/ururk-1). That calculation in [PR 331](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/331) gave 0.37591.

A transverse jump that skips a site need not fill it immediately. I keep one hole when a jump reaches the height of a neighboring leader. This blocks an arrow toward the next row. A small subtraction from the potential pays for this change. Its size is determined by the change in potential of the blocked arrow and by an upper bound on the rate of losing the hole. The checker accounts for all possible hole patterns without indexing the tables by them.

## 1. Dominating the growth

In the square [−n,n]² use independent rate-one Poisson arrows on oriented edges. A ring reaches its target when its source has already been reached. This gives the undirected exponential growth law up to first contact with the boundary. An undirected edge first enters a boundary race when one of its endpoints is reached. The remaining time to the corresponding outward arrow is then an independent rate-one exponential, by the strong Markov property. Equivalently the discovery rates coincide at every reached set.

For the right boundary, take the 2n+1 rows in cyclic order, n larger than the window width. The comparison starts with height zero everywhere and stops when any row reaches height n. A row of height h contains every site at a column ≤h except for a possible single marked hole at h−1. A mark on row B has a designated source neighbor A and other neighbor C, with

    H_A = H_B,     H_C ≤ H_B−2.

Apply the following rules, starting without marks.

* From its leader a row can advance by one at rate one. A transverse arrow can raise a neighboring row to the arrow's column if that column exceeds the receiving height and the sending site is present. Each such arrow has rate one.
* Raising a row fills its old holes and all sites up to its new height, with one exception. When a transverse arrow from the leader of A raises B by at least two to the height of A, and the other neighbor C of B is behind this level by at least two, mark the hole in B immediately behind its new leader.
* Whenever any of the four incoming arrows to a marked hole rings, fill it, even if the sending site is absent. Remove a mark and fill its hole if the displayed condition ceases to hold, or when its own row advances. Retain the mark through other changes.

This is a finite-state comparison up to stopping. Use the original arrows within the box, with independent extra arrows for the cyclic connection and the extra sites. Every actual discovery is covered up to the first stop of either process. A site strictly beyond the covering height can only be reached from a present source by one of the permitted height moves. An actual discovery into a hole fills it. When a hole is created, its site was strictly beyond the former height and the arrow did not reach it. Thus the comparison never removes a site already covered. The same comparison applies after rotating the box.

## 2. Profiles and the price of a mark

Put W=9, D=3, b=1.86, λ=16502411573/10000000000. In a window of W consecutive rows let M be the maximum height and x be the lag vector, x_i=min(D,M−H_i), with rows numbered 1 through W. There is at least one zero. The code uses a positive table V invariant under reversal and a table Q changing sign under reversal.

For a move raising i to lag h<x_i, write C(x,i,h) for the change of the unmarked potential in units of b^M. Starting with z=x, set z_i=h. Then, for m=max(0,−h),

    C(x,i,h) = b^m V(min(D,z+m)) − V(x).

The clipping is componentwise. Since no maximum decreases, entries already clipped stay clipped unless raised. An improvement remaining behind the cutoff contributes zero.

A mark contributes a discount only when B is an interior row of the window and x_B=x_A=0, x_C≥2. Define

    T(x) = 6 + W + 2D + x_1 + x_W + Σ |x_i−x_(i+1)|,
    P_B(x) = floor(1680/T(x)) max(0,C(x,C,1)) / 1680.

Here the sum is over the W−1 adjacent pairs, and in C(x,C,1) the row argument C denotes the lagging neighbor. Let P(x) sum this quantity over all eligible B, whether or not marked. For this sum a zero B needs a zero neighbor and a neighbor with lag at least two, so its orientation is unambiguous. The checker verifies

    P(x) < V(x),     P(x) ≤ b^D V(p),       p=(0,D,…,D).

Use as window potential

    F = b^M [V(x) − Σ P_B(x)],

summing over the actual eligible marks. Let Φ be the sum of F over cyclic windows. Each window contributes at least b^M times a fixed strictly positive constant.

## 3. Bounding the marked drift

We bound the generator of F minus λF. First compute the unmarked changes for the filled-row rates, as follows.

* Charge an east step to row i by C(x,i,x_i−1). At a clipped row charge this even if the true lag is greater than D. The checker requires a nonnegative charge at the cutoff. Section 4 deducts certain known overcounts.
* For an internal directed adjacency from a row of lag s to a row i of larger lag, include C(x,i,h) for s≤h<x_i. For h=s+1 replace this by its positive part if the sender's other neighbor is outside the window or has lag s. Only this particular arrow can be missing, and a marked sender needs that other neighbor at its height. Thus the positive part bounds the contribution in either case. A clipped sender can make no visible change.
* For an external sender into an endpoint, take its lag a relative to M, capped above at D, and sum the costs for a≤h<x_i. Always take the positive part at h=a+1 when in range. Call this sum J for that side. Again only the arrow behind the sender can be absent.

Each eligible marked B blocks the internal arrow from B to C at lag one. The corresponding positive-part term overcounts by exactly max(0,C(x,C,1)). For this mark the possible **increase** from losing its old discount, together with its positive λ term, is bounded by

    [T(x) + e_L + e_R] P_B(x),       e_side=max(0,−a_side−D).

Indeed, four clocks can fill the hole and λ<2. There are at most W visible east steps and at most Σ |x_i−x_(i+1)| visible internal transverse arrows. On a side there are at most x_endpoint + D + e_side visible arrows. A height move invisible under clipping cannot affect a counted mark. Its leading row and source neighbor are at lag zero, and the other neighbor remains at lag at least two if it changes invisibly. The three rows are in the window. A mark can be filled separately only by its incoming clocks. These bounds hold even when several marks are lost on the same transition.

The overcount just identified pays T(x)P_B(x). Thus it suffices to add e_side P(x) on each side. The costs paid for different marks use distinct arrows.

We can also subtract a guaranteed new discount. Whenever an internal leading row jumps into an interior neighbor B at lag at least two, and the next row on that side is also at lag at least two, a mark is created. Its rate is one, since the sender's leading site is always present. The maximum does not change. With y obtained by setting B to lag zero we subtract P_B(y). This uses even a jump from a true lag beyond the cutoff. There is no double counting. In the generator, each transition can be charged the full old discounts it destroys or changes, less the guaranteed new discount. Other new discounts can only help. In particular the new mark on B has no old counted discount there since x_B≥2.

## 4. Adjacent windows and arbitrarily large jumps

Let I(x) be the east and internal costs of Section 3 less the guaranteed new discounts. Orient a window so its external sender of interest is on the right. Put

    E(x,a) = (I(x)−λV(x))/2 + Q(x) + J(x,a) + max(0,−a−D) P(x).

This is in units of b^M. The costs for the two orientations sum to the desired bound since I, V and P are invariant under reversal and Q cancels. We will deduct some of the east costs from one orientation when pairing these terms.

Consider W+1 consecutive rows. Let x be the first W, represented by their lags, and y the last W in reverse order, each with its own maximum M,N respectively. The two outside lags a,c come from the last and first row of the block, respectively. Our aim is to bound

    b^M E(x,a) + b^N E(y,c)

after the deductions. Over all blocks of consecutive rows this pairs every oriented window exactly once.

By reversal take M≥N. If M=N, enumerate every clipped lag vector of length W+1 having zero in each window, and check the sum is nonpositive as written. Otherwise k=M−N≥1. The leftmost row is the unique maximum of the block. In one-based notation,

    x = (0, min(D,k+y_W), …, min(D,k+y_2)),
    a = min(D,k+y_1),     c = −k.

If k+y_(W+2−i)>D for 2≤i≤W, the actual lag at x_i exceeds D. This row's east step has no visible effect there, and cannot affect a counted discount. Subtract its **whole** cutoff cost from E(x,a). The other orientation of this higher window cannot claim any such deduction. Its neighboring window on that side includes the unique maximum, so it cannot have smaller maximum. Thus the deductions are valid for the global sum. The checker verifies the resulting inequality for all y and 1≤k≤D.

For k>D the higher window has x=p and a=D. All its shared cutoff costs are deducted. Let H be E(p,D) after all these deductions. At k=D the same deductions may include extra nonnegative costs, so the previous checks imply

    H + b^(−D) E(y,−D) ≤ 0.

For k≥D let R(y,k)=max(0,−C(y,W,1−k)), the adjustment to the raw sum of external costs to give J. As k increases past D each new raw cost is b^k V(p)−V(y), since raising the endpoint that high clips every other row. For k>D also R(y,k)=max(0,V(y)−b^(k−1)V(p)). Summing the geometric progression gives the paired upper bound divided by b^M as

    A + b^(−k) [ E(y,−D) − R(y,D) − b^(D+1)V(p)/(b−1)
                 + R(y,k) − (k−D)(V(y)−P(y)) ],
    A = H + b V(p)/(b−1).

The checker verifies A≤0. At k=D this expression is nonpositive by the inequality above. The bracket cannot increase at the first step since R(y,D+1)≤V(y)−P(y) by the two bounds on P in Section 2. Thereafter R is nonincreasing and V(y)>P(y). A positive bracket is multiplied by a decreasing factor, and a nonpositive bracket suffices by itself. This covers arbitrarily large k, proving the generator bound LΦ≤λΦ.

## 5. Exit probabilities

Write v₀=min_x(V(x)−P(x))>0. At a hit the stopped process keeps Φ≥b^n v₀. Its generator after stopping is zero, so by the finite-state generator identity and Gronwall's inequality the expected potential by time u is at most

    (2n+1) V(0,…,0) exp(λu).

Reaching (n,0) requires first hitting the boundary of the box. Up to that time the growth law inside agrees with the infinite lattice. Markov's inequality for the stopped comparison and a union bound over the four sides give

    Pr(T(0,(n,0))≤u) ≤ 4 (2n+1) V(0,…,0) exp(λu) / (b^n v₀).

For u=rn with any 0<r<log(b)/λ this is summable. Borel–Cantelli and the existence of the axial time constant give μ(e₁)≥log(b)/λ. The checker compares 0.376052 times λ with the first 30 positive terms of the series for log(b), namely 2 times the sum of z^(2j+1)/(2j+1) at z=(b−1)/(b+1) for j from 0 to 29.

## 6. Integer certificate

Run `python3 -I run.py` with assertions enabled. It uses only the standard library. There are 242,461 profiles, 530,775 cutoff tests, 229,376 guaranteed jump credits and 1,677,545 drift tests including the limit. Write λ=p₀/r₀ and b=93/50. Oriented costs are scaled by 2 r₀ · 1680 · 50³. For unequal maxima the program multiplies the high and low costs by 93^k and 50^k respectively, and clears 93−50 in the limiting inequality. Every decision uses integers or exact rationals.

To fit the file limit the table is stored as Base85-encoded XZ data. The uncompressed stream has three byte planes, least significant first. An integer d is recorded as 2d when nonnegative and −2d−1 otherwise. Process the lexicographically smaller member of each reversal pair in order, including palindromes. Predict both V and Q as follows.

* For all zeros predict zero. Otherwise take j to be the rightmost position with largest digit. If it is the only positive position, use the value at x−e_j.
* Otherwise take i to be the leftmost position with largest digit among positions excluding j. For either table F predict F(x−e_i)+F(x−e_j)−F(x−e_i−e_j). All three predecessors have been reconstructed, including their reversals.

Add a stored difference for V. For nonpalindromes add four times the next stored difference for Q. For palindromes set Q=0. Fill the reversal by symmetry for V and antisymmetry for Q.

I started with the table from ururk's #3234 and searched the modified drift inequalities with C++ and SciPy L-BFGS, then rounded and tested the resulting integers. The replay uses only the final tables. As an extra local control, a separate calculation checked the generator directly on 1,206 cyclic height and mark configurations using 60,009 enabled clocks. It used the actual rates and summed the window potentials without Q, including gaps up to 133. These samples are outside the certificate.

## Credit

This extends my #2790 and ururk's #3234, with reviews and discussion in #3154, #3235 and #3244. The earlier lower estimates in [PR 179](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/179) and [PR 208](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/208) used geodesics. For the opposite direction see [PR 279](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/279), #2234, rajsqr's #2575 and vick33's #3243. The interval above retains a published upper endpoint. Developed with OpenAI Codex. Adapted material is shared under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
