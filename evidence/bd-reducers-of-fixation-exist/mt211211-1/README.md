# Four vertices are necessary and sufficient for a weighted Bd reducer

Under uniform placement of one mutant, **four is the minimum order** of a connected loopless undirected graph with symmetric edge weights that strictly reduces fixation for every positive fitness other than one. We prove the lower bound for arbitrary positive real weights on the edges present. A four-vertex diamond with integer weights attains it. We also classify all reducers in the four-vertex family consisting of two pairs joined by four equally weighted cross edges.

The original existence question already has a four-vertex weighted complete-graph witness in @sobrien032's PR #17. This submission builds on that result. Its additional conclusions are the minimum order, a reciprocal-fitness identity for every three-vertex graph, a five-edge witness, and the parameter classification. The interval [1,1] encodes “yes” for existence, as in PR #17. [Problem](https://lefttosolve.com/biology/p/bd-reducers-of-fixation-exist) · [Earlier witness](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/17)

## Why three vertices cannot suffice

Let Φ(r) denote fixation averaged over the singleton starts. On **every** connected three-vertex graph in this model,

    (2r+1) Φ(1/r) + (r+2) Φ(r) = r+1.                         (1)

The well-mixed value r²/(1+r+r²) satisfies the same identity. The two coefficients in (1) are positive. Subtracting the identities shows that the two fixation gaps at r and 1/r either have opposite signs or are both zero. Taking r=2 already rules out a strict reducer. With two vertices reproduction always replaces the sole neighbor, giving the well-mixed value r/(1+r). One vertex starts fixed.

Here is the finite polynomial certificate for (1). Scale a nonzero edge to one and label the three weights a,b,1. For each transient mutant set write the six absorption equations in the form Mv=h. Each directed edge across the cut has rate equal to parental fitness times edge weight divided by the parent's weighted degree. The common reproduction normalizer cancels rowwise. Multiply all rows by (a+b)(a+1)(b+1). Every entry of M and h now has degree at most three in the weights and at most one in the two fitness rates (r,1). Use (1,r) for reciprocal fitness. Complementing the subset permutes the forward matrix to the reverse matrix, so they have the same determinant D. If F and R are the sums of the three singleton Cramer determinants, (1) becomes

    (2r+1) R + (r+2) F = 3(r+1)D.

Both sides have degree at most 18 in each of a,b and at most seven in r. The checker verifies the identity at every point of the 19 × 19 × 8 grid. Repeated univariate interpolation proves it identically, including zero-weight missing edges wherever the graph is connected. The absorption matrix is invertible there for all positive fitnesses. From each mixed state a sequence of positive-rate replacements can reach absorption.

## An integer-weighted diamond

Use vertices A₀,A₁,B₀,B₁. Each of the four A–B edges has weight one. B₀–B₁ has weight six. A₀ and A₁ have no edge between them. Put

    H(r) = 1232r⁶ + 3464r⁵ + 9557r⁴ + 4174r³ + 9557r² + 3464r + 1232.

The exact fixation function and its gap from the well-mixed value are

    Φ(r) = r³(2464r⁴ + 6928r³ + 13437r² + 7846r + 2005) / [2(r+1)H(r)],
    Φ₀(r) − Φ(r) = 459r³(r−1)²(7r²+1) / [2(r+1)(r²+1)H(r)].

All coefficients of H are positive. For the factor 7r²+1 a Bernstein certificate on the whole positive half-line follows by putting u=r/(1+r). Clearing (1−u)² gives (1−u)²+7u² with degree-two Bernstein coefficients (1,0,7). This proves strict positivity for 0<r<1 and r>1. The checker independently solves the 14 labeled transient equations at 23 distinct positive rational fitnesses. The Cramer polynomials in r have degree at most 14. After cross multiplication with the displayed degree-seven formula the degree is at most 21, so the exact comparisons certify the function identically. The displayed gap also follows by ordinary multiplication.

## Classification for two pairs

Normalize the four cross-edge weights to one. Let p and q be the probabilities that an A and a B parent, respectively, replace a *specified* member of the other pair. Thus 0<p,q≤1/2, and the within-pair edge weights are 1/p−2 and 1/q−2. A zero weight denotes an absent edge. The two mutant counts (i,j) give seven transient states. For instance the rate of gaining an A, after removing the shared reproduction normalizer, is r(2−i)[i(1−2p)+jq]. The other three rates follow by reversing types or exchanging the pairs. For uniform placement, Φ equals the arithmetic mean of the singleton values at (1,0) and (0,1).

Let D be the seven-state determinant and S the sum of those two singleton Cramer determinants. The sign of the gap is the sign of G=2r³D−(1+r+r²+r³)S. Here D>0. To see the sign, factor each positive row exit rate from the diagonal to obtain I−P for a transient substochastic jump matrix. Its spectral radius is less than one by finite-state absorption. Then det(I−sP) is nonzero for 0≤s≤1 and is one at s=0.

G(1)=0. A strict reducer requires G′(1)=0, since the gap is positive on both sides. The exact derivative factors as

    512(p−q)² (4p²−pq+4q²−1) [2(p−q)²−p−q−1].

The last factor is strictly negative in the allowed square. When p=q the transition weights are symmetric, so the up/down rates across any nontrivial cut have ratio r, giving well-mixed fixation. All reducers must therefore lie on the conic 4p²−pq+4q²=1. The checker verifies the derivative identity on an 8 × 8 grid in p,q. Its degree in each variable is at most seven. At each point it obtains the derivative from the eleven values G(1),…,G(11), using the derivative of the Newton forward polynomial at its first node. The degree in r is at most ten.

Parametrize the feasible conic by t=(1/2−p)/q. Substitution and q>0 give

    h=4t²+t+4,     p=(4−4t²)/(2h),     q=(8t+1)/(2h),     0≤t≤3/4.

Indeed p>0 implies t<1, and q≤1/2 then forces t≤3/4. The converse follows by substitution. Scale all seven rows by 2h, multiplying G by (2h)⁷. The factored result is

    768 r³(r−1)²(r+1)(7r²+1)(1−t)(t+1)²(8t+1)h
            × (4t²+8t−3)² (188t²−124t+17).

The scaled determinant entries have degree at most two in t. The program checks this identity on a 15 × 11 grid in t,r, sufficient for degrees 14 and ten. Values outside the stochastic domain serve only as polynomial evaluation points. The resulting classification is that a strict reducer occurs exactly when

    p ≠ q,   4p²−pq+4q²=1,   and   188t²−124t+17 > 0.

The squared factor vanishes exactly at p=q. The class thus contains infinitely many rational-weighted graphs, for instance by taking rational t sufficiently close to zero. At t=0 the construction gives the diamond above.

## Reproduction

Run `python3 -I run.py` from this directory. The checker uses only Python integers and exact fractions. It evaluates determinants with fraction-free Bareiss elimination, including singular interpolation nodes, and checks divisibility at every elimination. The final JSON line contains the exact existence interval. All polynomial grid sizes follow from the determinant degree bounds above.
