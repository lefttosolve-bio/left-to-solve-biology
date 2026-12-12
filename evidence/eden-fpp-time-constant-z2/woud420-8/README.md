# An exponential potential for the square-lattice time constant

For independent rate-one exponential edge times on the undirected square lattice I obtain

    μ(e₁) ≥ 0.372856099.

Here μ(e₁) is the limit of T(0,(n,0))/n. The interval's other endpoint, 0.503, is the published upper bound of [Alm and Parviainen](https://doi.org/10.1017/S0963548302005266), also recorded by [Alm and Deijfen, p. 4](https://arxiv.org/pdf/1412.5924#page=4). The new calculation concerns only the lower bound.

The proof gives an exponentially decaying upper bound for the probability of reaching the boundary of a square too quickly. Fill each row to the left of its rightmost reached site to speed up growth. On this faster process, use a sum of positive functions of 8 neighboring heights. A second table shifts contributions between consecutive summands. These corrections add up to zero, but allow a drift inequality to be checked on only 9 rows at a time. The calculation is uniform in the width of the square.

## 1. Comparison up to the first boundary hit

Use independent rate-one Poisson arrows in each direction of each edge. A ring from a reached site reaches the target. This has the first-passage growth law. The first time an undirected edge can matter is when one endpoint is reached. Its residual waiting time in the outward direction then has the required independent exponential law. Equivalently, condition after each discovery and compare the exponential races. We need only a finite box up to its first boundary hit.

Fix n larger than the window width. In the box [−n,n]², start at the origin. To control a hit of the right side, take 2n+1 rows on a cycle, one for each row of the box, with an additional connection between the top and bottom. Start all their heights at zero. Stop this comparison process when any height reaches n. Until then its transitions are

* in each row i, increase its height Hᵢ by one at rate one,
* for each ordered pair of neighboring rows j,i and each integer u with Hᵢ < u ≤ Hⱼ, raise Hᵢ to u at rate one.

To see the coupling, regard every point at or to the left of Hᵢ as already reached by the comparison. The first transition is an east arrow at its rightmost point. The second is a transverse arrow at column u. Use the same arrows as in the original box and fresh ones for the additional connections. Every genuine discovery remains covered up to the earlier of the two stopping times. Indeed a discovery to the right of the current height must use one of the displayed arrows, and motion to the west cannot violate coverage. Both processes have finite state spaces until stopped.

Thus a first boundary hit on the right by time t implies the comparison reaches height n by time t. The four sides have the same probability by symmetry, and the box process up to the first hit agrees in law with the unrestricted process. Any path to (n,0) must hit the boundary first or at its end.

## 2. Potential and drift

Use the constants

    w = 8,   D = 3,   b = 39/20,   λ = 17911182699/10000000000.

For an ordered window H of w consecutive heights, let M = max H and define its profile x by xᵢ = min(D,M−Hᵢ). A profile has at least one zero. The two tables V and Q are respectively symmetric and antisymmetric under reversal, with V strictly positive. Define

    F(H) = b^M V(x),      Φ = sum of F over all cyclic windows.

We will prove LΦ ≤ λΦ for the generator L of the comparison process. At a stopped state the inequality is automatic. The rise of one row may affect several windows. Linearity allows us to compute their drifts separately even though the underlying clocks are shared.

In units of b^M, changing the lag of row i to a smaller integer h has cost

    C(x,i,h) = b^(−m) V(y) − V(x),

where z is x with entry i replaced by h, m = min z and yⱼ = min(D,zⱼ−m). This is exact even with clipping. The maximum cannot decrease, and unchanged rows already at cutoff stay clipped. An unrecorded improvement behind the cutoff costs zero.

Compute an internal drift I(x) by summing

* C(x,i,xᵢ−1) for each row i,
* C(x,i,h) for every directed adjacency j to i within the window and every h from xⱼ through xᵢ−1.

For transverse jumps this counts every change of the profile and maximum exactly. When the source is clipped it cannot improve the target beyond the cutoff. When the target is clipped, every uncounted jump ends at or behind the cutoff. For an east step, the only possible excess is counting a step at lag D when the real lag is greater than D. The checker requires C(x,i,D−1) ≥ 0 whenever xᵢ = D, so this gives an upper bound.

For a neighbor outside the window, write a for its lag relative to this window's maximum, capped above at D but allowed to be arbitrarily negative. With the window oriented so this neighbor is on the right, set

    E(x,a) = (I(x) − λ V(x))/2 + Q(x)
             + sum of C(x,w,h) for h from a through x_w−1.

Here rows in the formula are numbered from 1. Empty sums are zero. The last sum is the transverse contribution from this neighbor. The other orientation uses the reversed profile. Over the two orientations the Q terms cancel and the two half contributions sum to I(x) − λ V(x).

## 3. Pairing adjacent windows

Take w+1 consecutive heights. Use the first w as the left window facing right, and the last w in reverse order as the right window facing left. Call their respective profiles x and y, their maxima M and N, and the two outside lags a and c. It suffices to verify

    b^M E(x,a) + b^N E(y,c) ≤ 0.                         (1)

Summing over all positions of this block counts every window exactly once facing each way. By Section 2 the result bounds LΦ − λΦ from above.

By reflection assume M ≥ N. The checker covers all possibilities as follows.

1. If M = N and some shared row attains this maximum, the last w−1 entries of x contain a zero. Choose any a between 0 and D. Then y starts with a followed by the reversal of those shared entries, and c equals the first entry of x.
2. If M = N without a maximizing shared row, the two endpoints are at the maximum. The shared entries can be any tuple of positive lags through D. Both outside lags equal zero.
3. If k = M−N > 0, the far left is the unique leader. Choose any profile y for the right window. Then x begins with zero and continues with the last w−1 entries of y in reverse order, increased by k and capped at D. We have a = min(D,k+y₁) and c = −k. Dividing (1) by b^M gives E(x,a) + b^(−k) E(y,−k) ≤ 0. The program checks k from 1 through D.

For every k ≥ D the left window is p = (0,D,…,D), with a = D. In E(y,−k), the additional jumps beyond k = D, to lags −d with D < d ≤ k, each contribute b^d V(p) − V(y). This uses reversal symmetry. Summing the geometric progression, the left side after division by b^M is

    A + b^(−k) [B(y) − (k−D)V(y)],
    A = E(p,D) + b V(p)/(b−1),
    B(y) = E(y,−D) − b^(D+1) V(p)/(b−1).

The checker tests A ≤ 0. The bracket decreases with k. While positive its scaled value cannot exceed the one for k = D. When nonpositive the entire expression is at most A. This proves all remaining cases.

## 4. Passage to the time constant

By the finite-state generator identity and Gronwall's inequality,

    E[Φ(t)] ≤ exp(λt) (2n+1) V(0,…,0).

After a hit the comparison stays stopped and Φ ≥ b^n min V. Markov's inequality and the union bound over four sides give

    P(T(0,(n,0)) ≤ t) ≤ 4 (2n+1) V(0,…,0) exp(λt) / (b^n min V).

For any r < log(b)/λ, taking t = rn makes this summable. Borel–Cantelli and the existence of the time constant give μ(e₁) ≥ log(b)/λ. The checker compares the claimed lower endpoint to this ratio using the first 30 positive terms of

    log b = 2 sum_{j≥0} z^(2j+1)/(2j+1),   z = (b−1)/(b+1).

## 5. Certificate and context

Run `python3 -I run.py`. There are 58,975 clipped profiles. The table gives integer V values on the lexicographically first of each reversal pair, including palindromes, then integer Q values on strictly smaller representatives. Palindromes have Q = 0. To fit the repository file limit each integer is stored as seven base-36 digits after adding 36⁷/2. Ignore line breaks. The checker uses Python integers and exact rational arithmetic throughout and tests 406,265 drift inequalities including the limiting row. It also checks all the east-step inequalities at the cutoff.

For discovery, I fixed b and a provisional rate, wrote the local inequalities as linear constraints in the two tables, minimized squared positive violations with L-BFGS in SciPy and rounded a scaled feasible vector to integers. I then bounded the largest required drift ratio for that integer table. The exact replay uses only the tables and the stated rational constants. No solver or rounding assumption is needed for verification.

The prior lower calculations in [PR 179](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/179) and [PR 208](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/208) use constraints on geodesics. The latter reported 0.32845659. The strip methods for the opposite bound, including [PR 279](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/279), desk #2234 and rajsqr's #2575, motivated looking at row fronts. The filled comparison, local exponential potential and adjoining-window drift test here were developed separately with OpenAI Codex.
