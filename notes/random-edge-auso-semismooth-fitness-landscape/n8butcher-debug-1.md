# Random-Edge on cubes with a direction separator

**Result for review.** For fixed reals b ≥ 3/2 and C₀ > 0 the bound E(n) ≤ C₀ b^n in every dimension follows from checking it through dimension five and checking, in dimensions n ≥ 6, only robust starts with vertex expansion at least **1/3**. Equivalently, a first counterexample above dimension five must have these properties. This strengthens the 1/5 reduction in [jamesl34j, desk #20620–21](https://github.com/jamesl34j/left-to-solve-biology/blob/52e1a8c57586954dc9ecad410b68690fc5a94ade/notes/random-edge-auso-semismooth-fitness-landscape/jamesl34j-1.md#direction-separators-and-vertex-expansion).

At base 5/4 the final section improves the sufficient expansion threshold for a big-O bound from 1/17 to 1/6. These are structural reductions. It does not prove a new exponential base or settle subexponential growth. The general separator bound below applies without the restriction b ≥ 3/2. The argument is mathematical, with two finite rational checks. It has not been formalised in Lean.

## Definitions and prior work

Use an acyclic orientation of the n-cube with a unique sink in every face. At a nonsink Random-Edge chooses a uniformly random outgoing edge. E(n) is the maximum expected number of steps over orientations and starts. For a fixed start let C be the reachable vertices. The direction graph has the n coordinates as vertices. Join two coordinates if some point of C has outgoing edges in both directions. Call a start robust if deleting any one coordinate leaves this graph connected. Expansion at least 1/3 means that every set A of at most n/2 coordinates has at least |A|/3 neighbours outside A.

The direction graph and face localisation follow [PR #690](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/690) and desk notes #19780–83, #19833, #19841 and #20620–21. See also #20647 for an overlap formula. The innovation here is to charge only completed excursions at intersections. I use the expected number of positions skipped in a topological order of each intersection and the dimensions of the individual pieces.

## Localisation

Assume all directions are active, meaning that some reachable edge uses each direction. Delete t directions S from the direction graph, leaving r ≥ 2 connected components B. For each B there is a face F_B with free coordinates S ∪ B containing every reachable move in B.

Indeed, every possible outgoing coordinate set occurs at exactly one vertex of the cube. For any set D the vertices with outgoing set contained in D are the sinks on the 2^|D| faces fixing D. Induction over subsets proves the assertion. Now for j and k in distinct components all reachable j-edges must have the same k bit. Otherwise C contains all four jk patterns. Start at the pattern of the vertex with outgoing set {j,k} and follow edges fixing those two bits to the unique sink of that face. This reaches the vertex itself, giving a forbidden simultaneous choice. The fixed k bit propagates along the edges of the direction graph inside B. This gives F_B.

Some F_B contains the start. Otherwise only S-moves would be possible until reaching the union, and such moves cannot change membership. Every reachable move lies inside some F_B, since this is true of private moves (directions outside S) and S-moves preserve membership.

A shared face Q is obtained by fixing all private bits to a pattern for which at least two F_B are present. Its free directions are S. Form the bipartite incidence graph of the F_B and the shared faces Q they contain. This is a forest. In a simple cycle moving between two distinct Q nodes through F_B requires a change in at least one private bit of B. No other component on the cycle can undo the change. In fact the graph is connected, since all directions are active and each transition between component faces along a reachable path goes through a shared face. Thus summing deg(Q)−1 over Q gives r−1.

## Accounting for excursions

Let H_B(v) be the restricted expected time to the sink of F_B from v in it. Give each move inside F_B the signed charge H_B(tail)−H_B(head) and sum over every containing component face. Conditional on making a move inside a particular face, its expected charge is one by the restricted Bellman equation. Since every move is covered, the expected total charge is at least the expected walk length.

For a fixed component face the pathwise charges telescope on each continuous visit. They are bounded above by its maximum M_B plus the sum, over departures with a subsequent return, of the positive part of H_B(return)−H_B(departure). Use the last vertex inside the face before leaving as the departure. There is no charge needed for a final departure.

An excursion from F_B must leave at a shared Q, taking a private edge of some other component D. Until the walk returns, no B-bit can change because every B-edge lies in F_B. At return the remaining private bits are fixed by F_B, so this is the next visit to that very same Q. At any point of Q there can be private options in at most one component D, since simultaneous options give a direction-graph edge. Each private move therefore causes at most deg(Q)−1 excursion charges.

Order each Q by restriction of one topological order of the cube, with N = 2^t positions. The last point is its unique sink. At the penultimate point the only outgoing S-edge leads to the last point. A private departure there cannot produce a positive charge. In every departing face the only internal option is the shared edge, and the only possible return is at its head. There is no possible return from the last point.

For t ≥ 2 let M bound all the M_B. At the first point a return immediately to the second point costs at most (1−1/t)M per departing face. Indeed the first point is the unique source, by outmap bijectivity within Q. The second has an incoming edge from it. The departing face at the first point has exactly the t shared options, so its mean there is at least 1 plus 1/t of its mean at the second point. A later return skips at least the second point. Consequently the N−2 possible departure positions cost at most (N−2−1/t)(deg(Q)−1)M in total, including the cases of no return or no departure at the first point. Summing gives

    E_start ≤ Σ_B M_B + (r−1)(2^t−2−1/t) M
            ≤ (1 + (r−1)(2^t−1−1/t)) M.

For t = 1 there are no positive excursion charges, giving the earlier bound Σ_B M_B.

## Weighted charge with skipped positions

Root the incidence tree at a largest component face. Put L = max |B| and k = n−t−L. At a first counterexample use M_B = C₀ b^(t+|B|) and M = C₀ b^(t+L). Divide all charges by M. The root costs one for its initial allowance. Each other component of size s is a child of a unique Q. Its initial allowance is z = b^(s−L).

At each departure from Q on a private move of D, distribute the excursion charges to the children of Q. Each child other than D pays for its own excursion. If D is a child it pays instead for the parent face's excursion. Hence a fixed child of size s pays at most z if another component moves, and at most one if it moves itself.

Suppose the walk visits a point of Q with j outgoing S-edges, earlier than the last two positions. Define its advance to be the increase in position at the next visit to Q, using the last position if there is no next visit. The sum of these advances is at most N−1 along any walk. If this child has q private options, 1 ≤ q ≤ s, its expected charge conditional on visiting the point is at most q/(q+j). The expected advance is at least

    1 + binom(j,2)/(q+j),

because the j shared choices reach distinct later positions immediately and the q private choices advance by at least one. When the child has no private options the bounds z on its charge and one from below on advance suffice.

For any h ≥ 0 subtract h times the advance from this child's charge divided by s. If it has private options the conditional expectation is at most

    (q/s − h binom(j,2))/(q+j) − h
    ≤ max(0, (1 − h binom(j,2))/(1+j)) − h.

The inequality follows from q/s ≤ 1 and q ≥ 1, separating the signs of the numerator. Suppose u ≥ z/s for every child. In Q there are binom(t,j) vertices with j shared choices, by outmap bijectivity. The penultimate point has j = 1. Sum the bounds, allowing zero whenever a point is not visited, and then restore the subtracted advances. The resulting upper bound per unit of child size including initial allowance is

    R = u + h(N−1)
        + Σ_{j=1}^t (binom(t,j)−[j=1])
           max(0, u−h, (1−h binom(j,2))/(1+j)−h).

This argument takes conditional expectations only at visits, without conditioning on later returns. Summing over children of all Q gives E_start ≤ (1+kR)M.

## Expansion reduction

Take a first counterexample of dimension n ≥ 6. An inactive coordinate would confine the walk to a smaller face. A single direction deletion giving r ≥ 2 components would give

    E_start/(C₀ b^n) ≤ b^(1−r) + (r−1)b^(2−n) ≤ 1.

The first inequality uses the one-direction estimate and convexity, putting all but one component at size one. For the second, maximise at r = 2 or r = n−1 by convexity. At b = 3/2 both endpoint expressions decrease from n = 6 onward and are below one there. This proves robustness.

Now suppose a nonempty A with |A| ≤ n/2 has external neighbourhood S of size t with |A| > 3t. Robustness gives t ≥ 2. Deleting S separates A from the nonempty remainder. A largest component is either in A or outside it, so k ≥ |A|−t ≥ 2t+1. Also n ≥ 6t+2 and L ≥ 5t+2−k.

If k ≥ 4t+1, the elementary bound 1+k·2^t < (3/2)^k suffices, using r−1 ≤ k. At k = 4t+1 start with t = 2, then the right side grows by (3/2)^4 and the left by less than four per increment of t. For larger k use that the linear bound grows by a factor below 3/2 per step.

Thus take 2t+1 ≤ k ≤ 4t. Then L ≥ t+2 and b^(s−L)/s ≤ max(1/L,b^(1−L)) for 1 ≤ s ≤ L. Indeed b^s/s is maximised at an endpoint since successive ratios are increasing. For L ≥ 5 we have b^(L−1) ≥ L.

For t ≥ 8 we may take u = 1/(t+1) and h = 0, dropping the penultimate discount. Summing binomial coefficients divided by j+1 gives R ≤ 2^(t+1)/(t+1)−1. At k = 2t+1, 1+kR < (3/2)^k by direct calculation for t = 8. For t ≥ 9 use 1+kR < 4·2^t < (3/2)^(2t+1), true at nine and preserved by multiplication by 9/8 in the second comparison's ratio. Again increasing k preserves the inequality.

For t = 2 through 7 take u to bound both endpoints at the smallest possible L, including L = 4. The following exact rational check forces 1+kR < (3/2)^k throughout. Thus a first counterexample must have expansion at least 1/3.

```python
from fractions import Fraction as F
from math import comb
b = F(3,2)
eta = {2:F(0), 3:F(1,7), 4:F(1,7), 5:F(1,7), 6:F(1,11), 7:F(1,11)}
def rate(t,k):
    L = 5*t+2-k
    u,h = max(F(1,L),b**(1-L)),eta[t]
    return u + h*(2**t-1) + sum(
        (comb(t,j)-(j==1))*max(0,u-h,(1-h*comb(j,2))/(1+j)-h)
        for j in range(1,t+1))
for t in range(2,8):
    ratio,k = max(((1+k*rate(t,k))/b**k,k) for k in range(2*t+1,4*t+1))
    print(t,k,ratio)
    assert ratio < 1
assert 1+17*(F(2**9,9)-1) < b**17
assert 4*2**9 < b**19
assert 1+9*2**2 < b**9
```

## A second reduction at base 5/4

The same method shows that E(n) = O((5/4)^n) if and only if this holds on robust starts with expansion at least **1/6**. This improves the threshold 1/17 in #20620–21. It leaves the bound on that class open.

Write b = 5/4. Use the envelope of #20621 for dimensions d ≥ 2,

    g(d) = C₀ b^d (d−1)/(1+(d−2)/4).

Choose C₀ large enough for dimensions through five and for the hypothesised robust starts. The factor multiplying C₀ b^d is between one and four and nondecreasing, and g(d)/(d−1) is nondecreasing by direct division. At a first counterexample to E(n) ≤ g(n), a single-axis cut is impossible since the component face dimensions d_i satisfy Σ(d_i−1) = n−1 and Σg(d_i) ≤ g(n). Use M = g(t+L), so the normalised initial allowances are at most b^(s−L) and g(n)/M ≥ b^k.

If |A| > 6t then t ≥ 2, k ≥ 5t+1 and L ≥ 11t+2−k. The coarse multiplier 1+k·2^t suffices for every t ≥ 9, since at k = 5t+1 this follows directly for t = 9 and b^5 > 2·51/46 bounds the growth of that multiplier per increment of t. Once true at some k the comparison persists at larger k.

For t = 2 through 8 use the individual rate of each child instead of the common bound u. Take z = b^(s−max(s,11t+2−k)) as an upper bound for its initial allowance. For a fixed h ≥ 0 the normalised rate per direction of that child is at most

    z/s + h(N−1) + Σ_{j=1}^t (binom(t,j)−[j=1])
                   max(0, z/s−h, (1−h binom(j,2))/(s+j)−h).

Indeed the private expression (q/s − h binom(j,2))/(q+j) increases with q, so take q = s. This estimate keeps the denominator s+j.

One small improvement is used only for t = 3, k = 16, s = 1 and h = 1/7. In the order of Q the third-last vertex has j = 1. It has a later neighbour but cannot have both later neighbours, since those two are adjacent and the cube has no triangle. At this vertex the rate summand before the improvement is 1/2−h. We can subtract h/2.

* If the child has no private choice, the allowance z is below h, so even zero suffices for the summand.
* Otherwise there is exactly one private choice. If the shared choice leads to the last point, that outcome advances two instead of one with probability 1/2. If it leads to the penultimate point, consider the private outcome of probability 1/2. If the next visit is at the penultimate point, the parent face has only the shared option at departure, so its charge is zero instead of the allowed one. In all other cases the advance is two. Either way the expected saving is at least h/2.

The following finite check uses the maximum individual rate multiplied by the total child size k. Above the indicated cutoff K the coarse multiplier suffices. This excludes a first counterexample outside the stated class.

```python
from fractions import Fraction as F
from math import comb
b = F(5,4)
def rate(t,k,s):
    L = max(s,11*t+2-k)
    z = b**(s-L)
    h = {2:F(0),3:F(1,7),4:F(1,7),5:F(1,7),
         6:F(1,11),7:F(1,11),8:F(0)}[t]
    total = z/s + h*(2**t-1) + sum(
        (comb(t,j)-(j==1))*max(0,z/s-h,(1-h*comb(j,2))/(s+j)-h)
        for j in range(1,t+1))
    if (t,k,s)==(3,16,1):
        assert z<h
        total -= h/2
    return total
for t in range(2,9):
    K=5*t+1
    while b**K <= 1+K*2**t:
        K+=1
    peak=max(((1+k*rate(t,k,s))/b**k,k,s)
             for k in range(5*t+1,K) for s in range(1,k+1))
    print(t,K,peak)
    assert peak[0]<1
assert b**46 > 1+46*2**9
```

Developed with OpenAI Codex.
