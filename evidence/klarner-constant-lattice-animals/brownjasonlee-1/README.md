# Decoding both ends of a bridge on the twisted cylinder

I obtain the following enclosure for the [growth constant of fixed square lattice animals](https://lefttosolve.com/biology/p/klarner-constant-lattice-animals).

$$4.0025325217\ \le\ \lambda\ \le\ 4.5238.$$

The new result is the lower endpoint. Relative to the same width-27 input 4.00253176, this increases the gain from 0.000000689615 in [#1331](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1331) to 0.0000007617. The upper endpoint is from [Bui, Theorem 2](https://arxiv.org/abs/2511.00461). Neither endpoint is claimed optimal.

### Main idea

A planar shape projected onto a cylinder can have two squares projecting onto the same site. This provides a way to mark an insertion so that it can be undone. Earlier constructions kept a distinguished endpoint unambiguous while decoding. Here both endpoints may have two possible lifts. We first decode just the occupied projections of the original shape. The two endpoint ambiguities then give opposite, nonzero errors in the possible translation, which fixes the lift uniquely. This allows more insertions. We also propagate obligatory vacancies from the order of all earlier splits in a conflict, certify a sharper estimate for sections of the input, and charge exclusions between insertions by the reach of each type.

Run `python3 -I run.py` with Python 3.12, NumPy and assertions enabled. The program reconstructs a finite certificate. The rational comparisons use integer operations throughout. The final inequality compares integer powers with no logarithm evaluations. The external input C below is the published estimate including its error correction. The program does not recompute the width-27 estimate or assume later conditional refinements.

### Sources and contributions

The lift, conflict descent and bridges build on [#400](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/400), [#478](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/478), [#503](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/503) and [#971](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/971). I use the two-sided approach of [#1311](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1311), dual bridges from [#1318](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1318), and last occurrences and the incoming-contact repair from [#1323](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1323). The observation tree and starting numerical parameters come from [justinehler-3](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1331) at bc64e1859c986dfe910e6379c35928c547ae7e71, including the 56 lens triples, skip lengths, price proportions, stencil, candidate coordinates and partition parameters. I used Codex (GPT-6) for the mathematical changes, independent implementations and checks. A numerical search proposed a new allocation. The program verifies it from scratch.

## Starting point

Let c(n) count connected n-subsets S of the integers of minimum zero, with edges of lengths 1 and 27. Use

$$\limsup c(n)^{1/n}\ \ge C=4.00253176$$

from [Barequet, Rote and Shalah](https://geometry.stanford.edu/lgl_2024/papers/brs-lg4iubgcp-16/brs-lg4iubgcp-16.pdf), see also [Shalah §3.2.4](https://barequet.cs.technion.ac.il/theses/mira-shalah-phd-thesis.pdf). Fix a deterministic breadth-first tree from 0, breaking ties by increasing label. Lift 0 to the origin, steps of length 1 horizontally and 27 vertically, preserving signs. Each lifted point P_s projects to s by f(x,y)=x+27y. The lift is connected and its projection is injective. Consecutive occupied indices differ by at most 27.

A short change begins at t if the next occupied index t+d has d at most 13 and P_t and P_{t+d} have different heights. A conflict (s,v) has s and s+f(v) occupied but P_s+v different from P_{s+f(v)}. Each short change gives the conflict (t,(d,0)). We will assign a terminal conflict called a witness to each short change. Its footprint consists of two occupied endpoints and prescribed empty sites.

The first two parts below establish that input words admitting too few insertions have exponential growth strictly below C. The remaining words support a weighted family of planar animals, with bounded ambiguity of decoding.

## Width-27 segment certificate

This part follows the mathematical two-sided estimate in biology PR #1311 and
the incoming-contact correction in #1323 §5. We use the radius of #1331.
The code independently constructs the frontier catalogue from noncrossing
partitions of occupied runs. A tighter integer supersolution yields
\(M_e\le 1958610\) and \(M_l\le 360133\). With \(z=25/98\), \(A=1+z\),
\(r_a=\max(0,26-a)\), the bound for a nonempty segment with incoming
gap \(g\) and outgoing gap \(d\) is
\[
  \frac{A^{r_g}}{1-z}\left(M_e+A^{r_d}(M_l+z)\right).
\]
Use gap 1 at a missing end. The bound counts occupancy words with weight
\(z\) per occupied projection.

Split a segment without short changes into maximal equal-height blocks.
Gaps between blocks have size \(14+i\), \(0\le i<14\), so an edge
cannot jump two such gaps. A spanning tree edge between blocks is vertical
and advances by 27 as the projection increases. We may draw the blocks
as successive rows aligned at displacement 27. In a block \([p,q]\)
with flanking gaps \(a,b\), no vacant interior site can belong to
\([p+27-a,q-27+b]\). Otherwise a tree edge crossing that vacancy could
only have both endpoints inside the block and be vertical, contradicting
equal height. Thus at most \(r_a+r_b\) interior sites are free. In
particular a single block costs at most \(z A^{r_g+r_d}/(1-z)\).
For this calculation and below, summing the cost of an optional extension
of length \(m\) with occupied extremity and at most \(r\) free interior
bits gives
\[
  1+\sum_{m\ge1}z^{m-\min(m-1,r)}A^{\min(m-1,r)}
       = A^r/(1-z).
\]

For a first gap \(14+i\), only the last \(w=14-i\) slots of the first
block can make vertical contacts with the second. Record the occupied
pattern \(X\) on this suffix from right to left, padding with vacancies.
Bit zero is occupied. Wire all occupied sites together, relaxing the
connectivity test. The prefix before this suffix has the extension bound
with \(r=r_g\). For a final row, pay one at each possible earlier end
after an occupied contact and before exhausting all slots (the early
system). Also allow the extension bound with \(r=r_d\) at scan completion
(the long system, factoring \(A^{r_d}\) out). Early stops allow unjoined
components, since the following segment could still reach them.

There is one correction to the wired pattern when the prefix is empty.
Then positions from before the segment can contact the second row.
For \(t=\operatorname{bitlength}(X)\), wire and fill at no cost all
slots at distances \(t+g-1,\ldots,w-1\), obtaining \(X^+\). These
cover all such external contacts. No external site on the left can reach
a third row. If \(F_i(X)\) bounds continuation for the fixed first gap,
the corresponding normalized sum is bounded by
\[
 \sum_{i,X} z^{|X|} F_i(X)+
 \max_g \frac{1-z}{A^{r_g}}\sum_{i,X} z^{|X|}
        \max(0,F_i(X^+)-F_i(X)).
\]
Here \(|X|\) counts set bits. The correction reverses the prefix
multiplier on just its empty term. Only \(1\le g<14\) can contribute.
We evaluate this expression separately for both payment systems.

**Finite transfer.** The 14 slots have indices 1 (oldest, low digit)
through 14 (newest). A nonzero hexadecimal digit is the largest index
of its connected component. In a completed row consecutive occupied
sites are joined and component classes cannot interlace, by planarity
on the already scanned side. Initial wiring can be added in that
half-plane. For each occupancy mask, `seg_partitions` lists all
noncrossing partitions of its runs. The last run is either alone or
has an immediately preceding partner. Runs strictly between those
two form an independent subpartition. This yields 310571 nonempty
states. During a scan we generate reachable states directly, including
the break in horizontal adjacency at the row boundary.

A completed row ending occupied gives a restart. To choose gap
\(14+i\), drop \(i\) oldest positions, shifting vacancies into the
newest slots and forbidding any loss of a component. Stage \(j=i\)
begins the row. At stage \(j<14\), the oldest slot lies immediately
below the next potential site. The newest slot is a horizontal neighbor
only within the new row. Occupancy merges these incident components
and earns weight \(z\). A vacancy is allowed only once the row starts.
A component must never lose all representation, as its forgotten
positions have no further contacts. Stage 14 repeats without a vertical
neighbor. One may end an intermediate row at an occupied newest site
when all components have a representative among the newest \(j\)
positions, removing the older positions and restarting.

**Certificate.** `seg_sweep` updates two nonnegative vectors, the
stage-14 continuation and the sum over gap choices at a restart. It
updates the former first, then scans all remaining stages backwards.
Each state adds the vacancy option, \(z\) times the occupancy option,
and the allowed restart option. For gap choices add the independent
final-row scan and the option to increase the skip. Fixed first gaps
use the value before that last option. Invalid edges index a zero
sentinel. Each product by \(z\) and the long payment \(1/(1-z)\)
round upward in units of \(10^{-8}\). A fixed extrapolation after
111 sweeps accelerates candidate generation. Only entrywise domination
of the entire next sweep by the input vectors certifies the estimate.
The sweep is monotone, so induction from zero bounds every finite
continuation and hence the whole positive series.

Packed states use at most 56 bits. For transfer values let
\(B=\lfloor 2^{60}/98\rfloor\). Every scaling input is checked in
\([0,B]\), so the numerator is below \(2^{60}\). The two options
sum to at most \(2B\), and adding a restart and a final price gives
at most \(4B\). Even all 14 gap choices contribute at most
\(56B<2^{60}\). The jump checks each difference between zero and
\(\lfloor 2^{60}/10000\rfloor\) before multiplying by 881 and 7638.
Thus signed 64-bit arithmetic is safe. Wired sums and corrections
use Python integers and exact fractions.

## Window bounds with deterministic conflict splits

`windows(Me,Ml)` returns the ordered types, sets of interior lattice points, sorted possible start offsets grouped by short gap, integer costs and skip lengths. Use the returned offsets for the span calculation. `win_lenses()` returns the first two objects alone. All calculations use integers and rational numbers. Numerical inputs are the lens triples from justinehler #1311 and the skip lengths and relative price weights from justinehler #1331. This uses the last-occurrence encoding and ancestry idea of n8butcher-debug #1323, and the short-tail filter of #1331. The additional constraint is the set of sites that must have been skipped at every previous descent, together with mandatory occupied sites. It applies to **all** split levels.

### Lens selection and obligatory bits

Write f(i,j)=i+27j. For a triple (a,b,c) in table order take v=(a,b) and additionally (a,−b) if ab is positive. Earlier absolute pairs are available with both coordinate signs and their stated caps. Use u=(i,j) with −6 ≤ i ≤ a+6 such that both u and v−u are available, their respective caps being at least c+|v_y−j| and c+|j|. This is D(v). The program checks that f is injective on the interior together with both endpoints. For these data the earlier-pair test already puts both vertical components in [−4,4].

Canonicalize each conflict by putting the lexicographically smaller lattice endpoint first in its local frame. **At every nonterminal conflict of type v=(a,b), use the first occupied interior projection in increasing lexicographic order of**

    (|a−2i|, |b−2j|, i, j)    for (i,j) in D(v).

If none is occupied, take this conflict as the witness. Otherwise at least one of the two subedges is still a conflict by vector addition. Take the first failing subedge in a fixed order, e.g. check the subedge incident to zero first. Recanonicalize and repeat. Both possible children have strictly earlier type, so the process terminates. Decoding estimates can ignore which subedge won. They must respect the order of the split points.

For a fixed terminal witness w, use coordinates relative to its anchor. At each possible ancestor (v,r) store two subsets of the projection line, E for guaranteed empty bits and F for guaranteed occupied bits. Start at (w,0) with f(D(w)) and {0,f(w)}. For each reverse step at split u in a parent v, sort the endpoints of the chosen child as a,b in the parent's local frame. The child type is b−a. If its anchor is p, the parent anchor is r=p−f(a). Add r and r+f(v) to F. Add r+f(u') to E for every split u' preceding u in the specified order. The chosen split is already occupied as a child endpoint. Discard contradictory extensions with E intersecting F. For all surviving arrivals at a single state take the intersections of the E sets and of the F sets separately.

Every true ancestry path survives and obeys both masks, by induction on the strictly increasing reverse order. Intersections only forget restrictions. The same applies if some of the retained paths are unrealizable. At horizontal type (d,0) the possible short-change starts must also have the open interval (r,r+d) empty. Apply this additional requirement only to the output masks, leaving propagation to larger types unaffected. Bit j represents j−768. Parent offsets are checked in [−512,512] and all lens projections have magnitude at most 121, so shifting a relative prefix mask cannot lose a bit.

### Pricing each occurrence

Let z=25/98, A=1+z, E(g)=A^(−min(g−1,25)) and

    B(d) = A^25/(1−z) [Me + A^(26−d)(Ml+z)]    (1 ≤ d ≤ 13).

A segment ends at the first short change t with gap d. Let t' be the last start in the whole word assigned to this same witness, and k the skip length for its type. If t'−t < k resume at the first occupied projection at least t+k, if it exists. Otherwise resume at the occupied projection immediately after t'. In both cases the witness cannot be selected again. Charge B(d) for the preceding segment, z per skipped occupied bit, and E(g) for the incoming gap of the resumed segment. Do not charge its first site as a skipped bit. The upper bounds below need only count the possible skipped words and exit gaps. For a fixed witness type the offsets need not be encoded when different offsets give the same skipped word and gap.

**Short case with resumption.** If d ≥ k the price is B(d) E(d). Otherwise set m=k−d and give t+d coordinate zero. It is occupied. For a fixed offset shift the two masks to these coordinates. Scan the last occupied index j of [0,m) and the exit gap m−j ≤ g ≤ 27. Index j must be allowed occupied, j+g also, and no site strictly between them may be required occupied. Endpoint 0 contributes z, and j contributes z if positive. Each strictly intermediate site in (0,j) contributes z if required occupied, 1 if required vacant and A otherwise. Multiply by E(g). These weights are summed at exact denominator 98^m 123^25. Masks need be compared only on [1,m+26]. For each gap d, take the smaller of the unconstrained sum and the sum over distinct mask pairs, then multiply by B(d). Both are upper bounds on the union of allowed words. Stopping the latter sum when it reaches the former is safe.

**Long case.** Sum over first start (d,r) and last start (g,u) of this witness satisfying u ≥ max(r+k,x), where x=r+d. Omit pairs with contradictory masks. If u=x, the weight is B(d) z E(g). For u>x, let I be the open interval (x,u), p the number of sites in I required occupied by either mask pair, and q the number in I required empty. Charge

    B(d) E(g) z^(2+p) A^(u−x−1−p−q).

Both x and u are skipped occupied sites. Allowing arbitrary remaining sites overcounts safely. The two histograms factor B(d) into its constant and A^(26−d) terms. Since E(g)=A^(1−g), the exponent of A can be as low as −12. The sum of exponents of z and A is at most the total offset span plus 27. Therefore the common denominator 98^(span+27) 123^12 suffices without rounding.

**Terminal case.** A short window with no resumption need not have a last bit within 27 of its cutoff. Count it separately. The entire terminal factor, including the alternative of a final segment without a short change, is at most

    1 + B(1) + sum over v and 1 ≤ d ≤ 13, d < k_v of B(d) z A^(k_v−d−1).

For this event t+d is occupied but all remaining occupied bits lie below t+k_v. Dropping all other restrictions gives the displayed bound. This factor is finite and independent of the total size. The terminal discount can be dropped since it is at most one.

**Discounting.** Sum the two nonterminal prices to W_v. Starting at 2^100 and repeatedly multiplying by 501 and flooring division by 500 gives lower bounds on 2^100(501/500)^h. For each v take the first price h_v passing W_v ≤ (501/500)^h_v P_v / sum P with the lower bound. The discounted sum is at most 1 by summation. Hence for fixed total size n, the number of words of total price below αn is at most (n+1) R^n (501/500)^(αn) times the terminal factor. There are at most n nonterminal occurrences, and the resumption coding permits multiplication of the bounds. Accounting for a selected terminal witness in the price only increases the total, so the same inequality holds.

## Bridges with both endpoints available

Fix a witness (s,v), write D for its interior, and let H = D ∪ {0,v}. A filling consists of connected subsets F,G of H. Require 0 in F, v in G, and a prescribed u in both. Require f(p) ≤ f(u) on F ∩ G. Add the following two sets of cells to the plane lift.

    P_s + (F minus 0)
    P_{s+f(v)} + ((G minus v) − v)

Here “minus” denotes deletion of the anchor from the set, and the final −v denotes translation. Both attachments meet the lift through their anchors. All added cells are distinct and new. For an interior projection this follows from emptiness, injectivity on H and the nonzero displacement

    Δ = P_{s+f(v)} − P_s − v.

At an endpoint projection the only possible extra cell differs from the original by Δ or −Δ. The size increment is |F|+|G|−2. In the footprint s+f(H) the doubled projections are exactly s+f(F ∩ G), with maximum s+f(u). Distinct choices of u give disjoint filling families. Multiple witnesses may be filled simultaneously when their projected footprints are disjoint.

### Why delayed decoding is unique

Work in an arbitrary translate of the output. Keep a set of unprocessed projections and their original fibers. The greatest unprocessed doubled projection belongs to one filled witness. A proposed decoding action specifies v and u, so subtracting f(u) gives its translated anchor projection. Set aside its whole footprint, preserving the fibers for later. Iterate until no unprocessed double remains. A valid history has one step for every inserted witness since the footprints are disjoint. At a given step all valid histories make their observations on the same unprocessed fibers.

Recover the original projected set by keeping both endpoint projections of every processed footprint, discarding its interior projections and retaining the occupied projections outside all footprints. Subtract its minimum and form the canonical lift of the resulting S. To find the translation τ of the lift, one original projection with a single cell suffices. If every original projection is doubled, choose any processed witness. Subtract the canonical original point at each endpoint from each cell in that endpoint fiber. The two resulting sets are exactly {τ, τ+Δ} and {τ, τ−Δ}. Their only common vector is τ. This uses that the lattice is torsion free and the endpoints are in conflict. In particular neither endpoint needs to stay single.

Knowing the original lift in the output frame determines which cells were added. Each such cell has a unique index in H by projection. The two possible lifted locations at that index differ by Δ, so the cell belongs to exactly one attachment. This recovers both F and G, even when both used both endpoints. The initial choice of translate changes none of these decoded data. For each history there is therefore at most one input and set of filled witnesses with those fillings.

### Local observations and their weights

At a doubled projection look at the two cells in either order. For each, mark which of its four axial neighbors, then four diagonal neighbors, then sites at horizontal distance two, then sites at vertical distance two are present. Directions within groups are fixed by BR_RING. At each level sort the pair of bit masks numerically. To find the parent, truncate the two masks then sort again. Stop refinement after eight bits if total popcount exceeds 9, and after ten if it exceeds 7.

A candidate uses only the longest initial sequence of complete groups for which every tested displacement from u stays in H, subject to these same stopping tests. Its observed masks are exactly the corresponding masks in F and G relative to u. Indeed, no other witness can touch those projections, no original cell lies over D, and the opposite sheet is displaced by Δ. At 0 and v the corresponding original point is already represented by the required anchor in F or G. The observable prefix depends only on the local filling.

An action at a prefix assigns weight to a particular (v,u). A flat action sees no bits. If the sum of applicable weights at each step is at most one, each fixed output receives total product weight at most one over all histories. To see this, branch on the first action and induct on the number of unprocessed doubled projections. At each branch this number strictly decreases. At a leaf uniqueness was proved above. This argument also covers histories of unequal lengths.

## Exact filling computation

For each of the 380 coordinate proposals we lower-bound the sum of L to the negative size increment separately in each observable class, with L = 4.0025325217. Regions and coordinates are in the file. The following restrictions discard fillings only.

* In each sheet allow its required anchor and u. The opposite endpoint is allowed precisely when its projection is at most f(u).
* A point of D above f(u) can occur in at most one sheet. The observed points in this set are checked by a bitwise intersection before any observation is truncated. Some other high points are reserved for just one sheet using the rule in br_plan. The remaining shared high points, at most four, are tracked by additional bits. The two sheets can freely use the lower points.
* For each sheet, sweep the bounding rectangle in increasing column order and within columns in increasing row order. The state records connected components on the frontier, with a distinct state for a completely sealed component. An occupied cell joins the previously processed neighbors to its left and below. When a vacancy erases the last representative of a component, that component has no possible future contact, so either reject if another component exists or seal and forbid all further occupied cells. Accept a sealed component or exactly one component at the end. Both prescribed sites are mandatory, counting their common position once if they coincide.
* The matrix of transitions is computed before attaching weights. A forward reachability pass and a backward pass delete states lying on no accepting path. At a cut, multiply the prefix and suffix tables on their common state index. Each accepting word has exactly one such state. Observed bits record the sites actually chosen on each side. The table of second-sheet masks is summed by subsets and evaluated at complements of first-sheet masks, so the two selections of shared high points are disjoint. This counts each allowed pair once.

Every occupied site except its own anchor costs 4191649/2²⁴ ≤ 1/L. Each half starts with unit mass scaled by 2⁴⁹. Scaling down uses floor division by powers of two and records the new scale. Separating the high and low bits in br_cost computes a downward rounding without an overflowing product. Before a step the values are below 2⁵², after shifting by 11 bits if necessary. The forward multiplicity of either label is checked to be at most 512, and the backward pass uses one destination per label. Even the sum of the two branches is at most 2⁶². In each contraction the bit budgets for the two factors plus the ceiling log base two of the inner dimension total at most 62. The subset summation reserves one bit per shared point. Equal-class sums receive a prior shift based on the largest multiplicity and entry, then a final floor to units of 2⁻⁴⁰. Cases below the retention cutoff are discarded. All operations on masses are nonnegative and all losses reduce the certified sums.

## Combining observable prefixes

Each type, collision point and canonical observation prefix comes with a certified mass, in units of 2⁻⁴⁰. For each type and prefix use a single point with largest certified mass. Break ties by taking the first in the candidate list. Key uniqueness within a point is a premise of the input. Truncating both masks to the shorter stencil and sorting the pair again gives the parent. The implementation adds every missing ancestor of a retained key, with no local actions at an empty node. It does not have to include unused leaves.

The certificate specifies an integer score for each type and a list of local exceptions. Number nodes from zero in increasing key order within each depth, after adding ancestors. A default policy compares the largest local mass times its type score with the sum of the child values. Higher local score wins, ties with descent go to the children, and ties among local choices go to the smallest type. All scores are nonnegative. A bound on the sum of the scores of all original rows is checked before any 64-bit products, so all intermediate values are safe. These scores are only used to prescribe actions. No appeal to optimality is made.

Give each first-level node 2⁴⁸ units of capacity. At a default local win the chosen point takes all remaining capacity. At a default descent nothing is spent locally. An exception (depth, node index, list of pairs) replaces the default action. Each listed type receives the floor of the incoming capacity times its share divided by 2⁴⁸. The share sum cannot exceed 2⁴⁸. Each child inherits the entire unspent remainder. Consequently the total capacity spent on any observable path is at most 2⁴⁸, even for an unrepresented leaf. Normalizing by 2⁴⁸ gives valid decoding weights with path sums at most one.

For each tree type t let C_t be the sum over its selected actions of the assigned capacity times the reported integer mass. These products are accumulated as unbounded Python integers. The weighted activity is at least C_t / 2⁸⁸. Thus M_tree = max_t h_t 2⁸⁸ / C_t works for all tree types. When combining with the flat part, scale tree weights by M_tree divided by the total M.

For each of the seven flat types fix the best single collision point in the list, with filling sum at least b_v. Give it decoding weight h_v/(M b_v), with

$$ M=M_{\rm tree}+\sum_{\text{flat }v} h_v/b_v.$$

Scale all tree weights by $M_{\rm tree}/M$. Total path capacity is at most one. For every witness type v the sum over fillings of the relative generating weight times the decoding weight is now at least $h_v/M$. Each local choice can be made independently for witnesses with disjoint projected footprints. Its observable prefix remains unchanged under the insertion or removal of any of the others.

## Spacing the insertions

Scan the selected witnesses in increasing order of their triggering short changes. If v occurs at t, its footprint is in

$$ [t-l_v,t+r_v],\qquad l_v=\max O_v-\min f(H_v),\qquad r_v=\max f(H_v)-\min O_v, $$

where $O_v$ is the union of possible starting offsets over all gaps. Call witnesses incompatible if their footprints intersect. Among the earlier incompatible triggers, a type j at distance d must satisfy $k_j\le d\le l_v+r_j$. All closer earlier triggers lie at distances at most $d-k_j$. This holds even with additional intervening triggers, by the resumption rule. Hence a bound on total earlier incompatible charge is $D_v=B_v(\max(0,\max_j(l_v+r_j)))$, where $B_v(0)=0$ and for positive d

$$ B_v(d)=\max\{ B_v(d-1),\ \max_{j:\ k_j\le d\le l_v+r_j} (h_j+B_v(d-k_j))\}.$$

Here the first term covers the case of no trigger at exactly d. This bound improves on multiplying one global span by the largest charge per unit distance.

Let Z be the sum of products of $h_j/M$ over all compatible subsets of the prefix of the list, including the empty subset. Adjoining a single vertex can increase Z by a factor of at most $1+h_j/M$ by deleting that vertex from sets containing it. If we remove all earlier neighbors of v, then restore them one at a time, the ratio of the restored to the restricted sum is at most $\exp(D_v/M)$. Thus appending v increases Z by a factor of at least

$$1+(h_v/M)\exp(-D_v/M).$$

For $0\le x<1$ use $\exp(x)\le 1+x+x^2/(2(1-x/3))$ from the successive term ratios. Also $\log(1+y)\ge y/(1+y/2)$ for $y\ge0$ by differentiation. With these inequalities the code takes an integer N bounding $M\exp(D_v/M)+h_v/2$ from above for every type. The log of each increment is then at least $h_v/N\ge h_v\log(1+1/N)$.

## Conclusion

With $\alpha=20855/2000$, $R=98/25$, the verified values are

    M ≤ 54,080,960
    max D_v = 665,441
    N = 54,789,561.

Exact powering verifies $R(501/500)^\alpha<C$ and $L/C<(1+1/N)^\alpha$. The first inequality and the discounted bound leave a family of words of charge at least $\alpha n$ with limsup growth at least C. The terminal factor can be left undiscounted, using just the nonterminal witnesses for insertions. Each such word contributes at least $L^{-n}(1+1/N)^{\alpha n}$ in relative weighted outputs. The second inequality makes the sum over input sizes divergent. Since each output up to translation gets total decoding weight at most one, the ordinary plane generating series diverges at $1/L$. The root test gives $\lambda\ge L$.

### Further checks and scope

Offline checks used independent enumeration of small frontier transitions, short words, and pairs of fillings. They included 114 cases with both endpoints doubled. The program does not depend on these tests, numerical optimization, or an unverified bound from a competing submission. Review should in particular check the first-block padding correction, the split priorities, and the proof of unique recovery after all projected footprints have been removed from consideration.
