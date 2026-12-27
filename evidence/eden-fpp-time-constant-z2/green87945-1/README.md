# A twelve-row upper bound for axial exponential first passage percolation

For independent undirected rate-one exponential edge times on the square lattice, I get **μ(e₁) ≤ 0.4387416826**. Only the upper endpoint is new. The other endpoint 0.30 is from [Alm and Parviainen (2002)](https://doi.org/10.1017/S0963548302005266), also recorded in [Alm and Deijfen, §2.1](https://arxiv.org/pdf/1412.5924).

The moving-window comparisons in PRs #47, #203, #208 and #241 led to the periodic lift and adaptive depth of Jerry1-cell (desk #1960–1965), then to two layers of pairs in [woud420-7, desk #2234](https://github.com/woud420/left-to-solve-biology/tree/848e49dea4e8b8f253fe298b3df4e373e6f4c4f9/evidence/eden-fpp-time-constant-z2/woud420-7), with upper endpoint 0.439177385223. I use their coupling and advance-time approach. My main changes are a separate representation for **exactly two** leading rows and a **local deletion test** for backing sites. These let a twelfth row fit while keeping four columns for two leaders. I also use the point-to-line theorem to avoid tracking vertical displacement.

## Comparison in the plane

Give each directed edge of the plane an independent rate-one Poisson clock. An arrow out of a reached vertex reaches its neighbor. This gives the same growth law as the undirected model. Reveal each undirected exponential delay only when the first endpoint is reached. The residual clocks on boundary edges are then independent rate-one exponentials by memorylessness, just as for the outward arrows. The process is nonexplosive since the total rate after k discoveries is at most 4(k+1).

Use row labels modulo 12. Each retained position has a representative in the actual reached set with the specified horizontal coordinate and row residue. Use arrows from these representatives. For an accepted arrival at an unrepresented position take the actual neighbor as its representative, even if that vertex was already reached. Discarding records leaves the plane unchanged. Representatives of neighboring labels need not themselves be adjacent. Each selected source and direction uses a distinct directed edge, and by strong Markov the future clocks are fresh at each update. This proves the rate comparison even across the seam.

Let X be the front column. The lag of a site is X minus its column. Start with three consecutive sites in one row by waiting for two successive east arrows from the origin, at total mean cost 2. At each accepted arrow insert its target, update X and the lags, then apply the rules below. A rightward arrow from a leader (lag zero) always advances, even if the resulting relative state repeats. Ignore internal arrows with no change.

## Four phases

Determine the phase after insertion, before deletion. In each row retain its smallest lag if within the cutoff, plus only the listed extras if present.

| Phase | Condition | Largest lag | Extra records |
|---|---|---:|---|
| G | One leader, no other row at lag 1 | 4 | Lags 1 and 2 in the leading row |
| O | One leader, another row at lag 1 | 3 | Lag 1 behind the leader, and selected lag-2 sites as below |
| T | Exactly two leaders | 3 | Lag 1 behind either leader |
| M | At least three leaders | 2 | Lag 1 behind any leader |

In O, keep lag 2 behind a row starting at 1 only if **at least one neighbor is empty or starts beyond 2**. Otherwise a vertical arrow from this backing site cannot improve either neighbor's smallest lag. Apply the test simultaneously using smallest lags. For example, a row with lags {1,2} between rows starting at 2 and 3 keeps both sites. If the latter catches up to 2, the middle row loses its backing site. Any loss of future options is allowed by the comparison.

A sole leader always has lag 1, because a new front is reached from its predecessor. In G it also has lag 2 since an advance into G comes from a sole leader already carrying lag 1. No internal move enters G from another phase. This explains the fixed anchor in the first two phases.

## Enumeration and checks

Each entry below lists the non-anchor digits in increasing order. A string such as 12 stands for the set {1,2}. The last column gives the number of states after symmetry reduction.

| Phase | Digits | Anchor | States |
|---|---|---|---:|
| G | empty, 4, 3, 2 | 012 | 2,099,200 |
| O | empty, 3, 2, 1, 12 | 01 | 4,827,664 |
| T | empty, 3, 2, 1, 0, 01 | 01 | 3,939,328 |
| M | empty, 2, 1, 0, 01 | 01 | 2,747,596 |

Every cyclic run of leaders contains a backed leader 01. Horizontal creation supplies a predecessor and vertical creation extends a run. Backing of a leader persists between advances. This permits anchoring T and M at any backed leader. The scan starts at this anchor, so an unfinished run at the end touches it as well.

In O an isolated row starting at 1, with neither neighbor starting at 0 or 1, must have a backing site unless both neighbors start at 2. Indeed creation by horizontal arrival supplies the backing, and vertical arrival cannot create an isolated row. After a T or M advance an isolated such row was a singleton leader run, hence backed. When the backing is deleted both neighbors have caught up and cannot fall behind again within O. The code also excludes redundant pairs and requires at least one non-anchor row starting at 1 in O. Extra unreachable states are harmless.

The address in G, O or M is the base-4 or base-5 word of the eleven non-anchor digits. T stores the other leader's position and backing bit, then ten base-4 digits with the final row moved into the other leader's slot if necessary. Thus T needs just 22 times 4¹⁰ addresses. The least address over all permitted anchors and both orientations represents the orbit. All variants map back to the same index.

Bit j denotes lag j. Internal arrivals either improve a row's smallest lag or add a permitted backing bit. For each target the two neighboring masks and two one-bit shifts count the incoming arrows with multiplicity. Advances rotate the winning row to zero, shift lags up one and insert the new leader. There are 13,613,788 states and 311,162,393 effective arrows including advances. As a development cross-check, separate coordinate-set enumeration at circumferences 5, 6, 7 and 8 agreed on every successor multiset (5,636, 28,926, 137,097 and 663,131 arrows respectively).

## Integer renewal inequality

Internal moves increase phase in the order G, O, T, M or strictly increase the sum of digit weights within the phase. The weights are the digits except in O, where they are 0,1,5,6,7,8 in table order including the anchor last. Crossing from beyond 2 to at most 2 gains at least four, paying for up to two neighboring backing deletions of weight one each. Internal successors are checked to lie in earlier batches of the descending order.

Let S = 10¹⁰. Write I and A for the multisets of internal and advancing destinations and d for their total size. Starting with V = 0, compute in descending order

    W(s) = ceil((S + sum_I W(t) + sum_A V(t)) / d(s))
    B    = max_s (W(s) - V(s)).

The implementation overwrites V with W. Advances go from M or T to O, or from O or G to G. Only G to G needs a saved copy, stored after the main array. For the next sweep subtract the first entry from W. Every sweep supplies a valid bound, regardless of convergence. The program reports B/S from sweep 30.

Indeed the mean waiting time is 1/d and each arrow has probability 1/d of being next. Induction over internal moves bounds the expected time to the next advance plus V of its destination divided by S by W(s)/S. Since W ≤ V + B, summing conditional expectations up to column n gives

    E[time to column n] ≤ 2 + (n−2) B/S + (max V − min V)/S.

The original process reaches the vertical line at n no later. Its passage time divided by n converges in L¹ to the same μ as passage to (n,0), by the point-to-line theorem ([Alm and Deijfen, §2.1, p. 5](https://arxiv.org/pdf/1412.5924#page=5)). The exponential law satisfies the required moment condition. Dividing by n and taking the limit proves the claim.

All arithmetic in the certificate is integer. Masks including shifts are at most 32, and there are at most 24 retained sites and 96 arrows. Addresses, indices including the G copy and batch offsets fit signed 32 bits (at most 80,000 states per batch). Each sweep starts with |V| ≤ 10S, checked after centering. There are fewer than 4 × 100 distinct phase/rank pairs. Each internal level increases the absolute bound by at most S+1 by averaging and rounding. Even 96 terms of magnitude 411S plus the ceiling adjustment fit signed 64 bits. The output uses the exact numerator and denominator.
