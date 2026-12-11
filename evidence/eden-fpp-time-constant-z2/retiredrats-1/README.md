# Longer two-edge detours in exponential first-passage percolation

For independent mean-one exponential edge times on the square lattice, the certificate gives **μ(e₁) ≥ 0.32776**. Here μ(e₁) is the almost-sure limit of T(0,ne₁)/n. The upper endpoint 0.503 in the submitted enclosure comes from Alm and Parviainen (2002). The new lower endpoint improves the 0.327010 reported in desk candidate #1068. [Published bounds](https://arxiv.org/html/1412.5924#S2.SS1) · [Preceding candidate](https://github.com/woud420/left-to-solve-biology/tree/27948879ac63d1d92a54a41ca7d02b96e1f5d616/evidence/eden-fpp-time-constant-z2/woud420-4)

## Counting a detour

Condition on the edge times of a fixed oriented self-avoiding path. Call a visit to a lattice neighbor of w a *contact* with w. If the path is a geodesic, the time between two contacts cannot exceed the sum of their two edge times to w. Candidate #1068 uses this condition for two-step square turns. This contribution additionally uses **consecutive contacts separated by four or more path edges**. For each central edge of time τ, inspect the eight path vertices on each side of its midpoint (a fifteen-step window). Count w once if it is absent from the window and two such consecutive contacts straddle the edge inside the window. A gap contributes only at those edges where this test succeeds. The extra multiplier at each counted edge is exp(−τ)(1+τ). The following argument justifies multiplying the factors even when several detours touch the same vertex.

## A center outside the path

A center has at most four contacts. Write their cumulative path times as a₁ < ⋯ < aₖ and their independent exponential spoke times as Zᵢ. All shortcut inequalities hold exactly when the intervals [aᵢ−Zᵢ,aᵢ+Zᵢ] intersect pairwise, equivalently when they have a common point. For any subset of k contacts the probability of this event is

    (k/2) ∫ exp(−Σᵢ |v−aᵢ|) dv.

Indeed, assign the largest left endpoint to its unique attaining interval. Integration over its position v gives the integrand times the number of aᵢ ≥ v. Subtracting k/2 from that multiplier gives half the derivative of the exponential integrand away from the contacts, whose integral is zero.

Group the selected gaps into connected components along the ordered contacts. In each component a gap is either a selected square turn or one of the longer gaps above. Temporarily impose the constraint on the whole longer gap of total time u. Its proposed multiplier is exp(−u)(1+u). Replacing that multiplier by the product of exp(−τ)(1+τ) over the counted edges only increases it, since 1+Στ ≤ ∏(1+τ) and each individual multiplier is at most one.

* If no two selected square turns are consecutive in a component, use only the first and last spokes. Their sum exceeds the full elapsed time S with probability exp(−S)(1+S). Splitting 1+S into the product of 1+gap time bounds it from above. This gives precisely the singleton-turn and longer-gap bounds, including when their spokes meet.
* Two consecutive square turns of times s,t have exact probability exp(−s−t)(3−exp(−s)−exp(−t)) by the integral. Only one additional gap can meet this group. By reversing time it suffices to put its duration u last. For four contacts the integral gives exp(−s−t−u) B(s,t,u), where

      B(s,t,u) = exp(−t)[2+2t−(exp(−2s)+exp(−2u))/2].

  At u=0, the four-contact event implies the original three-contact event, so B(s,t,0) ≤ 3−exp(−s)−exp(−t). Its derivative in u is exp(−t−2u) ≤ 1. Since the three-contact bracket is at least one, B(s,t,u) ≤ (3−exp(−s)−exp(−t))(1+u), as required.
* Three consecutive square turns exhaust the four spokes. The baseline bracket 1+t+(1−exp(−s))+(1−exp(−u)) bounds B from above. This follows from exp(−t)(1+2t) ≤ 1+t and (1−exp(−2s))/2 ≤ 1−exp(−s), with the same inequality for u.

Distinct components use disjoint sets of spokes. Different external centers also use different edges because each spoke has exactly one endpoint on the path. This licenses the product over components and centers.

## A center elsewhere on the path

The window may miss an actual visit to w. Suppose a new gap runs from path indices i to j, with central edge h inside it. If w occurs after the window, the chord from vertex i to w spans h. If w occurs before the window, use the chord from w to vertex j. The geodesic requires its exponential time to exceed the total path time between its endpoints. Assign τₕ to that chord, yielding exp(−τₕ), which is at most the multiplier claimed above.

No chord time is used twice at one h. The ordinary direct-chord test sees both endpoints in the window, whereas the new assignment has exactly one there. The outside endpoint uniquely determines the center, and consecutive contacts determine at most one straddling gap at h. The baseline also reserves two edge times at a chord end for an eligible square turn whose opposite corner is the other end. At the unseen end those two times cannot contain the central edge. At the seen end a turn directed into the gap toward h would visit another neighbor of w two steps later (or earlier from j), contradicting consecutiveness and the required gap of at least four. A turn directed away from the gap uses edges outside it. Thus each chord only pays for disjoint path-edge times. Distinct chords are independent given the path times.

## Transfer and arithmetic

The transfer enumerates all 3,208,299 fifteen-step self-avoiding words modulo vertical reflection. Appending a step checks for a collision against all sixteen current vertices. Forgetting older vertices gives a superset of the genuine path continuations. Row multiplicities count every allowed direction, including two directions going to the same reflected state. The central edge carries the horizontal weight x^Δ and time weight exp(−θτ), with x=269/100 and θ=30191/10000.

The inherited turn transfer expands the bracket of a chain as one plus a sum of terms. A singleton of time s contributes s. At an end of a longer chain it contributes 1−exp(−s), and internally it contributes s. For an endpoint of time s=a+b the expansion is (1−exp(−a))+exp(−a)(1−exp(−b)). Two ternary flags cover the two turns meeting the central edge. They remember whether a term has been chosen for that chain, or a choice still owes a factor at the next edge. The code checks alignment of old/new turn flags between successive windows. Each ordinary visible chord debits the time it spans, with its first or last two terms reserved when needed for a distant eligible turn. For a distant on-path corner the old turn's assigned exponential factor is bounded by the turn-chain factor, whose bracket is at least one.

If b extra centers cover this edge, its integration acquires exp(−bτ)(1+τ)^b. The program expands the polynomial and the at most two factors of 1−exp(−τ) exactly and uses ∫₀^∞ τᵏ exp(−qτ) dτ = k!/q^(k+1). Floating-point iteration proposes a positive vector. The separate check rounds the nonnegative rational matrix coefficients **up** to multiples of 2⁻²⁴ and verifies Mv<v row by row on integers, after checking the signed 64-bit accumulation bound. The dummy row has zero vector and represents absent transitions. The 28,874,691 real rows have positive entries in v, including rows with zero transition weight.

Thus the weighted sum over path lengths converges. At either end of a finite path only seven edges lie outside the central-edge computation. One may sum over every initial and terminal flag, overcounting the nonnegative expansion. The missing edges give a uniform finite factor: at most fourteen horizontal tilts bounded by x, finitely many choices of directions, and bounded-degree polynomial moments against an exponential density. For T(0,ne₁) ≤ cn the union bound over paths is therefore at most C exp(θcn) x^(−n). Summing in n and using Borel–Cantelli gives μ(e₁) ≥ log(x)/θ. The first 48 positive terms of the atanh series for log(x) certify the displayed decimal from below.

## Reproduction and attribution

Run `python3 -I run.py` with NumPy 2.2.6. It rebuilds the graph, all detour counts, the rational moments and the integer certificate from scratch.

The tilt, turn-chain bookkeeping and 15-step implementation are adapted from woud420's #1068, which builds on brightburrow's PR #47, psmcbat-debug's #355, woud420's #676/#898/#980 and mt211211's #909 (PR #151). The longer-contact rule, its joint four-spoke and chord accounting, and its transfer moments are the changes in this submission. [PR #47](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/47) · [PR #151](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/151)
