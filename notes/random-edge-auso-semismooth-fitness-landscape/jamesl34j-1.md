# Random-Edge on acyclic unique-sink cubes

Start at any vertex of an acyclic unique-sink orientation of an n-cube. At each nonsink choose a uniformly random outgoing edge. Write E(v) for the expected number of edges traversed before reaching the sink. The following are **computer-assisted upper bounds**, conditional on the earlier mathematical arguments and on the computations specified here.

| Start | Previous bound | Revised bound |
|---|---:|---:|
| Any vertex | 1.5795^n | 1.57915^n |
| One outgoing edge | 1.50415^n | 1.50282^n |

The arbitrary-start improvement comes from dimensions six and seven. The smaller base for forced starts uses deeper searches in dimensions eight and nine. The estimates are exponential and leave open whether the maximum expected time is subexponential. The model is the one in [proposal #12](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/12).

This addendum uses [Note27 at 79132117](https://github.com/jamesl34j/left-to-solve-biology/blob/79132117bf4cb4648a46e603b9681efc25747291/notes/random-edge-auso-semismooth-fitness-landscape/jamesl34j-1.md) and [Note26 at 1009c13d](https://github.com/jamesl34j/left-to-solve-biology/blob/1009c13ddedfaca7646a6460e5ad923438a83fad/notes/random-edge-auso-semismooth-fitness-landscape/jamesl34j-1.md). Keep their notation, equations (I)–(IX), and verifications unless explicitly replaced here. Both use [the two-vertex and square estimates of @sturdy4days, desk #15048](https://github.com/sturdy4days/left-to-solve-biology/blob/9df6d88750f3b58cfb81ece437b95d012612c40c/notes/random-edge-auso-semismooth-fitness-landscape/sturdy4days-1.md). In particular we keep the dimension-five estimate 9.698, the terminal rows in dimensions six and seven, the dimension-ten computation, and the comparisons in dimensions ten and eleven. The argument in [proof PR #696](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/696) uses Lean and has no dependence on these computations.

A separate [Lean proof about forced moves](#exact-reduction-for-forced-initial-moves) below gives an exact reduction, a two-move estimate and sharp bases for three through six forced moves. These results are independent of the computer-assisted bounds.

## What to check

* In dimension seven, the order after H can be chosen to force an adjacent pair. The pair must be checked as a unit for both the ordinary and the fee estimates. The two adjustments are applied separately and combined by taking the stronger one.
* In dimensions eight and nine, check that each orientation has an admissible search order and that the stopping tests enclose the real potential. Matching counts check consistency of the implementations. The coverage argument is shared.
* The auxiliary Lean statements near the end include an explicit finite-dimensional hypothesis. The full computational bounds above still need independent review.

## Terminal rows

The search must supply a closed suffix with W ≥ 20/3 and potential Φ minus the sum of its fees at most Q. The size limits required in dimensions six through nine are respectively 28, 34, 51 and 51 vertices. The first two rows use the recorded depths from Note26 and Note27.

| n | Q | Visits per traversal | Greatest depth |
|---:|---:|---:|---:|
| 6 | −1.59 | 1,467,797,461 | 28 |
| 7 | −1.91 | 36,886,864,728 | 34 |
| 8 | −1.895 | 41,233,946,009 | 34 |
| 9 | −1.55 | 2,178,113,866 | 27 |

### Terminal computations in dimensions eight and nine

The finite input Q bounds the excess of the potential over fees at the stopping suffix. See [the terminal search and integer checks](https://github.com/jamesl34j/left-to-solve-biology/blob/79132117bf4cb4648a46e603b9681efc25747291/notes/random-edge-auso-semismooth-fitness-landscape/jamesl34j-1.md#faster-terminal-traversal-in-dimensions-seven-and-eight) for the coverage argument, the symmetry reduction, and the directed rounding proof. We again use the two traversals from that argument. We lower Q in both dimensions, so the search must continue through some suffixes which previously stopped.

Make30.py derives the sources from the immutable Note27 revision. For dimension eight the compiled search and replay have space for 256 labels. For dimension nine we allocate eight 64-bit blocks and 512 labels, extend the fee table by the degree-nine fee 0.001, and preserve the ordering by making the key in the replay 8192d + 512|x| + x. The first program uses the rank of x in weight order plus 512d. Both orders agree. Each program checks every retained child using the same integer inequalities as before, with a signed-overflow trap enabled. Depth rather than the number of cube vertices bounds the bit positions used for the replay's record of insertion times.

The counts above include the shared prefix once. The logs are merged independently for each traversal by JoinEight30.py and JoinNine30.py. They must agree on both the visit count and the stop count at every depth. This compares two implementations of the same search. Any omission in the shared mathematical reductions would affect both.

## Arbitrary starts in dimensions six and seven at base 1.57915

Set b=1.57915 and Tₙ=bⁿ for n=6,7. The argument uses the notation and terminal rows in Notes 26 and 27, including T₅=9.698, the grouped opening (II)–(VIII), the pivot improvement and the fifth time row. The new ingredient is a pair of adjacent insertions forced by choosing the order after the initial suffix H. The computations below are outside Lean.

### Starting the comparison

In dimension six keep Q=−1.59 and the bound Φ(H)≤9.69. Use time origin 7.51 and allowance .006, giving Q′=−1.584. At gap D, the time at H is at most 9.69−7.51−P(D). On each grid interval take P at its left endpoint, then check the interpolated J at both endpoints. This suffices by monotonicity in time and linear interpolation in the gap.

In dimension seven keep Q=Q′=−1.91 and use time origin 12.76. We only need log W_H≤12.76. At a terminal stop, Φ is at most Q plus the largest 33 nonsink fees by the recorded maximum length 34. If the extension ends by crossing W=100, then W≤201. Otherwise it ends with a singleton on axis i. Just before it, all outmaps containing i are absent, so log W≤Q+C₆(0)=12.42562. The new vertex contributes at most 2^(1+T₆), less than .39 times exp(12.42562) by the opposite facet argument. Thus log W_H≤12.42562+log(1.39)<12.76 in this case too.

The lower bounds on Tₙ−2−Tₙ₋₁ are 3.808 and 6.97 respectively. Use δ=1/42,1/376 for the sibling estimates, and η=1/28,1/250 for the square. In each dimension (Tₙ−1)log 2 exceeds the cap on log W_H. Use the grouped cases of Note27 at s=3,4 in both dimensions and s=5 in dimension seven, with the same R≤.283. Use B₁ at degree one and the same direct cases at all other degrees. In the late comparisons, time is bounded below by Tₙ log 2−log(2R) minus the origin. This is at least 3 in dimension six and 4 in dimension seven. Use the appropriate linear interpolation, capped at the final time row, with the right endpoint for R.

### Fee time in dimension seven

Write G=P+J₄. Use (IX) of Note27 at positive fee time t=1.58830−R_A and gap D≤.5. Here R_A denotes the sum of omitted fees, and 1.58830=C₇(2)−F₂. Write Z(D,t) for the Fee29 correction, distinct from the fifth time row. The estimate used is

    log W_A + G(D) + Z(D,t) ≤ Q + C₇(0) − R_A − e.

The saving e starts at zero and will change once to .0078 in certain profiles. Use the same saving on the right of (I), including its fifth row. For constant e the usual insertion check gives (I). Fee29.py gives the heights at the first 28 positive grid points of each noninitial fee row in millionths. Use zero at all other knots and for the initial row. Times are in hundred-thousandths. Interpolate as in RowsHigh.py. The function G+Z is increasing in D, the correction lies in [0,.1), vanishes for D≥.5 and has time slopes in [0,1].

For a single insertion into positive fee time, the degree d is at least three. For d=3 the ending time is at most 1.18016 by the missing supersets argument. For either a single step or the pair below, let x,y be the old and new gaps, z the log increment of W and f the fee increment. A first failure of the displayed inequality requires log W_new>12.76+4.19, since

    Q+C₇(0)−1.58830−.0078 > 12.76+4.19+G(.5).

This covers H directly. Since z≤.72 and 2^(1+T₆)·100 < exp(12.76+4.19−.72), a first failure implies that before the step every singleton has mass ≤.01. Consequently for degree three at the first insertion we can use the conditional cut (D) with mass bound .9, since the three-face transfer (E) gives (73/83)(1+2·.01)≤.9. This sharper cut is used only for the fee inequality.

For x≤.5 and positive input fee time use induction. Otherwise the previous time in (I) exceeds 4.19−z, so G(x) is available up to a loss at most max(0,z−.19)(J₄(x)−J₃(x)). For a single insertion with x≤.5 and nonpositive input fee time, the loss may be taken as zero. Indeed, if the previous ordinary time was below 4, the displayed inequality with Z=0 follows there directly from f<.19 and the preceding numerical comparison. Thus for single steps Fee29.py needs only the loss .17 max(0,z−.19) at x≥.5. Check

    Z(y,t)−Z(x,t−f) ≤ f−z+G(x)−G(y)−loss−(e_new−e_old).

Use the smaller of .5 and the calculated upper bound for y. For fixed gaps, the time breakpoints are the knots in t and t−f and the degree-three cutoff where applicable.

### Forcing an adjacent pair

Only for grouped openings in dimension seven with s,t_open≥4, take the saving .0078 at B. If R_B≥C₇(3)−F₃=.40814, the omitted fees alone suffice, as .40814 exceeds C₇(4)+C₆(4)+.0078+.1. Otherwise B contains every degree-three outmap, since a missing one omits all its supersets.

If H already contains all 35 such outmaps, H could only end at the W=100 crossing. Neither a terminal stop of size ≤34 nor the last singleton case can contain them all. Here log 201+max P+.011+.0078 is less than Q plus the fees of the seven singletons and 35 triples, so take the saving from H.

Otherwise build B from H by always inserting a ready vertex of B of greatest outdegree. A ready vertex has all its successors already present. This order exists by acyclicity and closure. Consider the last degree-three insertion. No degree-two vertex can follow since its degree-three supersets must follow it. This insertion cannot end B since its strict supersets, of total fee .40814, would still be absent. Its immediate follower therefore has degree d=4,5 or 6. It could not have been ready before the degree-three insertion by the priority rule, so the two vertices are adjacent.

Treat these insertions as a single step, taking e from zero to .0078. Let r,s be the two weight increments divided by the respective previous totals. Put h(a)=b(1,a) in the binary entropy notation of Note27. The known neighbor has weight a=r/((1+r)s) times the follower's weight. The product of the d ratios of successor weights to that weight is 2^(−d). Thus the edge sum divided by the follower's weight is at least

    c = h(a)+(d−1)h((2^(−d)/a)^(1/(d−1))).

Indeed h(exp u) is convex by differentiation. The expression for c has its minimum dh(1/2) at a=1/2 and increases thereafter. Use the basic minimum unless the ratio box gives a lower bound above 1/2, in which case use that lower bound. With A(q,c)=b(1,q)−qc, put A₁=A(r,3h(1/2)) and A₂=A(s,c). The two entropy inequalities give

    y ≤ [x+A₁+(1+r)A₂]/[(1+r)(1+s)].

Apply (D) at both insertions, pulling the second lower bound back to x via the first inequality. For (I) check all five consecutive pairs of time rows, including the fifth row from Boost27c, using z=log((1+r)(1+s))<1 and total fee F₃+F_d−.0078. For the fee correction use f=F₃+F_d, ending time at most 1.18016+F_d, and the loss max(0,z−.18)(J₄(x)−J₃(x)) if x≥.5 or t≤f. The stricter loss at the shared endpoints covers both one-sided limits.

### Arithmetic and replay

Pair29.py uses (A) for both ratios, the upper endpoints for z and the lower endpoints for the denominator. The two numerator terms use tangent upper bounds from Tail23check.py. For (I) it suffices to test when either time is integral, since the interval between successive such values is linear. For each fixed time test the resulting comparison is piecewise linear in x. Check both endpoints and every grid crossing by either gap, rounding x down and y up. The pair checker reserves eight units of 10⁻¹² for interpolation, which covers P, J and Z at both ends, each rounded down by less than one unit, with one additional unit in the upper bound on J₄−J₃.

At the opening take the maximum of the fifth-row estimate and the fee estimate. As before, R_A+Z(D,1.58830−R_A) is nondecreasing in omitted fees, allowing the lower bound from (II) or the direct comparison. Above gap .5 or at nonpositive fee time use the usual late row. In the large-omission case the direct comparison already pays the saving and the entire fee correction. The fifth-row correction is also less than .1.

Run `python -IB Fee29.py`, `python -IB Pair29.py` and `python -IB Open29.py` with OpenLines29.txt next to the Python files extracted from Note27, including the pinned LF version of twoopen.py. Each @ row in OpenLines29.txt is a profile and m interval, optionally with a w interval. Three entries give the ordinary hint scaled by 10⁴ and five give the pivot hint scaled by 10¹⁰. As in Fixed27.py all lines and boxes are checked with directed rational bounds.

The single-insertion counts for degrees three through six are 3,067, 2,621, 1,595 and 317. The adjacent pair counts at d=4,5,6 are 3,589, 3,537 and 62,089. The opening replay checks 25 profiles, 118 boxes, 516 lines and 6,795 intervals in R.

In the adjacent-pair calculation the penalty applies at both shared endpoints. Where that penalty is active, the old Z vanishes and G minus the time loss is a convex combination of increasing rows. After adding the common gap term, each candidate correction is monotone in the gap. After adding the omitted fees, each is monotone in the omitted fees. These properties therefore hold for their pointwise maximum.

## Forced starts at base 1.50282

Apply (I)–(IX) of Notes 26 and 27 with the following replacements. The calculation assumes the terminal traversals in both dimensions and reuses Note27’s insertion proofs. It is computer-assisted, outside Lean. Set c = 1.50282 and round c^(n+1)−1 down to thousandths.

| n | Tₙ | Q = Q′ | Maximum terminal length needed | Cap on Φ(H) and time origin K |
|---|---|---|---|---|
| 8 | 38.098 | −1.895 | 51 | 20.15 |
| 9 | 57.758 | −1.55 | 51 | 31 |

Extend the stopping suffix to H as before. Each cap K covers the sum of the 50 largest nonsink fees plus Q, the crossing bound log 201 + max P + 1.1/100, and the last singleton bound Cₙ₋₁(0)+F₁+Q. Thus J₀ = 0 gives zero initial allowance. The tests (Tₙ−1)L > K and Q+Cₙ(0)−(Cₙ(2)−F₂)−F₃ ≥ K+6 preserve the start and entry conditions for (IX). Keep the FeeBoost.py correction in both dimensions and its maximum with RowsHigh.py in dimension eight.

Use T₇ = 1.5797⁷ or any smaller proven bound. In both rows Tₙ−1−(1+Tₙ₋₁) ≥ 11 allows δ = 1/4096 and, for the square in dimension eight, η = 1/2048.

* A sink is immediate. Use B₁ in both dimensions and B₂ in dimension nine. At degree two in dimension eight use the square with P alone.
* In both dimensions apply the grouped and pivot estimates for s = 3, 4, 5 with s−1 ≤ t ≤ n−1. This adds the degree-three opening in dimension nine. The crude mass bound gives R ≤ .283.
* At all degrees s ≥ 6 use the direct lines with M = 1, including degrees eight and nine in dimension nine. Bound R by .103 at degree six using (A), and by 1/s for s ≥ 7 using AM–GM on the successor weights.

For the grouped and large direct cases, TₙL−log(.566) > K+4 ensures the late row. The gap bound D ≤ 8L < 5.55 and fee-time cutoffs are unchanged.

The earlier targets through dimension seven and the bounds 86.35 and 131 in dimensions ten and eleven all satisfy 1+Tⱼ ≤ c^(j+1). The two new targets satisfy this by construction. For j ≥ 12 use the tail bound Uⱼ = .694 · 7.4 · (j+.995) · (5/4)^j / 5. The check at j = 12 and Uⱼ₊₁/Uⱼ ≤ c give 1+Uⱼ ≤ c^(j+1) throughout. The forced first step into the opposite facet gives the claimed base in every dimension. The arbitrary-start bounds from dimension eight onward also fit 1.577^n.

Run `python -IB Walk29.py` with Python 3.10+ alongside Final27.py and its dependencies from Note27, including the pinned LF copy of twoopen.py. The script recomputes every proposed line with the same integer and rational enclosures. The local run checked 41 grouped or direct profiles in 94 boxes and 3,443 intervals. Floating-point proposals may affect subdivision counts.

Walk29.py and Verify29.py take the insertion estimates of Note27 as inputs. Run the earlier checks listed below to reproduce them.

For deterministic replay, keep Verify29.py and Lines29.txt beside Walk29.py. Run `python -IB Verify29.py` in a fresh process. Each @ header specifies n,s,t and the m interval, optionally followed by the w interval. Three integers encode ordinary line parameters scaled by 10⁴. Five encode pivot parameters scaled by 10¹⁰. The replay recomputes every suggested line, continues the normal subdivision on any missing box, and checks the full R range. Its fixed subdivision covers the same 41 profiles in 97 boxes and 4,230 intervals, using 316 lines.

## Exact reduction for forced initial moves

This section is independent of the numerical searches. It uses the coordinate model in [proposal #12](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/12) and the [Lean proof at a6ef0571](https://github.com/jamesl34j/left-to-solve-biology/blob/a6ef0571b32141545b4ef8e9ff114c397b7afac4/proofs/random-edge-auso-semismooth-fitness-landscape.lean), desk #16825. The conditional estimates elsewhere in the note are unchanged.

Let $A_m$ be the set of expected lengths over all starts on all acyclic unique-sink orientations of the $m$-cube. Let $A_{n,k}$ restrict to walks whose first $k$ moves are forced. At each of those vertices there is exactly one outgoing edge. Further moves may also be forced.

**Exact identity.** Such a start requires $k \le n$. For all $m,k \ge 0$,

$$A_{m+k,k}=\{ k+t : t \in A_m \}.$$

In particular, the maximum is $k+E(m)$ if $E(m)=\max A_m$. The equality of sets concerns expectations. It makes no claim about the distribution of starts.

* **Removing a move.** Let $i$ be the sole outgoing axis. The starting vertex is the sink of its own facet perpendicular to $i$. Every other vertex of that facet precedes it in a topological order because each has a path to the sink within the facet. Hence the entire suffix from the next vertex stays in the opposite facet. Restricting the orientation preserves its later outgoing edges and their uniform probabilities. `FacetWalk.project` preserves the remaining forced moves and `FacetWalk.shorten` iterates the reduction.
* **Adding a move.** Put any chosen orientation in the upper facet. In the lower facet point each coordinate toward the chosen upper starting vector. Direct each crossing edge upward. A face meeting both layers has its unique sink in the upper layer. Giving upper ranks an offset of $2^m$ makes the orientation acyclic. The lower copy of the chosen start has just the crossing edge, and the walk in the upper facet has the original expectation. `FacetWalk.prepend` constructs this extension. Iterating it gives the reverse inclusion in `FacetWalk.attainable`.

### Consequences without a leading constant

Write $L$ for the expected number of moves and $m=n-k$. The general upper bound from `FacetWalk.scaled` is

$$L \le k+\min\left\{1.62677^m,\;\frac{(\log 2)e^2}{5}\left(m+\frac{199}{200}\right)\left(\frac54\right)^m\right\}.$$

Here $\log$ denotes the natural logarithm. For fixed $k$, the exact reduction also transports any lower-bound example in dimension $m$.

| Forced moves | Uniform bound | Lean result |
|---|---|---|
| 2 | $L \le 1.48034^n$ | `FacetWalk.two` |
| 3, 4, 5 or 6 | $L^k \le k^n$ | `FacetWalk.sharp` |
| Any $k$ at $n=k$ | $L=k$ is attained | `FacetWalk.equality` |

For each $3 \le k \le 6$, the best possible base in a bound $L \le b^n$ valid for **all** $n \ge k$ is therefore $k^{1/k}$. The lower bound on $b$ already follows by setting $n=k$. This sharpness concerns bounds with no prefactor and no excluded small dimensions. It does not determine the asymptotic growth rate. The two-move bound is an upper estimate only.

The finite comparisons check $0 \le m \le 14$ by rational arithmetic. For $m \ge 14$ the entropy majorant grows by a factor at most $67/50$ per dimension. This is below $1.48034$, and $(67/50)^k \le k$ for the four stated choices of $k$. Induction completes the remaining comparisons.

### Checking the forced-move result

Use Lean 4.33.1 and the project's Mathlib revision 0df444a3. Place the coordinate statement from #12 at commit `60baa7061e77abb1676c47226794c9710334fd8f` in `Statements/random-edge-auso-semismooth-fitness-landscape.lean`. Compile that statement in the project environment. Save the [checked proof](https://github.com/jamesl34j/left-to-solve-biology/blob/a6ef0571b32141545b4ef8e9ff114c397b7afac4/proofs/random-edge-auso-semismooth-fitness-landscape.lean) as `PrefixBase30.lean` beside the extracted `Spectrum30.lean`. The base source has SHA256 `03b6cfa1c611ba3127d7e8e9559f4a4dc98dc67dd74da37e7c67dc5244d154c3`. With the working directory and compiled statement on the Lean search path, run

```sh
lean -DautoImplicit=false -DrelaxedAutoImplicit=false -o PrefixBase30.olean PrefixBase30.lean
lean -DautoImplicit=false -DrelaxedAutoImplicit=false Spectrum30.lean
```

The five axiom reports for the new results list only `propext`, `Classical.choice` and `Quot.sound`. The base file supplies the earlier facet restriction and numerical estimates. The new source proves the reverse construction and the comparisons above.

As a separate check, `python -IB PrefixAudit30.py` enumerates all acyclic unique-sink orientations in dimensions zero through three. There are 1, 2, 12 and 728 respectively. In dimension three it checks all 5,824 orientation and start pairs using exact rational expectations. It also replays the 75 numerical comparisons. Neither enumeration nor the script is needed by Lean.

## Lean lemmas and scope

Follow29.lean imports Mathlib. Adjacent29.required proves the priority implication for the two consecutive insertions. Adjacent29.follower proves the lower bound on the sum of the binary entropy terms of the follower. Here x is the actual ratio for the known neighbor, a is a certified lower bound, b is the balancing ratio on all other edges and s indexes those edges. For the basic bound choose a largest ratio, which is at least the geometric mean 1/2, and take a = b = 1/2. When the known ratio is bounded below by a ≥ 1/2, take log b = (−d log 2 − log a)/(d−1). The product condition gives the log-sum hypothesis and b ≤ a. Adjacent29.together composes the two gap inequalities, given the separate estimates.

Bounds29.lean imports Stage23 from [the earlier build](https://github.com/jamesl34j/left-to-solve-biology/blob/1009c13ddedfaca7646a6460e5ad923438a83fad/notes/random-edge-auso-semismooth-fitness-landscape/jamesl34j-1.md#how-to-build-the-new-lean-statements). On Lean 4.33.1, Bounds29.general and Bounds29.forced derive the two all-dimension claims assuming Bounds29.Checked. This hypothesis contains all seven finite upper bounds in dimensions five through eleven. These files do not certify the search programs or remove this hypothesis.

### An alternative proof of adjacency

Corner29.lean gives another way to choose the order in dimension seven. Let S be the target B of the grouped comparison and suppose the sum of omitted fees is less than .40814. Use a proper S, which holds here because the opening vertices have been excluded. The orientation is acyclic. A set is closed when it contains every outgoing neighbor of each vertex it contains.

For clarity, closure implies downward closure in the outmaps. If u is present, the entire face varying its outgoing coordinates is present, since u is the unique source of that face. For a vertex v whose outmap is contained in the outmap of u, take the point of that face which agrees with v on its outgoing coordinates and with u elsewhere. The face varying the other coordinates from this point has v as its sink, so v is present. This is Corner29.lower.

Each triple has a strict superset represented in S, since the sum of the fees of its strict supersets is .40814. If H lacks a triple, choose a largest closed intermediate set A with H ⊆ A ⊆ S which still lacks a triple. An insertion from S into A exists and every such insertion fills all missing triples. Thus the only ready choice is the last missing triple x. There is at least one further insertion, because a strict superset of its outmap is in S and cannot be in A. Any ready choice y after x must point to x, or it would have been ready before. Its degree is at least four by downward closure and at most six since S is proper. Both the part from H to A and the part from A ∪ {x,y} to S can be ordered by successively adding ready vertices. This constructs the needed adjacent pair without a priority convention.

If H already contains all triples, downward closure gives all the singletons and pairs too. Their fees together with the triples total 18.5486. Corner29.prepaid checks that even an initial potential of 15 leaves room for the saving .0078. The bound log W_H ≤ 12.76, maximum P of 1.96651, zero initial time correction, and fee correction at most .1 suffice for this comparison. As above, the fee estimate is used only on its stated domain.

Corner29.lean imports ReverseOrder from [the same earlier build](https://github.com/jamesl34j/left-to-solve-biology/blob/1009c13ddedfaca7646a6460e5ad923438a83fad/notes/random-edge-auso-semismooth-fitness-landscape/jamesl34j-1.md#how-to-build-the-new-lean-statements). Its use of a maximal set establishes existence of the consecutive moves. The entropy and numerical checks are separate.

### From a closed set to two consecutive gap estimates

Charge29.lean imports Follow29 and Corner29. With weight exp((log 2) E(v)), the recurrence for the walk implies that the log ratios of the d successor weights to the current weight sum to −d log 2. Charge29.balance proves this identity. Charge29.basic gives the basic entropy bound by adding and cancelling an auxiliary term with ratio 1/2. Charge29.pair proves both edge estimates from a certified lower bound on the measured ratio.

Gap29.lean imports Charge29 and Nested159. The latter defines the entropy gap as log W minus the sum of the vertex terms w log w and internal edge terms b divided by W. Every internal edge in a closed set is counted once, at its tail. Gap29.step gives the exact update of this quantity for one insertion. Gap29.adjacent and Gap29.ordinary prove the two-step comparison with and without the stronger edge estimate. Corner29.adjacent supplies the readiness, edge and degree hypotheses. For Gap29.adjacent the ratio box must also certify 1/2 ≤ a ≤ r/((1+r)s). The positive old total follows from the presence of the sink.

Interval29.lean imports Nested159. It proves 0 ≤ D ≤ (n−1) log 2 for every closed set of positive total weight when n ≥ 1. For the lower bound, extend the weights by zero off the set and apply the cube entropy inequality. For the upper bound, drop the nonnegative edge terms within each of the two facets perpendicular to a fixed coordinate. Merging each crossing pair leaves an ordinary entropy on the remaining n−1 coordinates. This gives the range used in the checks through dimension eleven.

Shared29.lean imports Gap29. Shared29.single gives r ≤ 2/d. There is a further restriction for the two adjacent insertions. The successor sets are disjoint by parity. Their combined weight is at least (3w(x) + d w(y))/2 and at most W + w(x), where W precedes both insertions. In terms of the two ratios this gives

    r + d(1+r)s ≤ 2.

Shared29.restrict proves the inequality. It could discard additional boxes. Pair29.py checks the larger domain without this extra restriction.

Layers29.lean imports Shared29. Each vertex at distance two occurs under at most two immediate successors. Double counting gives a budget of 4W + 1 for the sum over immediate successors u of (4 + max(1,d(u)))w(u). The 1 covers the unique sink. Ratio29.lean imports Layers29. Removing an earliest successor repeatedly bounds the product of the factors below by the product of 4 + max(1,i) for 0 ≤ i < d. Ratio29.product gives the product of the weights from the walk recurrence. Applying arithmetic and geometric means with W ≥ 100 proves [inequality (A)](https://github.com/jamesl34j/left-to-solve-biology/blob/1009c13ddedfaca7646a6460e5ad923438a83fad/notes/random-edge-auso-semismooth-fitness-landscape/jamesl34j-1.md#a-two-step-bound-on-the-insertion-ratio), which limits the ratio intervals for the checks.

Ratio29.checked verifies the following strict upper bounds directly in Lean on the insertion ratio r. In a direct opening R = r/2. For a grouped opening, R uses the total before the insertion of y. If x = w(y)/W_B and r = w(v)/(W_B + w(y)), then R = (1+x)r/2.

| Degree | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| r below | .504 | .353 | .264 | .206 | .166 | .137 | .116 | .099 | .086 |

After the earlier imports are available, the new files can be compiled in this order.

```sh
set -e
for name in Follow29 Bounds29 Corner29 Charge29 Gap29 Interval29 Shared29 Layers29 Ratio29 Bonus29 Sharper29 Subsets29 Sequence29
do
  lean -DautoImplicit=false -o "$name.olean" "$name.lean"
done
```

## Stronger insertion estimates for future checks

The numerical work above uses the earlier inequality (A) and its wider intervals. The first refinement is independent of the numerical searches. It applies to every closed suffix A with total weight W ≥ 100 and every ready vertex v of outdegree d ≥ 3, with r = w(v)/W. It improves the local ratio constraint. The two all-dimension estimates at the start of this note are unchanged.

    (d r)^d (6/5) ∏_{i=0}^{d−1} (4 + max(1,i)) ≤ 8.02^d.

| d | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Strict upper bound for r | .474 | .337 | .254 | .200 | .162 | .134 | .113 | .097 | .084 |

Call the outgoing neighbors of v siblings. A child is an outgoing neighbor of a sibling. Each child has at most two parents among the siblings. Give a child with one parent multiplier 2 and one with two parents multiplier 1. In either case its total multiplicity, summed over its parents, is exactly two. Write m(z) for this multiplier.

For a sibling u with k > 0 outgoing edges, the product of the k ratios w(z)/w(u) is 2^(−k). Sum log t ≤ t−1 with t = 2 m(z) w(z)/w(u). If ℓ of these children have a single parent, the result is

    (k + ℓ log 2) w(u) ≤ 2 Σ_z m(z) w(z).

Use log 2 ≥ 2/3. Including the same unit allowance for the sink as in (A), the sum of sibling weights multiplied by their new factors 4 + max(1,k) + 2ℓ/3 is at most 4W + 1.

Order siblings by forward topological rank. The old product estimate follows by charging each sibling at least as many outgoing edges as it has later siblings. For the last three siblings x, y, z the old factors were 6, 5, 5. The square for each pair is reached from the earlier sibling. If y or z has at least two outgoing edges, the product is at least 6 × 6 × 5. Otherwise y points to the yz square and cannot point to the xy square, so x has a child with a single parent. If z also points to the yz square, both square children of x have a single parent. This gives (6+4/3) × 5 × 5. If z does not, y also has a child with a single parent. This gives (6+2/3) × (5+2/3) × 5. Each case yields at least 180. The increase from 150 to 180 gives the factor 6/5. The remaining arithmetic follows (A).


### Accounting for every pair

There is a stronger product comparison for d ≥ 4. It uses every subset of the siblings. For any m of them, sum their outdegrees k and their counts ℓ of children with a single parent. The totals K and L satisfy

    K ≥ m(m−1)/2,    K + L ≥ m(m−1).

Indeed the square of each pair is reached from at least one of the two siblings. If both point to it, they contribute two to K. Otherwise they contribute one to K and one to L. No other sibling can point to this square. Distinct pairs use distinct outgoing edges. Subsets29.sum_bound therefore bounds the sum of the m new factors below by 4m + 5m(m−1)/6.

Put a₀ = a₁ = 5, a₂ = 7, and aⱼ = 4 + 5j/3 for j ≥ 3. The first m terms have exactly this sum for m ≥ 3. For m = 1,2 use the individual lower bound 5. This gives the product inequality

    ∏ sibling factors ≥ ∏_{j=0}^{d−1} aⱼ.

For a proof, write the factors of a subset in increasing order p₁,…,pₘ. The partial sums of pᵢ − aᵢ₋₁ are nonnegative. Since log pᵢ − log aᵢ₋₁ ≥ (pᵢ − aᵢ₋₁)/pᵢ, summation by parts gives a nonnegative sum of log differences. Equivalently, remove a largest factor pₘ and use pₘ as a common denominator in the induction hypothesis. Sequence29.compareLogs follows the latter proof.

The two-step ratio estimate becomes (d r)^d ∏ aⱼ ≤ 8.02^d. Use the three-sibling estimate for d = 3. Here are the combined limits for W ≥ 100.

| d | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Strict upper bound for r | .474 | .319 | .230 | .174 | .137 | .111 | .092 | .078 | .066 |

Compile Bonus29, Sharper29, Subsets29 and Sequence29 in this order after Ratio29. Sharper29.checked and Sequence29.checked certify the tables directly from a closed set, a ready vertex, the lower bound on W and the degree range. The numerical work reported earlier in this note uses the old, wider intervals.

## Reproducing the calculations

Save the raw bytes of [Note26.md](https://raw.githubusercontent.com/jamesl34j/left-to-solve-biology/1009c13ddedfaca7646a6460e5ad923438a83fad/notes/random-edge-auso-semismooth-fitness-landscape/jamesl34j-1.md), [Sturdy24.md](https://raw.githubusercontent.com/sturdy4days/left-to-solve-biology/9df6d88750f3b58cfb81ece437b95d012612c40c/notes/random-edge-auso-semismooth-fitness-landscape/sturdy4days-1.md), [Note27.md](https://raw.githubusercontent.com/jamesl34j/left-to-solve-biology/79132117bf4cb4648a46e603b9681efc25747291/notes/random-edge-auso-semismooth-fitness-landscape/jamesl34j-1.md) and this file as Note29.md in an empty folder. Save Unpack29.py below in the same folder. Use Python 3.10 or later with assertions enabled and a fresh process for each check. The unpacker verifies the prior digests and extracts text only. The pinned copy of twoopen.py uses LF line endings.

```sh
set -e
python3 -IB Unpack29.py
python3 -IB Make30.py
for n in Eight30 Nine30
do
  for s in Suffix Replay
  do
    clang -O3 -std=c11 -ftrapv -march=native "$n$s.c" -lm -o "$n$s.exe"
  done
done
python3 -IB Farm30.py Eight30 128 12
python3 -IB Farm30.py Nine30 24 8
```

The first number is the number of parts per traversal and the second is the number of concurrent workers. Reducing the worker count does not affect the mathematical checks. Farm30.py requires fresh log names. It invokes both programs and checks the joined counts. Avoid fast-math. The original runs used Clang from the Windows Lean distribution, where the math functions linked without a separate -lm flag. To check the finite estimates, first reproduce the inherited terminal inputs and insertion estimates following [the earlier instructions](https://github.com/jamesl34j/left-to-solve-biology/blob/79132117bf4cb4648a46e603b9681efc25747291/notes/random-edge-auso-semismooth-fitness-landscape/jamesl34j-1.md#reproducing-this-revision), then run the following from the extracted directory.

```sh
set -e
python3 -IB Boost27c.py
python3 -IB FeeBoost.py
python3 -IB RowsHigh.py
python3 -IB FinalPeaks27.py
python3 -IB Fixed27.py main
python3 -IB Fixed27.py extra
python3 -IB Fee29.py
python3 -IB Pair29.py
python3 -IB Open29.py
python3 -IB Verify29.py
```

The first six commands recheck prior inputs. In particular, FinalPeaks27.py uses the earlier rows. The new caps for dimensions eight and nine are checked in Walk29.prepare through Verify29.py. Each table below gives depth, visits and stops. A visit counts a node of a search tree and need not be a distinct orientation.

### Dimension eight

```text
1 1 0
2 1 0
3 2 0
4 6 0
5 18 0
6 73 0
7 331 0
8 1672 1
9 9132 222
10 48951 3401
11 249113 28518
12 1204276 217071
13 5312656 1281460
14 21182831 6529561
15 74638432 27752729
16 230296819 100147317
17 615284746 303878723
18 1416925057 780108969
19 2790386077 1698318742
20 4609428186 3065939556
21 6273182831 4476827978
22 7010960451 5275970714
23 6432425301 5019625006
24 4872338288 3872766379
25 3156001381 2520301793
26 1890199088 1517395574
27 1064699347 884589410
28 495447034 419770017
29 182462673 157429581
30 56423709 45168437
31 25032405 20607772
32 8863484 7925932
33 941565 941522
34 72 72
```

### Dimension nine

```text
1 1 0
2 1 0
3 2 0
4 6 0
5 18 0
6 73 0
7 331 0
8 1672 10
9 9043 816
10 45035 5885
11 214594 45049
12 926494 255315
13 3598484 1259581
14 12209125 5126425
15 35743727 17509113
16 88787383 49108717
17 185876527 115392851
18 316635431 218247027
19 421129323 315269218
20 429614304 339840512
21 341119684 280649517
22 211808606 181377616
23 95639781 85652203
24 28574546 26256310
25 5771658 5604951
26 403788 401987
27 4229 4229
```

## Credits

This work by @jamesl34j extends the earlier notes linked above and builds on @darbybailey’s entropy method, @sturdy4days’s two-vertex estimates, and the mathematical contributions credited in those notes. Thanks to @0thomas for checking portions of a previous version and to @valentin641 for verifying the separate proof in #696. Earlier revisions used Codex with parallel assistants, Lean, Mathlib, Clang and Python. The forced-move extension used one Codex session with Lean, Mathlib and Python. It builds on the FacetWalk construction credited in the base proof. Thanks to @mettavector for checking desk #16379 and for the partial review of the computations in #16478. The earlier CC BY-SA 4.0 terms apply.

## Source files

### Unpack29.py

```python
"""In a fresh folder with Note26.md, Sturdy24.md, Note27.md and Note29.md, run
python3 -IB Unpack29.py. Extracts text only. No downloads or execution.
"""
from pathlib import Path
from hashlib import sha256
import re
assert __debug__
def read(filename,digest=None):
    data=Path(filename).read_bytes()
    if digest:
        assert sha256(data).hexdigest()==digest, filename
    return data.decode('utf-8').replace('\r','')
def get(src,key,name):
    marker='\n'+key+' '+name+'\n'
    assert src.count(marker)==1, name
    data=(src.split(marker)[1].split('\x60\x60\x60',1)[1].split('\n',1)[1].split('\n\x60\x60\x60',1)[0].rstrip()+'\n').encode()
    path=Path(name)
    if path.exists(): assert path.read_bytes()==data, name
    else: path.write_bytes(data)
    print(name,sha256(data).hexdigest())
old=read('Note26.md','d65c7bbc672215e84077d2b6833474d46cd11f13a7dd6e3505f59898853d9eb4')
other=read('Sturdy24.md','32d1f71a8329e39b3a0beb0a6686d567d3b26c0ed5acb8f4a54fcef450cd052e')
for f in ['Suffix21.c','Replay21.c','Entropy21unified.py','Tail23check.py','Better22.py','ReproduceBoth24.py']:
    get(old,'###',f)
get(other,'##','twoopen.py')
new=read('Note27.md','bf39c3f71eae7926360860d94e64fb936be145657ba594fff6eee4449f298373')
for f in ['Deep27Suffix.c','Deep27Replay.c','JoinDeep27.py','Twin27.c','Mirror27.c',
          'Check27.py','Ten27.py','Boost27c.py','FeeBoost.py','RowsHigh.py',
          'ShortFee.py','Extra27.py','FinalPeaks27.py','Final27.py',
          'Fixed27.py','Fixed27-main.txt','Fixed27-extra.txt',
          'Log27.lean','Stop27.lean','Pivot27.lean','Bounds27.lean','Swap27.lean','Order27.lean']:
    get(new,'###',f)
current=read('Note29.md')
files=re.findall(r'^### ([A-Za-z0-9_.-]+\.(?:py|txt|lean))\n\n\x60\x60\x60',current,re.M)
assert files and len(set(files))==len(files)
for f in files:
    if f!='Unpack29.py':
        get(current,'###',f)
```

### Make30.py

```python
"""Regenerate the two terminal checks from the pinned previous note.
Run after extracting the three indicated Deep27 files in this folder.
"""
from pathlib import Path
import sys,hashlib
assert __debug__
d=Path(__file__).resolve().parent
def write(f,text):
    (d/f).write_text(text,encoding='utf8',newline='\n')
    print(f,hashlib.sha256((d/f).read_bytes()).hexdigest())
def create(n,q,peak,prefix,limit):
    for kind in ('Suffix','Replay'):
        raw=(d/('Deep27'+kind+'.c')).read_text('utf8')
        assert raw.count('7,-191000,39000000000LL')==1
        x=raw.replace('7,-191000,39000000000LL',f'{n},-{q},{peak}LL')
        if n==9:
            x=x.replace('#define NN 256','#define NN 512').replace('#define CH 4','#define CH 8')
            x=x.replace('[256]','[512]').replace('available[4]','available[8]')
            x=x.replace('d*4096+__builtin_popcount(a)*256+a','d*8192+__builtin_popcount(a)*512+a')
            x=x.replace('390,200};','390,200,100};')
        x=x.replace('Twin27.c. Independent traversal for the Q8 = -1.675 terminal check.',prefix+'Suffix.c. First traversal.').replace('Twin27.c -lm',prefix+'Suffix.c -lm')
        x=x.replace('Mirror27.c. Replay of Twin27.c',prefix+'Replay.c. Second traversal')
        write(prefix+kind+'.c',x)
    y=(d/'JoinDeep27.py').read_text('utf8')
    old="(7,'Deep27',191000,42,39000000000)"
    assert y.count(old)==1
    write('Join'+prefix+'.py',y.replace(old,str((n,prefix,q,limit,peak))))
if __name__=='__main__':
    create(8,189500,39900000000,'Eight30',51)
    create(9,155000,61000000000,'Nine30',51)
```

### Farm30.py

```python
from concurrent.futures import ThreadPoolExecutor,as_completed
from pathlib import Path
import re,subprocess as sp,sys,time,os
prefix,parts,workers=sys.argv[1:4]
assert __debug__ and prefix in ('Eight30','Nine30')
parts=int(parts)
assert 1<=parts<=256 and 1<=int(workers)<=16
d=Path.cwd()
def job(side,i):
    stem=f'{prefix}{side}'
    log=d/f'{stem}-{i}.log'
    with log.open('xb') as f:
        result=sp.run([str(d/(stem+'.exe')),str(i),str(parts)],stdout=f,stderr=sp.STDOUT,creationflags=getattr(sp,'CREATE_NO_WINDOW',0))
    assert result.returncode==0 and re.search(r'^(?:PASS|REPLAY) n=',log.read_text(),re.M),log
    return log
if __name__=='__main__':
    with ThreadPoolExecutor(max_workers=int(workers)) as pool:
        assignments=[pool.submit(job,side,i) for i in range(parts) for side in ['Suffix','Replay']]
        total=0
        for j in as_completed(assignments):
            try:
                path=j.result()
                total+=1
                print(total,path.name,time.strftime('%H:%M:%S'),flush=True)
            except Exception:
                for k in assignments:k.cancel()
                raise
    with (d/f'Join{prefix}.log').open('wb') as out:
        sp.run([sys.executable,'-IB',f'Join{prefix}.py'],stdout=out,check=True)
    print((d/f'Join{prefix}.log').read_text().splitlines()[-1])
```

### Fee29.py

```python
"""Interpolation in total omitted fees after all degree-two insertions in n=7."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import Tail23check as t
from Tail23check import S,G,Dmax,loghi,ceil,potential,adj,F
from bisect import bisect_right
from functools import cache
from fractions import Fraction as R
times=[0,15000,30000,45000,60000,75000,90000,105000,118016,131860,146000]
raw=[
 [542,379,1725,2469,4576,4907,6188,7587,2718,1506,1034,82,2391,4629,8227,5291,1699,1234,3140,5923,12181,18561,27330,33091,39029,38024,27627,19268],
 [1146,739,2123,3117,7233,9079,10865,12586,9705,5493,4128,3117,4733,6375,8460,10147,10241,3262,4748,7313,13995,26509,44954,57229,57890,43240,29323,19743],
 [1712,1100,2486,3490,7573,9904,13041,16168,16571,12597,11133,10328,10277,9743,11364,10440,10241,9547,11101,9691,15574,28223,50137,69824,58681,43274,29367,19766],
 [2239,1461,2848,3856,7932,10293,13391,16515,17427,17597,17347,17059,17350,16978,18648,15887,13646,11239,13471,15629,22716,28870,52650,74612,58742,43316,29398,19786],
 [2729,1823,3210,4220,8300,10664,13775,16875,17835,17895,17755,17474,19828,22209,25561,23010,21419,15609,16633,17277,24532,36660,54559,76228,58801,43360,29427,19806],
 [3189,2186,3574,4586,8667,11035,14148,17252,18216,18258,18116,17910,20209,22396,26576,27629,27848,23142,23748,21870,28614,37643,61981,77718,58860,43403,29457,19826],
 [3623,2551,3938,4953,9034,11410,14517,17630,18594,18636,18494,18294,20587,22727,27060,27935,27848,28623,30436,30042,34483,41865,64991,78993,58913,43441,29495,19845],
 [3986,2865,4258,5272,9355,11734,14849,17954,18927,18966,18823,18623,20918,23057,27406,28254,28179,29214,30925,33902,41467,49138,67684,79078,58962,43474,29538,19865],
 [3986,4835,7151,8333,12483,15054,17839,21475,21985,22024,22327,22205,23412,26061,30925,30225,32022,29425,34257,35442,44943,56753,77985,79157,59020,43518,29568,19885],
 [3986,6616,9060,10492,15303,17996,21148,24564,25112,25150,25454,24989,27436,28551,33765,34391,33104,30708,34257,37905,46166,59655,85142,79237,59079,43561,29597,19905]
]
rows=[[0]*len(G)]+[[0]+[v*10**6 for v in r]+[0]*(len(G)-29) for r in raw]
J=t.J[-1]
assert __debug__ and S==10**12
# Times are in hundred-thousandths. Knot heights in raw are millionths.
def shape(t0):
 if t0<=0:return (0,0,1)
 if t0>=times[-1]:return (len(times)-2,1,1)
 i=bisect_right(times,t0)-1
 return (i,t0-times[i],times[i+1]-times[i])
def fee_row(value):
 q=value*10**5
 assert q==int(q)
 i,a,b=shape(int(q))
 return [R(x*(b-a)+a*y,b) for x,y in zip(rows[i],rows[i+1])]

def check():
 last=[0]*len(G)
 assert times[8]==118016 and times==sorted(set(times)) and times[0]==0 and len(times)==len(rows)
 for i,row in enumerate(rows):
  assert max(row)<S//10
  if i:assert max(v-u for v,u in zip(row,last))<=(times[i]-times[i-1])*10**7
  assert len(row)==len(G) and all(v>=u for v,u in zip(row,last))
  vals=[potential(x)+a+b for x,a,b in zip(G,J,row)]
  assert all(v<w for v,w in zip(vals,vals[1:]))
  assert vals[-1]<2*S
  last=row
 saved=t.increase,t.gain,t.cut
 t.cut=lambda a,d,M=S:saved[2](a,d,min(M,9*S//10) if d==3 else M)
 try:
  t.increase,t.gain=increase,{}
  for d in range(3,7):t.boxes(d)
 finally:
  t.increase,t.gain,t.cut=saved
@cache
def points(f):
 assert f in F[3:8] and f%10**7==0
 hi=118016 if f==F[3] else times[-1]+f//10**7
 q=f//10**7
 result=[]
 for ts in sorted(set(times+[v+q for v in times]+[hi])):
  if ts>hi:continue
  i,b,s=shape(ts-q)
  j,d,u=shape(ts)
  result.append((i,(s-b)*u,b*u,j,(u-d)*s,d*s,s*u,ts))
 return result
# Replacement for the one-step test in Tail23check. Here bill = F_d - z.
def increase(A,r,s,D,bill):
 den=S+r
 assert Dmax+A<=7*S
 D=max(D,0,-A)
 if D>Dmax:return True
 z=bill+loghi(S+s)
 pars=points(z)
 def at(x,y):
  y=min(y,S//2)
  penalty=ceil(17*max(0,loghi(S+s)-19*S//100),100) if x>=S//2 else 0
  slack=bill-penalty+potential(x)+adj(x,J)-potential(y)-adj(y,J)-5
  if slack>190*S//1000:return True
  a=[adj(x,row) for row in rows]
  b=[adj(y,row) for row in rows]
  for i,u,v,j,w,h,q,ts in pars:
   if b[j]*w+b[j+1]*h>a[i]*u+a[i+1]*v+q*slack:
    if s-r<10:raise ValueError((x,y,z,r,ts,slack))
    return False
  return True
 if not at(D,ceil((D+A)*S,den)) or not at(Dmax,ceil((Dmax+A)*S,den)):return False
 for x in G:
  if D<x<Dmax and not at(x,ceil((x+A)*S,den)):return False
  q=x*den-S*A
  if D*S<q<Dmax*S and not at(q//S,x):return False
 return True
if __name__=='__main__':check()
```

### Pair29.py

```python
"""The adjacent pair at the last degree-three insertion. Run python -IB Pair29.py."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import Fee29 as g
from Tail23check import S,F,G,Dmax,loghi,potential,adj,J,cut,root,C,ceil,hhi,hlo,loglo,prod
from functools import cache,lru_cache
from Boost27c import Z
J=J+[[v+w for v,w in zip(J[4],Z)]]
assert max(map(max,J))<26*S//100
goal=78*S//10000
assert __debug__ and S==10**12 and all(t%10**7==0 for t in F)
assert all(max(row)<S//10 for row in g.rows)
assert all(v==0 for row in g.rows for x,v in zip(G,row) if x>=S//2)

@cache
def pts(d):
 # Breakpoints t and t-F_3-F_d, up to the cutoff on the first step.
 f=(F[3]+F[d])//10**7
 hi=118016+F[d]//10**7
 out=[]
 for ts in sorted(set(g.times+[v+f for v in g.times]+[hi])):
  if ts>hi:continue
  i,b,s=g.shape(ts-f)
  j,w,u=g.shape(ts)
  out.append((i,(s-b)*u,b*u,j,(u-w)*s,w*s,s*u,ts<=f))
 return out
@lru_cache(maxsize=4096)
def vals(x):
 return [potential(x),*[adj(x,row) for row in J]]
@lru_cache(maxsize=4096)
def vals2(x):
 return [adj(x,row) for row in g.rows]
@cache
def A(l,u,d,extra=0):
 # Tangent upper bound for h(1,r)-r*(d*C+extra).
 m=max(1,(l+u)//2)
 c=d*C+extra
 z=hhi(S,m)-m*c//S
 dlo=loglo(S+m)-loghi(m)-c
 dhi=loghi(S+m)-loglo(m)-c
 return z+ceil(max((l-m)*dlo,(u-m)*dhi),S)
def pair(d,l,u,v,w):
 # r in [l,u] and s in [v,w].
 f=F[3]+F[d]
 den=(S+l)*(S+v)//S
 z=loghi(S+u)+loghi(S+w)
 assert z<=72*S//100
 bill=f-z-goal
 a1=A(l,u,3)
 a2=A(v,w,d)
 # extra cost relative to d*C
 if 2*l*S>w*(S+l):
  p=l*S*S//((S+l)*w)
  q=root(S*S//(2*p),d-1)//2
  extra=hlo(S,p)+(d-1)*hlo(S,q)-d*C
  a2=A(v,w,d,max(0,extra))
 B=a1+ceil(max((S+l)*a2,(S+u)*a2),S)
 D=max(-B,cut(l//2,3),cut(v//2,d)*(S+l)//S-a1)
 if D>Dmax:return True
 assert Dmax+B<7*S
 DZ=max(D,cut(l//2,3,9*S//10))
 def ok(x,y,strict=True):
  p,*a=vals(x);q,*b=vals(y)
  h=bill+p-q-8
  for j in range(5) if h<26*S//100 else () :
   u,w,t,r=a[j],a[j+1],b[j],b[j+1]
   if (h+u-t)*S<z*(r-t) or (h+w-r)*S<z*(w-u):return False
  # Only old gaps from DZ onwards require the fee-time test.
  if x<DZ and strict:return True
  yy=min(y,S//2)
  if yy!=y:q,*b=vals(yy)
  h=bill+p-q+a[4]-b[4]-8
  penalty=ceil(max(0,z-18*S//100)*(a[4]-a[3]+1),S)
  if x>=S//2:h-=penalty
  if yy==S//2 and x>S//2:return h>=0
  if h-penalty>10**11:return True
  e=vals2(x);k=vals2(yy)
  for i,aa,bb,j,cc,dd,vv,early in pts(d):
   pay=penalty if early and x<S//2 else 0
   if e[i]*aa+e[i+1]*bb+vv*(h-pay)<k[j]*cc+k[j+1]*dd:return False
  return True
 if DZ<=Dmax and not ok(DZ,ceil((DZ+B)*S,den)):return False
 if not ok(D,ceil((D+B)*S,den)) or not ok(Dmax,ceil((Dmax+B)*S,den)):return False
 for x in G:
  if D<x<Dmax and not ok(x,ceil((x+B)*S,den)):return False
  t=x*den-S*B
  if D*S<t<Dmax*S and not ok(t//S,x,t<DZ*S):return False
 return True
def run(d):
 top={3:504,4:353,5:264,6:206}
 for j in (3,d):
  assert (top[j]*j)**j*prod(4+max(1,i)for i in range(j))>=8020**j
 todo=[(0,top[3]*10**9,0,top[d]*10**9)]
 cnt=0
 while todo:
  l,u,v,w=todo.pop()
  cnt+=1
  if pair(d,l,u,v,w):continue
  if max(u-l,w-v)<=1000:raise ValueError(d,l,u,v,w,cnt)
  if u-l>=(w-v)*(d-2):
   mid=(l+u)//2
   todo.extend([(l,mid,v,w),(mid,u,v,w)])
  else:
   mid=(v+w)//2
   todo.extend([(l,u,v,mid),(l,u,mid,w)])
 print('degrees 3 and',d,'boxes',cnt,flush=True)
if __name__=='__main__':
 for d in (4,5,6):run(d)
```

### Open29.py

```python
"""Use the scripts unpacked from Note27. Run python -IB Open29.py."""
import sys
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
import Final27 as m
import Fee29 as t
from Pair29 import goal
from Final27 import (F,Q,S,L,lo,hi,comb,prod,charge,potential,fees,B,target,a,G,value)
b=F(157915,100000)
U=F(15883,10000)
assert __debug__ and m.q7==F(-191,100) and m.q8==F(-1675,1000)
assert m.c==F(150415,100000) and m.rows.G==t.G and m.rows.J==t.J and t.S==S
target.update({6:b**6,7:b**7})
a.bud[6]=F(-1584,1000)
a.start[6]=F(751,100)
a.start[7]=a.peak[7]=F(1276,100)
m.b=b
def delta(n):return F(1,{6:42,7:376,8:4096,9:4096}[n])

extra=F(goal,S)
assert extra==F(78,10000)
# Savings only for these grouped profiles.
def bonus(n,s,d):return extra if n==7 and s>=4 and d>=4 else F(0)
def verify():
 for n,size,q in [(6,28,F(-159,100)),(7,34,m.q7)]:
  K=a.peak[n]
  fee=sum(sorted([fees[d] for d in range(1,n+1) for _ in range(comb(n,d))],reverse=True)[:size-1])
  assert fee+q<=K
  cross=F(hi(201,1),Q)+F(t.t.P[-1],S)+F(11,1000)
  assert cross<=K
  H=charge(n-1,0)+q
  if n==6:
   assert H+fees[1]<=K
   for i,x in enumerate(G[:-1]):
    tm=max(F(0),K-a.start[n]-potential(F(x,1000),False))
    j=int(tm)
    for h in (i,i+1):
     v=t.t.J[j][h]+(tm-j)*(t.t.J[j+1][h]-t.t.J[j][h])
     assert v/S<=a.bud[n]-q
  else:
   assert cross+extra<q+7*fees[1]+35*fees[3]
   assert (target[6]+1)*F(hi(2,1),Q)+F(hi(100,39),Q)<H
   assert H+F(hi(139,100),Q)<K==a.start[n]
  assert (target[n]-1)*L>K and target[n]*L+F(lo(500,283),Q)>a.start[n]+(3 if n==6 else 4)
 assert U==charge(7,2)-fees[2] and U-charge(7,3)+fees[3]==F(118016,100000)
 assert charge(7,3)-fees[3]>charge(7,4)+charge(6,4)+extra+F(1,10)
 assert max(max(w) for w in t.rows)<S//10
 assert F(73,83)*(1+F(2,100))<=F(9,10)
 assert max(fees[3:7])<F(19,100) and hi(2,1)<Q
 assert all(v==0 for row in t.rows for v,x in zip(row,t.G) if 2*x>=S)
 assert max(v-w for v,w in zip(t.J,t.t.J[3]))<=17*S//100
 assert m.q7-extra+charge(7,0)-U>a.start[7]+F(419,100)+potential(F(1,2),True)
 assert (1+target[6])*F(hi(2,1),Q)+F(hi(100,1),Q)<a.start[7]+F(419,100)-F(72,100)
 assert F(hi(2,1),Q)<=F(72,100)
 assert target[6]-2-F(9698,1000)>=F(3808,1000)
 assert target[7]-2-target[6]>=F(6970,1000)
 for n,p in [(6,3808),(7,6970)]:
  assert 3**1000*2**p>=delta(n).denominator**1000
  assert 2**(1000+p)>={6:28,7:250}[n]**1000

def read(path):
 table={}
 for row in path.read_text('ascii').splitlines():
  if not row:continue
  fields=row.split()
  if fields[0]=='@':
   key=tuple(map(int,fields[1:4]))+tuple(map(F,fields[4:]))
   assert len(key) in (5,7) and key not in table
   table[key]=[]
  else:table[key].append(tuple(map(int,fields)))
 return table

def decode(key,w):
 if len(w)==3:return m.line(*key[:5],*(F(v,10000) for v in w))
 assert len(key)==7 and len(w)==5
 return m.pivot_line(*key,*(F(v,10**10) for v in w))

def cover(cap,top,late,lines,profile=None,n=0,s=0):
 if profile:
  assert late and not lines
  if profile not in table:return 0
  assert profile not in used
  used.add(profile)
  lines={decode(profile,w) for w in table[profile]}
  n,s,d=profile[:3]
  cap+=bonus(n,s,d)
 if n==7 and late:row=t.fee_row(U-charge(n,s)-(charge(n-1,d) if profile else 0))
 pending=[(F(0),top,0)]
 leaves=0
 while pending:
  x,y,depth=pending.pop()
  p,q=x.numerator,x.denominator
  D=F(max([0]+[u*p-v*q for u,v in lines]),Q*q)
  T=potential(D,late)
  if late:
   tm=target[n]*L+F(lo(y.denominator,2*y.numerator),Q)-a.start[n]
   if n==7:
    theta=min(F(1),max(F(0),tm-4))
    T+=max(theta*value(G,m.Z,1000*D),value(G,row,1000*D))/S
   else:
    assert n==6
    T-=max(0,4-tm)*(value(G,t.J,1000*D)-value(G,t.t.J[3],1000*D))/S
  if -F(lo(y.denominator,y.numerator),Q)-T<cap:
   leaves+=1
   continue
  assert depth<18,(n,s,x,y,profile)
  mid=(x+y)/2
  pending.extend([(x,mid,depth+1),(mid,y,depth+1)])
 return leaves

def openings():
 m.delta=delta
 m.cover=cover
 W=F(21,10)
 assert 1+2/W<=W and 1+(1+1/W)**2/W<=W
 count=leaves=0
 for n in (6,7):
  for s in range(1,n+1):
   cap=(target[n]-1)*L-a.bud[n]-charge(n,0)+charge(n,s)
   if s==1:assert B[1]<cap
   elif s in (3,4) or (n==7 and s==5):
    for d in range(s-1,n):
     _,k=m.grouped(n,s,d,cap)
     count+=1
     leaves+=k
   else:
    if s==2:
     top=F(1,2)
     M=W*(1+F(3,2*{6:28,7:250}[n]))/(1+W)
    else:
     top=F({5:132,6:103,7:84}[s],1000)
     assert (2*s*top)**s*prod(4+max(1,i)for i in range(s))>=F(802,100)**s
     M=F(1)
    leaves+=cover(cap,top,s!=2,a.direct(s,M),None,n,s)
    count+=1
 assert count==25 and used==set(table)
 print(count,'profiles',len(used),'boxes',sum(map(len,table.values())),'lines',leaves,'R intervals')

if __name__=='__main__':
 verify()
 table=read(here/'OpenLines29.txt')
 used=set()
 openings()
 print('Verified the opening comparisons for dimensions 6 and 7 at b =',b)
```

### OpenLines29.txt

```text
@ 6 3 2 1 1
2694 0 0
@ 6 3 3 0 1/2
9998 8037 0
8089 4121 0
@ 6 3 3 1/2 3/4
9533 9159 400000
7764 8094 0
6453 7429 0
@ 6 3 3 3/4 13/16
9081 9432 400000
7905 8909 15572
7195 8598 0
6049 8447 0
@ 6 3 3 13/16 7/8
8915 9635 400000
7575 9273 17641
6768 9093 339
6085 8961 0
5621 8882 0
@ 6 3 3 7/8 29/32 0 1/4
9939569003 9999999563 393578399697 9538343666 8632347745
7083598952 9935257845 2616544833 8809317575 5731361821
6126357001 9821666495 21804273 8860459502 5976899204
5182006089 9746579974 35464285 8823216443 6712510102
@ 6 3 3 7/8 29/32 1/4 1/2
9967838462 9999998501 400000000000 9173479371 5132217305
7703063062 9781941783 22189997193 9027905374 3908670185
6448063550 9506977233 710800130 8996560461 4532901709
5302690591 9267704917 225 8949059727 5404094856
@ 6 3 3 7/8 15/16 1/2 1
8787308760 9765559948 400000000000 9615237087 1321869628
6852363917 9221981217 11275978715 9336125398 2160575634
6030666417 9137746426 514540088 9457534012 2843734057
4393927575 7688077610 1809295 9419969178 3462284305
@ 6 3 3 29/32 15/16 0 1/4
7194046818 9985700577 4077730028 8996150771 5788449954
6130869835 9886857598 0 9137773400 5591115009
5084927867 9840948841 0 9069562584 6298010603
@ 6 3 3 29/32 15/16 1/4 1/2
9919462496 9999999632 398619991765 9828688774 2021985375
8020987514 9973081738 31200288486 9254262859 3972835598
6401005244 9699620930 1479424764 9269896094 4097772524
5663253048 9618060461 693421 9262071235 4661358065
@ 6 3 3 15/16 61/64 1/2 1
9852743360 9999999847 400000000000 9997577222 16728644
7300844203 9840427417 23276618684 9772074236 1489604787
6117162702 9542115584 1338961086 9638194401 2403243202
5359935238 9248196270 176135 9567089365 3027192922
@ 6 3 3 15/16 31/32 0 1/2
9852350813 9999999846 400000000000 9530546914 4109395333
8961969230 9999997495 62842225587 9534517879 4092273177
6551131474 9890752005 2551376124 9383164904 4146746969
5875114291 9842709164 0 9430142051 5230044556
5411062662 9840649812 0 9360269993 4990605138
5132546297 9824684973 150013 9366333690 5252800621
@ 6 3 3 61/64 31/32 1/2 1
9791594885 9999999847 400000000000 9986117551 3406597
7560196511 9957741432 31847424496 9881492775 821115180
6184967276 9690343470 1801864221 9721239982 2173455663
5334354161 9628813324 0 9675129092 2216607500
@ 6 3 3 31/32 1 0 1
9741408475 9999999847 400000000000 9999999845 4956074628
8376586632 9999939133 52336321618 9984038562 37993388
6491079888 9957438365 3637290340 9822434053 1933501004
6081306992 9911075043 618812793 9744964768 2585344647
5099 9870 0
@ 6 3 4 0 1/2
9998 8499 394851
8784 5227 9
@ 6 3 4 1/2 3/4
8962 8930 400000
7902 8179 0
6928 7644 0
6088 7273 0
@ 6 3 4 3/4 13/16
8481 9282 399944
7174 8806 4768
6599 8599 0
5859 8451 0
@ 6 3 4 13/16 7/8 0 1/4
9817810850 9999999847 387780585540 8103433727 5484264572
9396068323 9999999143 36184581807 8041726560 6028875482
6651078907 9843724857 430203333 8289603079 5323900467
5708326186 9695627385 93673392 8359323738 6379215506
@ 6 3 4 13/16 7/8 1/4 1/2
9949208143 9999999843 399705433243 8330260520 4405830786
6822984922 9467914041 6280924317 8583258303 3881799422
6077838940 9237922870 21784020 8470943273 4567718701
4184735489 8226060220 0 8548107456 5453670289
@ 6 3 4 13/16 7/8 1/2 1
5386694031 4506979384 400000000000 9628282081 935614890
6200961886 8328487499 3402416050 8904476735 2761181526
4280711617 5726647901 26637 8735346970 3450725316
@ 6 3 4 7/8 29/32 0 1/4
9773886960 9999999797 399943185249 8703071485 6418137259
6831214194 9971410547 2130490619 8544263051 5445557217
5615236374 9828818549 0 8682878819 5527724792
@ 6 3 4 7/8 29/32 1/4 1/2
9822625340 9999999839 399567048073 9086710866 4405915576
6823687227 9682699030 7921824007 8856062112 3624345045
5970220103 9528961394 111728640 8867424357 4123786724
4394126835 9255925168 957 8890158167 5308105314
@ 6 3 4 7/8 15/16 1/2 1
8540241991 9955237122 398507823632 9847623763 762812307
6430971263 9288206757 5845338955 9359210441 2173391516
5930020356 9183128949 1889887960 9369840327 2447529368
5140297407 8988331904 68665503 9419385809 3033053223
@ 6 3 4 29/32 15/16 0 1/2
9626290809 9999999570 388951885694 9628620506 3056779643
7617466382 9996540870 18338159525 9194732425 3789976263
6501018706 9853107036 4107692207 9048116936 3816794385
5845444249 9772342397 36957773 8943915964 4672563308
5229982021 9722772290 1143858 8929517145 5088073591
4710175608 9678412640 0 8927809099 5453963615
@ 6 3 4 15/16 31/32 0 1
9577549383 9999999846 400000000000 9946482583 1306030
6923773164 9948534657 13546304680 9610898441 1172242811
6023 9715 1309
5403 9669 0
4704 9632 0
@ 6 3 4 31/32 1 0 1
9423240308 9999999847 399764209460 9998172678 2035672
6225455715 9985700602 3748165704 9886516361 1118962648
5813925956 9952493683 832947643 9770160667 1713294316
5449652387 9923376383 59928177 9735749527 2250217592
4976708385 9886236558 0 9694838189 2715676704
@ 6 3 5 0 1/2
9998 8821 400000
8965 5603 0
@ 6 3 5 1/2 3/4
9301 9260 400000
7759 8091 2926
6380 7397 0
@ 6 3 5 3/4 1
8928 9770 400000
6337 9185 8294
5957 9096 3244
5556 8999 92
@ 6 4 3 1 1
9999 0 400000
8216 0 26881
6623 0 0
@ 6 4 4 0 1/2
9998 6986 0
9198 5300 0
@ 6 4 4 1/2 1
9999 9999 400000
7820 8458 14892
7549 8263 2252
7180 8042 0
6299 7499 0
@ 6 4 5 0 1/2
9998 7303 0
9262 5489 0
@ 6 4 5 1/2 1
9999 9999 400000
7390 8176 1604
6301 7501 0
@ 7 3 2 1 1
@ 7 3 3 0 1/2
8080 4108 0
@ 7 3 3 1/2 3/4
7764 8094 0
5535 7044 0
@ 7 3 3 3/4 7/8
6857 8928 2205
6207 8777 0
@ 7 3 3 7/8 1
6207 9597 4246
5851 9556 1018
5371 9499 0
@ 7 3 4 0 1/2
9998 8583 400000
8790 5236 0
@ 7 3 4 1/2 5/8
9574 8332 400000
8204 7065 0
6361 6679 0
@ 7 3 4 5/8 3/4
8615 8956 400000
7578 8374 8704
7025 8060 0
6274 7848 0
5470 7594 0
@ 7 3 4 3/4 13/16 0 1/4
9942834076 9999999847 400000000000 8168095248 6359136364
6832263178 9694671697 539113643 7748133499 5633452881
5549395032 9549773244 2641995 7711896094 6510408465
@ 7 3 4 3/4 13/16 1/4 1/2
9968123400 9999990880 392755749547 7643628425 2981667846
7050567904 9219812897 11011613098 8146844462 4153570216
6184654046 8678406830 0 7778096164 5009304189
@ 7 3 4 3/4 13/16 1/2 1
7354092404 7911687857 392401416485 9310957647 4310046102
5249730200 5521352366 262544 8080100602 3556952719
@ 7 3 4 13/16 7/8 0 1/4
7633494462 9895419751 275158986435 8909657749 7304396790
6737012328 9876699507 2180664504 8251319361 5530168159
5729805444 9750312757 23829770 8220497405 5709311738
4726181264 9615400155 1406855 8256058657 6764738695
@ 7 3 4 13/16 7/8 1/4 1/2
9912199923 9999999847 399955600622 8689382194 4028755457
6933147595 9492227343 13240969965 8589573755 3780024961
5981727849 9293058442 426843246 8536182192 4490248873
4759193025 8952619386 0 8522466956 5395538485
@ 7 3 4 13/16 7/8 1/2 1
8072437430 9392961270 400000000000 9405068760 2056589784
6328373779 8634033195 9282869776 9057403943 2659741752
5269721878 7192449711 0 8692932123 3360950194
@ 7 3 4 7/8 29/32 0 1/4
9805315654 9999999847 400000000000 8921667083 6323010639
7042202852 9994479906 5692350075 8615110578 5667597970
5640137483 9831410193 9621 8676208352 5470008776
4873765791 9786623885 180237 8656422283 6021636996
@ 7 3 4 7/8 29/32 1/4 1/2
9743960416 9999998934 341593156158 9096589196 2051001473
7377209789 9947754177 22584306804 8932379579 3838543806
5916367312 9537679148 1266979825 8884601050 4115777466
5177137341 9421451990 35472 8884847649 4668050345
@ 7 3 4 7/8 15/16 1/2 1
8355935655 9935769624 400000000000 9790578194 713812725
6500086519 9297834313 10644245699 9369379161 2176493889
5461271299 9062423158 1103150879 9411686930 2849101559
4887530012 8806567352 21751428 9324583808 3063923441
@ 7 3 4 29/32 15/16 0 1/4
9688004282 9999999847 399999824367 9134250921 6523435169
7886583489 9999999830 14907324458 9027221918 5937086268
5590145123 9882650715 0 9032419329 5458106823
@ 7 3 4 29/32 15/16 1/4 1/2
9701650757 9999999846 400000000000 9181039117 4032038542
8648460229 9999996835 55205071101 9256119535 4069930568
5914666707 9692884225 1944617614 9131296341 3736660107
5227459670 9628486276 1881145 9136237067 4202875541
@ 7 3 4 15/16 61/64 0 1/2
9505292059 9999999847 399993073388 9999999846 8209950660
6286550359 9974663707 4760948975 9409937762 3534464839
5778938844 9894979363 913121543 9310803344 3787217623
5353023779 9861769373 262586 9244696585 4226624278
5052907069 9845627516 204131 9255109133 4532464657
4974031817 9837626730 0 9247252266 4632073983
@ 7 3 4 15/16 31/32 1/2 1
9566262472 9999999847 400000000000 9999714893 1505425
6998710434 9963312126 24391149101 9880019439 710173446
5680881230 9607717380 2188855499 9606571298 1994103621
5242492383 9565553654 804240 9625361638 2247598239
@ 7 3 4 61/64 31/32 0 1/2
9502778948 9999999847 397054166999 9799448368 5217694018
7222716626 9999995477 12349123724 9597550778 3727141488
5479516925 9920739286 529587 9462141540 3708934251
4794904498 9899158860 90125 9445519345 4211162046
@ 7 3 4 31/32 1 0 1
9335579708 9999999842 399540024690 9999836779 58462115
6323563800 9993712447 6534599822 9913116336 676555729
5793935162 9963200534 2119708119 9812967497 1644134283
4757 9860 0
@ 7 3 5 0 1/2
9998 8800 400000
8958 5586 0
@ 7 3 5 1/2 3/4
4938 1 400000
7724 8071 7453
7165 7761 0
5409 6993 0
@ 7 3 5 3/4 7/8
9001 9587 400000
6917 8943 12626
6332 8804 785
5594 8648 0
@ 7 3 5 7/8 1
9366 9998 400000
6582 9640 17970
5741 9543 2976
5175 9476 0
@ 7 3 6 0 1/2
9998 8997 400000
9104 5938 3
@ 7 3 6 1/2 1
9425 9712 400000
5843 7921 6185
5501 7750 2059
5253 7626 111
@ 7 4 3 1 1
9996 0 400000
6623 0 0
@ 7 4 4 0 1/2
9998 6986 0
9198 5300 0
@ 7 4 4 1/2 3/4
9998 9691 400000
9044 8243 49249
8793 8008 3438
8032 7778 0
6867 7107 0
@ 7 4 4 3/4 13/16 0 1
8600771258 8432892439 388526876102 8219753308 4664849819
7973 8433 0
6423 8282 0
@ 7 4 4 13/16 7/8 0 1/2
9999990000 9999999413 399859429619 6998523705 877044576
8881914267 9775765693 399827904662 8898900147 4495342230
7769393198 9497409003 31824807781 8540429780 5797925401
7731778971 9504452498 10822415503 8530891606 5741765510
7528110353 9457566667 7036208504 8478171691 5876824009
7476136138 9437667138 2191242933 8477227071 5962997331
7189029364 9276767865 38936394 8508451338 6598104227
6198 8770 0
@ 7 4 4 13/16 7/8 1/2 1
7488042064 7966824716 399508280426 9265360689 2981455002
6958804416 5743192498 0 8665202551 3337039263
@ 7 4 4 7/8 29/32 0 1/4
9931826613 9999865700 400000000000 9109277926 4567110511
8624037625 9996394595 112852238818 8768496845 6602952304
7683378798 9857427950 39726744898 8952784639 5836799743
7477258340 9834277511 8201279842 8914699719 5914788127
7102677173 9793414256 183839 8874120628 6350020561
6296822149 9704825801 11410635 8851297226 7075166872
6013371810 9673848128 34848 8834989920 7263583181
5812351778 9646774199 315933 8827581168 7407097674
@ 7 4 4 7/8 29/32 1/4 1/2
9999990000 9999999847 400000000000 9277393715 9660396806
8051887530 9793959173 399893666319 9113722942 2816426885
7413242854 9437259523 30099249421 9017792253 4915674291
7296481469 9306250097 4518610171 8911768193 5182528313
6830462484 8801414537 71412 8863199170 5228897123
5507092897 7017291186 116630 8897553374 5316599274
@ 7 4 4 7/8 15/16 1/2 1
7935811800 8932979868 381129494789 9360282644 1206213030
7146269807 9062764300 25520586389 9451633857 2978253346
6996264821 8503013729 2681342047 9346651387 3305687650
6192712819 7180342300 463048 9345740489 3388525110
@ 7 4 4 29/32 59/64 0 1/4
9999990000 9999999847 400000000000 9999999847 9999990000
9077807353 9999994204 400000000000 9028748127 5789414284
7729810495 9934622357 44073174422 9048193034 5798209348
7410759056 9875644310 8564393960 9109263185 5696784539
7228533265 9853402760 144658681 9059230418 5963766390
6479963397 9809308396 4677541 9058568062 6576042246
6017599047 9757547643 5033650 9059437279 7095594906
5851249757 9752075206 0 9046630318 7118106317
5809394191 9735392644 2462 9059836031 7274364382
5784301477 9740345748 168400 9050504457 7217290228
5734285234 9736801134 0 9047631479 7237788894
5713752575 9736475601 19911 9045122735 7234951581
@ 7 4 4 29/32 15/16 1/4 1/2
8138561525 9864998239 397089729043 9227692663 4433694026
7422579045 9689821384 34266893776 9294973280 4261203992
7273715487 9661494391 11537958932 9270523082 4291766071
7139416394 9619850693 4219709219 9260939241 4646746067
6811520692 9560877686 100678936 9339357850 5286719833
5785927068 8714166640 82163 9244981207 5210652170
@ 7 4 4 59/64 15/16 0 1/8
9999990000 9999999847 400000000000 9999999847 9532163926
9151886429 9999999847 400000000000 9226500811 7914915150
7857098114 9999895609 18634594359 9151401917 7288479463
7429739264 9994945092 2245629531 9147070445 6854741416
6745919025 9965753993 544439 9204564486 6736475771
6123760323 9912557679 70954 9229647427 6985173894
@ 7 4 4 59/64 15/16 1/8 1/4
8922410075 9999998700 384454403455 9245963258 5793527219
7756663813 9977545204 49142497647 9180645594 5902342589
7393475904 9910720154 9240056702 9226770900 5537024594
7111804460 9800240459 0 9230690946 5340994974
6168113577 9734075864 1494 9238414255 6064278782
@ 7 4 4 15/16 121/128 0 1/8
9999990000 9999999847 400000000000 9999999847 9532104382
7912521051 9999998506 22580902804 9329749973 7345750005
7447107734 9999218263 3314502751 9280125756 6900335688
6751655785 9982128411 28907 9289830052 6685520247
6141604521 9930015202 2466909 9350647499 6884689018
@ 7 4 4 15/16 121/128 1/8 1/4
8885661025 9999999846 399973709453 9411635892 6427177988
7820908652 9997599226 58121046398 9353028995 6034476710
7413806419 9953968765 10405771472 9300679348 5549718594
7098442355 9840611539 30335425 9327765995 5122574741
6165065378 9780738911 103489 9340452791 5946671738
5577494097 9731094430 901292 9352696271 6470060150
@ 7 4 4 15/16 61/64 1/4 1/2
8861005907 9908052806 400000000000 9727751875 6203849180
7411766932 9794030484 36845715330 9468026579 3952287669
7284110733 9781033456 14395880149 9470513032 4110373885
7202147100 9772199334 7469507449 9473379373 4220048078
7007364217 9728089188 99833 9428249349 4452257467
6067308722 9524353643 5942 9427556012 5154616703
@ 7 4 4 15/16 61/64 1/2 1
9999990000 9999999847 400000000000 9999703811 1285486
7947575317 9696417963 400000000000 9725951512 2166953229
7245391738 9464428248 30820701841 9632284408 2668276184
7119744182 9335872064 10820378828 9566992211 2771343223
6981896219 9108432272 2220940588 9542540684 3275743539
6206972234 8074200271 0 9493129621 3214424005
@ 7 4 4 121/128 61/64 0 1/8
9359820125 7151610185 400000000000 9999999847 9999990000
7930732819 9999999835 24740371445 9421409803 7372974653
7473406478 9999886826 4256154694 9375478501 6947914037
6795999980 9993980885 482912 9362758295 6814555205
6128448390 9961952507 1598398 9393003004 6775901847
@ 7 4 4 121/128 61/64 1/8 1/4
8888766637 9999999847 392434238524 9495540651 6314591117
7453661387 9985015966 12187665063 9394887033 5591374822
7247154978 9943747201 3678577503 9373072733 5321980710
6910950731 9877036681 484478 9425346852 5151583320
6086003807 9820253472 112165 9437660148 5852033270
@ 7 4 4 61/64 123/128 0 1/8
9999990000 9999999847 400000000000 9575164906 7245109778
7873334938 9999999774 24232156930 9484754323 7133107148
7513354213 9999992864 5426138548 9469903004 7003309737
7225153674 9999528768 0 9439082691 6662040058
6361894441 9988298741 1203870 9451835591 6782822882
5790597238 9962068127 188190 9469109594 6729406292
@ 7 4 4 61/64 123/128 1/8 1/4
9798761850 9999999847 400000000000 9584475575 7378234214
7508887749 9997011920 14398552871 9487900453 5640462823
7285545297 9980272435 4736901374 9457645256 5382102802
7128942997 9945889469 139125066 9455417831 5078786330
6340558219 9876322115 85588 9496006910 5199080551
5853806827 9849498765 180266 9511177600 5760274907
@ 7 4 4 61/64 31/32 1/4 1/2
8545544744 9999887249 397737055764 9715345277 4082224393
7407424295 9866199299 39275414592 9583501367 3644004651
7241935780 9853678899 15456140903 9582820778 3736748559
7198014457 9847769290 9179949603 9591865325 3867278713
7141940169 9850501035 5422452137 9566362018 3677984207
7016710442 9837476424 98699478 9588377170 3998629079
6328709999 9786288487 6403891 9606987485 4787020445
5880513148 9762624889 33769 9598306970 4992059110
@ 7 4 4 61/64 31/32 1/2 3/4
7820893960 9921779218 397134250481 9749760335 2014603298
7340334542 9782028513 36667213452 9691522768 2950406648
7216276924 9776153552 14895387917 9678582479 2921331609
7161525273 9770492493 10307288516 9682574657 2999295941
7103522700 9766899186 5912499040 9679615868 3012595267
6923646636 9656402287 26968328 9659382302 3109241108
5919185639 8816078745 0 9661733044 3225831381
@ 7 4 4 61/64 31/32 3/4 1
10000 999950 400000000000 9999999847 2475788025
7822813219 9868781689 344647065077 9899630655 1201351963
7239472903 9662446161 33918596430 9810632595 1578684038
7142793287 9612267151 13138638040 9812665954 1766311760
6950044752 9157700664 2305637887 9780498213 1741279537
6201460992 8000260078 1968 9769240244 1698750730
@ 7 4 4 123/128 31/32 0 1/4
9999990000 9999999847 400000000000 9999999847 10000
8910509755 9999999799 400000000000 9621798800 6393048725
7586278764 9999746832 17268340835 9579539077 5699951092
7346408027 9996904829 6317910817 9555139851 5443639615
6953657262 9958669202 8633424 9521672786 5101585387
6394774201 9939569031 824755 9536998367 5530828247
5995328981 9933124843 1155547 9541931608 5805928114
5819894971 9925094678 20680 9541928181 6079539946
@ 7 4 4 31/32 125/128 0 1/4
5186113175 999950 400000000000 7429328776 10000
7697903614 9999995983 21246753168 9669534237 5773964595
7435107994 9999857689 8456992712 9650856031 5520513716
6992811035 9990187448 0 9608893578 5061567734
6206587331 9955185278 1029784 9610041552 5298696383
5917492857 9948374386 155550 9620930172 5636143675
@ 7 4 4 31/32 125/128 1/4 1/2
10000 9999999847 400000000000 9999999847 6287365597
8481371614 9999999422 367873241159 9871386011 4618300492
7616817100 9994413791 54113352814 9750760820 3880086072
7378761240 9976481508 20359654653 9714698775 3574632338
7238202120 9940248762 10139202235 9699334537 3459582066
7118339629 9897110346 4243765982 9679959178 3517647871
6933428148 9886127949 18991745 9691076962 3881967173
6314072659 9863771364 8633345 9690283602 4260278142
5912455477 9843192069 11814 9702019013 4702062454
@ 7 4 4 31/32 125/128 1/2 3/4
8263494996 9998590861 398986530822 9859981246 2448095077
7383526344 9904643252 41253241813 9806208264 2258181060
7229540419 9851634924 15874345439 9753913636 2632306149
7154668039 9846687631 8649318852 9750340674 2668083782
7073376467 9840924531 4085001090 9754463411 2773543574
6783336414 9815135382 25456977 9761610192 3137875723
5987474410 9570318357 1605558 9743872461 3551877376
@ 7 4 4 31/32 125/128 3/4 1
8009133445 9987120780 395083687617 9970834017 448465935
7262992968 9800168491 37221375647 9879276978 1486430271
7180400439 9795986588 15182865722 9874153710 1460047913
7138010965 9769529672 7838585004 9870989977 1578541795
6869308607 9451123034 0 9825062359 1674308896
5896788830 8433475172 32 9827069399 1694700371
@ 7 4 4 125/128 63/64 0 1/4
9723215334 9999999791 400000000000 9999163720 5209658507
7761831956 9999999844 24196855459 9756311757 5802058777
7367858125 9999987278 5242077366 9731751623 5408000339
7098796466 9999210368 65443 9708877114 5158907586
6252442768 9985815941 0 9710488890 5077184190
5818022005 9966932654 0 9714609900 5238261544
@ 7 4 4 125/128 63/64 1/4 1/2
8664236042 9999999821 400000000000 9824518678 4130245347
7374281003 9995936303 14027546897 9782382157 3527113283
7163991662 9975691001 4737729521 9763797985 3342236603
6897457893 9934491092 72479472 9733745130 2930510447
6133115485 9905587724 34024 9755582246 3946147135
5806766726 9896450512 0 9761238466 4226368676
@ 7 4 4 125/128 63/64 1/2 3/4
8451189291 9999975228 374739680238 9845159311 6895713543
7495119083 9984116744 49497364503 9873007922 1955232991
7279550656 9941359744 18373602432 9855882909 1942822329
7190913022 9918674007 9744241041 9831562428 2224678502
7091637604 9892536298 4355494499 9804382756 2455721391
6885712265 9885520328 2120970 9805645547 2587666966
6109275196 9860691087 612122 9807689708 2995775639
5611869163 9733004315 0 9828508720 3051930124
@ 7 4 4 125/128 63/64 3/4 1
8672821810 9999999757 392278514977 9999988561 35685985
7379346461 9929708286 42996284766 9934795146 1020209510
7204685612 9859216710 15930094691 9900369864 1296776487
7119615423 9859213502 8170289017 9882749809 1123078477
7044154381 9854515729 2888686562 9891749771 1241603260
6795557686 9842769475 491235 9898010282 1394246064
6017748641 9462084528 120205 9883728185 1676788930
@ 7 4 4 63/64 253/256 0 1/2
10000 349845408 400000000000 8096833415 618495529
7603316639 9999993970 20765004652 9861706642 3625073174
7349951450 9999813908 8352867144 9850155758 3444978013
6941491805 9988194053 0 9826504854 3119226204
6197883754 9972455272 1972 9815557886 3739734579
5943404100 9968768833 0 9811620985 3989691990
5745315301 9966303125 0 9811057763 4163817036
@ 7 4 4 63/64 127/128 1/2 1
8603607934 9999999755 400000000000 9999997296 223826173
7617399989 9996508644 55998256310 9988472634 712029987
7324102366 9988809332 22800742626 9942963331 545381821
7250997143 9975372287 11668287954 9945974182 1018497553
7171193635 9963890762 6665572409 9911988784 930204086
6871330380 9932406806 43544105 9895653089 1388898036
6297928705 9894983593 22942 9879606911 1790487646
5882870007 9878929529 4937847 9901431057 2322609005
@ 7 4 4 253/256 127/128 0 1/2
10000 999950 400000000000 9936793161 9999990000
7693757433 9999999847 23815718230 9898578438 3650220041
7306784305 9999983902 5223017122 9883754791 3364661735
7044633070 9999220987 8814645 9872748691 3176165381
6222514142 9985104567 0 9869819427 3140135990
5817751159 9980711873 41226 9862788340 3599141189
@ 7 4 4 127/128 255/256 0 1/2
7063615441 2081737017 400000000000 9978925927 4918419725
7797816789 9999999847 30635402930 9946398725 2633157294
7396157572 9999999843 6800712227 9922537425 3306305446
6761676900 9999963029 0 9912653755 3122374644
6044126164 9998615376 472 9913185488 3111314946
@ 7 4 4 127/128 255/256 1/2 1
9991448611 9999898213 400000000000 8382653407 9999990000
7561159887 9999992566 20642709188 9999692667 69079705
7274660448 9998763953 6621062348 9993771097 547955727
6962985506 9993428909 3425249 9975976807 640059021
6123235898 9975618362 2503480 9957821679 1260659371
5736421368 9947336795 803502 9939786010 1794218498
@ 7 4 4 255/256 1 0 1
8932442151 9999995399 400000000000 9999998941 8359140792
7631388822 9999999847 23970048237 9999934928 121119798
7357958313 9999999845 6377766739 9999974222 60902667
6743343711 9999953579 18677 9999369595 685885900
6077968933 9999283392 0 9989007342 612280698
@ 7 4 5 0 1/2
9998 7303 0
9262 5489 0
7001 1895 0
@ 7 4 5 1/2 3/4
9998 9912 400000
8981 8496 399874
8730 8318 36356
8595 8161 10602
8290 7957 0
7217 7291 0
@ 7 4 5 3/4 13/16
9999 9998 400000
8511 9016 400000
8308 8837 39694
8237 8762 21214
8164 8685 10946
8052 8568 2227
7126 8398 0
@ 7 4 5 13/16 7/8 0 1/2
8620801441 9321559064 382397477116 9207321434 8162570007
7661892502 9571817226 20772657092 8336362317 5072604507
7511929241 9533437566 6154247537 8323170133 5268574594
7307644084 9388539729 41563087 8450851962 6125907692
5760822831 9051258653 703022 8200821006 6780899285
@ 7 4 5 13/16 7/8 1/2 1
32949649 1765613330 399914651732 7379283917 1305676884
6872682547 6374366740 15282186 8548242619 3140422890
@ 7 4 5 7/8 15/16 0 1/2
8304910540 9966916962 394466765809 8687964538 3033894449
7256892246 9797977655 11731549904 8456936015 3436993400
7188334495 9729976559 3172279028 8824103574 4788268342
6625118043 9621833362 150592487 8890592042 5768970167
5818515098 9553660091 691242 8799376779 5974312096
@ 7 4 5 7/8 15/16 1/2 1
7582200952 9251027623 400000000000 9497964774 2748434423
7014235682 9133608155 5756808246 9396935192 2641695675
6584833480 8689033590 0 9369407729 3415007721
@ 7 4 5 15/16 31/32 0 1/2
8565251431 9999970403 400000000000 9473160764 3744915566
7310303294 9899022183 11522968925 9334550519 3777134436
6931081511 9870932762 0 9289803139 4209366971
5977343494 9815519800 29030582 9320794127 5207164611
@ 7 4 5 15/16 31/32 1/2 1
7642139237 9605857048 400000000000 9810755967 3445851780
7285731472 9735812465 14675498666 9728338474 1955361540
6985536869 9612514385 3603065031 9634057821 2093077278
6404298271 9512420290 19877031 9676121208 2733784889
@ 7 4 5 31/32 1 0 1
8214957035 9999976907 399869523050 9954230260 633052793
7297760916 9965992178 14540871293 9824547504 1623610114
7046192929 9915651464 3213701612 9709432644 2249707320
6886638432 9897317415 10942551 9703117360 2569812818
5847241074 9865684401 10102836 9719899144 3240510368
@ 7 4 6 0 1/2
9998 7575 400000
9322 5684 0
@ 7 4 6 1/2 3/4
8913 8523 400000
8462 8107 7896
7523 7461 0
@ 7 4 6 3/4 1
8185 9432 400000
7433 9202 14332
7214 9136 4747
6706 8984 0
@ 7 5 4 1 1
9157 0 400000
8172 0 11611
7449 0 0
@ 7 5 5 0 1
9403 7818 400000
7974 4043 2
6904 2273 0
@ 7 5 6 0 1
9985 9941 397098
8746 5783 388409
7766 3637 0
```

### Walk29.py

```python
"""Forced-start update for the abstract walk. Requires published Note27 modules.
Fresh process, Python 3.10+ with assertions enabled. Run python -IB Walk29.py.
Changing the terminal rows requires separate traversal certificates.
"""
from pathlib import Path
import sys
assert __debug__ and len(sys.argv)==1
sys.path.insert(0,str(Path(__file__).resolve().parent))
import Final27 as base
import Tail23check as t
from Final27 import F,Q,L,lo,charge,fees,B,target,a,comb,prod

c=F(150282,100000)
bounds={8:(51,F(-1895,1000),F(2015,100)),9:(51,F(-155,100),F(31))}

def prepare():
    assert base.c==F(150415,100000) and base.b==F(15797,10000)
    assert t.S==base.S and 1<c<base.c
    assert all(F(t.F[i],t.S)==fees[i] for i in range(10))
    base.c=c
    base.q8=bounds[8][1]
    for n,(size,q,k) in bounds.items():
        a.bud[n]=q
        a.peak[n]=a.start[n]=k
        goal=target[n]=F(int((c**(n+1)-1)*1000),1000)
        # Terminal suffix, extension to H, and zero initial adjustment.
        costs=sorted((fees[d] for d in range(1,n+1) for _ in range(comb(n,d))), reverse=True)
        assert sum(costs[:size-1])+q<=k
        assert F(t.loghi(201*t.S)+t.P[-1]+t.ceil(t.K,100),t.S)<=k
        assert charge(n-1,0)+fees[1]+q<=k and max(t.J[0])==0
        assert (goal-1)*L>k and goal*L+F(lo(500,283),Q)>k+4
        # At activation, the late row or the bound of 2 is available.
        omitted=charge(n,2)-fees[2]+fees[3]
        assert q+charge(n,0)-omitted>=k+4+2
        assert goal-1-(1+target[n-1])>=11
        assert 3*base.delta(n)*2**11>=1
        print('dimension',n,'goal',goal,'terminal',q,'time origin',k,flush=True)

def starts():
    profiles=boxes=leaves=0
    for n in (8,9):
        for s in range(1,n+1):
            cap=(target[n]-1)*L-a.bud[n]-charge(n,0)+charge(n,s)
            if s==1 or (n==9 and s==2):
                assert B[s]<cap
                continue
            if s in (3,4,5):
                for degree in range(s-1,n):
                    count,total=base.grouped(n,s,degree,cap)
                    print(n,s,degree,count,total,flush=True)
                    boxes+=count
                    leaves+=total
                    profiles+=1
                continue
            if s==2:
                T=F(21,10)
                eta=F(1,2048)
                assert 1+2/T<=T and 1+(1+1/T)**2/T<=T
                M=T*(1+3*eta/2)/(1+T)
                top=F(1,2)
            else:
                M=F(1)
                top=F(1,s)
                if s==6:
                    top=F(103,1000)
                    assert (2*s*top)**s*prod(4+max(1,i) for i in range(s))>=F(802,100)**s
            total=base.cover(cap,top,s!=2,a.direct(s,M),n=n,s=s)
            assert total,(n,s)
            leaves+=total
            profiles+=1
    assert profiles==41
    print('profiles, boxes, intervals',profiles,boxes,leaves)

def finish():
    # Rechecks 0 through 7 using Note27's previous ordinary targets,
    # the n=10,11 budgets, all 12 forced comparisons, and the tail ratio.
    base.finish()
    small=F(1577,1000)
    assert all(target[n]<=small**n for n in range(8,12))
    assert F(694,1000)*F(37,5)/5*(12+F(199,200))*F(5,4)**12<=small**12
    assert F(5,4)*(13+F(199,200))<=small*(12+F(199,200))
    print('Ordinary from n=8:',small,'forced from n=1:',c)

if __name__=='__main__':
    prepare()
    starts()
    finish()
```

### Verify29.py

```python
"""Replay the proposed lines in Lines29.txt. Use python -IB Verify29.py."""
from pathlib import Path
from fractions import Fraction as F
import sys
assert __debug__ and len(sys.argv)==1
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
import Walk29 as update
base=update.base
cover=base.cover
table={}
used=set()
for raw in (here/'Lines29.txt').read_text('ascii').splitlines():
    p=raw.split()
    if p[0]=='@':
        key=tuple(map(int,p[1:4]))+tuple(map(F,p[4:]))
        assert len(key) in (5,7) and key not in table
        table[key]=[]
    else:
        table[key].append(tuple(map(int,p)))

def replace(cap,top,late,lines,profile=None,n=0,s=0):
    if profile is None:
        return cover(cap,top,late,lines,None,n,s,False)
    assert late and not lines and profile not in used
    if profile not in table:return 0  # ordinary bisection or pivot fallback
    for v in table[profile]:
        if len(v)==3:
            lines.add(base.line(*profile[:5],*(F(x,10**4) for x in v)))
        else:
            assert len(profile)==7 and len(v)==5
            lines.add(base.pivot_line(*profile,*(F(x,10**10) for x in v)))
    answer=cover(cap,top,late,lines,profile,n,s,False)
    assert answer>0,profile
    used.add(profile)
    return answer

base.cover=replace
update.prepare()
update.starts()
update.finish()
assert set(table)==used
print(len(table),'boxes,',sum(map(len,table.values())),'replayed lines')
```

### Lines29.txt

```text
@ 8 3 2 1 1
@ 8 3 3 0 1
1 1 400000
5534 3047 17
@ 8 3 4 1/2 1
7712 8856 400000
6221 8110 10099
4772 7386 0
@ 8 3 4 0 1/2
8790 5236 0
@ 8 3 5 1/2 1
8708 9353 400000
6151 8075 11059
4730 7365 0
@ 8 3 5 0 1/2
9998 8797 400000
8958 5586 0
@ 8 3 6 1/2 1
9425 9712 400000
5234 7617 188
@ 8 3 6 0 1/2
9111 5954 0
@ 8 3 7 0 1
9889 9767 400000
6207 3853 14029
4838 2341 0
@ 8 4 3 1 1
9996 0 400000
6623 0 0
@ 8 4 4 255/256 1 0 1
9868090924 9999236314 66645965416 3231304178 225411554
7700353272 9999999836 30298288841 9996741230 1189508529
6758896509 9999953912 66484 9999155924 518208005
5596095390 9997463659 244795 9979890613 1120900006
@ 8 4 4 127/128 255/256 1/2 1
9999182395 9999999847 400000000000 9999999847 9999990000
7639180827 9999998068 27928423886 9999337518 7310897
6581762635 9985905643 13823717 9967274367 972045472
5386220208 9938967599 1512863 9940969800 2053901300
6024042171 9959708125 122001 9946743625 1588385285
@ 8 4 4 127/128 255/256 0 1/2
9736091585 9144302908 101297570828 9999759584 9999990000
7761388749 9999999840 31947114644 9935964902 3485484680
6760439884 9999966586 0 9909839525 3018788081
5538245412 9990220626 141244 9913401835 3120087247
@ 8 4 4 63/64 127/128 1/2 1
9140230742 9999999838 400000000000 9986264486 6841862794
7150882028 9949762082 8148973115 9829140793 684744303
5643809738 9876445186 45417 9899447334 2348118472
@ 8 4 4 63/64 127/128 0 1/2
10000 9999999847 400000000000 9917134512 9999990000
7670427847 9999998228 28124000854 9865105298 3685633808
6561151668 9977760694 15824275 9828500157 3415404615
5439154668 9959583883 275662 9808943115 4585923567
5921033413 9969548537 870585 9810561143 3914781915
@ 8 4 4 31/32 63/64 1/2 1
7954582903 9982886849 399790134704 9934112802 601955443
7143978317 9816429929 11381767464 9816690980 2002491590
5812339515 9738173165 25767 9838586541 2884931395
@ 8 4 4 125/128 63/64 1/4 1/2
9999990000 9999999847 400000000000 9791271245 2472690649
6091957704 8301064788 400000000000 8029977553 531555836
7425796223 9997820665 19496552099 9788084709 3587936680
6136442652 9904140219 57356 9761068727 4037079208
5486050150 9888179095 68967 9764358850 4445986670
@ 8 4 4 125/128 63/64 0 1/4
9998269229 9999999846 32331320019 5273869592 8296368028
7785700587 9999999847 30656758431 9757422471 5858331118
6667167783 9996471662 735601 9710930356 5095820635
5490772956 9961788939 1519 9712319742 5574501132
@ 8 4 4 31/32 125/128 1/4 1/2
10000 3236346603 273113677939 7456068932 912615006
7280493795 9959651137 14579030974 9707960351 3519655864
6025347540 9853840439 389051 9688075561 4415683696
@ 8 4 4 31/32 125/128 0 1/4
5186678593 999950 400000000000 7425073176 10000
7767156918 9999998865 28807012642 9675512544 5856777898
6589410667 9968387037 37912 9615499381 5096207154
5434268375 9940586815 3530 9621764336 5982874571
5943477883 9948888761 7489 9620169551 5606045693
@ 8 4 4 15/16 31/32 1/2 1
8060438288 9742556186 397295892190 9652464546 1666102557
7134206879 9614681831 9748391788 9658190225 2182946037
5517119020 8296595548 12181 9663708646 3219173678
@ 8 4 4 61/64 31/32 1/4 1/2
8285136787 9999290793 396475467545 9619806729 4431428744
7327892621 9857629968 10649389744 9572569899 3587993598
5833880739 9755328311 0 9598856029 4987278643
@ 8 4 4 123/128 31/32 0 1/4
9999988364 9999999847 400000000000 9999999847 10000
7647383959 9999894864 23758238373 9586887879 5782056252
6393977375 9939705677 834682 9536094623 5520402560
5454285705 9917565422 586600 9537622589 6283075130
5944398005 9929397360 45418 9536351486 5908021152
@ 8 4 4 61/64 123/128 0 1/4
9999990000 9999999847 400000000000 9582509079 5632169412
7563753598 9998454313 20095155013 9497014636 5722876337
6395417380 9921007371 340331 9462272006 5833752980
5392827731 9885245275 43170 9467051087 6712068262
5928523933 9907019332 62104 9457881718 6192439771
@ 8 4 4 15/16 61/64 1/4 1/2
8429140945 9987414769 392730453835 9656900174 4936907456
7225923971 9777088849 10703123091 9465625899 4131649210
5757833709 9300935874 29308 9435114900 5180352703
@ 8 4 4 15/16 61/64 0 1/4
9999990000 9999999847 400000000000 9488766070 5646886585
9044354023 9999999847 399996582384 9415392762 6317879107
7460175555 9969815770 15073707893 9313672513 5634705705
6053896004 9872688452 2416074 9356477934 6523037869
5532425078 9854251141 559508 9338744951 6763580179
5774675267 9863052456 0 9345747443 6649613183
@ 8 4 4 7/8 15/16 1/2 1
7813829472 9286468278 399853023128 9543642158 2810960108
7021473952 8692624903 5295201861 9365031536 3368905562
5312472197 5689466817 158799 9348527218 3314365629
@ 8 4 4 29/32 15/16 1/4 1/2
7809970060 9755315115 391582563543 9292265844 4376511878
7230249538 9651832757 9407542129 9304250869 4578428116
5582459582 8409432745 36491 9250415469 5255749374
@ 8 4 4 59/64 15/16 0 1/4
10000 999950 400000000000 9394045483 9999990000
7426685259 9921480461 13020883702 9209427148 5593183933
6125748945 9833251092 1142359 9192863719 6620225402
5518459653 9783919523 12992 9195966968 7181596821
5826131877 9809427265 171013 9194880611 6919224556
@ 8 4 4 29/32 59/64 0 1/4
9999990000 9999999847 400000000000 9999999847 9999990000
8908300693 9999806947 398905152099 9120813991 8472088238
7430828658 9878553044 12280146304 9101602808 5627868315
6207400943 9784918805 518902 9052222590 6827273944
5650322271 9721165857 2114276 9053414726 7363438204
@ 8 4 4 7/8 29/32 1/4 1/2
9999990000 9999999846 400000000000 9090255450 3596598939
8417691097 9746569528 398667193471 9135575319 6326048033
7295768560 9329534515 7228402115 8937200446 5156342164
5068299775 6315997234 0 8911979613 5421519587
@ 8 4 4 7/8 29/32 0 1/4
9999990000 9692541217 400000000000 9999999847 9999990000
9548077979 9999994008 399292438083 9149509220 7030305876
7480129565 9833086558 11474643833 8932048989 5971292146
6083521729 9700958876 453437 8814476190 7051543284
5669296087 9590844663 2489083 8851203831 7714679893
@ 8 4 4 13/16 7/8
9999 9999 400000
8574 9360 400000
8079 9167 20303
6895 8899 0
5782 8706 0
7854 9059 3859
6286 8785 0
7976 9117 10543
@ 8 4 4 3/4 13/16
9998 9904 400000
8722 8830 400000
8443 8632 18231
7197 8346 0
6055 8216 0
@ 8 4 4 1/2 3/4
9999 9689 400000
8788 8021 5216
6642 6995 0
@ 8 4 4 0 1/2
9998 6986 0
9198 5300 0
@ 8 4 5 31/32 1 0 1
7979680964 9999765958 400000000000 9937408323 575996737
7303421493 9960913370 16632885696 9792277680 1588412157
6222 9864 0
5485 9838 0
7089187034 9930407558 5796656944 9748959120 2169025450
@ 8 4 5 15/16 31/32 1/2 1
7654328973 9841769642 400000000000 9783719264 1512835601
7258968750 9628682720 14380406803 9660925048 2035144064
5966068464 9445192276 295666 9643363322 2796832963
6986394585 9604131980 4269459508 9657640904 2242202196
@ 8 4 5 61/64 31/32 0 1/2
8795540716 9999999847 399721697337 9872832540 8951690964
7490381029 9992976248 20769543763 9559758996 3528200420
6158234718 9863481772 25021907 9380430481 4684770902
5379840092 9835243081 199322 9387880446 5151480988
@ 8 4 5 15/16 61/64 0 1/2
8874091446 9999999847 399979397038 9565652997 3982779617
7314407325 9906240987 14243234757 9362416175 3703637546
6031724788 9777496506 24575992 9230167354 5358268242
5259009359 9717003297 25962 9238809982 5979297810
5669119973 9753068982 211177 9225620389 5605628396
@ 8 4 5 7/8 15/16 1/2 1
7600082467 9631956962 397566957748 6578878581 909734067
7120796468 9214918344 10328779607 9326535114 2251954306
5671133291 7068985748 0 9286655818 3113621586
@ 8 4 5 29/32 15/16 1/4 1/2
8057062338 9902231677 399844742228 9501295568 2858644197
7306445714 9710232661 17879069909 9181090641 3739188020
6056488992 9535612728 37485956 9192064667 4923714911
7111080993 9686872400 4544410955 9179445709 3917521991
@ 8 4 5 29/32 15/16 0 1/4
9059597058 9999999847 400000000000 8990723375 5229070090
7794994197 9996654081 22410058464 8966953287 5657161043
6287938267 9847190149 9881759 9053140259 6048006901
5350531157 9796567109 13748962 9033543413 6663519242
@ 8 4 5 7/8 29/32 0 1/2
9189121531 9999999847 399814369816 9037580335 3879174465
7631076434 9725409259 34705307100 8714668291 4608107552
6640393576 9545027085 10039044 8712471334 5856487674
5655 9088 0
7409118098 9691934171 10099248466 8702827547 4871682653
6025 9127 0
@ 8 4 5 13/16 7/8 1/2 1
10000 999950 400000000000 7324660414 1997090585
6892040882 6367279998 69312511 8563605044 3170041072
@ 8 4 5 13/16 7/8 0 1/2
6854745510 9994869166 399982617305 9996092032 8400691919
7965478398 9801547012 368078348510 8544924431 3768165728
7534271293 9541710898 11422794418 8320643873 5219719551
5764 8703 0
7097570463 9436304844 123174 8273015491 5662702529
@ 8 4 5 3/4 13/16 1/2 1
7077531895 2052246031 397304549637 8308473340 5137478555
7005605189 4856086344 276752 7882891310 3282793827
@ 8 4 5 3/4 13/16 0 1/2
8126940057 9483747334 400000000000 7887806713 4961362453
7812570912 9320033785 11184292557 7899537394 5650724524
6226160822 8692591409 141780 7652113602 6901523613
5450267788 8270873561 0 7604945118 7427907907
5831704794 8523308402 2927693 7607386872 7115708900
5718639447 8423829532 948614 7619290606 7258226962
@ 8 4 5 11/16 3/4 0 1
7831951342 7505189461 276211414721 6908789139 7108868210
8473 8012 913
7050 7768 0
@ 8 4 5 5/8 11/16
9998 9691 400000
9076 7665 10587
7432 7186 0
@ 8 4 5 1/2 5/8
9998 9363 400000
9640 7227 4025
7890 6617 0
@ 8 4 5 0 1/2
9998 7303 0
9262 5489 0
7001 1895 0
@ 8 4 6 7/8 1
8275 9745 400000
7533 9635 20571
6414 9471 0
7278 9598 7369
@ 8 4 6 3/4 7/8
8422 9158 400000
7895 8967 14993
6432 8559 0
@ 8 4 6 1/2 3/4
8997 8531 400000
8468 8112 10202
6567 6958 0
@ 8 4 6 0 1/2
9998 7572 400000
9322 5684 0
7284 2167 0
@ 8 4 7 1/2 1
8329 8801 400000
7448 8213 25507
6460 7596 0
5284 6920 0
@ 8 4 7 0 1/2
9998 7639 400000
9471 5809 0
7537 2438 0
@ 8 5 4 1 1
9153 0 400000
8206 0 17869
7449 0 0
@ 8 5 5 1/2 1
9254 9284 400000
7981 8184 5101
6547 7143 0
@ 8 5 5 0 1/2
9998 7206 400000
9998 6353 0
8860 3804 0
@ 8 5 6 0 1
7674 1 400000
8060 4221 10917
6662 1969 0
@ 8 5 7 0 1
9553 8337 400000
7915 3924 3177
6394 1671 0
@ 9 3 2 1 1
@ 9 3 3 0 1
@ 9 3 4 0 1
7377 5441 400000
5022 2522 0
@ 9 3 5 0 1
8378 7018 400000
5827 3396 2717
@ 9 3 6 0 1
1 14 400000
4790 2295 0
@ 9 3 7 0 1
9889 9767 400000
5268 2775 0
@ 9 3 8 0 1
5606 3143 1991
@ 9 4 3 1 1
6623 0 0
@ 9 4 4 3/4 1
9999 9999 400000
8219 9441 400000
7458 9210 8821
5860 8736 0
@ 9 4 4 1/2 3/4
9999 9689 400000
8409 7888 0
5976 6681 0
@ 9 4 4 0 1/2
9998 6986 0
9198 5300 0
@ 9 4 5 15/16 1
9999 9999 400000
7708 9834 27765
6535 9749 0
5529 9677 0
@ 9 4 5 7/8 15/16
9999 9999 400000
8236 9571 400000
7789 9491 22399
6697 9335 0
5571 9199 0
@ 9 4 5 3/4 7/8
9999 9999 400000
8406 9157 400000
8017 9010 18858
6950 8690 0
5756 8398 0
@ 9 4 5 1/2 3/4
9998 9911 400000
8585 8180 14347
7217 7291 0
@ 9 4 5 0 1/2
9998 7303 0
9262 5489 0
@ 9 4 6 3/4 1
8181 9431 400000
7446 9206 16793
6328 8872 0
@ 9 4 6 1/2 3/4
8997 8531 400000
8468 8112 10202
6567 6958 0
@ 9 4 6 0 1/2
9998 7572 400000
9322 5684 0
@ 9 4 7 1/2 1
8329 8801 400000
7448 8213 25507
6460 7596 0
@ 9 4 7 0 1/2
9998 7639 400000
9471 5809 0
7537 2438 0
@ 9 4 8 1/2 1
8570 8967 400000
7484 8237 36120
6673 7725 0
@ 9 4 8 0 1/2
9998 7702 400000
9610 5923 0
7767 2710 0
@ 9 5 4 1 1
9153 0 400000
8206 0 17869
7449 0 0
@ 9 5 5 7/8 1
9363 9876 400000
8101 9638 15683
6966 9436 0
@ 9 5 5 3/4 7/8
9640 9424 400000
8438 8994 7017
6601 8396 0
@ 9 5 5 1/2 3/4
9999 9129 400000
9114 7869 4110
7087 6839 0
@ 9 5 5 0 1/2
9998 7206 400000
9998 6353 0
8860 3804 0
@ 9 5 6 3/4 1
8316 9315 400000
8034 9213 15257
7116 8880 0
@ 9 5 6 1/2 3/4
9889 7719 393229
8839 7864 0
6272 6419 0
@ 9 5 6 0 1/2
9998 7388 400000
9998 6594 0
8994 4121 0
@ 9 5 7 1/2 1
9670 9674 400000
7962 8170 12189
6449 7079 0
@ 9 5 7 0 1/2
9998 7482 400000
9998 6749 0
9124 4461 0
@ 9 5 8 0 1
9268 7386 400000
7978 4051 12747
6889 2252 0
```

### Follow29.lean

```lean
import Mathlib

/- Two-insertion comparison for the abstract Random-Edge walk.
All sums use the individual ratios to the weight of the follower.
The first ratio corresponds to the known adjacent vertex. -/
namespace Adjacent29
open Real Set Finset
noncomputable section

/-- The next vertex has larger degree. Its successors are all in the
new suffix. If the previous insertion had not been one of those successors,
the priority rule would have chosen it earlier. -/
theorem required {ι : Type} [DecidableEq ι] (before targets : Finset ι) (v : ι)
    (chosen : ℕ) (higher : chosen < targets.card)
    (ready : targets ⊆ insert v before)
    (priority : targets ⊆ before → targets.card ≤ chosen) : v ∈ targets := by
  by_contra h
  apply (not_le.mpr higher)
  apply priority
  intro u hu
  exact (mem_insert.mp (ready hu)).resolve_left (fun e => h (e ▸ hu))

def h (x : ℝ) := (1+x)*log (1+x) - x*log x

/- The derivative with respect to log t. The monotonicity proof
follows EdgeEntropy.gm of the coordinate proof on PR #696. -/

private def g (t : ℝ) := t * (log (1+t) - log t)

private theorem dg {t : ℝ} (ht : 0 < t) :
    HasDerivAt g (log (1+t) - log t + t * (1 / (1+t) - t⁻¹)) t := by
  have h1 := (((hasDerivAt_id' t).const_add 1).log (by dsimp; linarith : 1+t ≠ 0))
  rw [← one_mul (log (1+t) - log t)]
  exact (hasDerivAt_id' t).mul (h1.sub (hasDerivAt_log ht.ne'))

private theorem gm : MonotoneOn g (Ioi 0) := by
  have hd : DifferentiableOn ℝ g (Ioi 0) :=
    fun _ ht => (dg ht).differentiableAt.differentiableWithinAt
  refine monotoneOn_of_deriv_nonneg (convex_Ioi _) hd.continuousOn
    (hd.mono interior_subset) ?_
  intro t ht
  have hp : 0 < t := interior_subset ht
  rw [(dg hp).deriv]
  have h1 : 0 < 1+t := by linarith
  have k := one_sub_inv_le_log_of_pos (div_pos h1 hp)
  rw [log_div h1.ne' hp.ne', inv_div] at k
  field_simp at k ⊢
  linarith

private def f (a t : ℝ) := h t - log t * g a

private theorem df (a : ℝ) {t : ℝ} (ht : 0 < t) :
    HasDerivAt (f a) ((g t - g a)/t) t := by
  have h1 := (hasDerivAt_id' t).const_add 1
  have h2 := hasDerivAt_log ht.ne'
  have H := ((h1.mul (h1.log (by dsimp; linarith : 1+t ≠ 0))).sub
    ((hasDerivAt_id' t).mul h2)).sub (h2.mul_const (g a))
  apply HasDerivAt.congr_deriv H
  unfold g
  field_simp
  ring

private theorem support {a t : ℝ} (ha : 0 < a) (ht : 0 < t) : f a a ≤ f a t := by
  have hd : DifferentiableOn ℝ (f a) (Ioi 0) :=
    fun _ hx => (df a hx).differentiableAt.differentiableWithinAt
  rcases le_total t a with hle | hle
  · have hd' := hd.mono (show Ioc (0:ℝ) a ⊆ Ioi 0 from fun _ hx => hx.1)
    have hanti : AntitoneOn (f a) (Ioc 0 a) := by
      refine antitoneOn_of_deriv_nonpos (convex_Ioc _ _) hd'.continuousOn
        (hd'.mono interior_subset) ?_
      intro x hx
      have h' : x ∈ Ioc (0:ℝ) a := interior_subset hx
      rw [(df a h'.1).deriv]
      exact div_nonpos_of_nonpos_of_nonneg (sub_nonpos.mpr (gm h'.1 ha h'.2)) h'.1.le
    exact hanti ⟨ht,hle⟩ ⟨ha,le_rfl⟩ hle
  · have hd' := hd.mono (show Ici a ⊆ Ioi 0 from fun _ hx => lt_of_lt_of_le ha hx)
    have hmono : MonotoneOn (f a) (Ici a) := by
      refine monotoneOn_of_deriv_nonneg (convex_Ici _) hd'.continuousOn
        (hd'.mono interior_subset) ?_
      intro x hx
      have h' : a ≤ x := interior_subset hx
      have hx' := ha.trans_le h'
      rw [(df a hx').deriv]
      exact div_nonneg (sub_nonneg.mpr (gm ha hx' h')) hx'.le
    exact hmono (mem_Ici.mpr le_rfl) (mem_Ici.mpr hle) hle

/-- If x is the known ratio and a its lower bound, put all other
ratios at b so that the product is preserved. For b ≤ a this gives
a lower bound on the sum of the binary entropy contributions. -/
theorem follower {ι : Type} (s : Finset ι) (y : ι → ℝ) {x a b : ℝ}
    (hb : 0 < b) (hba : b ≤ a) (hax : a ≤ x) (hy : ∀ i ∈ s, 0 < y i)
    (total : log x + (∑ i ∈ s, log (y i)) = log a + s.card*log b) :
    h a + s.card*h b ≤ h x + ∑ i ∈ s, h (y i) := by
  have ha := hb.trans_le hba
  have first := support ha (ha.trans_le hax)
  have rest := sum_le_sum (s := s) fun i hi => support hb (hy i hi)
  unfold f at first rest
  rw [sum_const,nsmul_eq_mul,sum_sub_distrib,← sum_mul] at rest
  have delta := mul_nonneg (sub_nonneg.mpr (gm hb ha hba))
    (sub_nonneg.mpr (Real.log_le_log ha hax))
  linarith only [first,rest,delta,congrArg (fun z : ℝ => z * g b) total]

/-- Compose the two gap comparisons with their respective normalizers. -/
theorem together (r s x u y A B : ℝ) (hr : 0 ≤ r) (hs : 0 ≤ s)
    (first : (1+r)*u ≤ x+A) (second : (1+s)*y ≤ u+B) :
    y ≤ (x+A+(1+r)*B)/((1+r)*(1+s)) := by
  rw [le_div_iff₀ (by positivity)]
  linarith only [first,mul_le_mul_of_nonneg_left second (by positivity : 0 ≤ 1+r)]

end
end Adjacent29

#print axioms Adjacent29.required
#print axioms Adjacent29.follower
#print axioms Adjacent29.together
```

### Bounds29.lean

```lean
import Stage23

namespace Bounds29
open Finset Real SuffixAUSO Bio.RandomEdgeAUSO

theorem growth (n : ℕ) (hn : 11 ≤ n) :
    log 2 * exp 2 / 5 * ((n:ℝ)+199/200) * (5/4:ℝ)^n ≤ (157915/100000:ℝ)^n := by
  induction n,hn using Nat.le_induction with
  | base =>
    have h2 : log 2 ≤ 694/1000 := by linarith only [log_two_lt_d9]
    have he : exp 2 ≤ 37/5 := by
      rw [show (2:ℝ)=1+1 by norm_num,exp_add]
      linarith only [pow_le_pow_left₀ (exp_pos _).le exp_one_lt_d9.le 2,
        show exp 1 * exp 1 = exp 1 ^ 2 from (sq _).symm]
    refine le_trans (mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right
      (div_le_div_of_nonneg_right (mul_le_mul h2 he (exp_pos _).le (by norm_num)) (by norm_num))
      (by positivity)) (by positivity)) ?_
    norm_num
  | succ n hn ih =>
    have nh : (11:ℝ) ≤ n := by exact_mod_cast hn
    have hl : 0 < log 2 := log_pos (by norm_num)
    rw [pow_succ,pow_succ]
    refine le_trans ?_ (mul_le_mul_of_nonneg_right ih (by norm_num))
    push_cast
    have a : ((n:ℝ)+1+199/200)*(5/4) ≤ ((n:ℝ)+199/200)*(157915/100000) := by
      linarith only [nh]
    linarith only [mul_le_mul_of_nonneg_left a
      (show (0:ℝ) ≤ log 2 * exp 2 / 5 * (5/4:ℝ)^n by positivity)]


theorem outside {n : ℕ} (O : AUSO n) (x : Cube n) (r : n ≤ 4 ∨ 11 ≤ n) :
    expSteps O x ≤ (157915/100000:ℝ)^n := by
  rcases r with h|h
  · interval_cases n
    · exact (expSteps_le_pow_sub_one O x).trans (by norm_num)
    · exact (expSteps_le_pow_sub_one O x).trans (by norm_num)
    · exact (Three22.square O x).trans (by norm_num)
    · exact (Three22.three O x).trans (by norm_num)
    exact (Four23.four O x).trans (by norm_num)
  exact (TiltNumbers.all_dimensions O x).trans (growth n h)


theorem after_twelve (n : ℕ) (hn : 12 ≤ n) :
    1 + log 2 * exp 2 / 5 * ((n:ℝ)+199/200) * (5/4:ℝ)^n ≤ (150282/100000:ℝ)^(n+1) := by
  have hl : 0 < log 2 := log_pos (by norm_num)
  induction n,hn using Nat.le_induction with
  | base =>
    have h2 : log 2 ≤ 694/1000 := by linarith only [log_two_lt_d9]
    have he : exp 2 ≤ 37/5 := by
      rw [show (2:ℝ)=1+1 by norm_num,exp_add]
      linarith only [pow_le_pow_left₀ (exp_pos _).le exp_one_lt_d9.le 2,
        show exp 1 * exp 1 = exp 1 ^ 2 from (sq _).symm]
    refine le_trans (add_le_add (le_refl (1:ℝ)) (mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right
      (div_le_div_of_nonneg_right (mul_le_mul h2 he (exp_pos _).le (by norm_num)) (by norm_num))
      (by positivity)) (by positivity))) ?_
    norm_num
  | succ n hn ih =>
    have en : (12:ℝ) ≤ n := by exact_mod_cast hn
    rw [pow_succ (5/4:ℝ),pow_succ (150282/100000:ℝ) (n+1)]
    refine le_trans ?_ (mul_le_mul_of_nonneg_right ih (by norm_num))
    push_cast
    have a : ((n:ℝ)+1+199/200)*(5/4) ≤ ((n:ℝ)+199/200)*(150282/100000) := by
      linarith only [en]
    linarith only [mul_le_mul_of_nonneg_left a
      (show (0:ℝ) ≤ log 2 * exp 2 / 5 * (5/4:ℝ)^n by positivity)]


noncomputable def limits : ℕ → ℝ
  | 5 => 9698/1000
  | 6 => (157915/100000:ℝ)^6
  | 7 => (157915/100000:ℝ)^7
  | 8 => 38098/1000
  | 9 => 57758/1000
  | 10 => 8635/100
  | 11 => 131
  | _ => 0

def Checked : Prop :=
  ∀ m, 5 ≤ m → m ≤ 11 → ∀ (P : AUSO m) (v : Cube m), expSteps P v ≤ limits m

theorem general (h : Checked) {n : ℕ} (O : AUSO n) (x : Cube n) :
    expSteps O x ≤ (157915/100000:ℝ)^n := by
  by_cases hs : n ≤ 4 ∨ 11 ≤ n
  · exact outside O x hs
  refine (h n (by omega) (by omega) O x).trans ?_
  have lo : 5 ≤ n := by omega
  have hi : n ≤ 10 := by omega
  interval_cases n <;> norm_num [limits]

theorem forced (z : Checked) {n : ℕ} (O : AUSO n) (x : Cube n)
    (h : (outIdx O x).card = 1) : expSteps O x ≤ (150282/100000:ℝ)^n := by
  cases n with
  | zero =>
    have hu := (Finset.card_le_univ (outIdx O x)).trans_eq (Fintype.card_fin 0)
    omega
  | succ n =>
    obtain ⟨P,v,e⟩ := FacetWalk.reduce O x h
    rw [e]
    by_cases small : n ≤ 4
    · interval_cases n
      · exact (add_le_add (le_refl (1:ℝ)) (expSteps_le_pow_sub_one P v)).trans (by norm_num)
      · exact (add_le_add (le_refl (1:ℝ)) (expSteps_le_pow_sub_one P v)).trans (by norm_num)
      · exact (add_le_add (le_refl (1:ℝ)) (Three22.square P v)).trans (by norm_num)
      · exact (add_le_add (le_refl (1:ℝ)) (Three22.three P v)).trans (by norm_num)
      exact (add_le_add (le_refl (1:ℝ)) (Four23.four P v)).trans (by norm_num)
    by_cases ub : n ≤ 11
    · have lb : 5 ≤ n := by omega
      refine (add_le_add (le_refl (1:ℝ)) (z n lb ub P v)).trans ?_
      interval_cases n <;> norm_num [limits]
    exact (add_le_add (le_refl (1:ℝ)) (TiltNumbers.all_dimensions P v)).trans
      (after_twelve n (by omega))
end Bounds29

#print axioms Bounds29.outside
#print axioms Bounds29.general
#print axioms Bounds29.forced
```

### Corner29.lean

```lean
import ReverseOrder

/- An order-free argument for the two-insertion saving in dimension seven.
Choose a largest closed intermediate set still missing a triple. -/
namespace Corner29
open Finset Bio.RandomEdgeAUSO SuffixAUSO SiblingWalk ReverseOrder
noncomputable section
variable {n : ℕ} {O : AUSO n} {B : Finset (Cube n)} {v : Cube n}

/-- The entire face generated by the outgoing directions of a vertex
belongs to every closed set containing it. Adapted from ReverseOrder.outward. -/
theorem whole (hc : Closed O B) (hv : v ∈ B) (u : Cube n)
    (face : ∀ i ∉ outIdx O v, u i = v i) : u ∈ B := by
  classical
  let T := univ.filter (fun w : Cube n => w ∉ B ∧ ∀ i ∉ outIdx O v, w i = v i)
  by_contra hn
  have hu : u ∈ T := mem_filter.mpr ⟨mem_univ _,hn,face⟩
  obtain ⟨w,hw,low⟩ := exists_min_image T (idx O) ⟨u,hu⟩
  obtain ⟨out,fix⟩ := (mem_filter.mp hw).2
  have idw : w = v := by
    apply separate O v w (outIdx O v) fix
    intro i hi
    rw [(mem_outIdx_iff O v i).mp hi]
    by_contra he
    have step : flipAt w i ∈ T := by
      refine mem_filter.mpr ⟨mem_univ _,?_,?_⟩
      · intro hc'
        have a := hc _ hc' i (backward (mt (mem_outIdx_iff O w i).mp he))
        rw [flipAt_involutive] at a
        exact out a
      intro j hj
      rw [flipAt_ne_coord _ (show j ≠ i by rintro rfl; contradiction),fix j hj]
    exact (not_lt_of_ge (low _ step)) (Nat.succ_lt_succ (back O (Bool.eq_false_iff.mpr he)))
  exact out (idw.symm ▸ hv)

/-- Every closed set is downward closed in outmap inclusion. -/
theorem lower (hb : Closed O B) (hv : v ∈ B) (x : Cube n)
    (sub : outIdx O x ⊆ outIdx O v) : x ∈ B := by
  classical
  let w : Cube n := fun i => if i ∈ outIdx O x then x i else v i
  have hw : w ∈ B := whole hb hv w (fun i hi => if_neg (fun h => hi (sub h)))
  by_contra no
  obtain ⟨i,hi,diff⟩ := inward hb no w hw
  exact diff (if_pos hi)

def fee : ℕ → ℝ
  | 1 => 80630/100000
  | 2 => 37020/100000
  | 3 => 14658/100000
  | 4 => 5780/100000
  | 5 => 2288/100000
  | 6 => 894/100000
  | 7 => 390/100000
  | _ => 0

theorem fee_nonneg (d : ℕ) : 0 ≤ fee d := by unfold fee; split <;> norm_num

def omitted (O : AUSO 7) (B : Finset (Cube 7)) : ℝ :=
  ∑ u, if u ∈ B then 0 else fee (outIdx O u).card

/-- Each triple has a strict superset still in B if the omitted fees
are less than the sum of the prices of its strict supersets. -/
theorem covered {P : AUSO 7} {S : Finset (Cube 7)}
    (small : omitted P S < 40814/100000) (x : Cube 7) (triple : (outIdx P x).card = 3) :
    ∃ u ∈ S, outIdx P x ⊆ outIdx P u ∧ 4 ≤ (outIdx P u).card := by
  classical
  let c (d : ℕ) := if 4 ≤ d then fee d else 0
  let e := Equiv.ofBijective (outIdx P) (outIdx_bijective P)
  have cost : (∑ u, if outIdx P x ⊆ outIdx P u then c (outIdx P u).card else 0) =
      BlockBudget.binSum c 7 (outIdx P x).card :=
    (e.sum_comp (fun U => if outIdx P x ⊆ U then c U.card else 0)).trans
      (BlockBudget.by_sets _ c)
  rw [triple,show BlockBudget.binSum c 7 3 = 40814/100000 by
    norm_num [BlockBudget.binSum,sum_range_succ,Nat.choose,c,fee]] at cost
  by_contra fail
  apply (not_le.mpr small)
  rw [← cost]
  unfold omitted
  refine sum_le_sum (fun u _ => ?_)
  unfold c
  split_ifs with rel large mem
  all_goals first | exact le_rfl | exact fee_nonneg _ | exact (fail ⟨u,mem,rel,large⟩).elim

/-- A closed set which contains all triples contains every vertex
of degree at most three. -/
theorem small_inside {P : AUSO 7} {S : Finset (Cube 7)}
    (closed : Closed P S) (all3 : ∀ x : Cube 7, (outIdx P x).card = 3 → x ∈ S)
    (u : Cube 7) (hu : (outIdx P u).card ≤ 3) : u ∈ S := by
  obtain ⟨T,hT,_,size⟩ := exists_subsuperset_card_eq (subset_univ (outIdx P u)) hu
    (by rw [card_univ,Fintype.card_fin]; decide)
  obtain ⟨v,hv⟩ := (outIdx_bijective P).2 T
  rw [← hv] at hT size
  exact lower closed (all3 v size) _ hT

/- With all triples already present, closure supplies all singletons
and pairs as well. At potential at most 15 the initial saving is paid. -/
set_option maxHeartbeats 1100000 in
theorem prepaid {P : AUSO 7} {H : Finset (Cube 7)} (hc : Closed P H)
    (all3 : ∀ u : Cube 7, (outIdx P u).card = 3 → u ∈ H)
    (X : ℝ) (hx : X ≤ 15) :
    X + 78/10000 ≤ (∑ u ∈ H, fee (outIdx P u).card) - 191/100 := by
  classical
  let c (d : ℕ) := if d ≤ 3 then fee d else 0
  let e := Equiv.ofBijective (outIdx P) (outIdx_bijective P)
  have total : (∑ u, c (outIdx P u).card) = BlockBudget.binSum c 7 0 := by
    have sets := BlockBudget.by_sets (n := 7) ∅ c
    simp only [empty_subset,if_true,card_empty] at sets
    exact (e.sum_comp (fun U => c U.card)).trans sets
  have part : (∑ u ∈ H, c (outIdx P u).card) = ∑ u, c (outIdx P u).card := by
    apply sum_subset (subset_univ _)
    intro u _ no
    exact if_neg (fun small => no (small_inside hc all3 _ small))
  have bound : (∑ u ∈ H, c (outIdx P u).card) ≤ ∑ u ∈ H, fee (outIdx P u).card := by
    refine sum_le_sum fun u _ => ?_
    unfold c
    split
    · exact le_rfl
    exact fee_nonneg _
  have price : BlockBudget.binSum c 7 0 = 1854860/100000 := by
    norm_num [BlockBudget.binSum,sum_range_succ,Nat.choose,c,fee]
  rw [part,total,price] at bound
  linarith only [bound,hx]

/- There is a closed intermediate set A with a ready last triple x,
immediately followed by a vertex y of degree four through six pointing
to x. The intermediate sets remain inside S. -/
set_option maxHeartbeats 1300000 in
theorem adjacent {P : AUSO 7} {S H : Finset (Cube 7)}
    (sub : H ⊆ S) (hc : Closed P H) (sc : Closed P S) (proper : S ≠ univ)
    (missing : ∃ u : Cube 7, (outIdx P u).card = 3 ∧ u ∉ H)
    (small : omitted P S < 40814/100000) :
    ∃ (A : Finset (Cube 7)) (x y : Cube 7), H ⊆ A ∧ Closed P A ∧
      insert y (insert x A) ⊆ S ∧ Ready P A x ∧ Ready P (insert x A) y ∧
      (outIdx P x).card = 3 ∧ (∀ u : Cube 7, (outIdx P u).card = 3 → u ∈ insert x A) ∧
      4 ≤ (outIdx P y).card ∧ (outIdx P y).card ≤ 6 ∧
      ∃ i ∈ outIdx P y, flipAt y i = x := by
  classical
  let family := S.powerset.filter fun A => H ⊆ A ∧ Closed P A ∧
    ∃ u : Cube 7, (outIdx P u).card = 3 ∧ u ∉ A
  have start : H ∈ family := mem_filter.mpr ⟨mem_powerset.mpr sub,Subset.rfl,hc,missing⟩
  obtain ⟨A,ha,maximal⟩ := exists_max_image family Finset.card ⟨H,start⟩
  obtain ⟨bound,inside,ac,t,ht,absent⟩ := mem_filter.mp ha
  have incl := mem_powerset.mp bound
  have full (v : Cube 7) (hv : v ∈ S) (rv : Ready P A v)
      (u : Cube 7) (hu : (outIdx P u).card = 3) : u ∈ insert v A := by
    by_contra out
    have h : insert v A ∈ family := mem_filter.mpr
      ⟨mem_powerset.mpr (insert_subset hv incl),inside.trans (subset_insert _ _),
       add_ready ac rv,u,hu,out⟩
    have c := maximal _ h
    rw [card_insert_of_notMem rv.1] at c
    omega
  obtain ⟨u,hu,rel,large⟩ := covered small t ht
  have ts := lower sc hu t rel
  obtain ⟨x,hx,rx⟩ := exists_ready sc (show ¬S ⊆ A from fun z => absent (z ts))
  have eq : t = x := (mem_insert.mp (full x hx rx t ht)).resolve_right absent
  subst x
  have extra : u ∉ insert t A := by
    intro z
    rcases mem_insert.mp z with z|z
    · rw [z] at large
      omega
    exact absent (lower ac z _ rel)
  obtain ⟨y,hy,ry⟩ := exists_ready sc (show ¬S ⊆ insert t A from fun z => extra (z hu))
  refine ⟨A,t,y,inside,ac,insert_subset hy (insert_subset hx incl),rx,ry,ht,full _ ts rx,?_,?_,?_⟩
  · by_contra! bad
    exact ry.1 (small_inside (add_ready ac rx) (full _ ts rx) y (by omega))
  · by_contra! bad
    have top : outIdx P y = univ := eq_of_subset_of_card_le (subset_univ _) (by
      rw [card_univ,Fintype.card_fin]; omega)
    exact proper (eq_univ_of_forall fun w => lower sc hy w (by rw [top]; exact subset_univ _))
  by_contra fail
  have ready : Ready P A y := by
    refine ⟨fun h => ry.1 (mem_insert_of_mem h),fun i hi => ?_⟩
    exact (mem_insert.mp (ry.2 i hi)).resolve_left (fun e => fail ⟨i,hi,e⟩)
  have te := (mem_insert.mp (full _ hy ready t ht)).resolve_right absent
  exact ry.1 (mem_insert.mpr (Or.inl te.symm))

end
end Corner29
#print axioms Corner29.prepaid
#print axioms Corner29.covered
#print axioms Corner29.adjacent
```

### Charge29.lean

```lean
import Follow29
import Corner29

/- Edge entropy for a forced adjacency, directly from Random-Edge. -/
namespace Charge29
open Real Finset Bio.RandomEdgeAUSO MetricWalk Adjacent29
noncomputable section
variable {n : ℕ} (O : AUSO n)

def mass (v : Cube n) := exp (log 2 * expSteps O v)
def rel (v u : Cube n) := mass O u / mass O v

theorem pos (v : Cube n) : 0 < mass O v := exp_pos _
theorem positive (v u : Cube n) : 0 < rel O v u := div_pos (pos O u) (pos O v)

/-- Bellman's equation gives the product constraint in log coordinates. -/
theorem balance (v : Cube n) (hd : (outIdx O v).card ≠ 0) :
    ∑ u ∈ nextSet O v, log (rel O v u) = -((nextSet O v).card:ℝ)*log 2 := by
  have nz : ((nextSet O v).card:ℝ) ≠ 0 := by rw [count_next]; exact_mod_cast hd
  have step (u : Cube n) :
      log (rel O v u) = log 2 * expSteps O u - log 2 * expSteps O v := by
    rw [rel,log_div (pos O u).ne' (pos O v).ne',mass,mass,log_exp,log_exp]
  simp_rw [step]
  rw [sum_sub_distrib,← mul_sum,sum_const,nsmul_eq_mul,next_exp O v hd]
  field_simp
  ring

/-- Both insertion ratios can be computed using just the old total mass. -/
theorem scaled (x v : Cube n) {W : ℝ} (hw : 0 < W) :
    (mass O x/W) / ((1+mass O x/W)*(mass O v/(W+mass O x))) = rel O v x := by
  have hx := pos O x
  have hv := pos O v
  unfold rel
  field_simp

def other (k : ℕ) (a : ℝ) := exp ((-((k:ℝ)+1)*log 2 - log a)/k)

theorem separate (k : ℕ) (hk : 0 < k) {a : ℝ} (ha : 1/2 ≤ a) : other k a ≤ a := by
  have p : 0 < a := by linarith
  have h := log_le_log (by norm_num : (0:ℝ) < 1/2) ha
  rw [log_div one_ne_zero (by norm_num),log_one] at h
  have hkp : (0:ℝ) < k := by exact_mod_cast hk
  unfold other
  nth_rw 2 [← exp_log p]
  rw [Real.exp_le_exp]
  apply (div_le_iff₀ hkp).mpr
  nlinarith [mul_nonneg (show (0:ℝ) ≤ k+1 by positivity) (show 0 ≤ log a + log 2 by linarith)]

/-- One known successor ratio suffices, even with a rounded lower bound. -/
theorem charge (v x : Cube n) (edge : x ∈ nextSet O v) (hd : 2 ≤ (outIdx O v).card)
    {a : ℝ} (ha : 1/2 ≤ a) (hx : a ≤ rel O v x) :
    let k := (outIdx O v).card - 1
    h a + k*h (other k a) ≤ ∑ u ∈ nextSet O v, h (rel O v u) := by
  let s := (nextSet O v).erase x
  have card : s.card = (outIdx O v).card - 1 := by
    unfold s; rw [card_erase_of_mem edge,count_next]
  have hk : 0 < s.card := by rw [card]; omega
  have kp : (s.card : ℝ) ≠ 0 := by positivity
  have size : ((nextSet O v).card : ℝ) = s.card + 1 := by
    exact_mod_cast (card_erase_add_one edge).symm
  have total : log (rel O v x) + (∑ u ∈ s,log (rel O v u)) =
      log a + s.card * log (other s.card a) := by
    rw [add_comm,show s = (nextSet O v).erase x from rfl,
        sum_erase_add _ _ edge,balance O v (by omega),size,other,log_exp]
    change _ = log a + s.card * ((-((s.card:ℝ)+1)*log 2 - log a)/s.card)
    field_simp
    ring
  have cmp := follower s (rel O v) (exp_pos _) (separate s.card hk ha) hx
    (fun i _ => positive O v i) total
  dsimp only
  rw [← card,← sum_erase_add _ _ edge,add_comm (∑ u ∈ (nextSet O v).erase x, h (rel O v u))]
  exact cmp

/-- The unrefined estimate also covers a single successor. Cancel an
auxiliary equal term on each side of the entropy comparison. -/
theorem basic (v : Cube n) (hd : (outIdx O v).card ≠ 0) :
    (outIdx O v).card * h (1/2) ≤ ∑ u ∈ nextSet O v, h (rel O v u) := by
  have eq : log (1/2) + (∑ u ∈ nextSet O v, log (rel O v u)) =
      log (1/2) + (nextSet O v).card * log (1/2) := by
    rw [balance O v hd,log_div one_ne_zero (by norm_num),log_one]
    ring
  have c := follower (nextSet O v) (rel O v) (by norm_num : (0:ℝ) < 1/2)
    le_rfl le_rfl (fun i _ => positive O v i) eq
  rw [count_next] at c
  exact le_of_add_le_add_left c

/-- The adjacent insertion test can use a lower bound on the measured
ratio without supplying any hypothesis about the other edges. -/
theorem pair (v x : Cube n) (edge : ∃ i ∈ outIdx O v, flipAt v i = x)
    (three : (outIdx O x).card = 3) (higher : 4 ≤ (outIdx O v).card)
    {W a : ℝ} (hw : 0 < W) (ha : 1/2 ≤ a)
    (box : a ≤ (mass O x/W) / ((1+mass O x/W)*(mass O v/(W+mass O x)))) :
    let k := (outIdx O v).card - 1
    3*h (1/2) ≤ ∑ u ∈ nextSet O x, h (rel O x u) ∧
    h a + k*h (other k a) ≤ ∑ u ∈ nextSet O v, h (rel O v u) := by
  rw [scaled O x v hw] at box
  refine ⟨?_,charge O v x (mem_image.mpr edge) (by omega) ha box⟩
  have b := basic O x (by omega)
  rw [three] at b
  norm_num at b
  exact b

end
end Charge29
#print axioms Charge29.balance
#print axioms Charge29.scaled
#print axioms Charge29.charge
#print axioms Charge29.basic
#print axioms Charge29.pair
```

### Gap29.lean

```lean
import Charge29
import Nested159

/- Change of the actual gap of Nested159 across two adjacent insertions. -/
namespace Gap29
open Finset Real Bio.RandomEdgeAUSO MetricWalk Nested159 ReverseOrder Charge29 Adjacent29
noncomputable section

theorem mix {p q : ℝ} (hp : 0 < p) (hq : 0 < q) :
    mixing p q = p * h (q/p) := by
  have a : 1+q/p = (p+q)/p := by field_simp
  unfold mixing h
  rw [a,log_div (by positivity) hp.ne',log_div hq.ne' hp.ne']
  field_simp
  ring

theorem algebra (W p t c : ℝ) (hw : 0 < W) (hp : 0 < p) :
    (1+p/W)*(log (p+W)-(p*log p+p*c+t)/(p+W)) =
      (log W - t/W) + (h (p/W) - (p/W)*c) := by
  have u := mix hw hp
  unfold mixing at u
  rw [add_comm W p] at u
  have pw := add_pos hp hw
  have a : h (p/W) = ((p+W)*log (p+W) - W*log W - p*log p)/W := by
    rw [u,mul_div_cancel_left₀ _ hw.ne']
  rw [a]
  field_simp
  ring

variable {n : ℕ} (O : AUSO n)

theorem total_step (A : Finset (Cube n)) (v : Cube n) (hv : v ∉ A) :
    total O (insert v A) = mass O v + total O A := by
  unfold total
  rw [sum_insert hv]
  rfl

def cost (v : Cube n) := ∑ u ∈ nextSet O v, h (rel O v u)

theorem matching (v : Cube n) :
    (∑ i ∈ outIdx O v, mixing (Nested159.weight O v) (Nested159.weight O (flipAt v i))) =
      Nested159.weight O v * cost O v := by
  unfold cost nextSet
  rw [sum_image (fun _ _ _ _ he => SuffixAUSO.flipAt_inj _ he),mul_sum]
  apply sum_congr rfl
  intro i _
  exact mix (pos O v) (pos O (flipAt v i))

def rate (A : Finset (Cube n)) (v : Cube n) := mass O v / total O A

theorem step (A : Finset (Cube n)) (v : Cube n) (hv : v ∉ A)
    (hw : 0 < total O A) :
    (1+rate O A v)*gap O (insert v A) =
      gap O A + (h (rate O A v) - rate O A v * cost O v) := by
  unfold gap
  rw [total_step O A v hv,sum_insert hv,matching]
  exact algebra _ _ _ _ hw (pos O v)

def allowance (q c : ℝ) := h q - q*c

theorem composition (A : Finset (Cube n)) (x v : Cube n) (hx : x ∉ A)
    (hv : v ∉ insert x A) (hw : 0 < total O A)
    (a b : ℝ) (ha : a ≤ cost O x) (hb : b ≤ cost O v) :
    let r := rate O A x
    let s := rate O (insert x A) v
    gap O (insert v (insert x A)) ≤
      (gap O A + allowance r a + (1+r)*allowance s b)/((1+r)*(1+s)) := by
  have hw' : 0 < total O (insert x A) := by
    rw [total_step O A x hx]
    exact add_pos (pos _ _) hw
  have hr := (div_pos (pos O x) hw).le
  have hs := (div_pos (pos O v) hw').le
  refine together _ _ _ (gap O (insert x A)) _ _ _ hr hs ?_ ?_
  · rw [step O A x hx hw]
    exact add_le_add le_rfl (sub_le_sub_left (mul_le_mul_of_nonneg_left ha hr) _)
  · rw [step O (insert x A) v hv hw']
    exact add_le_add le_rfl (sub_le_sub_left (mul_le_mul_of_nonneg_left hb hs) _)

def improved (d : ℕ) (a : ℝ) :=
  h a + (↑(d-1:ℕ):ℝ)*h (other (d-1) a)

/-- From the geometry of an insertion pair to the comparison used in the
finite checks. No assumption on the post-insertion gap is required. -/
theorem adjacent (A : Finset (Cube n)) (x v : Cube n) (hx : Ready O A x)
    (hv : Ready O (insert x A) v) (hw : 0 < total O A)
    (edge : ∃ i ∈ outIdx O v, flipAt v i = x)
    (three : (outIdx O x).card = 3) (higher : 4 ≤ (outIdx O v).card)
    {a : ℝ} (ha : 1/2 ≤ a)
    (box : a ≤ rate O A x / ((1 + rate O A x)*rate O (insert x A) v)) :
    let r := rate O A x
    let s := rate O (insert x A) v
    gap O (insert v (insert x A)) ≤
      (gap O A + allowance r (3*h (1/2)) +
        (1+r)*allowance s (improved (outIdx O v).card a))/((1+r)*(1+s)) := by
  unfold rate at box
  rw [total_step O A x hx.1,add_comm (mass O x) (total O A)] at box
  have both := Charge29.pair O v x edge three higher hw ha box
  exact composition O A x v hx.1 hv.1 hw _ _ both.1 both.2

/-- Without a useful ratio box the unrefined estimate still applies. -/
theorem ordinary (A : Finset (Cube n)) (x v : Cube n) (hx : Ready O A x)
    (hv : Ready O (insert x A) v) (hw : 0 < total O A)
    (three : (outIdx O x).card = 3) (higher : 4 ≤ (outIdx O v).card) :
    let r := rate O A x
    let s := rate O (insert x A) v
    gap O (insert v (insert x A)) ≤
      (gap O A + allowance r (3*h (1/2)) +
        (1+r)*allowance s ((outIdx O v).card*h (1/2)))/((1+r)*(1+s)) := by
  refine composition O A x v hx.1 hv.1 hw _ _ ?_ (basic O v (by omega))
  have t := basic O x (by omega)
  rw [three] at t
  norm_num at t
  exact t

end
end Gap29

#print axioms Gap29.step
#print axioms Gap29.composition
#print axioms Gap29.adjacent
#print axioms Gap29.ordinary
```

### Interval29.lean

```lean
import Nested159

/- Bounds on the horizontal interval of the gap comparisons.
The upper bound pairs along the first coordinate. -/
namespace Interval29
open Finset Real Bio.RandomEdgeAUSO MetricWalk ReverseOrder Nested159
noncomputable section

theorem edge {a b : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) : 0 ≤ EdgeEntropy.h a b := by
  rcases ha.eq_or_lt with eq|ha
  · simp [← eq,EdgeEntropy.h]
  rcases hb.eq_or_lt with eq|hb
  · simp [← eq,EdgeEntropy.h]
  have aa := mul_le_mul_of_nonneg_left (log_le_log ha (le_add_of_nonneg_right hb.le)) ha.le
  have bb := mul_le_mul_of_nonneg_left (log_le_log hb (le_add_of_nonneg_left ha.le)) hb.le
  unfold EdgeEntropy.h
  linarith only [aa,bb]

theorem edges (n : ℕ) (w : Cube n → ℝ) (hw : ∀ x, 0 ≤ w x) :
    0 ≤ EdgeEntropy.cubeEdges n w := by
  induction n with
  | zero => exact le_rfl
  | succ n ih =>
    rw [EdgeEntropy.cubeEdges]
    exact add_nonneg (add_nonneg (ih _ (fun _ => hw _)) (ih _ (fun _ => hw _)))
      (sum_nonneg fun _ _ => edge (hw _) (hw _))

theorem entropy (n : ℕ) (q : Cube n → ℝ) (hq : ∀ x, 0 ≤ q x) :
    (∑ x, q x) * log (∑ x, q x) - (∑ x, q x*log (q x)) ≤ (∑ x, q x) * (n * log 2) := by
  have t := EdgeEntropy.log_sum q (fun _ => 1) hq (fun _ => zero_le_one) (fun _ _ => zero_lt_one)
  simp only [log_one,zero_sub,mul_neg,sum_neg_distrib,sum_const,card_univ,
    nsmul_eq_mul,mul_one,SuffixAUSO.card_cube,Nat.cast_pow,Nat.cast_ofNat,log_pow] at t
  linarith only [t]

theorem drop (n : ℕ) (w : Cube (n+1) → ℝ) (hw : ∀ x, 0 ≤ w x) :
    (∑ x, w x) * log (∑ x, w x) - (∑ x, w x*log (w x)) - EdgeEntropy.cubeEdges (n+1) w ≤
      (∑ x, w x) * (n * log 2) := by
  let a := EdgeEntropy.side w true
  let b := EdgeEntropy.side w false
  have ha (x : Cube n) : 0 ≤ a x := hw _
  have hb (x : Cube n) : 0 ≤ b x := hw _
  have t := entropy n (fun x => a x+b x) (fun x => add_nonneg (ha x) (hb x))
  have e := add_nonneg (edges n a ha) (edges n b hb)
  rw [EdgeEntropy.cubeEdges,EdgeEntropy.split_sum w,
      EdgeEntropy.split_sum (fun x => w x*log (w x))]
  change (∑ x, (a x + b x)) * log (∑ x, (a x + b x)) -
      (∑ x, (a x + b x)*log (a x+b x)) ≤ _ at t
  rw [sum_add_distrib] at t
  simp only [EdgeEntropy.h,sum_sub_distrib]
  simp only [a,b,EdgeEntropy.side] at t e ⊢
  linarith only [t,e]

variable {n : ℕ} (O : AUSO n) (A : Finset (Cube n))

def restricted (v : Cube n) := if v ∈ A then Nested159.weight O v else 0

theorem nn (v : Cube n) : 0 ≤ restricted O A v := by
  unfold restricted Nested159.weight
  split <;> positivity

theorem all_mass : ∑ v, restricted O A v = total O A := by
  unfold restricted total
  rw [← sum_filter,filter_mem_eq_inter,univ_inter]

theorem formula (hc : Closed O A) (hw : 0 < total O A) :
    total O A * gap O A = BlockBridge.gap (nextSet O) (restricted O A) := by
  let w := restricted O A
  have one (v : Cube n) :
      BlockBridge.lump (w v) + BlockBridge.incident (nextSet O) w v =
      if v ∈ A then Nested159.weight O v * log (Nested159.weight O v) +
        ∑ i ∈ outIdx O v, mixing (Nested159.weight O v) (Nested159.weight O (flipAt v i)) else 0 := by
    unfold BlockBridge.incident nextSet BlockBridge.lump
    rw [sum_image (fun _ _ _ _ he => SuffixAUSO.flipAt_inj _ he)]
    by_cases hv : v ∈ A
    · rw [if_pos hv,show w v = Nested159.weight O v by simp [w,restricted,hv]]
      congr 1
      refine sum_congr rfl (fun i hi => ?_)
      rw [show w (flipAt v i) = Nested159.weight O (flipAt v i) by
        simp [w,restricted,hc v hv i hi]]
      rfl
    · simp [hv,w,restricted, SuffixMixture.h]
  have r := sum_congr (show (univ : Finset (Cube n)) = univ from rfl) (fun v _ => one v)
  rw [sum_add_distrib,← sum_filter,filter_mem_eq_inter,univ_inter] at r
  unfold BlockBridge.gap
  rw [all_mass,← sub_add_eq_sub_sub,r]
  unfold gap BlockBridge.lump
  rw [mul_sub,mul_div_cancel₀ _ hw.ne']

theorem nonnegative (hc : Closed O A) (hw : 0 < total O A) : 0 ≤ gap O A := by
  apply nonneg_of_mul_nonneg_right _ hw
  rw [formula O A hc hw]
  exact BlockBridge.cube_gap O _ (nn O A)

theorem upper {m : ℕ} (P : AUSO (m+1)) (B : Finset (Cube (m+1)))
    (hc : Closed P B) (hw : 0 < total P B) : gap P B ≤ m*log 2 := by
  apply le_of_mul_le_mul_left _ hw
  rw [formula P B hc hw,BlockBridge.gap,← all_mass P B]
  let f := restricted P B
  have e (v : Cube (m+1)) :
      BlockBridge.incident (nextSet P) f v = SuffixAUSO.oriented P.orient f v := by
    unfold BlockBridge.incident nextSet
    rw [sum_image (fun _ _ _ _ he => SuffixAUSO.flipAt_inj _ he)]
    unfold outIdx
    rw [sum_filter]
    rfl
  have s := Finset.sum_congr (show (univ : Finset (Cube (m+1))) = univ from rfl) (fun v _ => e v)
  rw [SuffixAUSO.cube_sum (m+1) P.orient f P.consistent] at s
  rw [s]
  exact drop m f (nn P B)

end
end Interval29
#print axioms Interval29.nonnegative
#print axioms Interval29.upper
```

### Shared29.lean

```lean
import Gap29

/- A restriction on the two ratios before doing any gap comparison.
The two neighbor sets are disjoint by parity, so they share one budget. -/
namespace Shared29
open Finset Real Bio.RandomEdgeAUSO MetricWalk ReverseOrder Nested159 SuffixAUSO
open Charge29 Gap29
noncomputable section
variable {n : ℕ} (O : AUSO n)

/-- A log tangent, summed over the outgoing edges. -/
theorem budget (v : Cube n) :
    (outIdx O v).card * mass O v ≤ 2 * total O (nextSet O v) := by
  by_cases he : (outIdx O v).card = 0
  · simp [he,show nextSet O v = ∅ from card_eq_zero.mp ((count_next O v).trans he),total]
  have t (u : Cube n) :
      log 2 + log (rel O v u) ≤ 2 * rel O v u - 1 := by
    rw [← log_mul (by norm_num) (positive O v u).ne']
    exact log_le_sub_one_of_pos (mul_pos (by norm_num) (positive O v u))
  have c := sum_le_sum (s := nextSet O v) (fun u _ => t u)
  rw [sum_add_distrib,sum_const,nsmul_eq_mul,balance O v he,sum_sub_distrib,
      sum_const,nsmul_eq_mul,← mul_sum] at c
  unfold rel at c
  rw [← sum_div,count_next] at c
  have z : ((outIdx O v).card:ℝ) ≤ 2 * ((∑ u ∈ nextSet O v, mass O u) / mass O v) := by
    linarith only [c]
  rw [← mul_div_assoc] at z
  exact (le_div_iff₀ (pos O v)).mp z

theorem contained (A : Finset (Cube n)) (v : Cube n) (r : Ready O A v) :
    nextSet O v ⊆ A := by
  intro u hu
  obtain ⟨i,hi,rfl⟩ := mem_image.mp hu
  exact r.2 i hi

theorem monotone {A B : Finset (Cube n)} (incl : A ⊆ B) : total O A ≤ total O B :=
  sum_le_sum_of_subset_of_nonneg incl (fun u _ _ => (pos O u).le)

theorem single (A : Finset (Cube n)) (v : Cube n) (r : Ready O A v)
    (hw : 0 < total O A) (hd : (outIdx O v).card ≠ 0) :
    rate O A v ≤ 2 / (outIdx O v).card := by
  have h := (budget O v).trans (mul_le_mul_of_nonneg_left
    (monotone O (contained O A v r)) (by norm_num))
  rw [rate,div_le_div_iff₀ hw (by positivity)]
  rwa [mul_comm (mass O v)]

/-- Distinct parity classes imply disjoint successor sets. -/
theorem apart (x v : Cube n) (e : x ∈ nextSet O v) :
    Disjoint (nextSet O x) (nextSet O v) := by
  apply disjoint_left.mpr
  intro u h g
  have z := (ahead h).2
  rw [(ahead e).2,(ahead g).2] at z
  cases eq : parity v <;> simp [eq] at z

theorem joint (A : Finset (Cube n)) (x v : Cube n) (hx : Ready O A x)
    (hv : Ready O (insert x A) v) (edge : ∃ i ∈ outIdx O v, flipAt v i = x) :
    (outIdx O x).card * mass O x + (outIdx O v).card * mass O v ≤
      2 * (mass O x + total O A) := by
  have incl : nextSet O x ∪ nextSet O v ⊆ insert x A :=
    union_subset ((contained O A x hx).trans (subset_insert x A)) (contained O _ v hv)
  have sum : total O (nextSet O x ∪ nextSet O v) =
      total O (nextSet O x) + total O (nextSet O v) :=
    sum_union (apart O x v (mem_image.mpr edge))
  have le := monotone O incl
  rw [sum,total_step O A x hx.1] at le
  linarith only [le,budget O x,budget O v]

/-- For a degree-three insertion and its follower the two rate intervals
can be clipped together by a polynomial inequality. -/
theorem restrict (A : Finset (Cube n)) (x v : Cube n) (hx : Ready O A x)
    (hv : Ready O (insert x A) v) (edge : ∃ i ∈ outIdx O v, flipAt v i = x)
    (hw : 0 < total O A) (three : (outIdx O x).card = 3) :
    let r := rate O A x
    let s := rate O (insert x A) v
    r + (1+r)*(outIdx O v).card*s ≤ 2 := by
  have h := joint O A x v hx hv edge
  rw [three] at h
  norm_num at h
  dsimp only [rate]
  rw [total_step O A x hx.1]
  have hp := add_pos (pos O x) hw
  have z : 1+mass O x/total O A = (mass O x + total O A)/total O A := by
    field_simp
    ring
  rw [z]
  field_simp
  linarith only [h]

end
end Shared29
#print axioms Shared29.single
#print axioms Shared29.joint
#print axioms Shared29.restrict
```

### Layers29.lean

```lean
import Shared29

/- Geometry and double counting behind the insertion ratio bound (A). -/
namespace Layers29
open Finset Real Bio.RandomEdgeAUSO MetricWalk ReverseOrder Nested159 SuffixAUSO
open Charge29 Gap29 Shared29 SiblingWalk
noncomputable section
variable {n : ℕ} (O : AUSO n)

def parents (v z : Cube n) := (nextSet O v).filter fun u => z ∈ nextSet O u

theorem axes_of_parent {v u z : Cube n} (hu : u ∈ parents O v z) :
    (axes v z).card = 2 ∧ u ∈ (axes v z).image (flipAt v) := by
  obtain ⟨p,q⟩ := mem_filter.mp hu
  obtain ⟨i,hi,h⟩ := mem_image.mp p
  obtain ⟨j,hj,rfl⟩ := mem_image.mp q
  have ne : i ≠ j := by
    intro e
    subst j
    rw [← h,mem_outIdx_iff,O.consistent,(mem_outIdx_iff _ _ _).mp hi] at hj
    contradiction
  have eq : axes v (flipAt u j) = {i,j} := by
    have t := SiblingWalk.two_axes u ne
    rwa [show flipAt u i = v by rw [← h,flipAt_involutive]] at t
  rw [eq]
  exact ⟨by simp [ne],mem_image.mpr ⟨i,mem_insert_self _ _,h⟩⟩

theorem at_most_two (v z : Cube n) : (parents O v z).card ≤ 2 := by
  rcases (parents O v z).eq_empty_or_nonempty with e|⟨u,hu⟩
  · simp [e]
  have t : parents O v z ⊆ (axes v z).image (flipAt v) := fun _ h => (axes_of_parent O h).2
  exact (card_le_card t).trans (card_image_le.trans_eq (axes_of_parent O hu).1)

/-- The layer after the immediate successors costs at most twice the
remaining weight, allowing common children of two successors. -/
theorem two (A : Finset (Cube n)) (v : Cube n) (c : Closed O A) (r : Ready O A v) :
    (∑ u ∈ nextSet O v, total O (nextSet O u)) ≤
    2 * (total O A - total O (nextSet O v)) := by
  let B := A \ nextSet O v
  have incl (u : Cube n) (hu : u ∈ nextSet O v) : nextSet O u ⊆ B := by
    intro z hz
    obtain ⟨i,hi,e⟩ := mem_image.mp hz
    refine mem_sdiff.mpr ⟨?_,disjoint_left.mp (apart O u v hu) hz⟩
    rw [← e]
    exact c u (contained O A v r hu) i hi
  have eq (u : Cube n) (hu : u ∈ nextSet O v) :
      total O (nextSet O u) = ∑ z ∈ B, if z ∈ nextSet O u then mass O z else 0 := by
    rw [← sum_filter,filter_mem_eq_inter,inter_eq_right.mpr (incl _ hu)]
    rfl
  have rest : total O A - total O (nextSet O v) = total O B := by
    exact (sum_sdiff_eq_sub (contained O A v r)).symm
  rw [rest,sum_congr rfl eq,sum_comm]
  change _ ≤ 2 * ∑ z ∈ B, mass O z
  rw [mul_sum]
  refine sum_le_sum fun z _ => ?_
  rw [← sum_filter,sum_const,nsmul_eq_mul]
  exact mul_le_mul_of_nonneg_right (by exact_mod_cast at_most_two O v z) (pos O z).le

def factor (d : ℕ) : ℝ := 4 + (max 1 d : ℕ)

theorem total_factor (A : Finset (Cube n)) (v : Cube n) (c : Closed O A) (r : Ready O A v) :
    (∑ u ∈ nextSet O v, factor (outIdx O u).card * mass O u) ≤ 4 * total O A + 1 := by
  have one (u : Cube n) : factor (outIdx O u).card * mass O u ≤
      4 * mass O u + 2 * total O (nextSet O u) + (if u = globalSink O then 1 else 0) := by
    have b := budget O u
    unfold factor
    by_cases e : (outIdx O u).card = 0
    · have k := (outIdx_eq_empty_iff _ _).mp (card_eq_zero.mp e)
      have t : mass O u = 1 := by rw [mass,expSteps_eq_zero_of_card_zero O e,mul_zero,exp_zero]
      rw [e,t] at b
      rw [e,t,if_pos k]
      norm_num at b ⊢
      linarith only [b]
    · rw [max_eq_right (Nat.one_le_iff_ne_zero.mpr e)]
      split <;> linarith only [b]
  have le := sum_le_sum (s := nextSet O v) (fun u _ => one u)
  rw [sum_add_distrib,sum_add_distrib,← mul_sum,← mul_sum,sum_ite_eq'] at le
  have t := two O A v c r
  have eq : (∑ u ∈ nextSet O v, mass O u) = total O (nextSet O v) := rfl
  rw [eq] at le
  split at le <;> linarith only [t,le]

end
end Layers29
#print axioms Layers29.at_most_two
#print axioms Layers29.two
#print axioms Layers29.total_factor
```

### Ratio29.lean

```lean
import Layers29

/- Insertion ratio inequality (A), including the loss at the unique sink. -/
namespace Ratio29
open Finset Real Bio.RandomEdgeAUSO MetricWalk ReverseOrder Nested159 SuffixAUSO
open Charge29 Gap29 Shared29 SiblingWalk Layers29
noncomputable section
variable {n : ℕ} (O : AUSO n)

theorem fp (i : ℕ) : 0 < factor i := by unfold factor; positivity

/-- Remove an earliest sibling and use its outgoing edges to the squares
of all other siblings. -/
theorem rank (v : Cube n) (s : Finset (Cube n)) (hs : s ⊆ nextSet O v) :
    (∏ i ∈ range s.card, factor i) ≤ ∏ u ∈ s, factor (outIdx O u).card := by
  induction s using Finset.strongInductionOn with
  | _ s ih =>
    rcases s.eq_empty_or_nonempty with e|ne
    · simp [e]
    obtain ⟨x,hx,least⟩ := exists_min_image s (fun u => (topoRank O u).val) ne
    have lower := spread_rank O hs hx least
    have mono : factor (s.erase x).card ≤ factor (outIdx O x).card := by
      unfold factor
      exact add_le_add le_rfl (Nat.cast_le.mpr (max_le_max le_rfl lower))
    have smaller := ih (s.erase x) (erase_ssubset hx) ((erase_subset _ _).trans hs)
    rw [← card_erase_add_one hx,prod_range_succ,← prod_erase_mul _ _ hx]
    exact mul_le_mul smaller mono (fp _).le (prod_nonneg fun _ _ => (fp _).le)

theorem product (v : Cube n) (hd : (outIdx O v).card ≠ 0) :
    ∏ u ∈ nextSet O v, mass O u = (mass O v/2)^(outIdx O v).card := by
  have p := pos O v
  refine Real.log_injOn_pos (Set.mem_Ioi.mpr (prod_pos (fun u _ => pos O u))) (Set.mem_Ioi.mpr (pow_pos (div_pos p (by norm_num)) _)) ?_
  rw [Real.log_prod (fun u _ => (pos O u).ne'),log_pow,log_div p.ne' (by norm_num)]
  have h := balance O v hd
  have e (u : Cube n) : log (rel O v u) = log (mass O u) - log (mass O v) :=
    log_div (pos O u).ne' p.ne'
  simp_rw [e] at h
  rw [sum_sub_distrib,sum_const,nsmul_eq_mul,count_next] at h
  linarith only [h]

theorem amgm {ι : Type} (s : Finset ι) (w : ι → ℝ) (p : ∀ i ∈ s, 0 < w i)
    (a : ℝ) (ha : 0 < a) (h : ∑ i ∈ s, w i ≤ s.card*a) : ∏ i ∈ s, w i ≤ a^s.card := by
  have t (i : ι) (hi : i ∈ s) : log (w i) - log a ≤ w i / a - 1 := by
    rw [← log_div (p i hi).ne' ha.ne']
    exact log_le_sub_one_of_pos (div_pos (p i hi) ha)
  have g := sum_le_sum t
  rw [sum_sub_distrib,sum_sub_distrib,sum_const,sum_const,nsmul_eq_mul,nsmul_eq_mul,
      ← sum_div] at g
  rw [← log_le_log_iff (prod_pos p) (pow_pos ha _),log_prod (fun i hi => (p i hi).ne'),log_pow]
  linarith only [g,(div_le_iff₀ ha).mpr h]

theorem bound (A : Finset (Cube n)) (v : Cube n) (c : Closed O A) (r : Ready O A v)
    (hw : 100 ≤ total O A) (hd : (outIdx O v).card ≠ 0) :
    let d := (outIdx O v).card
    (d * rate O A v)^d * (∏ i ∈ range d, factor i) ≤ (802/100:ℝ)^d := by
  let d := (outIdx O v).card
  let W := total O A
  let t := (d:ℝ) / W
  have wp : 0 < W := by unfold W; linarith
  have dp : (0:ℝ) < d := by exact_mod_cast Nat.pos_of_ne_zero hd
  have tp : 0 < t := div_pos dp wp
  let f := fun u => factor (outIdx O u).card * mass O u
  have posf (u : Cube n) : 0 < f u := mul_pos (fp _) (pos O u)
  have B : ∑ u ∈ nextSet O v, f u ≤ (nextSet O v).card * ((401/100)*W/d) := by
    rw [count_next]
    change _ ≤ (d:ℝ) * ((401/100)*W/d)
    rw [mul_div_cancel₀ _ dp.ne']
    apply (total_factor O A v c r).trans
    unfold W
    linarith only [hw]
  have u := amgm (nextSet O v) f (fun i _ => posf i) _ (by positivity) B
  unfold f at u
  rw [prod_mul_distrib,product O v hd,count_next] at u
  have p := rank O v (nextSet O v) Subset.rfl
  rw [count_next] at p
  have m := mul_le_mul_of_nonneg_right (le_trans
    (mul_le_mul_of_nonneg_right p (pow_pos (div_pos (pos O v) (by norm_num : (0:ℝ) < 2)) d).le) u)
    (pow_pos (mul_pos (by norm_num : (0:ℝ) < 2) tp) d).le
  rw [mul_assoc,← mul_pow,← mul_pow] at m
  have left : mass O v/2 * (2*t) = d*rate O A v := by
    change mass O v/2 * (2*((d:ℝ)/W)) = d*(mass O v/W)
    ring
  have right : (401/100)*W/d * (2*t) = 802/100 := by
    unfold t
    field_simp
    ring
  rw [left,right,mul_comm] at m
  exact m

def cap : ℕ → ℝ
  | 3 => 504/1000
  | 4 => 353/1000
  | 5 => 264/1000
  | 6 => 206/1000
  | 7 => 166/1000
  | 8 => 137/1000
  | 9 => 116/1000
  | 10 => 99/1000
  | 11 => 86/1000
  | _ => 2

set_option maxHeartbeats 2400000 in
theorem compare (d : ℕ) (lo : 3 ≤ d) (hi : d ≤ 11) :
    (802/100:ℝ)^d < (d * cap d)^d * (∏ i ∈ range d, factor i) := by
  interval_cases d <;> norm_num [cap,prod_range_succ,factor]

theorem checked (A : Finset (Cube n)) (v : Cube n) (c : Closed O A) (r : Ready O A v)
    (hw : 100 ≤ total O A) (lo : 3 ≤ (outIdx O v).card) (hi : (outIdx O v).card ≤ 11) :
    rate O A v < cap (outIdx O v).card := by
  let d := (outIdx O v).card
  have t := bound O A v c r hw (by omega)
  have p : 0 ≤ cap d := by
    have l : 3 ≤ d := lo
    have u : d ≤ 11 := hi
    interval_cases d <;> norm_num [cap]
  by_contra! he
  apply (not_le.mpr (compare d lo hi))
  exact le_trans (mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (by positivity)
    (mul_le_mul_of_nonneg_left he (Nat.cast_nonneg d)) d) (prod_nonneg fun _ _ => (fp _).le)) t

end
end Ratio29
#print axioms Ratio29.rank
#print axioms Ratio29.product
#print axioms Ratio29.bound
#print axioms Ratio29.checked
```

### Bonus29.lean

```lean
import Ratio29
namespace Bonus29
open Finset Real Bio.RandomEdgeAUSO MetricWalk ReverseOrder Nested159 SuffixAUSO
open Charge29 Gap29 Shared29 SiblingWalk Layers29 Ratio29
noncomputable section
variable {n : ℕ} (O : AUSO n) (v : Cube n)

def singletons (u : Cube n) :=
  (nextSet O u).filter fun z => (parents O v z).card = 1

def pay (u : Cube n) : ℝ := factor (outIdx O u).card + (2/3)*(singletons O v u).card

theorem base (u : Cube n) : factor (outIdx O u).card ≤ pay O v u :=
  le_add_of_nonneg_right (by positivity)

theorem five (u : Cube n) : 5 ≤ pay O v u := by
  apply le_trans _ (base O v u)
  unfold factor
  have h : (1:ℝ) ≤ ↑(max 1 (outIdx O u).card) := by exact_mod_cast le_max_left 1 _
  linarith

theorem paypos (u : Cube n) : 0 < pay O v u := (fp _).trans_le (base O v u)

theorem earned (u : Cube n) (d k : ℕ) (hd : d ≤ (outIdx O u).card)
    (hk : k ≤ (singletons O v u).card) :
    4 + (d:ℝ) + 2/3*k ≤ pay O v u := by
  unfold pay factor
  exact add_le_add (add_le_add le_rfl (Nat.cast_le.mpr (hd.trans (le_max_right _ _))))
    (mul_le_mul_of_nonneg_left (Nat.cast_le.mpr hk) (by norm_num))

theorem alone {i j : Fin n} (ne : i ≠ j) (hi : i ∈ outIdx O v)
    (hj : j ∈ outIdx O (flipAt v i)) (miss : i ∉ outIdx O (flipAt v j)) :
    flipAt (flipAt v i) j ∈ singletons O v (flipAt v i) := by
  let x := flipAt v i
  let y := flipAt v j
  let z := flipAt x j
  have hz : z ∈ nextSet O x := mem_image.mpr ⟨j,hj,rfl⟩
  have alt : z = flipAt y i := flipAt_comm v i j
  have ax : axes v z = {i,j} := by
    have a := two_axes x ne
    rwa [show flipAt x i = v by unfold x; rw [flipAt_involutive]] at a
  refine mem_filter.mpr ⟨hz,?_⟩
  have single : parents O v z = {x} := by
    ext u
    simp only [mem_singleton]
    constructor
    · intro hu
      have a := (axes_of_parent O hu).2
      rw [ax,image_insert,image_singleton] at a
      rcases mem_insert.mp a with h|h
      · exact h
      have h' := mem_singleton.mp h
      subst u
      obtain ⟨k,hk,ek⟩ := mem_image.mp (mem_filter.mp hu).2
      exact False.elim (miss ((flipAt_inj y (ek.trans alt)) ▸ hk))
    · rintro rfl
      exact mem_filter.mpr ⟨mem_image.mpr ⟨i,hi,rfl⟩,hz⟩
  change (parents O v z).card = 1
  rw [single,card_singleton]

theorem excludes {α : Type} [DecidableEq α] {A : Finset α} {i j : α} (le : A.card ≤ 1)
    (hj : j ∈ A) (ne : i ≠ j) : i ∉ A := by
  intro hi
  have h : ({i,j} : Finset α) ⊆ A := insert_subset hi (singleton_subset_iff.mpr hj)
  have t := (card_le_card h).trans le
  simp [ne] at t

/-- Three neighbors in order give a product of at least 180 instead of 150. -/
theorem triple {i j k : Fin n} (ij : i ≠ j) (ik : i ≠ k) (jk : j ≠ k)
    (hi : i ∈ outIdx O v) (hj : j ∈ outIdx O v) (hk : k ∈ outIdx O v)
    (p : (topoRank O (flipAt v i)).val ≤ (topoRank O (flipAt v j)).val)
    (q : (topoRank O (flipAt v j)).val ≤ (topoRank O (flipAt v k)).val) :
    180 ≤ pay O v (flipAt v i) * pay O v (flipAt v j) * pay O v (flipAt v k) := by
  let x := flipAt v i
  let y := flipAt v j
  let z := flipAt v k
  have xy : j ∈ outIdx O x := SiblingWalk.first O v ij hi hj p
  have xz : k ∈ outIdx O x := SiblingWalk.first O v ik hi hk (p.trans q)
  have yz : k ∈ outIdx O y := SiblingWalk.first O v jk hj hk q
  have two : 2 ≤ (outIdx O x).card := by
    by_contra! h
    exact excludes (show (outIdx O x).card ≤ 1 by omega) xz jk xy
  have six (w : Cube n) (h : 2 ≤ (outIdx O w).card) : 6 ≤ pay O v w := by
    linarith only [earned O v w 2 0 h (Nat.zero_le _)]
  have goal (a b c : ℝ) (_aa : 0 ≤ a) (bb : 0 ≤ b) (cc : 0 ≤ c) (num : 180 ≤ a*b*c)
      (ax : a ≤ pay O v x) (by' : b ≤ pay O v y) (cz : c ≤ pay O v z) :
      180 ≤ pay O v x * pay O v y * pay O v z := by
    exact num.trans (mul_le_mul (mul_le_mul ax by' bb (paypos O v _).le)
      cz cc (mul_pos (paypos O v _) (paypos O v _)).le)
  by_cases y2 : 2 ≤ (outIdx O y).card
  · exact goal 6 6 5 (by norm_num) (by norm_num) (by norm_num) (by norm_num)
      (six x two) (six y y2) (five _ _ _)
  by_cases z2 : 2 ≤ (outIdx O z).card
  · exact goal 6 5 6 (by norm_num) (by norm_num) (by norm_num) (by norm_num)
      (six x two) (five _ _ _) (six z z2)
  have a : flipAt x j ∈ singletons O v x :=
    alone O v ij hi xy (excludes (A := outIdx O y) (by omega) yz ik)
  by_cases shared : j ∈ outIdx O z
  · have b : flipAt x k ∈ singletons O v x :=
      alone O v ik hi xz (excludes (A := outIdx O z) (by omega) shared ij)
    have t : 2 ≤ (singletons O v x).card := by
      by_contra! h
      exact excludes (show (singletons O v x).card ≤ 1 by omega) b
        (fun e => jk (flipAt_inj x e)) a
    exact goal (4+2+2/3*2) 5 5 (by norm_num) (by norm_num) (by norm_num) (by norm_num)
      (by simpa using earned O v x 2 2 two t) (five _ _ _) (five _ _ _)
  · have b : flipAt y k ∈ singletons O v y := alone O v jk hj yz shared
    exact goal (4+2+2/3*1) (4+1+2/3*1) 5 (by norm_num) (by norm_num) (by norm_num)
      (by norm_num) (by simpa using earned O v x 2 1 two (card_pos.mpr ⟨_,a⟩))
      (by simpa using earned O v y 1 1 (card_pos.mpr ⟨_,yz⟩) (card_pos.mpr ⟨_,b⟩))
      (five _ _ _)

theorem largest (S : Finset (Cube n)) (sub : S ⊆ nextSet O v) (size : S.card = 3) :
    180 ≤ ∏ u ∈ S, pay O v u := by
  obtain ⟨x,hx,least⟩ := exists_min_image S (fun u => (topoRank O u).val)
    (card_pos.mp (by omega))
  have subs := (erase_subset x S).trans sub
  have a : (S.erase x).card = 2 := by rw [card_erase_of_mem hx,size]
  obtain ⟨y,hy,second⟩ := exists_min_image (S.erase x) (fun u => (topoRank O u).val)
    (card_pos.mp (by omega))
  have b : ((S.erase x).erase y).card = 1 := by rw [card_erase_of_mem hy,a]
  obtain ⟨z,hz⟩ := card_eq_one.mp b
  have zmem : z ∈ (S.erase x).erase y := by rw [hz];exact mem_singleton_self _
  have ze := mem_of_mem_erase zmem
  have zn := (mem_erase.mp ze).1
  have yn := (mem_erase.mp hy).1
  have zy := (mem_erase.mp zmem).1
  obtain ⟨i,hi,ei⟩ := mem_image.mp (sub hx)
  obtain ⟨j,hj,ej⟩ := mem_image.mp (sub (mem_of_mem_erase hy))
  obtain ⟨k,hk,ek⟩ := mem_image.mp (sub (mem_of_mem_erase ze))
  have ij : i ≠ j := fun h => yn (by rw [← ej,← ei,h])
  have ik : i ≠ k := fun h => zn (by rw [← ek,← ei,h])
  have jk : j ≠ k := fun h => zy (by rw [← ek,← ej,h])
  have t := triple O v ij ik jk hi hj hk (by rw [ei,ej]; exact least _ (mem_of_mem_erase hy))
    (by rw [ej,ek]; exact second z ze)
  rw [ei,ej,ek] at t
  rw [← prod_erase_mul _ _ hx,← prod_erase_mul _ _ hy,hz,prod_singleton]
  linarith only [t]

theorem raised (s : Finset (Cube n)) (hs : s ⊆ nextSet O v) (hd : 3 ≤ s.card) :
    6/5 * (∏ i ∈ range s.card, factor i) ≤ ∏ u ∈ s, pay O v u := by
  induction s using Finset.strongInductionOn with
  | _ s ih =>
    by_cases e : s.card = 3
    · apply le_trans _ (largest O v s hs e)
      rw [e]
      norm_num [prod_range_succ,factor]
    obtain ⟨x,hx,least⟩ := exists_min_image s (fun u => (topoRank O u).val)
      (card_pos.mp (by omega))
    have lower := spread_rank O hs hx least
    have mono : factor (s.erase x).card ≤ pay O v x := by
      apply le_trans _ (base O v x)
      unfold factor
      exact add_le_add le_rfl (Nat.cast_le.mpr (max_le_max le_rfl lower))
    have smaller := ih (s.erase x) (erase_ssubset hx) ((erase_subset _ _).trans hs)
      (by rw [card_erase_of_mem hx]; omega)
    rw [← card_erase_add_one hx,prod_range_succ,← mul_assoc,← prod_erase_mul _ _ hx]
    exact mul_le_mul smaller mono (fp _).le (prod_nonneg fun _ _ => (paypos O v _).le)

end
end Bonus29
#print axioms Bonus29.triple
#print axioms Bonus29.raised
```

### Sharper29.lean

```lean
import Bonus29
namespace Sharper29
open Finset Real Bio.RandomEdgeAUSO MetricWalk ReverseOrder Nested159 SuffixAUSO
open Charge29 Gap29 Shared29 SiblingWalk Layers29 Ratio29 Bonus29
noncomputable section
variable {n : ℕ} (O : AUSO n) (v : Cube n)

/-- Spend a second copy of a child's weight only if there is exactly one parent. -/
def mult (z : Cube n) : ℝ := if (parents O v z).card = 1 then 2 else 1
def bill (u : Cube n) := ∑ z ∈ nextSet O u, mult O v z * mass O z

theorem layer (A : Finset (Cube n)) (c : Closed O A) (r : Ready O A v) :
    (∑ u ∈ nextSet O v, bill O v u) ≤ 2 * (total O A - total O (nextSet O v)) := by
  let B := A \ nextSet O v
  have incl (u : Cube n) (hu : u ∈ nextSet O v) : nextSet O u ⊆ B := by
    intro z hz
    obtain ⟨i,hi,e⟩ := mem_image.mp hz
    refine mem_sdiff.mpr ⟨?_,disjoint_left.mp (apart O u v hu) hz⟩
    rw [← e]
    exact c u (contained O A v r hu) i hi
  have eq (u : Cube n) (hu : u ∈ nextSet O v) :
      bill O v u = ∑ z ∈ B, if z ∈ nextSet O u then mult O v z * mass O z else 0 := by
    rw [← sum_filter,filter_mem_eq_inter,inter_eq_right.mpr (incl _ hu)]
    rfl
  have rest : total O A - total O (nextSet O v) = total O B := by
    exact (sum_sdiff_eq_sub (contained O A v r)).symm
  rw [rest,sum_congr rfl eq,sum_comm]
  change _ ≤ 2 * ∑ z ∈ B, mass O z
  rw [mul_sum]
  refine sum_le_sum fun z _ => ?_
  rw [← sum_filter,sum_const,nsmul_eq_mul,← mul_assoc]
  apply mul_le_mul_of_nonneg_right _ (pos O z).le
  change ((parents O v z).card:ℝ) * mult O v z ≤ 2
  unfold mult
  split
  · rename_i e
    norm_num [e]
  · rw [mul_one]
    exact_mod_cast at_most_two O v z


/-- The recurrence pays d, and each single-parent child pays an extra 2/3. -/
theorem local_charge (u : Cube n) (hd : (outIdx O u).card ≠ 0) :
    ((outIdx O u).card + (2/3:ℝ)*(singletons O v u).card) * mass O u ≤ 2 * bill O v u := by
  have gain (z : Cube n) :
      (if (parents O v z).card = 1 then (2/3:ℝ) else 0) ≤ log (mult O v z) := by
    unfold mult
    split
    · linarith only [Real.log_two_gt_d9]
    · simp
  have each (z : Cube n) :
      log 2 + log (rel O u z) + (if (parents O v z).card = 1 then (2/3:ℝ) else 0) ≤
      2 * ((mult O v z * mass O z) / mass O u) - 1 := by
    have mp : 0 < mult O v z := by unfold mult; split <;> norm_num
    have t := log_le_sub_one_of_pos (mul_pos (mul_pos (by norm_num : (0:ℝ) < 2)
      (positive O u z)) mp)
    rw [log_mul (mul_pos (by norm_num : (0:ℝ) < 2) (positive O u z)).ne' mp.ne',
        log_mul (by norm_num) (positive O u z).ne'] at t
    have h : 2 * rel O u z * mult O v z = 2 * ((mult O v z * mass O z)/mass O u) := by
      unfold rel
      ring
    rw [h] at t
    exact le_trans (add_le_add le_rfl (gain z)) t
  have e := sum_le_sum (s := nextSet O u) (fun z _ => each z)
  rw [sum_add_distrib,sum_add_distrib,sum_const,nsmul_eq_mul,balance O u hd,
      ← sum_filter,sum_const,nsmul_eq_mul,sum_sub_distrib,sum_const,nsmul_eq_mul,
      ← mul_sum,← sum_div] at e
  change _ + ((singletons O v u).card:ℝ) * (2/3) ≤
    2 * (bill O v u / mass O u) - (nextSet O u).card * (1:ℝ) at e
  rw [count_next,← mul_div_assoc (2:ℝ) (bill O v u) (mass O u)] at e
  rw [← le_div_iff₀ (pos O u)]
  linarith only [e]

theorem weighted (A : Finset (Cube n)) (c : Closed O A) (r : Ready O A v) :
    (∑ u ∈ nextSet O v, pay O v u * mass O u) ≤ 4 * total O A + 1 := by
  have one (u : Cube n) : pay O v u * mass O u ≤
      4 * mass O u + 2 * bill O v u + (if u = globalSink O then 1 else 0) := by
    by_cases e : (outIdx O u).card = 0
    · have k := (outIdx_eq_empty_iff _ _).mp (card_eq_zero.mp e)
      have t : mass O u = 1 := by rw [mass,expSteps_eq_zero_of_card_zero O e,mul_zero,exp_zero]
      have g : nextSet O u = ∅ := card_eq_zero.mp ((count_next O u).trans e)
      rw [if_pos k]
      norm_num [pay,factor,e,t,singletons,g,bill]
    have b := local_charge O v u e
    unfold pay factor
    rw [max_eq_right (Nat.one_le_iff_ne_zero.mpr e)]
    split <;> linarith only [b]
  have le := sum_le_sum (s := nextSet O v) (fun u _ => one u)
  rw [sum_add_distrib,sum_add_distrib,← mul_sum,← mul_sum,sum_ite_eq'] at le
  have t := layer O v A c r
  have eq : (∑ u ∈ nextSet O v, mass O u) = total O (nextSet O v) := rfl
  rw [eq] at le
  split at le <;> linarith only [t,le]

theorem bound (A : Finset (Cube n)) (v : Cube n) (c : Closed O A) (r : Ready O A v)
    (hw : 100 ≤ total O A) (size : 3 ≤ (outIdx O v).card) :
    let d := (outIdx O v).card
    (d * rate O A v)^d * (6/5 * ∏ i ∈ range d, factor i) ≤ (802/100:ℝ)^d := by
  have hd : (outIdx O v).card ≠ 0 := by omega
  let d := (outIdx O v).card
  let W := total O A
  let t := (d:ℝ) / W
  have wp : 0 < W := by unfold W; linarith
  have dp : (0:ℝ) < d := by exact_mod_cast Nat.pos_of_ne_zero hd
  have tp : 0 < t := div_pos dp wp
  let f := fun u => pay O v u * mass O u
  have posf (u : Cube n) : 0 < f u := mul_pos (paypos O v u) (pos O u)
  have B : ∑ u ∈ nextSet O v, f u ≤ (nextSet O v).card * ((401/100)*W/d) := by
    rw [count_next]
    change _ ≤ (d:ℝ) * ((401/100)*W/d)
    rw [mul_div_cancel₀ _ dp.ne']
    apply (weighted O v A c r).trans
    unfold W
    linarith only [hw]
  have u := amgm (nextSet O v) f (fun i _ => posf i) _ (by positivity) B
  unfold f at u
  rw [prod_mul_distrib,product O v hd,count_next] at u
  have p := raised O v (nextSet O v) Subset.rfl (by rw [count_next]; exact size)
  rw [count_next] at p
  have m := mul_le_mul_of_nonneg_right (le_trans
    (mul_le_mul_of_nonneg_right p (pow_pos (div_pos (pos O v) (by norm_num : (0:ℝ) < 2)) d).le) u)
    (pow_pos (mul_pos (by norm_num : (0:ℝ) < 2) tp) d).le
  rw [mul_assoc,← mul_pow,← mul_pow] at m
  have left : mass O v/2 * (2*t) = d*rate O A v := by
    change mass O v/2 * (2*((d:ℝ)/W)) = d*(mass O v/W)
    ring
  have right : (401/100)*W/d * (2*t) = 802/100 := by
    unfold t
    field_simp
    ring
  rw [left,right,mul_comm] at m
  exact m

def cap : ℕ → ℝ
  | 3 => 474/1000
  | 4 => 337/1000
  | 5 => 254/1000
  | 6 => 200/1000
  | 7 => 162/1000
  | 8 => 134/1000
  | 9 => 113/1000
  | 10 => 97/1000
  | 11 => 84/1000
  | _ => 2

set_option maxHeartbeats 2400000 in
theorem compare (d : ℕ) (lo : 3 ≤ d) (hi : d ≤ 11) :
    (802/100:ℝ)^d < (d * cap d)^d * (6/5 * ∏ i ∈ range d, factor i) := by
  interval_cases d <;> norm_num [cap,prod_range_succ,factor]

theorem checked (A : Finset (Cube n)) (v : Cube n) (c : Closed O A) (r : Ready O A v)
    (hw : 100 ≤ total O A) (lo : 3 ≤ (outIdx O v).card) (hi : (outIdx O v).card ≤ 11) :
    rate O A v < cap (outIdx O v).card := by
  let d := (outIdx O v).card
  have t := bound O A v c r hw lo
  have p : 0 ≤ cap d := by
    have l : 3 ≤ d := lo
    have u : d ≤ 11 := hi
    interval_cases d <;> norm_num [cap]
  by_contra! he
  apply (not_le.mpr (compare d lo hi))
  exact le_trans (mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (by positivity)
    (mul_le_mul_of_nonneg_left he (Nat.cast_nonneg d)) d) (mul_nonneg (by norm_num) (prod_nonneg fun _ _ => (fp _).le))) t

end
end Sharper29
#print axioms Sharper29.weighted
#print axioms Sharper29.bound
#print axioms Sharper29.checked
```

### Subsets29.lean

```lean
import Sharper29
namespace Subsets29
open Finset Real Bio.RandomEdgeAUSO MetricWalk ReverseOrder Nested159 SuffixAUSO
open Charge29 Gap29 Shared29 SiblingWalk Layers29 Ratio29 Bonus29
noncomputable section
variable {n : ℕ} (O : AUSO n) (v : Cube n)

def pts (i j : Fin n) : ℝ := if j ∈ outIdx O (flipAt v i) then 1 else 0

/-- For each other outgoing direction j, either the sibling in direction j
points to the ij square, or the sibling in direction i points there alone. -/
theorem row (T : Finset (Fin n)) (sub : T ⊆ outIdx O v) (i : Fin n) (hi : i ∈ T) :
    ((T).card:ℝ)-1 ≤ (∑ j ∈ T, pts O v j i) +
      (singletons O v (flipAt v i)).card := by
  let x := flipAt v i
  let R := (T).erase i
  let A := R.filter fun j => i ∉ outIdx O (flipAt v j)
  have incl : A.image (flipAt x) ⊆ singletons O v x := by
    intro w hw
    obtain ⟨j,hj,rfl⟩ := mem_image.mp hw
    obtain ⟨jR,miss⟩ := mem_filter.mp hj
    obtain ⟨ne,jv⟩ := mem_erase.mp jR
    have either := square O v ne.symm ((mem_outIdx_iff _ _ _).mp (sub hi)) ((mem_outIdx_iff _ _ _).mp (sub jv))
    have out := either.resolve_right (mt (mem_outIdx_iff _ _ _).mpr miss)
    exact alone O v ne.symm (sub hi) ((mem_outIdx_iff _ _ _).mpr out) miss
  have t := card_le_card incl
  rw [card_image_of_injective _ (fun _ _ h => flipAt_inj x h)] at t
  have b : (∑ j ∈ R, pts O v j i) + (A.card:ℝ) = R.card := by
    unfold pts A
    rw [← sum_filter,sum_const,nsmul_eq_mul,mul_one,← Nat.cast_add,
      card_filter_add_card_filter_not]
  have h : ∑ j ∈ R, pts O v j i ≤ ∑ j ∈ T, pts O v j i :=
    sum_le_sum_of_subset_of_nonneg (erase_subset _ _) (fun _ _ _ => by unfold pts; split <;> norm_num)
  have m : ((T).card:ℝ) = (R.card:ℝ)+1 := by exact_mod_cast (card_erase_add_one hi).symm
  have c : (A.card:ℝ) ≤ (singletons O v x).card := by exact_mod_cast t
  unfold x at c
  linarith only [m,h,b,c]

theorem degrees (T : Finset (Fin n)) (sub : T ⊆ outIdx O v) :
    ((T).card:ℝ)*((T).card-1:ℝ) ≤
      (∑ u ∈ T.image (flipAt v), ((outIdx O u).card:ℝ)) +
      (∑ u ∈ T.image (flipAt v), ((singletons O v u).card:ℝ)) := by
  have r := sum_le_sum (s := T) (row O v T sub)
  rw [sum_const,nsmul_eq_mul,sum_add_distrib,sum_comm] at r
  rw [sum_image (fun _ _ _ _ he => flipAt_inj _ he),
      sum_image (fun _ _ _ _ he => flipAt_inj _ he)]
  refine r.trans (add_le_add (sum_le_sum ?_) le_rfl)
  intro i _
  unfold pts
  rw [← sum_filter,sum_const,nsmul_eq_mul,mul_one]
  exact Nat.cast_le.mpr (card_le_card (fun j hj => (mem_filter.mp hj).2))

theorem half (s : Finset (Cube n)) (sub : s ⊆ nextSet O v) :
    (s.card:ℝ)*(s.card-1:ℝ) ≤ 2*∑ u ∈ s, ((outIdx O u).card:ℝ) := by
  induction s using Finset.strongInductionOn with
  | _ s ih =>
    rcases s.eq_empty_or_nonempty with e|ne
    · simp [e]
    obtain ⟨x,hx,least⟩ := exists_min_image s (fun u => (topoRank O u).val) ne
    have h : ((s.erase x).card:ℝ) ≤ (outIdx O x).card := by exact_mod_cast spread_rank O sub hx least
    have t := ih (s.erase x) (erase_ssubset hx) ((erase_subset x s).trans sub)
    rw [← card_erase_add_one hx,← sum_erase_add _ _ hx]
    push_cast
    linarith only [h,t]

theorem sum_bound (S : Finset (Cube n)) (hs : S ⊆ nextSet O v) :
    let d := ((S).card:ℝ)
    4*d + 5/6*d*(d-1) ≤ ∑ u ∈ S, pay O v u := by
  have p (u : Cube n) : 4 + ((outIdx O u).card:ℝ) + 2/3 * (singletons O v u).card ≤ pay O v u :=
    earned O v u _ _ le_rfl le_rfl
  have h := sum_le_sum (s := S) (fun u _ => p u)
  rw [sum_add_distrib,sum_add_distrib,sum_const,nsmul_eq_mul,← mul_sum] at h
  let T := (outIdx O v).filter fun i => flipAt v i ∈ S
  have eq : T.image (flipAt v) = S := by
    ext w
    constructor
    · intro h
      obtain ⟨i,hi,rfl⟩ := mem_image.mp h
      exact (mem_filter.mp hi).2
    · intro h
      obtain ⟨i,hi,rfl⟩ := mem_image.mp (hs h)
      exact mem_image.mpr ⟨i,mem_filter.mpr ⟨hi,h⟩,rfl⟩
  have sz : T.card = S.card := by
    rw [← eq,card_image_of_injective _ (fun _ _ he => flipAt_inj _ he)]
  have t := degrees O v T (filter_subset _ _)
  rw [eq,sz] at t
  dsimp only
  linarith only [h,t,half O v _ hs]

end
end Subsets29
#print axioms Subsets29.sum_bound
```

### Sequence29.lean

```lean
import Subsets29

/- A product comparison from lower bounds on all subset sums. -/
namespace Sequence29
open Finset Real Bio.RandomEdgeAUSO MetricWalk ReverseOrder Nested159 SuffixAUSO
open Charge29 Gap29 Shared29 SiblingWalk Layers29 Ratio29 Bonus29 Subsets29
noncomputable section
variable {n : ℕ} (O : AUSO n) (v : Cube n)

def ref (j : ℕ) : ℝ := if j ≤ 1 then 5 else if j = 2 then 7 else 4+5/3*j

theorem posRef (j : ℕ) : 0 < ref j := by unfold ref; split_ifs <;> positivity

theorem sumRef (m : ℕ) (hm : 3 ≤ m) :
    ∑ j ∈ range m, ref j = 4*(m:ℝ)+5/6*m*(m-1:ℝ) := by
  induction m,hm using Nat.le_induction with
  | base => norm_num [sum_range_succ,ref]
  | succ m h ih =>
    rw [sum_range_succ,ih,ref,if_neg (by omega),if_neg (by omega)]
    push_cast
    ring

theorem compare (S : Finset (Cube n)) (hs : S ⊆ nextSet O v) :
    ∑ i ∈ range S.card, ref i ≤ ∑ u ∈ S, pay O v u := by
  by_cases hp : 3 ≤ S.card
  · rw [sumRef _ hp]
    exact sum_bound O v S hs
  have a := sum_le_sum (s := S) (fun u _ => five O v u)
  rw [sum_const,nsmul_eq_mul] at a
  apply le_trans _ a
  have small : S.card ≤ 2 := by omega
  generalize S.card = m at small ⊢
  interval_cases m <;> norm_num [sum_range_succ,ref]

theorem tangent (a p : ℝ) (ha : 0 < a) (hp : 0 < p) :
    (p-a)/p ≤ log p - log a := by
  have h := log_le_sub_one_of_pos (div_pos ha hp)
  rw [log_div ha.ne' hp.ne'] at h
  rw [sub_div,div_self hp.ne']
  linarith only [h]

/-- Remove a maximum value. Use that value as the common denominator
in the induction hypothesis and the supporting line for the last term. -/
theorem compareLogs (S : Finset (Cube n)) (hs : S ⊆ nextSet O v)
    (X : ℝ) (hp : 0 < X) (upper : ∀ u ∈ S, pay O v u ≤ X) :
    ((∑ u ∈ S, pay O v u) - (∑ i ∈ range S.card, ref i))/X ≤
      (∑ u ∈ S, log (pay O v u)) - ∑ i ∈ range S.card, log (ref i) := by
  induction S using Finset.strongInductionOn generalizing X with
  | _ S ih =>
    rcases S.eq_empty_or_nonempty with e|ne
    · simp [e]
    obtain ⟨x,hx,big⟩ := exists_max_image S (pay O v) ne
    have sub := (erase_subset x S).trans hs
    have p := paypos O v x
    have prev := ih (S.erase x) (erase_ssubset hx) sub (pay O v x) p
      (fun u hu => big u (mem_of_mem_erase hu))
    have t := tangent _ _ (posRef (S.erase x).card) p
    refine (div_le_div_of_nonneg_left (sub_nonneg.mpr (compare O v S hs)) p (upper x hx)).trans ?_
    rw [← card_erase_add_one hx,sum_range_succ,sum_range_succ,
      ← sum_erase_add _ _ hx,← sum_erase_add _ (fun u => log (pay O v u)) hx]
    rw [show ∀ a b c d : ℝ, (a+b)-(c+d) = (a-c)+(b-d) by intros; ring,add_div]
    linarith only [prev,t]

theorem productBound :
    (∏ i ∈ range (outIdx O v).card, ref i) ≤ ∏ u ∈ nextSet O v, pay O v u := by
  let S := nextSet O v
  rw [← count_next]
  rcases S.eq_empty_or_nonempty with e|ne
  · change (∏ i ∈ range S.card, ref i) ≤ ∏ u ∈ S, pay O v u
    simp [e]
  obtain ⟨x,hx,big⟩ := exists_max_image S (pay O v) ne
  have t := compareLogs O v S Subset.rfl _ (paypos O v x) big
  rw [← log_le_log_iff (prod_pos fun i _ => posRef i) (prod_pos fun u _ => paypos O v u),
      log_prod (fun i _ => (posRef i).ne'),log_prod (fun u _ => (paypos O v u).ne')]
  exact sub_nonneg.mp (le_trans
    (div_nonneg (sub_nonneg.mpr (compare O v S Subset.rfl)) (paypos O v x).le) t)

theorem bound (A : Finset (Cube n)) (v : Cube n) (c : Closed O A) (r : Ready O A v)
    (hw : 100 ≤ total O A) (size : 3 ≤ (outIdx O v).card) :
    let d := (outIdx O v).card
    (d * rate O A v)^d * (∏ i ∈ range d, ref i) ≤ (802/100:ℝ)^d := by
  have hd : (outIdx O v).card ≠ 0 := by omega
  let d := (outIdx O v).card
  let W := total O A
  let t := (d:ℝ) / W
  have wp : 0 < W := by unfold W; linarith
  have dp : (0:ℝ) < d := by exact_mod_cast Nat.pos_of_ne_zero hd
  have tp : 0 < t := div_pos dp wp
  let f := fun u => pay O v u * mass O u
  have posf (u : Cube n) : 0 < f u := mul_pos (paypos O v u) (pos O u)
  have B : ∑ u ∈ nextSet O v, f u ≤ (nextSet O v).card * ((401/100)*W/d) := by
    rw [count_next]
    change _ ≤ (d:ℝ) * ((401/100)*W/d)
    rw [mul_div_cancel₀ _ dp.ne']
    apply (Sharper29.weighted O v A c r).trans
    unfold W
    linarith only [hw]
  have u := amgm (nextSet O v) f (fun i _ => posf i) _ (by positivity) B
  unfold f at u
  rw [prod_mul_distrib,product O v hd,count_next] at u
  have p := productBound O v
  have m := mul_le_mul_of_nonneg_right (le_trans
    (mul_le_mul_of_nonneg_right p (pow_pos (div_pos (pos O v) (by norm_num : (0:ℝ) < 2)) d).le) u)
    (pow_pos (mul_pos (by norm_num : (0:ℝ) < 2) tp) d).le
  rw [mul_assoc,← mul_pow,← mul_pow] at m
  have left : mass O v/2 * (2*t) = d*rate O A v := by
    change mass O v/2 * (2*((d:ℝ)/W)) = d*(mass O v/W)
    ring
  have right : (401/100)*W/d * (2*t) = 802/100 := by
    unfold t
    field_simp
    ring
  rw [left,right,mul_comm] at m
  exact m

def cap : ℕ → ℝ
  | 4 => 319/1000
  | 5 => 230/1000
  | 6 => 174/1000
  | 7 => 137/1000
  | 8 => 111/1000
  | 9 => 92/1000
  | 10 => 78/1000
  | 11 => 66/1000
  | _ => 2

set_option maxHeartbeats 2400000 in
theorem tests (d : ℕ) (lo : 4 ≤ d) (hi : d ≤ 11) :
    (802/100:ℝ)^d < (d * cap d)^d * (∏ i ∈ range d, ref i) := by
  interval_cases d <;> norm_num [cap,ref,prod_range_succ]

theorem checked (A : Finset (Cube n)) (v : Cube n) (c : Closed O A) (r : Ready O A v)
    (hw : 100 ≤ total O A) (lo : 4 ≤ (outIdx O v).card) (hi : (outIdx O v).card ≤ 11) :
    rate O A v < cap (outIdx O v).card := by
  let d := (outIdx O v).card
  have t := bound O A v c r hw (by omega)
  have p : 0 ≤ cap d := by
    have l : 4 ≤ d := lo
    have u : d ≤ 11 := hi
    interval_cases d <;> norm_num [cap]
  by_contra! he
  apply (not_le.mpr (tests d lo hi))
  exact le_trans (mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (by positivity)
    (mul_le_mul_of_nonneg_left he (Nat.cast_nonneg d)) d) (prod_nonneg fun _ _ => (posRef _).le)) t

end
end Sequence29
#print axioms Sequence29.productBound
#print axioms Sequence29.bound
#print axioms Sequence29.checked
```

### Spectrum30.lean

```lean
import PrefixBase30

/-! Forced initial steps for Random-Edge. The attainable expectations after k forced moves are exactly the values in the lower dimension plus k. -/

namespace FacetWalk
open Finset Bio.RandomEdgeAUSO SuffixAUSO OrderFilter
noncomputable section

/-- The next k moves each have exactly one outgoing edge. -/
def Forced {n : ℕ} (O : AUSO n) : ℕ → Cube n → Prop
  | 0, _ => True
  | k+1, v => (outIdx O v).card = 1 ∧ ∀ j ∈ outIdx O v, Forced O k (flipAt v j)

/-- A suffix contained in a facet preserves all forced moves. -/
theorem project {n : ℕ} (O : AUSO (n+1)) (i : Fin (n+1)) (b : Bool)
    (r : ℕ) (hr : ∀ y, r ≤ idx O y → y i = b) (k : ℕ) (x : Cube n)
    (h : r ≤ idx O (ins i b x)) (run : Forced O k (ins i b x)) :
    Forced (facet O i b) k x := by
  induction k generalizing x with
  | zero => trivial
  | succ k ih =>
    rw [Forced] at run ⊢
    have inside : i ∉ outIdx O (ins i b x) := by
      intro e
      have step := Nat.succ_lt_succ (topoRank_lt_of_orient O ((mem_outIdx_iff _ _ _).mp e))
      have bad := hr _ (le_trans h step.le)
      rw [cross,same] at bad
      cases b <;> contradiction
    have ho := mask O i b x inside
    have hc := congrArg Finset.card ho
    rw [Finset.card_image_of_injective _ (show Function.Injective i.succAbove from Fin.succAbove_right_injective)] at hc
    refine ⟨hc.symm.trans run.1,?_⟩
    intro j hj
    have e : i.succAbove j ∈ outIdx O (ins i b x) := by
      rw [ho]
      exact mem_image_of_mem _ hj
    apply ih
    · rw [move]
      exact h.trans (Nat.succ_lt_succ (topoRank_lt_of_orient O ((mem_outIdx_iff _ _ _).mp e))).le
    rw [move]
    exact run.2 _ e

theorem dropOne {n k : ℕ} (O : AUSO (n+1)) (v : Cube (n+1)) (run : Forced O (k+1) v) :
    ∃ (P : AUSO n) (x : Cube n), expSteps O v = 1 + expSteps P x ∧ Forced P k x := by
  rw [Forced] at run
  have hv := run.1
  obtain ⟨j,hj⟩ := Finset.card_eq_one.mp hv
  have step := Nat.succ_lt_succ (topoRank_lt_of_orient O
    ((mem_outIdx_iff O v j).mp (by simp [hj])))
  have cut (y : Cube (n+1)) (hy : idx O (flipAt v j) ≤ idx O y) : y j = !(v j) := by
    by_contra hn
    have he : y j = v j := by
      cases h : y j <;> cases g : v j <;> simp [h,g] at hn ⊢
    have e : idx O y ≤ idx O v := by
      refine extreme O v y (univ.erase j) ?_ false ?_
      · intro a ha
        have : a = j := by simpa using ha
        rwa [this]
      intro a ha
      apply Bool.eq_false_iff.mpr
      intro ht
      have e := (mem_outIdx_iff O v a).mpr ht
      rw [hj,Finset.mem_singleton] at e
      exact (Finset.mem_erase.mp ha).1 e
    exact (not_lt_of_ge (hy.trans e)) step
  let x := v ∘ j.succAbove
  have hflip : ins j (!(v j)) x = flipAt v j := by
    rw [← cross]
    unfold x
    rw [write]
  refine ⟨facet O j (!(v j)), x, ?_, project O j (!(v j)) _ cut k x (by rw [hflip]) ?_⟩
  · rw [expSteps_bellman _ (by omega : (outIdx O v).card ≠ 0), hj,
      Finset.sum_singleton, Finset.card_singleton, Nat.cast_one, div_one]
    rw [← tail O j (!(v j)) _ cut x (by rw [hflip]),hflip]
  rw [hflip]
  exact run.2 _ (by simp [hj])

theorem shorten {n k : ℕ} (O : AUSO n) (v : Cube n) (run : Forced O k v) :
    k ≤ n ∧ ∃ (P : AUSO (n-k)) (x : Cube (n-k)), expSteps O v = (k:ℝ) + expSteps P x := by
  induction k generalizing n with
  | zero => exact ⟨Nat.zero_le _, O, v, by simp⟩
  | succ k ih =>
    cases n with
    | zero =>
      rw [Forced] at run
      have h := (Finset.card_le_univ (outIdx O v)).trans_eq (Fintype.card_fin 0)
      omega
    | succ n =>
      obtain ⟨P,x,e,more⟩ := dropOne O v run
      obtain ⟨le,Q,y,m⟩ := ih P x more
      rw [Nat.succ_sub_succ_eq_sub]
      refine ⟨by omega,Q,y,?_⟩
      rw [e,m,Nat.cast_succ]
      ring

end
end FacetWalk

namespace FacetWalk
open Finset Bio.RandomEdgeAUSO SuffixAUSO OrderFilter
noncomputable section

/-- The lower facet points towards a prescribed vertex. -/
def toward {n : ℕ} (x : Cube n) : AUSO n where
  orient v j := decide (v j ≠ x j)
  consistent v j := by simp [flipAt]
  rank v := (univ.filter fun j => v j = x j).card
  rank_lt v := by
    have h := (card_le_univ (univ.filter fun j => v j = x j)).trans_eq (Fintype.card_fin n)
    exact h.trans_lt (Nat.lt_two_pow_self)
  rank_mono v j hj := by
    have ne := of_decide_eq_true hj
    apply card_lt_card
    constructor
    · intro k hk
      have eq := (mem_filter.mp hk).2
      have kj : k ≠ j := by rintro rfl; exact ne eq
      exact mem_filter.mpr ⟨mem_univ _,by rw [flipAt_ne_coord _ kj,eq]⟩
    intro sub
    apply ne
    apply (mem_filter.mp (sub (show j ∈ univ.filter (fun k => flipAt v j k = x k) from ?_))).2
    rw [mem_filter,flipAt_self]
    exact ⟨mem_univ _,by cases a : v j <;> cases b : x j <;> simp_all⟩
  face_unique_sink p := by
    refine ⟨fun j => (p j).getD (x j),⟨?_,?_⟩,?_⟩
    · intro j b hb
      simp [hb]
    · intro j hj
      simp [hj]
    intro v hv
    funext j
    cases e : p j with
    | some b => exact hv.1 j b e
    | none =>
      have h := hv.2 j e
      simpa using h

def lower {n : ℕ} (i : Fin (n+1)) (v : Cube (n+1)) : Cube n := v ∘ i.succAbove

@[simp] theorem lower_ins {n : ℕ} (i : Fin (n+1)) (b : Bool) (v : Cube n) :
    lower i (ins i b v) = v := by funext j; exact other i b v j

theorem lower_move {n : ℕ} (i : Fin (n+1)) (v : Cube (n+1)) (j : Fin n) :
    lower i (flipAt v (i.succAbove j)) = flipAt (lower i v) j := by
  exact by
    have h : ins i (v i) (lower i v) = v := write i v
    have h' := move i (v i) (lower i v) j
    rw [h] at h'
    rw [← h',lower_ins]

def glueDir {n : ℕ} (A : Bool → AUSO n) (i : Fin (n+1)) (v : Cube (n+1)) :=
  ins i (!(v i)) ((A (v i)).orient (lower i v))

@[simp] theorem glue_same {n : ℕ} (A : Bool → AUSO n) (i : Fin (n+1)) (v : Cube (n+1)) :
    glueDir A i v i = !(v i) := same _ _ _

@[simp] theorem glue_other {n : ℕ} (A : Bool → AUSO n) (i : Fin (n+1)) (v : Cube (n+1))
    (j : Fin n) : glueDir A i v (i.succAbove j) = (A (v i)).orient (lower i v) j := by
  simp [glueDir]

/-- Join two arbitrary orientations, directing every cross-edge upward. -/
def glue {n : ℕ} (A : Bool → AUSO n) (i : Fin (n+1)) : AUSO (n+1) where
  orient := glueDir A i
  consistent v j := by
    rcases i.eq_self_or_eq_succAbove j with rfl|⟨k,rfl⟩
    · rw [glue_same,glue_same,flipAt_self]
    rw [glue_other,glue_other,lower_move,flipAt_ne_coord _ (Fin.succAbove_ne _ _).symm,
      AUSO.consistent]
  rank v := (if v i then 2^n else 0) + (A (v i)).rank (lower i v)
  rank_lt v := by
    have m := (A (v i)).rank_lt (lower i v)
    rw [pow_succ]
    split <;> omega
  rank_mono v j hj := by
    rcases i.eq_self_or_eq_succAbove j with rfl|⟨k,rfl⟩
    · rw [glue_same] at hj
      have m := (A (v j)).rank_lt (lower j v)
      rw [flipAt_self]
      cases e : v j <;> simp [e] at hj m ⊢; omega
    rw [glue_other] at hj
    rw [lower_move,flipAt_ne_coord _ (Fin.succAbove_ne _ _).symm]
    exact Nat.add_lt_add_left ((A (v i)).rank_mono _ k hj) _
  face_unique_sink p := by
    let b := (p i).getD true
    obtain ⟨x,hx,unique⟩ := (A b).face_unique_sink (p ∘ i.succAbove)
    refine ⟨ins i b x,⟨?_,?_⟩,?_⟩
    · intro j a he
      rcases i.eq_self_or_eq_succAbove j with rfl|⟨k,rfl⟩
      · simp [b,he]
      rw [other]
      exact hx.1 k a he
    · intro j he
      rcases i.eq_self_or_eq_succAbove j with rfl|⟨k,rfl⟩
      · simp [b,he]
      rw [glue_other,same,lower_ins]
      exact hx.2 k he
    intro w hw
    have side : w i = b := by
      unfold b
      cases e : p i with
      | some a => exact hw.1 i a e
      | none =>
        have h := hw.2 i e
        rw [glue_same] at h
        simpa using h
    have back : lower i w = x := by
      apply unique
      constructor
      · exact fun j a he => hw.1 _ a he
      intro j he
      have h := hw.2 _ he
      rw [glue_other,side] at h
      exact h
    rw [← back,← side]
    exact (write i w).symm


theorem topEdges {n : ℕ} (A : Bool → AUSO n) (i : Fin (n+1)) (x : Cube n) :
    outIdx (glue A i) (ins i true x) = (outIdx (A true) x).image i.succAbove := by
  have no : i ∉ outIdx (glue A i) (ins i true x) := by
    rw [mem_outIdx_iff]
    change glueDir A i _ i ≠ true
    simp
  rw [mask _ _ _ _ no]
  congr 1
  ext j
  rw [mem_outIdx_iff,mem_outIdx_iff]
  change glueDir A i (ins i true x) (i.succAbove j) = true ↔ _
  simp

theorem topForced {n k : ℕ} (A : Bool → AUSO n) (i : Fin (n+1)) (x : Cube n)
    (h : Forced (A true) k x) : Forced (glue A i) k (ins i true x) := by
  induction k generalizing x with
  | zero => trivial
  | succ k ih =>
    rw [Forced] at h ⊢
    rw [topEdges, card_image_of_injective _ (show Function.Injective i.succAbove from Fin.succAbove_right_injective)]
    refine ⟨h.1,?_⟩
    intro j hj
    obtain ⟨l,hl,rfl⟩ := mem_image.mp hj
    rw [← move]
    exact ih _ (h.2 l hl)

theorem topSteps {n : ℕ} (A : Bool → AUSO n) (i : Fin (n+1)) (x : Cube n) :
    expSteps (glue A i) (ins i true x) = expSteps (A true) x := by
  suffices ∀ k : ℕ, ∀ z : Cube n, 2^n ≤ (A true).rank z + k →
      expSteps (glue A i) (ins i true z) = expSteps (A true) z from
    this (2^n) x (by omega)
  intro k
  induction k with
  | zero =>
    intro z e
    have := (A true).rank_lt z
    omega
  | succ k ih =>
    intro z e
    have ho := topEdges A i z
    have hc := congrArg Finset.card ho
    rw [card_image_of_injective _ (show Function.Injective i.succAbove from Fin.succAbove_right_injective)] at hc
    by_cases empty : (outIdx (A true) z).card = 0
    · rw [expSteps_eq_zero_of_card_zero _ (hc.trans empty), expSteps_eq_zero_of_card_zero _ empty]
    rw [expSteps_bellman _ (hc.trans_ne empty), expSteps_bellman _ empty, hc, ho,
      Finset.sum_image (show Function.Injective i.succAbove from Fin.succAbove_right_injective).injOn]
    congr 2
    apply Finset.sum_congr rfl
    intro j hj
    have a := (A true).rank_mono _ j ((mem_outIdx_iff _ _ _).mp hj)
    rw [← move]
    exact ih _ (by omega)

theorem prepend {n k : ℕ} (P : AUSO n) (x : Cube n) (h : Forced P k x) :
    ∃ (O : AUSO (n+1)) (v : Cube (n+1)), Forced O (k+1) v ∧ expSteps O v = 1 + expSteps P x := by
  let A : Bool → AUSO n := fun b => if b then P else toward x
  let i : Fin (n+1) := 0
  have only : outIdx (glue A i) (ins i false x) = {i} := by
    ext j
    rw [mem_outIdx_iff,mem_singleton]
    change glueDir A i (ins i false x) j = true ↔ _
    rcases i.eq_self_or_eq_succAbove j with rfl|⟨l,rfl⟩
    · simp
    rw [glue_other,same,lower_ins]
    simp [A,toward,Fin.succAbove_ne]
  refine ⟨glue A i,ins i false x,?_,?_⟩
  · rw [Forced,only,card_singleton]
    refine ⟨rfl,?_⟩
    intro j hj
    rw [mem_singleton] at hj
    rw [hj,cross]
    exact topForced A i x h
  rw [expSteps_bellman _ (by rw [only,card_singleton]; decide),only,sum_singleton,
    card_singleton,Nat.cast_one,div_one,cross,show (!false) = true from rfl,topSteps]
  rfl

/-- Exactly the attainable expectations in dimension n, translated by k. -/
theorem attainable (n k : ℕ) (t : ℝ) :
    (∃ (O : AUSO (n+k)) (v : Cube (n+k)), Forced O k v ∧ expSteps O v = t) ↔
    ∃ (P : AUSO n) (x : Cube n), (k:ℝ) + expSteps P x = t := by
  constructor
  · rintro ⟨O,v,h,rfl⟩
    have a := (shorten O v h).2
    rw [Nat.add_sub_cancel] at a
    obtain ⟨P,x,e⟩ := a
    exact ⟨P,x,e.symm⟩
  rintro ⟨P,x,rfl⟩
  induction k with
  | zero => exact ⟨P,x,by trivial,by simp⟩
  | succ k ih =>
    obtain ⟨O,v,h,e⟩ := ih
    obtain ⟨Q,y,q,m⟩ := prepend O v h
    refine ⟨Q,y,q,?_⟩
    rw [m,e,Nat.cast_succ]
    ring

end
end FacetWalk

namespace FacetWalk
open Real Finset Bio.RandomEdgeAUSO SuffixAUSO
noncomputable section

def capTail (m : ℕ) : ℝ := log 2 * exp 2 / 5 * ((m:ℝ)+199/200) * (5/4:ℝ)^m

theorem scaled {n k : ℕ} (O : AUSO n) (v : Cube n) (h : Forced O k v) :
    expSteps O v ≤ (k:ℝ) + min ((162677/100000:ℝ)^(n-k)) (capTail (n-k)) := by
  obtain ⟨_,P,x,e⟩ := shorten O v h
  rw [e]
  exact add_le_add le_rfl (le_min (EarlyFlow.uniform _ _) (TiltNumbers.all_dimensions _ _))

/-- A rational majorant, with the large dimensions handled by the entropy estimate. -/
def major (m : ℕ) : ℝ :=
  if m ≤ 1 then ((2 ^ m - 1 : ℕ) : ℝ) else
  if m ≤ 7 then (162677/100000)^m else
  if m = 8 then (162455/100000)^8 else
  if m = 9 then 7281/100 else 10244/10000 * ((m:ℝ)+199/200) * (5/4)^m

theorem major_le {m : ℕ} (O : AUSO m) (x : Cube m) : expSteps O x ≤ major m := by
  unfold major
  split
  · exact expSteps_le_pow_sub_one O x
  split
  · exact EarlyFlow.uniform O x
  split
  next e => subst m; exact FacetEight.dimension_eight O x
  split
  next e => subst m; exact NinthFacet.dimension_nine O x
  have h2 : log 2 ≤ 0.693147181 := by linarith only [log_two_lt_d9]
  have he : exp 2 ≤ 7.3890562 := by
    rw [show (2:ℝ)=1+1 by norm_num,exp_add]
    linarith only [pow_le_pow_left₀ (exp_pos _).le exp_one_lt_d9.le 2,
      show exp 1 * exp 1 = exp 1 ^ 2 from (sq _).symm]
  refine (TiltNumbers.all_dimensions O x).trans ?_
  refine mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right ?_ (by positivity)) (by positivity)
  exact (div_le_div_of_nonneg_right (mul_le_mul h2 he (exp_pos _).le (by norm_num))
    (by norm_num : (0:ℝ) ≤ 5)).trans (by norm_num)

theorem major_pos (m : ℕ) : 0 ≤ major m := by
  unfold major
  split_ifs <;> positivity

theorem major_growth (m : ℕ) (hm : 14 ≤ m) : major (m+1) ≤ major m * (67/50) := by
  have h : (14:ℝ) ≤ m := by exact_mod_cast hm
  have a : ((m:ℝ)+1+199/200)*(5/4) ≤ ((m:ℝ)+199/200)*(67/50) := by linarith only [h]
  unfold major
  split_ifs <;> try omega
  rw [pow_succ]
  push_cast
  linarith only [mul_le_mul_of_nonneg_left a (show (0:ℝ) ≤ 10244/10000 * (5/4:ℝ)^m by positivity)]

theorem two_numbers (m : ℕ) : 2 + major m ≤ (148034/100000:ℝ)^(m+2) := by
  by_cases small : m ≤ 14
  · interval_cases m <;> norm_num [major]
  have h : 14 ≤ m := by omega
  clear small
  induction m,h using Nat.le_induction with
  | base => norm_num [major]
  | succ m hm ih =>
    rw [show m+1+2=m+2+1 by omega,pow_succ]
    refine le_trans ?_ (mul_le_mul_of_nonneg_right ih (by norm_num))
    linarith only [major_growth m hm,major_pos m]

theorem two {n : ℕ} (O : AUSO n) (v : Cube n) (h : Forced O 2 v) :
    expSteps O v ≤ (148034/100000:ℝ)^n := by
  obtain ⟨le,P,x,e⟩ := shorten O v h
  have a := (add_le_add (le_refl (2:ℝ)) (major_le P x)).trans (two_numbers _)
  rw [Nat.sub_add_cancel le] at a
  rw [e]
  simpa using a

set_option maxHeartbeats 15000000 in
theorem sharp_numbers (k m : ℕ) (lo : 3 ≤ k) (hi : k ≤ 6) :
    ((k:ℝ) + major m)^k ≤ (k:ℝ)^(m+k) := by
  by_cases small : m ≤ 14
  · interval_cases k <;> interval_cases m <;> norm_num [major]
  have h : 14 ≤ m := by omega
  clear small
  induction m,h using Nat.le_induction with
  | base => interval_cases k <;> norm_num [major]
  | succ m hm ih =>
    have power : (67/50:ℝ)^k ≤ (k:ℝ) := by interval_cases k <;> norm_num
    have step : (k:ℝ) + major (m+1) ≤ ((k:ℝ) + major m)*(67/50) := by
      linarith only [major_growth m hm,Nat.cast_nonneg (α := ℝ) k]
    have pos := major_pos (m+1)
    refine (pow_le_pow_left₀ (by positivity) step k).trans ?_
    rw [mul_pow,show m+1+k=m+k+1 by omega,pow_succ]
    exact mul_le_mul ih power (by positivity) (by positivity)

/-- No leading constant is needed. The base k^(1/k) is attained at n=k. -/
theorem sharp {n k : ℕ} (O : AUSO n) (v : Cube n) (h : Forced O k v)
    (lo : 3 ≤ k) (hi : k ≤ 6) : (expSteps O v)^k ≤ (k:ℝ)^n := by
  obtain ⟨le,P,x,e⟩ := shorten O v h
  have a := sharp_numbers k (n-k) lo hi
  rw [Nat.sub_add_cancel le] at a
  rw [e]
  exact (pow_le_pow_left₀ (add_nonneg (Nat.cast_nonneg _) (expSteps_nonneg _ _))
    (add_le_add le_rfl (major_le P x)) k).trans a

theorem equality (k : ℕ) : ∃ (O : AUSO k) (v : Cube k), Forced O k v ∧ expSteps O v = (k:ℝ) := by
  let x : Cube 0 := fun _ => false
  have h : (outIdx (toward x) x).card = 0 := by
    have near := (card_le_univ (outIdx (toward x) x)).trans_eq (Fintype.card_fin 0)
    omega
  have a := (attainable 0 k (k:ℝ)).2 ⟨toward x,x,by rw [expSteps_eq_zero_of_card_zero _ h,add_zero]⟩
  rw [Nat.zero_add k] at a
  exact a

end
end FacetWalk

#print axioms FacetWalk.attainable
#print axioms FacetWalk.scaled
#print axioms FacetWalk.two
#print axioms FacetWalk.sharp
#print axioms FacetWalk.equality
```

### PrefixAudit30.py

```python
"""Exact cross-check of the forced-start claims. No third-party packages."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product

def enumerate_cube(n):
    vertices = range(1 << n)
    # Each bit selects one of two possible orientations of a single edge.
    edges = [(v, v ^ (1 << i)) for v in vertices for i in range(n) if not v & (1 << i)]
    faces = [[(v, [v ^ (1 << i) for i in range(n) if pattern[i] == 2])
              for v in vertices if all(b == 2 or (v >> i) & 1 == b for i,b in enumerate(pattern))]
             for pattern in product(range(3), repeat=n) if pattern.count(2) >= 2]
    runs = [Counter() for _ in range(n+1)]
    count = 0
    for code in range(1 << len(edges)):
        succ = [set() for v in vertices]
        for j,(u,v) in enumerate(edges):
            if (code >> j) & 1:
                u,v = v,u
            succ[u].add(v)
        if any(sum(succ[v].isdisjoint(nbrs) for v,nbrs in face) != 1 for face in faces):
            continue
        steps,forced = {},{}
        while True:
            live = [v for v in vertices if v not in steps and succ[v].issubset(steps)]
            if not live: break
            for v in live:
                d = len(succ[v])
                steps[v] = 1 + sum(steps[w] for w in succ[v])/d if d else Q(0)
                forced[v] = 1 + forced[next(iter(succ[v]))] if d==1 else 0
        if len(steps) != len(vertices): continue
        count += 1
        for v in vertices:
            assert forced[v] <= n
            for k in range(forced[v]+1):
                runs[k][steps[v]] += 1
    return count,runs

def price(m):
    if m < 2: return Q((1 << m) - 1)
    if m <= 7: return Q(162677,100000)**m
    if m == 8: return Q(162455,100000)**m
    if m == 9: return Q(7281,100)
    return Q(10244,10000)*(m+Q(199,200))*Q(5,4)**m

def main():
    cubes = [enumerate_cube(n) for n in range(4)]
    assert [c[0] for c in cubes] == [1,2,12,728]
    for n,(cnt,rows) in enumerate(cubes):
        print(f'n={n}, {cnt} AUSOs, {cnt*2**n} starts')
        for k,attain in enumerate(rows):
            assert set(attain) == {v+k for v in cubes[n-k][1][0]}
            print(f'  k={k}: {sum(attain.values())} starts, {len(attain)} values, maximum {max(attain)}')
    # The ratio for successive tail prices decreases with m, starting from m=14.
    ratio=Q(67,50)
    assert price(15) <= ratio*price(14)
    assert Q(693147181,10**9)*Q(73890562,10**7)/5 <= Q(10244,10000)
    for k in range(2,7):
        base_power=Q(148034,100000)**k if k==2 else Q(k)
        assert ratio**k <= base_power
        equal=[]
        for m in range(15):
            a=(k+price(m))**k
            b=base_power**(m+k)
            assert a <= b
            if a==b: equal.append(m)
        print(f'k={k}: all 15 rational comparisons passed, equality at residual dimensions {equal}')
        assert equal == ([] if k==2 else [0])
if __name__=='__main__': main()
```
