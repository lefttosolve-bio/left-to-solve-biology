# Random-Edge on acyclic unique-sink orientations

For any acyclic unique-sink orientation of the n-cube, start at a vertex v and choose uniformly among outgoing edges until the unique sink is reached. Write E for the expected number of moves, and d for the outdegree of v. Using the definitions in the [proposed statement #12](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/12), I obtain the following **computer-assisted estimates in all dimensions**.

    E ≤ 1.58584^n
    E ≤ 1.5127^n when d = 1

The unrestricted estimate improves the previous 1.588^n result. The subexponential question remains open. This is an abstract mathematical model. It supplies no prediction for a particular infection or treatment.

**Exact results in Lean.** The four-dimensional maximum is 1207/216, matching the earlier computation in [@joshbuva’s #1067](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1067). At outdegrees 1, 2, 3 and 4 the sharp values are 19/4, 535/96, 1207/216 and 1183/216 respectively. The upper bounds and matching examples were kernel-checked in separate builds using identical definitions. In particular, allowing three choices at the start can produce a longer mean than allowing all four. [The forced opening result](#any-number-of-forced-opening-moves) extends the small cases to infinite families. With k forced opening moves in dimension 3+k, the exact maximum is k+15/4.

## Verification map

* [The standalone proof in #696](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/696/commits/0bea184c301f543d5ec15a7c6c08b8bc65a47730) gives 1.6449^n for every start, with improvements to 1.5516^n, 1.6305^n, 1.6423^n and 1.6445^n at d=1 through 4. That proof is entirely in Lean. It does not depend on this note.
* In the stronger result here, `Range23.outside` handles n≤4 and n≥11 in Lean. The integrated argument uses the simpler bound 6029/1000 from `Four23.four` in dimension four. The separate sharp calculation is described below. At n=5 the existing `Five22.sound` certificate theorem applies. The Lean evaluator gave `(67715, true)` and the external check agreed on 9.994. The table evaluation remains outside the kernel proof.
* For n=6 through 8, the improvement uses the exact information in the nested cuts and a separate estimate for a three-dimensional face. The argument below supplements the [previous reverse entropy calculation](#a-uniform-bound-of-1588-and-a-degree-one-bound-of-1514). Two independent traversals agree on 6,626,327,238 visits across 78 depth counts. Use the first three rows in the new budget table. They are applied in order of increasing dimension. For n=9 and n=10 the earlier six graph types and scalar tests give 1.581^9 and 1.566^10.
* `Stages23.bill` checks all 40 opening comparisons in Lean. `Stages23.combine` and `Stages23.one` give the two all-dimension implications. Their remaining inputs are the Boolean five-dimensional check and the existence of `Stages23.Data` in dimensions six through ten. The latter requires the mathematical arguments, integer interval checks and terminal coverage described here. For the stronger bound at d=1, reduce to the opposite facet using `FacetWalk.reduce`. At n=11 on that facet use `Stages23.eleven` with tilt log(7/5) and t=2/5 to bound E by 141. From n=12 on the existing asymptotic bound suffices.
* A finite closed set in `Data` means a vertex set containing all successors of every member. It can occur as the final segment of a topological order. If x is outside and ready, all successors of x lie inside that set, so put x immediately before it. This is why the estimates apply to arbitrary closed supersets encountered by `Stages23.reach`. The smaller dimension used for a degree-one step in the three-face estimate is supplied by the preceding case.

### The four-dimensional upper bound of 6029/1000

This improves the earlier 6351/1000 estimate. The result `Four23.four` in `Four23A.lean` is unconditional. Its Boolean check is proved by `decide +kernel`. The file builds immediately after `Finish22.lean` and uses the same dimensions, orientations and expectations as #12. Compile with `lean -j1 -DautoImplicit=false -o Four23A.olean Four23A.lean`.

The proof refines the even-vertex argument from Facet21. Begin with the sink at zero, and read the other seven even vertices in decreasing topological rank. For an odd vertex, its successors are a prefix of its neighbors in this order. When an even vertex v is processed, the possible outgoing sets g satisfy `Facet21.split_sum`. Each w in g has all its successors processed, while each adjacent odd vertex outside g has one more successor v.

The first even vertex after zero is treated by separate cases for its actual outgoing set. If w is in that set, all later adjacent even vertices must point to w. We keep these forced directions in a list. Later steps merge all choices of g obeying the count identity and these directions. The upper estimate for an odd neighbor w keeps the old mean only if some choice includes w. When some choice excludes w, we also take the updated mean after including the cost through v. The latter bound uses only choices excluding w, since the edge cannot be traversed in both directions. Every mean rounds upward to thousandths.

An odd row can have a large partial mean before all its successors are known. It suffices to check odd means at the end of the order, when every row is complete. The invariant in `Four23.Ready` distinguishes completed means from partial ones. In particular, zero is a valid placeholder for the initially empty partial sum.

### What the small examples establish

The dimension-three maximum 15/4 and the maximum 19/4 for a forced start in dimension four are already proved in Sharp22. For four dimensions, [@joshbuva’s #1067](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1067) reported the maximum 1207/216. Two separate enumerations by splitting along one coordinate and by ordering vertices from the sink agree on all four degree rows with the sink fixed at zero. Both visit 299,511 admissible labelled orientations after removing cycles and duplicate orders. Counts below refer to orientation and starting vertex pairs attaining the indicated value.

| Outdegree | Largest observed expectation | Pairs |
|---:|---:|---:|
| 1 | 19/4 | 2,448 |
| 2 | 535/96 | 96 |
| 3 | 1207/216 | 48 |
| 4 | 1183/216 | 24 |

In Witness23, direct each edge toward the earlier endpoint in the order 0, 8, 12, 13, 9, 11, 15, 1, 3, 14, 10, 2, 6, 7, 4, 5. Each vertex number gives four binary coordinates. The start 7 has three outgoing edges to 6, 3 and 15. Their expected lengths are 361/72, 17/4 and 9/2. Adding one to their average gives 1207/216. Lean checks every step, including the face condition. Two different sinks in the same face would have to differ only on coordinates along which both have no outgoing edge. A finite pair test excludes this, while a maximum-rank vertex supplies existence. The general forced-step correspondence also gives a **realized** mean of 1423/216 in dimension five. MoreWitness23 proves that the other two entries 535/96 and 1183/216 are also attained by concrete four-dimensional examples.

The finite example checks are independent of the two uniform upper bounds.

### Verifying the four-dimensional degree bounds

The file `Four23Degree.lean` builds on the even-vertex argument from Facet21. The upper bounds in the table above are proved in the Lean kernel. The Boolean test is first evaluated for convenience, then proved by kernel reduction in Four23Kernel.lean. The scan splits after three further even vertices. For each consecutive slice the kernel checks all continuations, and a separate check establishes that nothing is left. The proof reassembles the three earlier levels and derives the whole certificate. The unconditional theorem `SharpFour23.four` gives the upper bound 1207/216, with four degree-specific versions. `SharpFour23.forced_five` proves the matching upper bound 1423/216 in dimension five with a forced first move. The two builds use the same definitions. The bounds hold for every four-dimensional acyclic unique-sink orientation under the definitions of #12.

Normalize the sink to zero and order the even vertices from the sink toward the source using the rank and symmetry lemmas in Facet21. For each odd vertex, its successors form a prefix of its neighbors in this order. Inserting a new even vertex v selects the set g of adjacent odd vertices to which v points. Every w in g has all its successors processed. Each neighbor outside g has v as one more successor. The necessary count identity in `Facet21.split_sum` prunes the choices for g.

Two estimates per odd vertex suffice. The first bounds its mean when all its successors have been processed. The second bounds the current partial mean, assuming every processed neighbor is a successor. Once v points to w for the first time, the number of processed neighbors of w is its exact outgoing degree. Test the partial bound against the target for that degree and carry the result unchanged through every later edge. Rows that remain open after processing all even vertices are tested at the end. For a partial mean extended by v, use the largest permitted bound for v among the choices with w outside g. All divisions round upward in units of 1/864.

The checker usually merges all allowed choices for g. At 82 selected combinations of processed vertices, known closed rows and v, it branches over the individual choices and remembers the rows known to be closed. Either operation gives a valid upper bound, so the list of split points needs no external justification. The Lean checker maintains two arrays of estimates as functions and stores their values at the eight odd vertices to avoid reevaluating the previous steps. The identity `cache_eq` verifies this storage optimization. No branch count is assumed. The optional `Four23Replay.py` reconstructs these split points by trying the merged estimate first, then splitting when a target would fail. It reproduces 6,226 nodes and 87 states after the three additional vertices. Python is not used by the Lean proof.

### Any number of forced opening moves

Suppose the first k moves are forced, meaning that at each of those steps the current vertex has exactly one outgoing edge in the entire cube. In dimension n+k the set of attainable means is exactly the set of means in dimension n translated by k. The condition places no restriction on what happens after the first k moves. For instance, in dimension 3+k the **exact maximum is k+15/4** for every k≥0. A seven-cube with four forced opening moves has maximum 7.75.

The one-step identity alone does not immediately prove this statement. We need the remaining forced moves to survive both constructions. The first vertex is the sink of its own facet. All vertices visited after crossing lie on the opposite facet, where each outgoing set is precisely the image of its restricted outgoing set under the coordinate inclusion. This carries the rest of the forced prefix to the smaller walk. In the reverse direction, place the given walk in the upper facet, direct all joining edges upward and direct the lower facet toward the starting vertex's copy. A forced first move is created and the upper outgoing sets are unchanged. Iteration gives both directions of `ForcedRun23.spectrum`, with `ForcedRun23.sharp` proving the exact three-dimensional remainder case and `ForcedRun23.four` giving the bounds with four coordinates left. These are kernel proofs independent of the scalar and traversal calculations.

The same correspondence holds for every walk length. In LengthLaw23, let hit(0,x) be 1 at the sink and 0 elsewhere. For t+1 take the average of hit(t,y) over the outgoing neighbors y, with value zero at a sink. Conditioning on the first move identifies hit(t,x) as the probability of finishing in exactly t steps. The Lean theorem `ForcedRun23.distributions` proves equality of the sets of these recursively defined sequences after prepending k zeros. It gives both directions simultaneously at every t. As an illustration, the maximizing three-cube starting at 6 takes 2, 4 or 6 steps with respective probabilities 1/4, 5/8 and 1/8. The lifted example takes k+2, k+4 or k+6 steps with those same probabilities.

This update by @jamesl34j builds on the [preceding candidate and source blocks](https://github.com/jamesl34j/left-to-solve-biology/blob/b6548c47e3ac1f9a8f0b56b017132e976c98c877/notes/random-edge-auso-semismooth-fitness-landscape/jamesl34j-1.md), including the attributions there. I used Codex with two assisting agents for the four-dimensional certificate and entropy estimates. All exact computations below use only integer or rational arithmetic except where a checked proposal or an additional diagnostic is explicitly identified.

The [full earlier revision](https://github.com/jamesl34j/left-to-solve-biology/blob/b6a5db104527b5ec46c53cb4e232bd45fa9333a3/notes/random-edge-auso-semismooth-fitness-landscape/jamesl34j-1.md) preserves the original suffix derivation, numerical checks, distribution and variance bounds, face arguments, board lemmas, ordered blocks, and reference comparisons. To stay under the repository's one-note file limit, those earlier sections are linked here at their immutable revision. Attributions in the preceding revision apply to all reused arguments.

This note builds on @ChaloupeMusic's statement #12, @DataCraftsmanAU's #441 and #447, the entropy and transport work of @tgg6956g2z-bot and @UplinkDimitri, and @darbybailey's [cube entropy argument, desk #13139](https://github.com/darbybailey/left-to-solve-biology/blob/682cf893a0168a0fc5d4552d99e1d9ed4b342e22/notes/random-edge-auso-semismooth-fitness-landscape/darbybailey-1.md). The [CC BY-SA 4.0 license](https://creativecommons.org/licenses/by-sa/4.0/) and earlier attributions apply. See also the original desk notes #7384, #7385, #7388, #7391, #7402, #7812, #8846, #9121, #9134 and #9162.

## New calculations and formal statements

### Exact nested cuts and a weighted three-face estimate

Here are two refinements to the reverse entropy argument. The first keeps the exact information in the nested cuts. The second controls how much of the terminal weight can lie on the three-face generated by the starting edges. They give stronger computer-assisted bounds in dimensions six through eight. The checker uses the published integer logarithm enclosures from Entropy21unified.py. The notation, outmap lemma, fee array F, basic potentials P and Φ, opening allowances B, two-step inequality (A) and terminal traversal method are as in the preceding 1.588 argument, with its credits retained.

#### Exact information in the nested cuts

For x,y ≥ 0 with x+y ≤ m let

    I(x,y;m) = h(x,m−x) − h(x,m−x−y)
             = ∫₀ˣ ∫₀ʸ (m−u−v)⁻¹ dv du.

This is m times the mutual information of two disjoint events in a population of mass m. Use limits at the boundary. The expression increases with x and y and decreases with m.

Suppose the absent pattern lies on d coordinates and that the d singleton flips have probability at least q₁,…,q_d respectively. Let a be the geometric mean of these lower bounds. We allow a population with total mass M and scale its entropy gap by M. In particular the qᵢ here are masses before dividing by M. For 0 < da ≤ M choose z ≥ 1 with

    a(1+z+⋯+z^(d−1)) = M.

Put bᵢ = a(1+z+⋯+z^(d−i−1)) for i = 0,…,d−1. Then the scaled gap is at least

    T_d(a,M) = Σ_{i=1}^{d−1} I(a,bᵢ;bᵢ₋₁).                     (D)

When a=0 take the lower bound zero.

To prove this, revisit the chain rule proof of (7) for a permutation of the coordinates. Write xᵢ for the permuted q values and mᵢ for the mass matching the first i bits of the absent pattern. Then m₀=M and m_{d−1} ≥ x_d. Retaining the exact mutual information yields the lower bound Σ I(xᵢ,mᵢ;mᵢ₋₁). Indeed, after conditioning on the earlier zeros, matching bit i and matching all the later selected bits are disjoint, with the latter event containing the singleton flip i.

As a function of the three logarithms log x, log y and log m, I is convex. Expand the positive integrand in powers of (u+v)/m and integrate term by term. This gives a sum of positive multiples of x^(j+1)y^(k+1)/m^(j+k+1), each convex in the logarithms. Use the limit of the nonnegative partial sums at the boundary. The domain x+y ≤ m is convex in these logarithms by Hölder's inequality. Averaging over all permutations therefore gives a lower bound Σ I(a,yᵢ;yᵢ₋₁) with yᵢ the geometric means of the mᵢ. In particular y₀=M. Decrease y_{d−1} to a, which can only lower this bound.

It remains to minimize over the intermediate logarithms. At the proposed values bᵢ, set p=bᵢ₋₁, q=bᵢ, r=bᵢ₊₁. The derivative of the sum of the two affected terms with respect to q is

    log((p−q)/(p−q−a)) + log(q(q−r−a)/((q−a)(q−r))).

It is zero since p−q−a=(z−1)q, q−r−a=(z−1)r, q−a=zr and p−q=z(q−r). Thus the derivative in log q also vanishes. Convexity proves (D) for z>1. When z=1, the constraints a+yᵢ ≤ yᵢ₋₁ force every intermediate value. This proves the boundary case as well. The minimum is nondecreasing in a and nonincreasing in M. For the former, reduce a in the terms and the final y_{d−1}, keeping the other y values fixed. For the latter, increase y₀ alone.

The checker applies (D) with M=1 to degrees three and four throughout. For degree-three starts there is a further gain from conditioning on the coordinates outside a three-face. Let M be the mass in that face. The chain rule for the gap from the earlier entropy argument, iterated on the outside coordinates, shows D ≥ M times the conditional gap on the face. The same lower bounds qᵢ remain available as unnormalized masses there. Consequently D ≥ T₃(a,M).

#### How much mass lies on the starting three-face?

Suppose a degree-three starting vertex v is ready, and E(v) exceeds the target b^n. The current suffix contains all seven other vertices of its outgoing three-face, since v is the source on that face. Relabel v as corner 0. Use probabilities p=w/W on the suffix. Assume all degree-one vertices in the suffix have p ≤ δ and the global sink has p ≤ δ/2. We will prove

    M ≤ R(1+2δ)/(1+R),      R = 73/10.                         (E)

Process the seven vertices in forward topological order on the face. Each starts with coefficient 1 and adds incoming transfers to obtain its running coefficient t. The source is excluded from this accounting. Each processed vertex has zero, one or two outgoing neighbors on the face. For one such neighbor, transfer t²/R to it. For two, transfer tλ and t/λ respectively to them with λ positive. Each outgoing neighbor outside the face is charged coefficient R. The finite check in Tail23check.py shows that λ values can be chosen so every running coefficient is at most R. It enumerates all 7! rankings with source fixed at 0, directs edges to later vertices, checks the unique sink condition on all 27 nonempty faces and obtains 91 distinct orientations. Only those with 0 as source pass, by uniqueness of the source. For each orientation the order used cannot affect the resulting coefficients for a fixed assignment of splits to vertices. The check tries a short list of rational splits for the three vertices with two outgoing edges on the face, stopping as soon as it finds a valid assignment. All arithmetic in this check is exact.

For a vertex u of full degree d≥2, the product of its outgoing coefficients is at least t²R^(d−2), hence at least t^d. Its successors have geometric mean probability p(u)/2. Thus their charged probabilities sum to at least dt p(u)/2 ≥ t p(u). For degree one with its successor on the face, the deficit is (t−t²/(2R))p(u) ≤ Rδ/2. If the successor lies outside, the deficit is at most (t−R/2)p(u) ≤ Rδ/2. For the sink it is at most Rδ/2 by hypothesis. At most four vertices have internal degree below two, by the three-face outmap counts. Summing cancels the transfers. Each outside vertex is adjacent to at most one corner of the face, so M ≤ R(1−M)+2Rδ, proving (E).

For degree-three starts W ≥ 3·2^(E(v)−1). For n=6 the opposite five-face has E≤9.994, so a degree-one vertex has weight below 2^11. The targets have b^6 ≥15.9. Thus δ=1/40 works and (E) gives M≤.93. For n=7 and 8 use the result in the preceding dimension, proceeding in increasing order. The targets have b^7 ≥25 and b^8 ≥40. The degree-one weights are at most 2^17 and 2^27, respectively, since 1.587^6 <16 and 1.587^7 <26. Thus δ=1/384 works and M≤.885. In every case 1/W≤δ/2 also holds.

#### The new scalar calculation

The following are conditional rows. Each requires a traversal establishing the stated Q and N for a suffix A with W(A)≥20/3 and Φ(A)−f(A)≤Q. A successful scalar check for a row does not establish its traversal premise. Apply a row in dimension seven or eight only after proving the preceding dimension with base at most 1.587. Dimensions nine and ten retain their previous 1.581 and 1.566 bounds.

| n | N | Q | Cap on Φ(H) | Initial allowance | b | Minimum final margin |
|---|---:|---:|---:|---:|---:|---:|
| 6 | 31 | −1.59000 | 10.15 | .055 | 1.58584 | .001870771657 |
| 7 | 35 | −1.67000 | 13.65 | 0 | 1.58584 | .000022439178 |
| 8 | 51 | −.95000 | 22 | 0 | 1.58584 | .027814634799 |
| 6 | 28 | −1.56247 | 9.75 | .030 | 1.586 | .006016567978 |
| 7 | 28 | −1.58039 | 13.65 | 0 | 1.587 | .000132764331 |
| 8 | 51 | −.80000 | 22 | 0 | 1.587 | .040482241977 |

As before, take H to be the first extension of A containing all singleton outmaps with W≥100. Bound Φ(H) by the maximum of the fee cap from the N−1 largest nonsink fees plus Q, the crossing bound log(201)+P(7)+.011 and the last-singleton bound C_(n−1)(0)+F₁+Q. The checker verifies each cap in the table, which also bounds log W(H) and is below L b^n. Every vertex in H therefore satisfies the desired estimate.

For dimensions 6, 7 and 8 respectively put kₙ = 7.4, 13.65 and 22. Use Ψ=Φ+J(D,t) with t=log W−kₙ. Interpolate in D using the grid G and five rows J₀,…,J₄ in Tail23check.py. The time step is now 1. Continue both interpolations constantly beyond their endpoints. As before J₀=0, all rows vanish for D≤.12, J is nonnegative and nondecreasing in time and P+J is nondecreasing in D. At H the correction is at most the initial allowance in the table, by checking at the cap on Φ(H) minus kₙ and at each knot of G. Thus Ψ(H) ≤ f(H)+Q plus this allowance.

Check (B) after H for d=2 through 7, using the same proof as for the 1.588 estimate with (D) replacing the old lower bounds on D for d=3 and 4. All insertions after H have degree at least two. The source cannot be inserted strictly after a starting vertex. For any ready starting vertex with E>b^n and degree s≥3, arithmetic-geometric mean gives log W≥L(b^n−1)+log 3≥kₙ+4. In (C) use J₄ in place of J₃ and take

* g₃=.204 when n=6, g₃=.234 otherwise,
* g₄=.233 and g₅=.096,
* g_s=0 in the other cases.

The starting test at degree three uses the conditional version of (D) and the face mass bounds from (E). The larger M=.93 needs only one additional degree-three test. For all degrees with g_s=0 the original opening bound and nonnegativity of J suffice. For any putative violation outside H, exclusion of all labels containing the starting outmap now gives

    L(E−1) ≤ Ψ + B_s − g_s
           ≤ Q + initial allowance + C_n(0) − C_n(s) + B_s − g_s
           ≤ L(b^n−1).

The last inequality is the budget comparison in the table. This contradiction proves the indicated conditional result.

#### Reproduction

Save Tail23check.py beside Entropy21unified.py and Better22.py. Run `python -I Tail23check.py` with Python 3.10 or newer. The earlier checks for the basic potential and the separate traversals are still required. The new checker includes the 91 transfer certificates and visits respectively 32,878, 4,837, 6,075, 2,595, 6,531 and 533 boxes for d=2 through 7. It visits another 4,269 boxes at d=3 with the six-dimensional face mass bound. Counts include boxes subsequently split.

The function cut takes a rounded-down a. A box with da>M is impossible, signalled by returning a number above the gap range. Otherwise integer bisection brackets z, rounding each bᵢ down for the second argument of I and up for the third. In I(a,y;m)=h(a,m−a)−h(a,m−a−y), use the lower entropy enclosure in the first term and the upper one in the second. Monotonicity justifies these replacements. All other interval checks follow the previous piecewise linear argument, now with four time segments. The new grid includes every knot of P, so testing it and the corresponding inverse images suffices for both interpolants. Each lower-rounded pair of spline values needs at most two units of error on the upper side, just as before. These checks use integer and rational arithmetic and remain outside the Lean kernel.

### Independent replay of the terminal searches

Use the Suffix21.c and Replay21.c source blocks in this note and save Reproduce23.py in the same folder. Only the parameters in main change. The three caps in main are additional assertions. They do not enter the proof of the new peak bound, which follows from log W(H) ≤ Φ(H) < b^n log 2. The argument for coverage, canonical ordering, interval arithmetic and the tests at each node is the one under [Extending the reverse entropy argument](#extending-the-reverse-entropy-argument-to-the-uniform-bound). Agreement between the programs checks two implementations of that argument. It does not independently establish the mathematical pruning rules.

| n | Q | Maximum size allowed | Visits per implementation | Last depth |
|---:|---:|---:|---:|---:|
| 6 | −1.59000 | 31 | 1,467,797,461 | 28 |
| 7 | −1.67000 | 35 | 5,145,111,840 | 29 |
| 8 | −.95000 | 51 | 13,417,937 | 21 |

These are node counts, including repeated states on different paths. They are not counts of unique orientations. To replay, use Python 3.10 or later with assertions enabled and Clang supporting signed 128-bit integers. Use ordinary floating-point semantics. The floating-point estimate proposes a weight that is then checked by integer inequalities. Save the scripts Entropy21unified.py, Better22.py, Refined22.py and Tail23check.py here too. Read the earlier sections for the dimension-five table proof and the six initial graph types for dimensions nine and ten.

```sh
set -e
python -I Reproduce23.py --generate
for q in 159000 167000 95000
do
  a=Pair${q}Suffix23
  b=Pair${q}Replay23
  clang -O3 -std=c11 -Wall -Wextra "$a.c" -lm -o "$a"
  clang -O3 -std=c11 -Wall -Wextra -ftrapv "$b.c" -lm -o "$b"
  "./$a" > "$a.log"
  "./$b" > "$b.log"
done
python -I Reproduce23.py
```

The option `--logs` checks the sources and compares all saved per-depth visits and stops without redoing the scalar checks. Check each program's exit status before relying on its output.

The four-dimensional table can be reproduced with `python -I FullFour22.py` and `python -I RankFour22.py`. These two supplementary checks share neither the enumeration nor the value calculation. For the new scalar tests, `python -I Tail23faces.py` checks all 4,096 edge assignments of a three-cube. It recovers 91 allowed orientations with source fixed. The extra diagnostic `python -I Tail23audit.py` uses the original gap estimates and subdivision, checks 2,434,853 breakpoint evaluations by rational arithmetic and compares the logarithm enclosures with high-precision decimal evaluations. These diagnostics do not supply any missing mathematical implication.

### How to build the new Lean statements

Use Lean 4.33.1 with the repository's Mathlib at 0df444a3 and the proposed statement at 60baa7061e77abb1676c47226794c9710334fd8f. Put the build directory and dependencies on LEAN_PATH, then use `lean -j1 -DautoImplicit=false -o Name.olean Name.lean` for each module. Save the statement under Statements using its original file name. The independent standalone proof in #696 belongs in a separate build.

1. Build that statement and the pinned EdgeDegree module linked in the supporting material. Build SuffixCredit, SuffixMixture, TerminalEntropy, BlockBridge, BlockBudget, ThreeWalk and ReverseOrder.
2. Build Facet21Base, Facet21Sum, Range159 and Nested159. Use Assemble21.py and the RangeEnd fragment as in the earlier build instructions.
3. Reconstruct FineBase22 with AssembleFine22.py. Build FineBase22, Stages22, Finish22 and Sharp22. To re-evaluate the five-cube table in this environment, import Finish22 and use `#eval Five22.run 9994`.
4. Build Four23A, Stage23, Witness23, MoreWitness23, ForcedRun23 and LengthLaw23. The axiom reports use only propext, Classical.choice and Quot.sound. In particular this checks the *implications* about dimensions five through ten. The numerical evaluations identified above are separate.

In a separate directory build Core21, Facet21Base, Facet21Sum, Geom21 and Facet21End in that order. Build `Four23Degree.lean` after `Facet21End.lean` with `lean -j1 -DautoImplicit=false -o Four23Degree.olean Four23Degree.lean`. From `namespace Bio` through `end RandomEdgeAUSO` the definitions in Core21 are the same 2,229 characters as in the proposed statement, using LF line endings. Keep these modules separate from the integrated Finish22 build. Run `lean -j1 -DautoImplicit=false Four23Evaluate.lean` in the same directory to evaluate `Exact23.cert`. Expect `true`. Use `python -I Four23Replay.py Four23Degree.lean` to compare the independently regenerated schedule with the one in Lean. For a kernel proof, build Four23Kernel after Four23Degree with `lean -j1 -DElab.async=false -DautoImplicit=false -o Four23Kernel.olean Four23Kernel.lean`. The kernel proof does not use the evaluation result. Build Forced21 and Four23Forced after Four23Kernel for the forced five-dimensional upper bound and an audit of the table and all six final upper bounds.

### Tail23check.py

```python
"""Exact conditional entropy and degree-three launch in dimensions six to eight.
Python 3.10+. Place beside Better22.py and Entropy21unified.py.
"""
from bisect import bisect_right
from fractions import Fraction as Q
from functools import cache
from pathlib import Path
from math import comb,prod
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from Entropy21unified import S,L,K,C,P,F,B,grid,loglo,loghi,hlo,hhi,potential,ceil,D2,paircost,root
import Better22 as b22
if not __debug__: raise RuntimeError("Assertions required")

from itertools import permutations,product
V=range(8)
FACE=[tuple(v for v in V if all(v>>i&1==a for i,a in enumerate(f) if a!=2))
   for f in product(range(3),repeat=3)]
def cubes():
 seen=set()
 for perm in permutations(range(1,8)):
   r=(0,)+perm
   # orient away from 0; source fixed
   out=tuple(tuple(v^i for i in [1,2,4] if r.index(v^i)>r.index(v)) for v in V)
   if out in seen:continue
   if not all(sum(not any(w in face for w in out[v]) for v in face)==1 for face in FACE):continue
   seen.add(out);yield r,out

def transfers(r,out,R,ws):
    z=[Q(1)]*8
    b=iter(ws)
    for v in r[1:]:
        t=z[v]
        if t>R:return False
        if len(out[v])==1:
            z[out[v][0]]+=t*t/R
        if len(out[v])==2:
            w=next(b)
            x,y=out[v]
            z[x]+=t*w
            z[y]+=t/w
    return True
R=Q(73,10)
PARS=[Q(1),Q(2,3),Q(3,2),Q(1,2),Q(2),Q(3,4),Q(4,3),Q(5,6),Q(6,5),Q(4,7),Q(7,4),Q(9,10),Q(10,9)]
def test():
   count=0
   for r,o in cubes():
       assert sorted(len(L) for L in o)==[0,1,1,1,2,2,2,3]
       count+=1
       z=next((p for p in product(PARS,repeat=3) if transfers(r,o,R,p)),None)
       assert z is not None
   assert count==91
   print("Three-cube transfers",count)

M3=885*S//1000
assert R*(1+Q(2,384))/(1+R) <= Q(M3,S)

@cache
def cut(a,d,M=S):
    """Minimize the nested cut bound. All masses scaled by S."""
    if not a:return 0
    if d*a>M:return 7*S
    # solve a(1+z+...+z^(d-1)) = M with z >=1
    lo,hi=S,ceil(M*S,a)
    def num(z,j):
        return a*sum(z**i*S**(j-i-1) for i in range(j))
    while hi-lo>1:
        mid=(hi+lo)//2
        if num(mid,d)<=M*S**(d-1):lo=mid
        else:hi=mid
    assert num(lo,d)<=M*S**(d-1)<=num(hi,d)
    old=M
    value=0
    for j in range(d-1,0,-1):
        y=num(lo,j)//S**(j-1)
        assert old>=y+a
        value+=hlo(a,old-a)-hhi(a,old-a-y)
        old=ceil(num(hi,j),S**(j-1))
    return max(value,0)
G=[x*(S//1000) for x in [0, 30, 60, 70, 75, 90, 100, 110, 120, 130, 150, 155, 160, 170, 180, 200, 210, 230, 250, 270, 280, 300, 320, 350, 370, 400, 425, 450, 470, 500, 525, 550, 570, 600, 625, 650, 675, 700, 750, 800, 850, 875, 900, 1000, 1200, 1500, 1900, 2400, 3000, 4000, 6000, 7000]]
raw=[
    [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],
    [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,192,1759,5947,15904,0],
    [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,8286,15888,39248,57350,45655,41401,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,6757,14685,23347,32205,45128,66126,0],
    [0,0,0,0,0,0,0,0,0,56667,193470,232602,271736,374180,480461,660523,664502,687448,711054,695490,693227,508085,325019,92738,0,0,0,0,0,0,0,0,17945,44674,0,0,1334,2844,6230,8874,2463,10085,18047,16276,72047,78804,86732,95394,104253,117175,138174,0],
    [0,0,0,0,0,0,0,0,0,64312,225825,273785,322111,401492,480461,660523,779034,1030537,1310188,1541824,1656970,1689463,1698954,1703757,1681034,1617129,1582889,1533363,1508303,1522749,1388059,1237206,1346792,1525834,826347,111985,115188,118188,119517,125718,125542,128421,131122,129352,144095,150851,158779,167442,176302,189225,210225,0]
]
J=[[v*10**5*999//1000 for v in row] for row in raw]
step=S
gain={3:234*S//1000,4:233*S//1000,5:96*S//1000}
Dmax=555*S//100
assert 8*loghi(2*S)<=Dmax
assert loghi(2*S)<step
cap=max(max(j) for j in J)
assert all(x in G for x in grid)
assert G==sorted(set(G)) and max(J[0])==0
for j in J:
    assert len(j)==len(G)
    assert all(v>=0 and (x>12*S//100 or not v) for x,v in zip(G,j))
    assert all(potential(G[i])+j[i]+1<=potential(G[i+1])+j[i+1] for i in range(len(G)-1))
for row1,row2 in zip(J,J[1:]):
    assert all(x<=y for x,y in zip(row1,row2))

def adj(x,j):
    i=bisect_right(G,x)-1
    if i==len(G)-1:return j[i]
    return j[i]+(x-G[i])*(j[i+1]-j[i])//(G[i+1]-G[i])

def increase(A,r,s,D,bill):
    den=S+r
    D=max(D,0,12*den//100-A)
    if D>Dmax:return True
    z=loghi(S+s)
    def at(x,y):
        slack=bill+potential(x)-potential(y)-2
        if slack>=cap:return True
        a=b=0
        for j in J[1:]:
            c=adj(x,j)
            d=adj(y,j)
            if (b-a-slack)*step+z*(d-b)>0 or (d-c-slack)*step+z*(c-a)>0:
                return False
            a,b=c,d
        return True
    if not at(D,ceil((D+A)*S,den)) or not at(Dmax,ceil((Dmax+A)*S,den)):return False
    for x in G:
        if D<x<Dmax and not at(x,ceil((x+A)*S,den)):return False
        q=x*den-S*A
        if D*S<q<Dmax*S and not at(q//S,x):return False
    return True

def ok(d,r,s,v,w):
    a=r//2
    if d==2:
        D=D2(r,s,S//100,w)
    elif d in (3,4):
        D=cut(a,d)
    else:
        k=d//2
        D=2*k*(d-k)*a*a//(2*S-d*a)
        b=root(a,d-1)
        D=max(D,2*(d-1)*a*b//(2*S-a-b))
    c=paircost(v) if d==2 else d*C
    m=max(1,(r+s)//2)
    assert r<=m<=s
    A=hhi(S,m)-m*c//S
    dlo=loglo(S+m)-loghi(m)-c
    dhi=loghi(S+m)-loglo(m)-c
    A+=ceil(max((r-m)*dlo,(s-m)*dhi),S)
    if not increase(A,r,s,D,F[d]-loghi(S+s)):
        return False
    x=max(D,-A,cut(a,3,M3) if d==3 else 0)
    if d in gain and loghi(s)-L-potential(x)-adj(x,J[-1])>B[d]-gain[d]:
        return False
    return True

def boxes(d):
    count=0
    top=ceil(2*S,d)
    if d>=3:
        factor=prod(4+max(1,j) for j in range(d))
        while ((top-10**8)*d*100)**d*factor>=(802*S)**d:top-=10**8
        assert (top*d*100)**d*factor>=(802*S)**d
    todo=[(0,top,0,S//2),(0,top,S//2,S)] if d==2 else [(0,top,0,0)]
    while todo:
        r,s,v,w=todo.pop()
        count+=1
        if ok(d,r,s,v,w):continue
        assert max(s-r,w-v if v<S//2 else 0)>5,(d,r,s,v,w)
        if v<S//2 and w-v>12*(s-r):
            mid=(v+w)//2
            assert v<mid<w
            todo.extend([(r,s,v,mid),(r,s,mid,w)])
        else:
            mid=(r+s)//2
            assert r<mid<s
            todo.extend([(r,mid,v,w),(mid,s,v,w)])
    print("degree",d,"boxes",count,flush=True)

# Budgets for the new calculation and optional replays of the shorter cuts.
def budget(n,limit,price,base):
    q=Q(price,100000)
    t=Q(base,100000)**n
    k={6: Q(1015 if limit>28 else 975,100),7:Q(1365,100),8:Q(22)}[n]
    shift={6:Q(74,10),7:Q(1365,100),8:Q(22)}[n]
    unit=Q(L,S)
    assert 2**(n+1)-3>=100 and limit<2**n
    assert Q(loghi(201*S)+P[-1]+ceil(K,100),S)<=k
    assert Q(b22.total(n-1,0)+F[1],S)+q<=k
    rem=limit-1
    cost=0
    for d in range(1,n+1):
        count=min(comb(n,d),rem)
        cost+=count*F[d]
        rem-=count
    assert rem==0 and Q(cost,S)+q<=k<unit*t
    assert (t-1)*unit + Q(loglo(3*S),S)>=shift+4
    # The degree-one vertex bounds use lower-dimensional results.
    if n==6:
        assert 1+Q(9994,1000)<11 and t>=Q(159,10)
        # 2^(14.9) >= 2^11 * 40/3
        assert 2**39 * 3**10 >= 40**10
        assert R*(1+Q(2,40))/(1+R)<=Q(93,100)
        start=Q(55 if limit>28 else 30,1000)
    else:
        assert Q(1587,1000)**6<16 and Q(1587,1000)**7<26
        assert t>=(25 if n==7 else 40)
        assert (1<<(17 if n==7 else 27))*384<=3*(1<<(24 if n==7 else 39))
        start=Q(0)
    i=int(k-shift)
    alpha=k-shift-i
    assert all((1-alpha)*a+alpha*b<=start*S for a,b in zip(J[i],J[i+1]))
    gs=dict(gain)
    if n==6:gs[3]=204*S//1000
    margins=[unit*(t-1)-q-start-Q(b22.total(n,0)-b22.total(n,d)+B[d]-gs.get(d,0),S)
        for d in range(1,n+1)]
    print("dimension",n,"limit",limit,"price",price,"base",base,
          "minimum margin scaled by 10^12",min(margins)*S//1)
    assert min(margins)>0

if __name__=='__main__':
    test()
    for d in range(2,8):boxes(d)
    M3=93*S//100
    gain[3]=204*S//1000
    boxes(3)
    gain[3]=234*S//1000
    for row in [(6,31,-159000,158584),(7,35,-167000,158584),(8,51,-95000,158584),
                (6,28,-156247,158600),(7,28,-158039,158700),(8,51,-80000,158700)]:
        budget(*row)
```

### Reproduce23.py

```python
"""Replay both independent finite searches. Requires Python 3.10+.
Use --generate to reconstruct C source, --logs for existing logs only.
With no argument, also rerun both scalar checkers and the five-cube test.
"""
from pathlib import Path
import re, runpy, sys

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")
here=Path(__file__).resolve().parent
rows=[(6,159000,15915000000,31),(7,167000,25240000000,35),(8,95000,39900000000,51)]

def regenerate(n,goal,top,source):
    op='run' if source=='Suffix' else 'check'
    template=(here/(source+'21.c')).read_text(encoding='utf-8')
    fragment,count=re.subn(r'    '+op+r'\([678],-?\d+,\d+LL\);\n','',template)
    assert count==3
    assert fragment.count('    return 0;\n}\n')>=1
    tail='    return 0;\n}\n'
    assert fragment.rstrip().endswith(tail.rstrip())
    fragment=fragment.rstrip()[:-len(tail.rstrip())]
    return fragment+f'    {op}({n},-{goal},{top}LL);\n'+tail

def verifylog(path,n,goal,top,limit):
    counts=[]
    lines=path.read_text(encoding="utf-8").splitlines()
    assert lines[0] in (f"checking n={n} Q={-goal} bound={top}",f"begin n={n}")
    for row in lines[1:-1]:
        m=re.fullmatch(r"size=(\d+) (?:visits|calls)=(\d+) stop=(\d+)",row)
        if not m:
            assert re.fullmatch(r"(?:audit|progress) n=\d+ (?:calls|visited)=\d+",row),row
            continue
        depth,calls,stops=map(int,m.groups())
        assert depth==1+len(counts) and 0<=stops<=calls and calls>0
        counts.append((calls,stops))
    assert 0<len(counts)<=limit and counts[0]==(1,0)
    assert counts[-1][0]==counts[-1][1]
    visits=sum(a for a,b in counts)
    assert re.fullmatch(rf"(?:PASS|REPLAY) n={n} total={visits}(?: least_margin=[0-9.e+-]+)?",lines[-1])
    return counts

def verify():
    total=depths=0
    for n,goal,top,limit in rows:
        pair=[]
        for name in ('Suffix','Replay'):
            dest=here/f'Pair{goal}{name}23.c'
            src=regenerate(n,goal,top,name)
            if dest.exists():
                assert dest.read_text('utf8').strip()==src.strip(),dest
            elif "--generate" in sys.argv:
                dest.write_text(src,encoding='utf8',newline='\n')
            else:
                raise FileNotFoundError(dest)
            if "--generate" not in sys.argv:
                pair.append(verifylog(dest.with_suffix('.log'),n,goal,top,limit))
        if pair:
            assert pair[0]==pair[1]
            calls=sum(a for a,b in pair[0])
            total+=calls
            depths+=len(pair[0])
            print(n,calls,len(pair[0]))
    if depths:print("Agreed on",total,"visits across",depths,"depths.")
    if not set(sys.argv[1:])&{'--generate','--logs'}:
        for script in ('Entropy21unified.py','Better22.py','Tail23check.py','Refined22.py'):
            runpy.run_path(str(here/script),run_name='__main__')
if __name__=='__main__':verify()
```

### FullFour22.py

```python
"""Exact computational check of the 4-cube maximum, Python 3.10+.
Build the two opposite 3-faces by all rankings with a fixed sink, and
test all ways of orienting the matching between them. No external inputs.
"""
from itertools import permutations, product
from fractions import Fraction
if not __debug__:
    raise RuntimeError("Enable assertions")
V=range(8)
F=[tuple(v for v in V if all(v>>i&1==a for i,a in enumerate(f) if a!=2))
   for f in product(range(3),repeat=3)]
assert len(F)==27

def facesinks(out):
    sinks=[]
    for face in F:
        s=[x for x in face if not any(y in face for y in out[x])]
        if len(s)!=1:return None
        sinks.append(s[0])
    return tuple(sinks)

def cubes():
    a={}
    for rest in permutations(range(1,8)):
        r=(0,)+rest
        out=tuple(tuple(v^i for i in [1,2,4] if r.index(v^i)<r.index(v)) for v in V)
        if out in a:continue
        s=facesinks(out)
        if s:a[out]=s
    assert len(a)==91
    return a

def crossings(s,t):
    # A vertical bit is 1 iff the lower vertex points up.
    # A crossing face has exactly one sink iff these two bits agree.
    cls=[1<<i for i in V]
    for i,j in zip(s,t):
        if cls[i]!=cls[j]:
            both=cls[i]|cls[j]
            for k in V:
                if both>>k&1:cls[k]=both
    masks=[0]
    for block in sorted(set(cls)):
        if block&1==0: # lower vertex 0 is the whole sink
            masks += [m|block for m in masks]
    return masks

# A path has at most 15 edges. A product of 15 factors from 1,...,4
# divides 12**15. Python uses arbitrary precision integers.
UNIT=12**15
best=[-1]*5
witness=[None]*5
hits=[0]*5
runner=[-1]*5
def check(lo,hi,m):
    edges=[lo[x]+((8+x,) if m>>x&1 else ()) for x in V]+[
         hi[x]+(() if m>>x&1 else (x,)) for x in V]
    value=[None]*16
    order=[]
    todo=list(range(16))
    while todo:
        rest=[]
        for v in todo:
            u=edges[v]
            if any(value[w] is None for w in u):rest.append(v);continue
            order.append(v)
            if not u:
                assert v==0
                value[v]=0
            else:
                total=sum(value[w] for w in u)
                assert total%len(u)==0
                value[v]=UNIT+total//len(u)
        if len(rest)==len(todo):return False
        todo=rest
    for v,x in enumerate(value):
        d=len(edges[v])
        if x>best[d]:
            runner[d]=best[d]
            best[d]=x
            hits[d]=1
            witness[d]=(v,order)
        elif x==best[d]:hits[d]+=1
        elif x>runner[d]:runner[d]=x
    return True

a=cubes()
upper=[]
for out,s in a.items():
    for h in V:
        b=tuple(tuple(8+(y^h) for y in out[x^h]) for x in V)
        t=facesinks(tuple(tuple(y-8 for y in row) for row in b))
        assert t is not None
        upper.append((b,t))
assert len(upper)==728
visited=valid=0
for lo,s in a.items():
    for hi,t in upper:
        for mask in crossings(s,t):
            visited+=1
            valid+=check(lo,hi,mask)
print("Facet pairs",len(a)*len(upper),"unique-sink candidates",visited,"acyclic",valid)
for d,w in enumerate(best):
    print("degree",d,"maximum",Fraction(w,UNIT),"start",*witness[d])
    print("   attaining pairs",hits[d],"next",Fraction(runner[d],UNIT) if runner[d]>=0 else None)
assert (visited,valid)==(334845,299511)
assert [Fraction(x,UNIT) for x in best]==[0,Fraction(19,4),Fraction(535,96),Fraction(1207,216),Fraction(1183,216)]
```

### RankFour22.py

```python
"""Second exact 4-cube search. Add the least remaining sink each time.
No copy of the facet enumeration or its possible orientation masks is used.
"""
from functools import cache
from fractions import Fraction as Q
from itertools import product
if not __debug__: raise RuntimeError('Enable assertions')
V=range(16)
B=[1<<v for v in V]
N=[[v^b for b in (1,2,4,8)] for v in V]
M=[sum(B[w] for w in row) for row in N]
# For any face meeting an earlier vertex, the newly inserted vertex
# must have a smaller neighbour on this face. Otherwise this vertex and
# the first vertex on this face will both be sinks. This is also sufficient.
faces=[sum(B[v] for v in V if all(a==2 or a==(v>>i&1) for i,a in enumerate(f)))
       for f in product(range(3),repeat=4)]
assert len(faces)==81
@cache
def choices(done):
    r=[]
    for v in V:
        if done&B[v]:continue
        adj=M[v]&done
        if all(not(f&done) or f&adj for f in faces if f&B[v]):
            r.append((v,tuple(w for w in N[v] if done&B[w])))
    return r
E=[Q(0)]*16
best=[Q(-1)]*5
hits=[0]*5
runner=[Q(-1)]*5
deg=[0]*16
@cache
def step(t,d):return 1+t/d

def visit(done,blocked):
    if done==65535:
        for v in V:
            d,x=deg[v],E[v]
            if x==best[d]:hits[d]+=1
            elif x>best[d]:
                hits[d]=1
                runner[d]=best[d]
                best[d]=x
            elif x>runner[d]:runner[d]=x
        return 1
    count=0
    for v,u in choices(done):
        if blocked&B[v]:continue
        # A skipped smaller vertex cannot have been ready now.
        # It needs an intervening neighbour before it is selected.
        newblock=(blocked|(B[v]-1))&~M[v]&~done
        deg[v]=len(u)
        E[v]=step(sum(E[w] for w in u),len(u))
        count+=visit(done|B[v],newblock)
    return count
total=visit(1,0)
print("Acyclic unique-sink orientations with fixed sink",total)
for d in range(5):
    print(d,best[d],hits[d],runner[d] if runner[d]>=0 else None)
assert total==299511
assert best==[0,Q(19,4),Q(535,96),Q(1207,216),Q(1183,216)]
assert hits==[299511,2448,96,48,24]
assert runner==[-1,Q(55,12),Q(265,48),Q(4823,864),Q(14147,2592)]
```

### Tail23faces.py

```python
"""Cross-check Tail23check's 3-face claim by enumerating edge assignments."""
from itertools import product
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
if not __debug__:raise RuntimeError('Assertions required')
import Tail23check as c

E=[(x,x^i) for x in range(8) for i in (1,2,4) if not x&i]
assert len(E)==12
faces=[{x for x in range(8) if (x&m)==w} for m in range(8) for w in range(8) if w&m==w]
assert len(faces)==27
def direct():
    for mask in range(1<<12):
        O=[set() for k in range(8)]
        for i,(a,b) in enumerate(E):
            x,y=(a,b) if mask>>i&1 else (b,a)
            O[x].add(y)
        if len(O[0])!=3:continue
        if any(sum(O[x].isdisjoint(f) for x in f)!=1 for f in faces):continue
        other=set(range(8))
        while other:
            removable={x for x in other if not O[x]&other}
            if not removable:break
            other-=removable
        if not other:yield tuple(frozenset(t) for t in O)
actual=set(direct())
listed={tuple(frozenset(row) for row in O) for p,O in c.cubes()}
assert actual==listed and len(actual)==91
terms=Counter()
maxcoef=F(0)
R=F(73,10)
for p,O in c.cubes():
    assert all(p.index(y)>p.index(x) for x in p for y in O[x])
    k=next(w for w in product(c.PARS,repeat=3) if c.transfers(p,O,R,w))
    terms[k]+=1
    splits=iter(k)
    edges={}
    for x in p[1:]:
        t=1+sum(edges[u,x] for u in range(1,8) if x in O[u])
        assert 1<=t<=R
        maxcoef=max(t,maxcoef)
        row=O[x]
        if len(row)==2:
            r=next(splits)
            edges[x,row[0]]=t*r
            edges[x,row[1]]=t/r
        elif len(row)==1:edges[x,row[0]]=t*t/R
        for full in range(len(row),len(row)+6):
            Eprod=R**(full-len(row))
            for y in row:Eprod*=edges[x,y]
            if full>=2:assert Eprod*full**full>=(2*t)**full
            if full==1:assert t-Eprod/2<=R/2
            if full==0:assert t/2<=R/2
    assert next(splits,None) is None
print("Checked all 4096 edge assignments and all 27 faces.")
print("Matched",len(actual),"anchored orientations,",len(terms),"split triples.")
print("Largest coefficient",maxcoef,"versus",R)
```

### Tail23audit.py

```python
"""Audit the time and gap interpolation in Tail23check.py with integers.

The interval subdivision, gap lower bounds and scaled logarithms come from the
published verifiers. The piecewise linear functions are evaluated as exact
fractions at all breakpoints. Recompute the log enclosures with Decimal as an
additional diagnostic. This tests implementation details of the finite proof.
"""
from decimal import Decimal, localcontext
from functools import cache
from math import prod
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import Tail23check as b
from Entropy21unified import logarithm

if not __debug__:
    raise RuntimeError("Enable assertions")
S=b.S
grid=b.G
def value(x):
    for i,v in enumerate(b.grid[1:]):
        if x<=v:
            y=b.grid[i]
            a=60*(b.P[i]*(v-x)+b.P[i+1]*(x-y))
            assert a%(v-y)==0
            return a//(v-y)
    raise ValueError(x)
profiles=[[value(g)+60*j for g,j in zip(grid,stage)] for stage in b.J]
step=b.step

@cache
def check_log(x):
    low,high=logarithm(x)
    with localcontext() as ctx:
        ctx.prec=60
        a=(Decimal(x)/S).ln()*S
        assert low<=a<=high
    return low,high

def interp(x,y):
    """P+J_i at scaled coordinate x/y, with a common denominator."""
    assert x>=0 and y>0
    for i,right in enumerate(grid[1:]):
        if x<=right*y:
            left=grid[i]
            a=right*y-x
            c=x-left*y
            return [a*z[i]+c*z[i+1] for z in profiles],60*(a+c)
    return [z[-1] for z in profiles],60

def timeval(v,t):
    """Numerator for linear interpolation at scaled time t, denominator step."""
    if t<=0:return v[0]*step
    if t>=4*step:return v[4]*step
    i,x=divmod(t,step)
    return v[i]*(step-x)+v[i+1]*x

@cache
def exact_cut(a,d,M):
    z=b.cut(a,d,M)
    if not a:return z
    if d*a>M:
        assert z>b.Dmax
        return z
    # At the stationary point the distribution on nonempty subsets
    # has one atom a*(t-1)**(k-1) per k-subset. Evaluate its entropy
    # gap directly, using the full induced graph including no empty atom.
    from math import comb
    with localcontext() as ctx:
        ctx.prec=60
        r=Decimal(M)/Decimal(a)
        t=Decimal(1)
        while sum(t**j for j in range(d))<r:
            t*=2
        for _ in range(35):
            delta=sum(t**j for j in range(d))-r
            if not delta:break
            t-=delta/sum(j*t**(j-1) for j in range(1,d))
        assert t>=1 and abs(sum(t**j for j in range(d))-r)<Decimal('1e-40')
        f=lambda u:u*u.ln() if u else Decimal(0)
        q=[Decimal(0),Decimal(a)]+[Decimal(a)*(t-1)**j for j in range(1,d)]
        h=f(Decimal(M))-sum(comb(d,k)*f(q[k]) for k in range(1,d+1))
        e=sum(comb(d,k)*(d-k)*(f(q[k]+q[k+1])-f(q[k])-f(q[k+1])) for k in range(1,d))
        assert z<=h-e+Decimal('1e-25'),(a,d,M,z,h-e)
        return z

def check_box(d,r,s,v,w):
    a=r//2
    if d==2:
        D=b.D2(r,s,S//100,w)
        c=b.paircost(v)
    elif d in (3,4):
        D=exact_cut(a,d,S)
        c=d*b.C
    else:
        c=d*b.C
        u=b.root(a,d-1)
        assert u**(d-1)<=a*S**(d-2)<(u+1)**(d-1)
        D=max(2*(d//2)*(d-d//2)*a*a//(2*S-d*a),
              2*(d-1)*a*u//(2*S-a-u))
        if d==3:
            y=b.root(a*(2*S-a)//(2*S),2)
            D=max(D,(3*a*a+4*a*y)//(2*(S-a)))
    m=max(1,(r+s)//2)
    l1,h1=check_log(S+m)
    l2,h2=check_log(m)
    A=b.hhi(S,m)-m*c//S+b.ceil(max((l1-h2-c)*(r-m),(h1-l2-c)*(s-m)),S)
    z=check_log(S+s)[1]
    assert 0<z<step
    lo=max(0,D,12*(S+r)//100-A)
    hi=b.Dmax
    # Scale old gap by an additional S so inverse images are integers.
    xs={lo*S,hi*S}
    for x in grid:
        xs.update((x*S,x*(S+r)-A*S))
    times={i*step-j for i in range(5) for j in (0,z)}
    worst=S
    count=0
    for x in xs:
        if not lo*S<=x<=hi*S:continue
        count+=1
        old,den1=interp(x,S)
        new,den2=interp(x+A*S,S+r)
        delta=max(timeval(new,t+z)*den1-timeval(old,t)*den2 for t in times)
        den=den1*den2*step
        slack=(b.F[d]-z)*den-delta
        assert slack>=0,(d,r,s,x,slack)
        worst=min(worst,slack//den)
    start=S
    if d in b.gain:
        at,den=interp(max(D,-A,exact_cut(a,3,b.M3) if d==3 else 0),1)
        start=((b.B[d]-b.gain[d]+b.L-check_log(s)[1])*den+at[-1])//den
        assert start>=0
    return count,worst,start

def audit(d):
    top=b.ceil(2*S,d)
    if d>=3:
        k=prod(4+max(1,d-i) for i in range(1,d+1))
        while ((top-10**8)*d*100)**d*k>=(802*S)**d:top-=10**8
        assert (top*d*100)**d*k>=(802*S)**d
    stack=[(0,top,0,S//2),(0,top,S//2,S)] if d==2 else [(0,top,0,0)]
    leaves=points=0
    w1=w2=S
    while stack:
        r,s,v,w=stack.pop()
        if b.ok(d,r,s,v,w):
            leaves+=1
            k,a,c=check_box(d,r,s,v,w)
            points+=k
            w1,w2=min(w1,a),min(w2,c)
        elif d==2 and v<S//2 and w-v>12*(s-r):
            t=(v+w)//2
            assert v<t<w
            stack.extend([(r,s,v,t),(r,s,t,w)])
        else:
            t=(r+s)//2
            assert r<t<s
            stack.extend([(r,t,v,w),(t,s,v,w)])
    print(d, leaves, points, w1, w2 if d in b.gain else '-',flush=True)
    return leaves,points

if __name__=='__main__':
    print('degree | accepted boxes | gap points | minimum slack B and C in trillionths')
    totals=[audit(d) for d in range(2,8)]
    b.gain[3]=204*S//1000
    b.M3=93*S//100
    totals.append(audit(3))
    print('Exact checks passed for',sum(n for n,p in totals),'boxes and',
          sum(p for n,p in totals),'gap points.')
    print('Logarithm inputs checked at 60-digit precision',check_log.cache_info().currsize)
```

### Four23Replay.py

```python
"""Reconstruct the adaptive branch schedule of Four23Degree.lean.

Usage: python -I Four23Replay.py [path/to/Four23Degree.lean]
No external data or third-party dependencies. The Lean checker does not
use Python output at run time. For every node, first try the relaxation
that merges outgoing sets there and thereafter. If a limit is exceeded,
retry each possible outgoing set separately and recurse.
"""
from collections import defaultdict
from fractions import Fraction
from functools import cache
from pathlib import Path
import re
import sys

if not __debug__:
    raise RuntimeError("Enable assertions.")

UNIT = 864
LIMITS = (0, UNIT*19//4, UNIT*535//96, UNIT*1207//216, UNIT*1183//216)
BITS = (1, 2, 4, 8)
EVEN = (0, 3, 5, 6, 9, 10, 12, 15)
ODD = (1, 2, 4, 7, 8, 11, 13, 14)
SPLIT = set()
LAYER = []
PEAK = [0]*5

@cache
def choices(p):
    result = []
    for v in EVEN[1:]:
        if v in p:
            continue
        if v in (5, 6, 9, 10, 12) and 3 not in p:
            continue
        if v in (6, 9, 10) and 5 not in p:
            continue
        row = tuple(v ^ b for b in BITS)
        k = {w: sum((w ^ b) in p for b in BITS) for w in row}
        pairs = []
        for mask in range(1, 16):
            g = tuple(w for i, w in enumerate(row) if mask & (8 >> i))
            d = len(g)
            if 2 * sum(k[w] for w in g) == sum(k.values()) + d*(d-1):
                pairs.append((g, set(row).difference(g), d))
        result.append((v, row, k, pairs))
    return result

def advance(row, k, m, h, group):
    u, t = m.copy(), h.copy()
    for w in row:
        price = max((y for _, r, _, y in group if w in r), default=0)
        may_close = any(w in g for g, _, _, _ in group)
        # A partial mean is multiplied by the number of terms it covers.
        t[w] = (k[w]*h[w] + UNIT + price + k[w]) // (k[w]+1) if price else 0
        u[w] = max(m[w] if may_close else 0, t[w])
    return u, t

def walk(p, f, m, h, mode):
    size = 1
    start = len(LAYER)
    if len(p) == 4 and mode == "verify":
        LAYER.append(0)
    if len(p) == 8:
        if mode == "verify":
            PEAK[4] = max(PEAK[4], max(h.values()))
        return max(h.values()) <= LIMITS[4], 1
    for v, row, k, pairs in choices(p):
        options = [(g, r, d, UNIT+(sum(m[w] for w in g)+d-1)//d)
                   for g, r, d in pairs if not set(f).intersection(r)]
        if not options:
            continue
        for g, _, d, y in options:
            if y > LIMITS[d] or any(h[w] > LIMITS[k[w]] for w in g):
                return False, 0
            if mode == "verify":
                PEAK[d] = max(PEAK[d], y)
                for w in g:
                    PEAK[k[w]] = max(PEAK[k[w]], h[w])
        key = p, f, v
        if mode == "find":
            ok, _ = walk(p+(v,), f, *advance(row, k, m, h, options), "merge")
            if ok:
                continue
            SPLIT.add(key)
        full = mode != "merge" and key in SPLIT
        for group in [[o] for o in options] if full else [options]:
            locked = group[0][0] + f if full else f
            ok, count = walk(p+(v,), locked, *advance(row, k, m, h, group), mode)
            if not ok:
                return False, 0
            size += count
    if len(p) == 4 and mode == "verify":
        LAYER[start] = size
    return True, size

def code(entries):
    return sum(w << (4*i) for i, w in enumerate(entries))

def main():
    initial = {w: UNIT if w in BITS else 0 for w in ODD}
    assert walk((0,), (), initial, initial, "find")[0]
    ok, count = walk((0,), (), initial, initial, "verify")
    assert ok and tuple(PEAK) == LIMITS
    cases = defaultdict(set)
    for p, f, v in SPLIT:
        cases[code(reversed(p+(v,)))].add(code(f))
    print("Split cases", len(SPLIT), "nodes", count, "layer three", len(LAYER))
    print("Maxima by degree", *(Fraction(x, UNIT) for x in PEAK))
    if len(sys.argv) > 1:
        source = Path(sys.argv[1]).read_text(encoding="utf-8")
        matches = re.findall(r"if a == (\d+) then \[([0-9, ]+)\]\.contains b", source)
        got = {int(row): set(map(int, f.split(","))) for row, f in matches}
        assert got == cases
        print("Schedule matches the Lean file.")
    else:
        for row, f in sorted(cases.items()):
            print("  if a ==", row, "then", str(sorted(f))+".contains b else")

if __name__ == "__main__":
    main()
```

### Four23A.lean

```lean
import Finish22

namespace Four23
open Facet21

/-- Amounts are measured in thousandths. The register stores an
upper bound on a mean, which can become a partial mean if the
current odd row is not finished. -/
abbrev M := ℕ → ℕ

def avg (a n : ℕ) := (a + (n - 1)) / n
def price (m : M) (g : List ℕ) := 1000 + avg ((g.map m).sum) g.length
def count (p : List ℕ) (w : ℕ) := (seen p w).length
def rows (p : List ℕ) (v : ℕ) :=
  let t := ((nbr v).map (count p)).sum
  (subs (nbr v)).filter fun g =>
    !g.isEmpty && decide (2 * (g.map (count p)).sum = t + g.length * (g.length-1))

def options (p f : List ℕ) (v : ℕ) :=
  (rows p v).filter fun g => (nbr v).all fun w => !(f.contains w) || g.contains w

def admitted (p f : List ℕ) (v : ℕ) (full : Bool) :=
  let l := options p f v
  if full then l.map (fun g => ([g], g ++ f)) else [(l,f)]

def best (m : M) (l : List (List ℕ)) :=
  (l.map (price m)).foldr max 0

def adjust (p : List ℕ) (v : ℕ) (m : M) (l : List (List ℕ)) : M :=
  fun w =>
    if w ∈ nbr v then
      let hold := if l.any (fun g => g.contains w) then m w else 0
      let r := l.filter (fun g => !(g.contains w))
      let k := count p w
      let add := if r.isEmpty then 0 else avg (k*m w + 1000 + best m r) (k+1)
      max hold add
    else m w

def scan (c d : ℕ) : ℕ → M → List ℕ → List ℕ → List ℕ → Bool
  | 0,m,_,_,_ => od.all fun w => decide (m w ≤ c)
  | n+1,m,f,p,t => t.all fun v => !(gate p v) ||
      (admitted p f v (decide (p.length ≤ d))).all fun q =>
        q.1.isEmpty || (decide (best m q.1 ≤ c) &&
        scan c d n (adjust p v m q.1) q.2 (v::p) (t.erase v))

def cert (c d : ℕ) := scan c d 7 initial.m [] [0] [3,5,6,9,10,12,15]

noncomputable section
variable {x : ℕ → Pt} {v w : ℕ} {p f : List ℕ} {m : M}

/-- A row with no processed incoming edge yet may grow. Otherwise
its mean is final. The list f records some of the rows known to be
final, so it can be used to prune candidate choices. -/
def Ready (x : ℕ → Pt) (p f : List ℕ) (m : M) : Prop :=
  ∀ w ∈ od, (seen p w ⊆ dest x w →
    w ∉ f ∧ 1000 * cost x (seen p w) ≤ (count p w : ℝ) * m w) ∧
    (¬seen p w ⊆ dest x w → 1000 * (x w).e ≤ m w)

theorem start (hx : Basic x) : Ready x [0] [] initial.m := by
  intro w hw
  have c : w ∈ nbr 0 ↔ 0 ∈ nbr w :=
    ⟨fun h => (ev_adj _ (by decide : 0 ∈ ev) _ h).2,fun h => (od_adj _ hw _ h).2⟩
  by_cases h : w ∈ nbr 0
  · have i := c.mp h
    have f : 0 ∈ dest x w := by
      obtain ⟨a,ha⟩ := List.length_pos_iff_exists_mem.mp
        (List.length_pos_iff.mpr (hx.live w (od_lt _ hw) (od_ne _ hw)))
      obtain ⟨ha',r⟩ := List.mem_filter.mp ha
      have t : (x w).r < (x a).r := of_decide_eq_true r
      refine List.mem_filter.mpr ⟨i,decide_eq_true ?_⟩
      rcases List.mem_cons.mp (show a ∈ 0::[3,5,6,9,10,12,15] from (od_adj _ hw _ ha').1) with rfl|ha
      · exact t
      exact t.trans (hx.high a ha)
    simp [count,seen,h,initial,i,cost,hx.stop,f]
  simp [count,seen,h,cost]

theorem done_odd (hx : Basic x) (hp : p.Nodup) (hs : Ready x p f m)
    (hw : w ∈ od) (all : dest x w ⊆ p) : 1000 * (x w).e ≤ m w := by
  by_cases sub : seen p w ⊆ dest x w
  · have h := ((hs w hw).1 sub).2
    have perm : (seen p w).Perm (dest x w) := by
      apply (List.perm_ext_iff_of_nodup (hp.filter _) ((odd_nd w hw).filter _)).mpr
      intro v
      exact ⟨fun hv => sub hv,fun hv => List.mem_filter.mpr
        ⟨all hv,decide_eq_true (od_adj w hw v (List.mem_filter.mp hv).1).2⟩⟩
    have c : cost x (seen p w) = cost x (dest x w) := (perm.map _).sum_eq
    rw [count,perm.length_eq,c,← hx.bell w (od_lt w hw)] at h
    have pos := List.length_pos_iff.mpr (hx.live w (od_lt w hw) (od_ne w hw))
    apply le_of_mul_le_mul_left _ (show (0:ℝ) < (dest x w).length by exact_mod_cast pos)
    linarith only [h]
  exact (hs w hw).2 sub

theorem avg_upper {d : ℕ} (n : ℕ) (hd : 0 < d) :
    (n : ℝ) ≤ (d : ℝ) * (avg n d : ℝ) := by
  have h : n + (d-1) < (avg n d + 1) * d :=
    (Nat.div_lt_iff_lt_mul hd).mp (Nat.lt_succ_self _)
  rw [Nat.add_mul, Nat.one_mul, mul_comm] at h
  exact_mod_cast (show n ≤ d * avg n d by omega)

theorem price_bound (hx : Basic x) (hv : v ∈ ev) (hn : v ≠ 0)
    (hm : ∀ a ∈ dest x v, 1000 * (x a).e ≤ m a) :
    1000 * (x v).e ≤ price m (dest x v) := by
  have pos := List.length_pos_iff.mpr (hx.live _ (ev_lt _ hv) hn)
  have q := avg_upper (((dest x v).map m).sum) pos
  have z := summed ⟨id,m⟩ (dest x v) hm
  dsimp only at z
  rw [← hx.bell v (ev_lt _ hv)] at z
  apply le_of_mul_le_mul_left _ (show (0:ℝ) < (dest x v).length by exact_mod_cast pos)
  unfold price
  simp only [Nat.cast_add,Nat.cast_ofNat]
  linarith only [z,q]

theorem incoming (hw : w ∈ nbr v) {l : List (List ℕ)} {g : List ℕ}
    (hg : g ∈ l) (hn : w ∉ g) :
    (count p w : ℝ) * m w + 1000 + price m g ≤
      (count (v::p) w : ℝ) * adjust p v m l w := by
  let r := l.filter fun z => !(z.contains w)
  have mem : g ∈ r := List.mem_filter.mpr ⟨hg,by simp [hn]⟩
  have nonempty : r.isEmpty = false := by
    cases e : r with
    | nil => rw [e] at mem; simp at mem
    | cons => rfl
  have le : price m g ≤ best m r := maxmem (List.mem_map.mpr ⟨_,mem,rfl⟩)
  have h : count p w * m w + 1000 + price m g ≤ count p w * m w + 1000 + best m r :=
    Nat.add_le_add_left le _
  have a := (Nat.cast_le (α := ℝ)).mpr h
  have b := avg_upper (count p w * m w + 1000 + best m r) (show 0 < count p w + 1 by omega)
  have z : avg (count p w * m w + 1000 + best m r) (count p w + 1) ≤ adjust p v m l w := by
    simp only [adjust,if_pos hw]
    change _ ≤ max _ (if r.isEmpty then 0 else _)
    rw [nonempty]
    exact le_max_right _ _
  have c : count (v::p) w = count p w + 1 := by simp [count,seen,hw]
  rw [c]
  have r' := a.trans (b.trans (mul_le_mul_of_nonneg_left (Nat.cast_le.mpr z) (by positivity)))
  simpa only [Nat.cast_add,Nat.cast_mul,Nat.cast_ofNat] using r'

theorem carry (hx : Basic x) (hv : v ∈ ev) (hn : v ≠ 0) (hp : p.Nodup)
    (sub : p ⊆ ev) (order : ∀ u ∈ ev, u ∈ p ↔ (x v).r < (x u).r)
    (hs : Ready x p f m) (full : Bool) :
    ∃ q ∈ admitted p f v full, q.1 ≠ [] ∧
      1000 * (x v).e ≤ best m q.1 ∧ Ready x (v::p) q.2 (adjust p v m q.1) := by
  have hk (w : ℕ) (hw : w ∈ nbr v) :
      count p w = ((nbr w).filter fun u => decide ((x v).r < (x u).r)).length := by
    have odd := (ev_adj _ hv _ hw).1
    unfold count
    apply List.Perm.length_eq
    apply (List.perm_ext_iff_of_nodup (hp.filter _) ((odd_nd w odd).filter _)).mpr
    intro u
    simp only [List.mem_filter,decide_eq_true_eq]
    constructor
    · rintro ⟨hu,h⟩
      exact ⟨(ev_adj u (sub hu) w h).2,(order u (sub hu)).mp hu⟩
    rintro ⟨hu,h⟩
    have e := od_adj w odd u hu
    exact ⟨(order u e.1).mpr h,e.2⟩
  have doneW (w : ℕ) (hw : w ∈ dest x v) : 1000 * (x w).e ≤ m w := by
    have odd := (ev_adj _ hv _ (List.mem_filter.mp hw).1).1
    apply done_odd hx hp hs odd
    intro u hu
    apply (order u (od_adj _ odd _ (List.mem_filter.mp hu).1).1).mpr
    exact lt_trans (of_decide_eq_true (List.mem_filter.mp hw).2)
      (of_decide_eq_true (List.mem_filter.mp hu).2)
  have incomingW (w : ℕ) (hw : w ∈ nbr v) (d : w ∉ dest x v) :
      v ∈ dest x w ∧ seen p w ⊆ dest x w := by
    have odd := (ev_adj _ hv _ hw).1
    have nr : (x v).r ≠ (x w).r := fun e =>
      disj _ hv _ odd (hx.inj _ (ev_lt _ hv) _ (od_lt _ odd) e)
    have le : ¬ (x v).r < (x w).r := fun e =>
      d (List.mem_filter.mpr ⟨hw, decide_eq_true e⟩)
    have lt : (x w).r < (x v).r := by omega
    refine ⟨List.mem_filter.mpr ⟨(ev_adj _ hv _ hw).2,decide_eq_true lt⟩,?_⟩
    intro a ha
    obtain ⟨ha,hw'⟩ := List.mem_filter.mp ha
    exact List.mem_filter.mpr ⟨(ev_adj a (sub ha) w (of_decide_eq_true hw')).2,
      decide_eq_true (lt.trans ((order a (sub ha)).mp ha))⟩
  have legal : dest x v ∈ options p f v := by
    apply List.mem_filter.mpr
    constructor
    · refine List.mem_filter.mpr ⟨submem (fun w => decide ((x v).r < (x w).r)) (nbr v),?_⟩
      simp [hx.live v (ev_lt v hv) hn,split_sum hx hv hk]
    apply List.all_eq_true.mpr
    intro w hw
    by_cases d : w ∈ dest x v
    · simp [d]
    have out := ((hs w (ev_adj _ hv _ hw).1).1 (incomingW w hw d).2).1
    simp [out]
  have choice : ∃ q ∈ admitted p f v full, dest x v ∈ q.1 ∧ q.2 ⊆ dest x v ++ f := by
    cases full
    · exact ⟨_,List.mem_singleton_self _,legal,fun _ h => List.mem_append_right _ h⟩
    · exact ⟨_,List.mem_map.mpr ⟨_,legal,rfl⟩,List.mem_singleton_self _,List.Subset.refl _⟩
  obtain ⟨⟨l,t⟩,hq,hg,ht⟩ := choice
  change dest x v ∈ l at hg
  change t ⊆ dest x v ++ f at ht
  have b := price_bound hx hv hn doneW
  have hi : price m (dest x v) ≤ best m l := maxmem (List.mem_map.mpr ⟨_,hg,rfl⟩)
  refine ⟨_,hq,List.ne_nil_of_mem hg,b.trans (Nat.cast_le.mpr hi),?_⟩
  intro w hw
  by_cases i : w ∈ nbr v
  · have se : seen (v::p) w = v::seen p w := by simp [seen,i]
    by_cases d : w ∈ dest x v
    · have opp : v ∉ dest x w := fun h =>
        (of_decide_eq_true (List.mem_filter.mp d).2).not_gt
          (of_decide_eq_true (List.mem_filter.mp h).2)
      have a : l.any (fun g => g.contains w) = true :=
        List.any_eq_true.mpr ⟨_,hg,by simp [d]⟩
      have mono : m w ≤ adjust p v m l w := by
        simp only [adjust,if_pos i,a,if_true]
        exact le_max_left _ _
      exact ⟨fun s => False.elim (opp (s (by rw [se];simp))),
        fun _ => (doneW w d).trans (Nat.cast_le.mpr mono)⟩
    obtain ⟨vw,prior⟩ := incomingW w i d
    have all : seen (v::p) w ⊆ dest x w := by
      rw [se]
      exact List.cons_subset.mpr ⟨vw,prior⟩
    obtain ⟨no,small⟩ := (hs w hw).1 prior
    have fresh : w ∉ t := fun h => Or.elim (List.mem_append.mp (ht h)) d no
    refine ⟨fun _ => ⟨fresh,?_⟩,fun h => False.elim (h all)⟩
    have z : cost x (seen (v::p) w) = 1 + (x v).e + cost x (seen p w) := by simp [se,cost]
    rw [z]
    change _ ≤ _ * (adjust p v m l w : ℝ)
    linarith only [b,small,incoming (p := p) (m := m) i hg d]
  have nw : w ∉ dest x v := fun d => i (List.mem_filter.mp d).1
  have z : seen (v::p) w = seen p w := by simp [seen,i]
  change (_ → _ ∧ _ ≤ _ * (adjust p v m l w : ℝ)) ∧ _
  simp only [count,z,adjust,if_neg i]
  refine ⟨fun s => ⟨?_,((hs w hw).1 s).2⟩,(hs w hw).2⟩
  exact fun h => Or.elim (List.mem_append.mp (ht h)) nw ((hs w hw).1 s).1

theorem bound_all (hx : Basic x) (l : List ℕ) {n : ℕ} {c d : ℕ} {m : M} {f : List ℕ} {p t : List ℕ}
    (zero : 0 ∈ p)
    (hs : Ready x p f m)
    (cover : (p ++ l).Perm ev)
    (cross : ∀ a ∈ l, ∀ b ∈ p, (x a).r < (x b).r)
    (sorted : l.Pairwise fun a b => (x b).r < (x a).r)
    (valid : Allowed p l)
    (perm : l.Perm t)
    (len : n = l.length)
    (run : scan c d n m f p t = true) :
    (∀ v ∈ l, 1000 * (x v).e ≤ (c : ℝ)) ∧ (∀ w ∈ od, 1000 * (x w).e ≤ (c : ℝ)) := by
  induction l generalizing n m f p t with
  | nil =>
    rw [List.append_nil] at cover
    have np := (show ev.Nodup by decide).perm cover.symm
    refine ⟨by simp, ?_⟩
    intro w hw
    have sub : dest x w ⊆ p := by
      intro v hv
      exact cover.mem_iff.mpr (od_adj _ hw _ (List.mem_filter.mp hv).1).1
    rw [len,List.length_nil,scan] at run
    exact (done_odd hx np hs hw sub).trans (Nat.cast_le.mpr (of_decide_eq_true (List.all_eq_true.mp run w hw)))
  | cons v l ih =>
    obtain ⟨hv,rest⟩ := List.cons_perm_iff_perm_erase.mp perm
    obtain ⟨first,later⟩ := List.pairwise_cons.mp sorted
    have vp : v ∈ ev := cover.mem_iff.mp (List.mem_append_right _ (List.mem_cons_self ..))
    have sub : p ⊆ ev := fun _ h => cover.mem_iff.mp (List.mem_append_left _ h)
    have nd : p.Nodup := (List.nodup_append.mp
      ((show ev.Nodup by decide).perm cover.symm)).1
    have after : ∀ u ∈ ev, u ∈ p ↔ (x v).r < (x u).r := by
      intro u hu
      refine ⟨cross v (by simp) u,fun high => ?_⟩
      rcases List.mem_append.mp (cover.mem_iff.mpr hu) with h|h
      · exact h
      rcases List.mem_cons.mp h with rfl|h
      · exact False.elim ((lt_irrefl _) high)
      exact False.elim ((first u h).not_gt high)
    rw [Allowed] at valid
    have yes : gate p v = true := decide_eq_true valid.1
    rw [len,List.length_cons,scan] at run
    have r := List.all_eq_true.mp run v hv
    simp only [yes,Bool.not_true,Bool.false_or] at r
    have hn : v ≠ 0 := by
      intro eq
      subst v
      exact (lt_irrefl _ ((after _ (by decide)).mp zero))
    obtain ⟨q,hq,ne,one,hs'⟩ := carry hx vp hn nd sub after hs (decide (p.length ≤ d))
    have z := List.all_eq_true.mp r q hq
    simp [ne] at z
    have cross' : ∀ a ∈ l, ∀ b ∈ v::p, (x a).r < (x b).r := by
      intro a ha b hb
      rcases List.mem_cons.mp hb with rfl|hb
      · exact first a ha
      exact cross a (List.mem_cons_of_mem _ ha) b hb
    obtain ⟨even,odd⟩ := ih (List.mem_cons_of_mem _ zero) hs' (List.perm_middle.symm.trans cover) cross' later valid.2 rest rfl z.2
    refine ⟨?_,odd⟩
    intro u hu
    rcases List.mem_cons.mp hu with rfl|hu
    · exact one.trans (Nat.cast_le.mpr z.1)
    exact even u hu

theorem labelled {c d : ℕ} (cert : cert c d = true) (hx : Basic x) (i : ℕ) (hi : i < 16) :
    (x i).e ≤ ((c : ℝ)/1000:ℝ) := by
  obtain ⟨l,all,sort,ok⟩ := ordered hx
  obtain ⟨a,b⟩ := List.pairwise_cons.mp sort
  have cross : ∀ u ∈ l, ∀ v ∈ [0], (x u).r < (x v).r := by
    intro u hu v hv
    rw [List.mem_singleton.mp hv]
    exact a u hu
  have perm : l.Perm [3,5,6,9,10,12,15] := (List.perm_cons 0).mp all
  have len : 7 = l.length := perm.length_eq.symm
  obtain ⟨e,o⟩ := bound_all hx l (by simp : 0 ∈ [0]) (start hx) all cross b ok perm len cert
  have cases_i : i ∈ ev ∨ i ∈ od := by
    interval_cases i <;> decide
  have h : 1000 * (x i).e ≤ (c : ℝ) := by
    rcases cases_i with h|h
    · rcases List.mem_cons.mp (all.mem_iff.mpr h) with rfl|h
      · rw [hx.stop,mul_zero]
        positivity
      exact e _ h
    exact o _ h
  linarith only [h]

open Finset Bio.RandomEdgeAUSO SuffixAUSO Facet21.Geometry

theorem four_of_cert {c d : ℕ} (h : cert c d = true) (O : AUSO 4) (v : Cube 4) :
    expSteps O v ≤ c/1000 := by
  classical
  obtain ⟨p,_,hp⟩ := exists_max_image univ (score O) ⟨Equiv.refl _,mem_univ _⟩
  have best (q) := hp q (mem_univ _)
  have base : Basic (points O p) := by
    refine ⟨rank_inj O p,?_,live O p,fun i _ => bell O p i,
      fun i _ => rect O p i,high O p,mid O p best,low O p best⟩
    change expSteps O (vertex O p 0) = 0
    rw [vertex_zero]
    exact expSteps_eq_zero_of_card_zero O ((card_outIdx_eq_zero_iff O _).mpr rfl)
  obtain ⟨i,hi,eq⟩ := covers O p v
  rw [eq]
  exact labelled h base i hi

end

end Four23
#print axioms Four23.four_of_cert

namespace Four23

set_option maxHeartbeats 100000000 in
set_option maxRecDepth 8000 in
theorem table : cert 6029 1 = true := by decide +kernel

open Bio.RandomEdgeAUSO
theorem four (O : AUSO 4) (v : Cube 4) : expSteps O v ≤ 6029/1000 :=
  four_of_cert table O v

end Four23

#print axioms Four23.four
```

### Stage23.lean

```lean
import Four23A

namespace Stages23
open Finset Real SuffixAUSO Bio.RandomEdgeAUSO ReverseOrder SiblingWalk BlockBudget Nested159
noncomputable section
variable {n : ℕ} {O : AUSO n} {B : Finset (Cube n)} {J : ℝ → ℝ → ℝ}

def base (m : ℕ) : ℝ :=
  if m = 9 then 1581/1000 else if m = 10 then 1566/1000 else 158584/100000

def budget : ℕ → ℝ
  | 6 => -(159/100) + 55/1000
  | 7 => -(167/100)
  | 8 => -(95/100)
  | _ => 5583/10000

def launch (m s : ℕ) :=
  opening s - (if m ≤ 8 then
    if s = 3 then (if m = 6 then 204/1000 else 234/1000) else
    if s = 4 then 233/1000 else if s = 5 then 96/1000 else 0
    else 0)

set_option maxHeartbeats 20000000 in
theorem bill (m s : ℕ) (hl : 6 ≤ m) (hu : m ≤ 10) (lo : 1 ≤ s) (hi : s ≤ m) :
    budget m + (binSum fee m 0 - binSum fee m s) + launch m s ≤
      log 2 * (base m ^ m - 1) := by
  have hlog : (693147180:ℝ)/1000000000 ≤ log 2 := by linarith only [log_two_gt_d9]
  refine le_trans ?_ (mul_le_mul_of_nonneg_right hlog
    (sub_nonneg.mpr (one_le_pow₀ (by unfold base; split_ifs <;> norm_num))))
  interval_cases m <;> interval_cases s <;>
    norm_num [base,budget,launch,opening,binSum,sum_range_succ,fee,Nat.choose]

def correction (O : AUSO n) (J : ℝ → ℝ → ℝ) (A : Finset (Cube n)) :=
  if n ≤ 8 then
    J (gap O A) (log (total O A) - (if n = 6 then 74/10 else if n = 7 then 1365/100 else 22))
  else 0

def potential (O : AUSO n) (P : ℝ → ℝ) (J : ℝ → ℝ → ℝ) (A : Finset (Cube n)) :=
  phi O P A + correction O J A

/-- In dimensions six to eight B is the extended suffix containing
all singleton labels. J is the supplementary function of gap and time. -/
structure Data (O : AUSO n) (P : ℝ → ℝ) (J : ℝ → ℝ → ℝ) (B : Finset (Cube n)) : Prop where
  closed : Closed O B
  sink : globalSink O ∈ B
  peak : ∀ x ∈ B, expSteps O x ≤ base n ^ n
  initialBlock : potential O P J B ≤ budget n + ∑ u ∈ B, fee (degree O u)
  step : ∀ A, B ⊆ A → Closed O A → ∀ y, Ready O A y → degree O y < n →
    potential O P J (insert y A) ≤ potential O P J A + fee (degree O y)
  start : ∀ A, B ⊆ A → Closed O A → ∀ x, Ready O A x →
    base n ^ n < expSteps O x →
    log (weight O x / total O A) - log 2 - P (gap O A) - correction O J A ≤
      launch n (degree O x)

theorem reach {P : ℝ → ℝ} (z : Data O P J B) (x : Cube n) (hx : x ∉ B) :
    ∃ A, B ⊆ A ∧ Closed O A ∧ Ready O A x ∧
      potential O P J A ≤ budget n + ∑ u ∈ A, fee (degree O u) := by
  classical
  let T := univ.filter fun A : Finset (Cube n) =>
    B ⊆ A ∧ Closed O A ∧ x ∉ A ∧ potential O P J A ≤ budget n + ∑ u ∈ A, fee (degree O u)
  obtain ⟨A,hA,high⟩ := exists_max_image T Finset.card
    ⟨B,mem_filter.mpr ⟨mem_univ _,Subset.rfl,z.closed,hx,z.initialBlock⟩⟩
  obtain ⟨sub,c,e,b⟩ := (mem_filter.mp hA).2
  obtain ⟨y,_,r⟩ := exists_ready (O := O) (S := univ)
    (fun _ _ _ _ => mem_univ _) (B := A) (fun h => e (h (mem_univ x)))
  by_cases he : y = x
  · subst y
    exact ⟨A,sub,c,r,b⟩
  have ex : x ∉ insert y A := by simp [Ne.symm he,e]
  have cl := add_ready c r
  have small : degree O y < n := by
    have nt := no_superset cl ex y (mem_insert_self _ _)
    have lt : outIdx O y ⊂ univ :=
      ⟨subset_univ _,fun hu => nt ((subset_univ _).trans hu)⟩
    exact (card_lt_card lt).trans_eq (by rw [card_univ,Fintype.card_fin])
  have good : insert y A ∈ T := by
    refine mem_filter.mpr ⟨mem_univ _,sub.trans (subset_insert _ _),cl,ex,?_⟩
    rw [sum_insert r.1]
    linarith only [b,z.step A sub c y r small]
  have := high _ good
  rw [card_insert_of_notMem r.1] at this
  omega

theorem certificate {P : ℝ → ℝ} (z : Data O P J B) (hl : 6 ≤ n) (hu : n ≤ 10)
    (x : Cube n) : expSteps O x ≤ base n ^ n := by
  by_cases hx : x ∈ B
  · exact z.peak x hx
  obtain ⟨A,sub,c,r,b⟩ := reach z x hx
  have hd : 1 ≤ degree O x := by
    apply Nat.pos_of_ne_zero
    intro he
    exact hx (((card_outIdx_eq_zero_iff O x).mp he).symm ▸ z.sink)
  have lim : degree O x ≤ n := (card_le_univ _).trans_eq (Fintype.card_fin n)
  have hw : 0 < total O A := by
    exact sum_pos (fun _ _ => exp_pos _) ⟨globalSink O, sub z.sink⟩
  by_contra! high
  have st := z.start A sub c x r high
  rw [weight,log_div (exp_pos _).ne' hw.ne',log_exp] at st
  have cost := charge c r.1
  have ht := bill n (degree O x) hl hu hd lim
  apply (not_le_of_gt high)
  unfold potential phi at b
  apply le_of_mul_le_mul_left _ (log_pos (by norm_num : (1:ℝ) < 2))
  linarith only [b,cost,ht,st,show 0 ≤ 1.1 / total O A by positivity]

end
end Stages23

#print axioms Stages23.bill
#print axioms Stages23.certificate


namespace Range23
open Bio.RandomEdgeAUSO Real SuffixAUSO

theorem growth (n : ℕ) (hn : 11 ≤ n) :
    log 2 * exp 2 / 5 * ((n:ℝ)+199/200) * (5/4:ℝ)^n ≤ (158584/100000:ℝ)^n := by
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
    have a : ((n:ℝ)+1+199/200)*(5/4) ≤ ((n:ℝ)+199/200)*(158584/100000) := by
      linarith only [nh]
    linarith only [mul_le_mul_of_nonneg_left a
      (show (0:ℝ) ≤ log 2 * exp 2 / 5 * (5/4:ℝ)^n by positivity)]


theorem outside {n : ℕ} (O : AUSO n) (x : Cube n) (r : n ≤ 4 ∨ 11 ≤ n) :
    expSteps O x ≤ (158584/100000:ℝ)^n := by
  rcases r with h|h
  · interval_cases n
    · exact (expSteps_le_pow_sub_one O x).trans (by norm_num)
    · exact (expSteps_le_pow_sub_one O x).trans (by norm_num)
    · exact (Three22.square O x).trans (by norm_num)
    · exact (Three22.three O x).trans (by norm_num)
    exact (Four23.four O x).trans (by norm_num)
  exact (TiltNumbers.all_dimensions O x).trans (growth n h)

theorem reduce
    (finite : ∀ m : ℕ, 5 ≤ m → m ≤ 10 → ∀ (P : AUSO m) (v : Cube m),
      expSteps P v ≤ (158584/100000:ℝ)^m)
    {n : ℕ} (O : AUSO n) (x : Cube n) : expSteps O x ≤ (158584/100000:ℝ)^n := by
  by_cases h : n ≤ 4 ∨ 11 ≤ n
  · exact outside O x h
  exact finite n (by omega) (by omega) O x

end Range23

#print axioms Range23.outside
#print axioms Range23.reduce


namespace Stages23
open Finset Real SuffixAUSO Bio.RandomEdgeAUSO ReverseOrder SiblingWalk BlockBudget Nested159
noncomputable section
variable {n : ℕ}

theorem combine
    (five : Five22.checkTable 9994 Five22.build = true)
    (middle : ∀ m : ℕ, 6 ≤ m → m ≤ 10 → ∀ Q : AUSO m, ∃ P J A, Data Q P J A)
    (O : AUSO n) (x : Cube n) : expSteps O x ≤ (158584/100000:ℝ)^n := by
  refine Range23.reduce ?_ O x
  intro m hl hu Q u
  by_cases hm : m = 5
  · subst m
    exact ((Five22.five five Q u).1).trans (by norm_num)
  obtain ⟨_,_,_,z⟩ := middle m (by omega) hu Q
  refine (certificate z (by omega) hu u).trans (pow_le_pow_left₀ ?_ ?_ _)
  · unfold base; split_ifs <;> norm_num
  · unfold base; split_ifs <;> norm_num

theorem eleven (O : AUSO 11) (x : Cube 11) : expSteps O x ≤ 141 := by
  let θ := log (1+2/5)
  let t : ℝ := 2/5
  have hp := TiltNumbers.admissible t le_rfl
  have ht : 0 ≤ TiltEdge.slope t := by linarith only [hp]
  have hu : TiltEdge.slope t ≤ 61589/100000 := by
    unfold TiltEdge.slope TiltEdge.gain t
    linarith only [log_two_lt_d9]
  have hl : 3209/10000 ≤ θ - TiltEdge.loss t := by
    unfold θ TiltEdge.loss TiltEdge.gain t
    linarith only [EarlierCutoff.log_lower_cubic (2/5) (by norm_num)]
  have h := OrderFilter.by_degree O x θ t (by unfold t; norm_num) le_rfl hp
  rw [show exp θ = (1:ℝ)+2/5 by unfold θ; rw [exp_log (by norm_num)]] at h
  have discard (d : ℕ) : 0 ≤ exp 1 * OrderFilter.missed 11 d ((1+2/5)/4) + TiltFlow.opening d := by
    apply add_nonneg
    · unfold OrderFilter.missed
      exact mul_nonneg (exp_pos _).le (mul_nonneg (by positivity)
        (sub_nonneg.mpr (one_le_pow₀ (by norm_num))))
    unfold TiltFlow.opening
    split_ifs <;> norm_num
  have e1 : exp 1 ≤ 2.7183 := by linarith only [exp_one_lt_d9]
  have e3 : 1/6*(exp 1)^3 ≤ 3.348 := by
    linarith only [pow_le_pow_left₀ (exp_pos _).le e1 3]
  have hB : OrderFilter.budgetAt 11 ((1+2/5)/4) ≤ 731/10 := by
    unfold OrderFilter.budgetAt
    refine le_trans (add_le_add (add_le_add (mul_le_mul_of_nonneg_right e1
      (by norm_num)) le_rfl) (mul_le_mul_of_nonneg_right e3 (by norm_num))) ?_
    norm_num
  apply le_of_mul_le_mul_left _ (show (0:ℝ) < 3209/10000 by norm_num)
  refine le_trans (mul_le_mul_of_nonneg_right hl (expSteps_nonneg O x)) (h.trans ?_)
  refine le_trans (mul_le_mul_of_nonneg_left
    ((sub_le_self _ (discard _)).trans hB) ht) ?_
  linarith only [hu]

theorem after_twelve (n : ℕ) (hn : 12 ≤ n) :
    1 + log 2 * exp 2 / 5 * ((n:ℝ)+199/200) * (5/4:ℝ)^n ≤ (15127/10000:ℝ)^(n+1) := by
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
    rw [pow_succ (5/4:ℝ),pow_succ (15127/10000:ℝ) (n+1)]
    refine le_trans ?_ (mul_le_mul_of_nonneg_right ih (by norm_num))
    push_cast
    have a : ((n:ℝ)+1+199/200)*(5/4) ≤ ((n:ℝ)+199/200)*(15127/10000) := by
      linarith only [en]
    linarith only [mul_le_mul_of_nonneg_left a
      (show (0:ℝ) ≤ log 2 * exp 2 / 5 * (5/4:ℝ)^n by positivity)]

/-- The first move is forced. In the remaining facet use the sharper
bounds in dimensions nine through eleven before entering the asymptotic range. -/
theorem one
    (five : Five22.checkTable 9994 Five22.build = true)
    (middle : ∀ m : ℕ, 6 ≤ m → m ≤ 10 → ∀ Q : AUSO m, ∃ P J A, Data Q P J A)
    (O : AUSO n) (x : Cube n) (h : (outIdx O x).card = 1) :
    expSteps O x ≤ (15127/10000:ℝ)^n := by
  cases n with
  | zero =>
    have hu := (Finset.card_le_univ (outIdx O x)).trans_eq (Fintype.card_fin 0)
    omega
  | succ n =>
    obtain ⟨P,v,e⟩ := FacetWalk.reduce O x h
    rw [e]
    by_cases hl : n ≤ 1
    · refine (add_le_add (le_refl (1:ℝ)) (expSteps_le_pow_sub_one P v)).trans ?_
      interval_cases n <;> norm_num
    by_cases ht : n = 2
    · subst n
      exact (add_le_add (le_refl (1:ℝ)) (Three22.square P v)).trans (by norm_num)
    by_cases hm : n ≤ 5
    · have low : 3 ≤ n := by omega
      refine (add_le_add (le_refl (1:ℝ)) (combine five middle P v)).trans ?_
      interval_cases n <;> norm_num
    by_cases hu : n ≤ 10
    · have lo : 6 ≤ n := by omega
      obtain ⟨_,_,_,z⟩ := middle n lo hu P
      refine (add_le_add (le_refl (1:ℝ)) (certificate z lo hu v)).trans ?_
      interval_cases n <;> norm_num [base]
    by_cases h11 : n = 11
    · subst n
      exact (add_le_add (le_refl (1:ℝ)) (eleven P v)).trans (by norm_num)
    exact (add_le_add (le_refl (1:ℝ)) (TiltNumbers.all_dimensions P v)).trans
      (after_twelve n (by omega))

end
end Stages23

#print axioms Stages23.combine
#print axioms Stages23.one
```

### Witness23.lean

```lean
import Finish22

namespace PairCriterion23
open Bio.RandomEdgeAUSO SuffixAUSO Finset

/-- Two different vertices cannot both be sinks in a common face if,
in a direction on which they differ, one has an outgoing edge.
Existence follows by maximizing the rank on that face. -/
theorem faces {n : ℕ} (r : Cube n → ℕ) (e : Cube n → Fin n → Bool)
    (mono : ∀ v i, e v i = true → r v < r (flipAt v i))
    (sep : ∀ v w, (∀ i, v i = w i) ∨
       ∃ i, v i ≠ w i ∧ (e v i = true ∨ e w i = true))
    (p : Fin n → Option Bool) : ∃! v, IsSinkIn e p v := by
  classical
  let S := univ.filter (fun v : Cube n => ∀ i b, p i = some b → v i = b)
  have ex : S.Nonempty := by
    refine ⟨fun i => (p i).getD false,mem_filter.mpr ⟨mem_univ _,?_⟩⟩
    intro i b h
    simp [h]
  obtain ⟨v,hv,hmax⟩ := exists_max_image S r ex
  have a := (mem_filter.mp hv).2
  have b (i) (hi : p i = none) : e v i = false := by
    have t : flipAt v i ∈ S := by
      refine mem_filter.mpr ⟨mem_univ _,?_⟩
      intro j c hc
      have ne : j ≠ i := by rintro rfl; simp [hi] at hc
      rw [flipAt_ne_coord v ne]
      exact a j c hc
    cases he : e v i
    · rfl
    exact False.elim (not_lt_of_ge (hmax _ t) (mono v i he))
  refine ⟨v,⟨a,b⟩,?_⟩
  intro w hw
  rcases sep w v with same|⟨i,ne,h⟩
  · exact funext same
  cases hi : p i with
  | some c => exact False.elim (ne ((hw.1 i c hi).trans (a i c hi).symm))
  | none => simp [hw.2 i hi,b i hi] at h

end PairCriterion23

/- A concrete extremal walk on four coordinates. Number a vertex using
binary place values 1,2,4,8. The height increases toward the sink 0. -/
namespace Witness23
open Bio.RandomEdgeAUSO SuffixAUSO

def vertex (n : ℕ) : Cube 4 := fun i => n.testBit i.val
def height (v : Cube 4) : ℕ :=
  (if v 3 then (if v 2 then (if v 1 then (if v 0 then 9 else 6) else (if v 0 then 12 else 13)) else (if v 1 then (if v 0 then 10 else 5) else (if v 0 then 11 else 14)))
   else (if v 2 then (if v 1 then (if v 0 then 2 else 3) else (if v 0 then 0 else 1)) else (if v 1 then (if v 0 then 7 else 4) else (if v 0 then 8 else 15))))

def edge (v : Cube 4) (i : Fin 4) := decide (height v < height (flipAt v i))

set_option maxHeartbeats 12000000 in
def exampleCube : AUSO 4 where
  orient := edge
  consistent := by decide +kernel
  rank := height
  rank_lt := by decide +kernel
  rank_mono := fun _ _ h => of_decide_eq_true h
  face_unique_sink := PairCriterion23.faces height edge
    (fun _ _ h => of_decide_eq_true h) (by decide +kernel)

set_option maxHeartbeats 7000000 in
theorem attained : expSteps exampleCube (vertex 7) = 1207/216 := by
  have h0 : expSteps exampleCube (vertex 0) = 0 :=
    expSteps_eq_zero_of_card_zero exampleCube (by decide +kernel)
  have h8 : expSteps exampleCube (vertex 8) = 1 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 8) = {3} by decide +kernel]
    norm_num [show flipAt (vertex 8) 3 = vertex 0 by decide +kernel,
      h0]
  have h12 : expSteps exampleCube (vertex 12) = 2 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 12) = {2} by decide +kernel]
    norm_num [show flipAt (vertex 12) 2 = vertex 8 by decide +kernel,
      h8]
  have h13 : expSteps exampleCube (vertex 13) = 3 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 13) = {0} by decide +kernel]
    norm_num [show flipAt (vertex 13) 0 = vertex 12 by decide +kernel,
      h12]
  have h9 : expSteps exampleCube (vertex 9) = 3 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 9) = {0, 2} by decide +kernel]
    norm_num [show (0 : Fin 4) ≠ 2 by decide,
      show flipAt (vertex 9) 0 = vertex 8 by decide +kernel,
      show flipAt (vertex 9) 2 = vertex 13 by decide +kernel,
      h8,
      h13]
  have h11 : expSteps exampleCube (vertex 11) = 4 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 11) = {1} by decide +kernel]
    norm_num [show flipAt (vertex 11) 1 = vertex 9 by decide +kernel,
      h9]
  have h15 : expSteps exampleCube (vertex 15) = 9/2 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 15) = {1, 2} by decide +kernel]
    norm_num [show (1 : Fin 4) ≠ 2 by decide,
      show flipAt (vertex 15) 1 = vertex 13 by decide +kernel,
      show flipAt (vertex 15) 2 = vertex 11 by decide +kernel,
      h13,
      h11]
  have h1 : expSteps exampleCube (vertex 1) = 5/2 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 1) = {0, 3} by decide +kernel]
    norm_num [show (0 : Fin 4) ≠ 3 by decide,
      show flipAt (vertex 1) 0 = vertex 0 by decide +kernel,
      show flipAt (vertex 1) 3 = vertex 9 by decide +kernel,
      h0,
      h9]
  have h3 : expSteps exampleCube (vertex 3) = 17/4 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 3) = {1, 3} by decide +kernel]
    norm_num [show (1 : Fin 4) ≠ 3 by decide,
      show flipAt (vertex 3) 1 = vertex 1 by decide +kernel,
      show flipAt (vertex 3) 3 = vertex 11 by decide +kernel,
      h1,
      h11]
  have h14 : expSteps exampleCube (vertex 14) = 17/4 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 14) = {0, 1} by decide +kernel]
    norm_num [show (0 : Fin 4) ≠ 1 by decide,
      show flipAt (vertex 14) 0 = vertex 15 by decide +kernel,
      show flipAt (vertex 14) 1 = vertex 12 by decide +kernel,
      h15,
      h12]
  have h10 : expSteps exampleCube (vertex 10) = 49/12 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 10) = {0, 1, 2} by decide +kernel]
    norm_num [show (0 : Fin 4) ≠ 1 by decide,
      show (0 : Fin 4) ≠ 2 by decide,
      show (1 : Fin 4) ≠ 2 by decide,
      show flipAt (vertex 10) 0 = vertex 11 by decide +kernel,
      show flipAt (vertex 10) 1 = vertex 8 by decide +kernel,
      show flipAt (vertex 10) 2 = vertex 14 by decide +kernel,
      h11,
      h8,
      h14]
  have h2 : expSteps exampleCube (vertex 2) = 34/9 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 2) = {0, 1, 3} by decide +kernel]
    norm_num [show (0 : Fin 4) ≠ 1 by decide,
      show (0 : Fin 4) ≠ 3 by decide,
      show (1 : Fin 4) ≠ 3 by decide,
      show flipAt (vertex 2) 0 = vertex 3 by decide +kernel,
      show flipAt (vertex 2) 1 = vertex 0 by decide +kernel,
      show flipAt (vertex 2) 3 = vertex 10 by decide +kernel,
      h3,
      h0,
      h10]
  have h6 : expSteps exampleCube (vertex 6) = 361/72 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 6) = {2, 3} by decide +kernel]
    norm_num [show (2 : Fin 4) ≠ 3 by decide,
      show flipAt (vertex 6) 2 = vertex 2 by decide +kernel,
      show flipAt (vertex 6) 3 = vertex 14 by decide +kernel,
      h2,
      h14]
  have h7 : expSteps exampleCube (vertex 7) = 1207/216 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 7) = {0, 2, 3} by decide +kernel]
    norm_num [show (0 : Fin 4) ≠ 2 by decide,
      show (0 : Fin 4) ≠ 3 by decide,
      show (2 : Fin 4) ≠ 3 by decide,
      show flipAt (vertex 7) 0 = vertex 6 by decide +kernel,
      show flipAt (vertex 7) 2 = vertex 3 by decide +kernel,
      show flipAt (vertex 7) 3 = vertex 15 by decide +kernel,
      h6,
      h3,
      h15]
  exact h7

theorem realised : ∃ (O : AUSO 4) (v : Cube 4), (outIdx O v).card = 3 ∧
    expSteps O v = 1207/216 :=
  ⟨exampleCube, vertex 7, by decide +kernel, attained⟩

theorem forced_five : ∃ (O : AUSO 5) (v : Cube 5), (outIdx O v).card = 1 ∧
    expSteps O v = 1423/216 := by
  refine (FacetWalk.spectrum 4 (1423/216)).mpr ⟨exampleCube,vertex 7,?_⟩
  rw [attained]
  norm_num

end Witness23
#print axioms Witness23.realised
#print axioms Witness23.forced_five
```

### MoreWitness23.lean

```lean
import Witness23

namespace PairWitness23
open Bio.RandomEdgeAUSO SuffixAUSO

def vertex (n : ℕ) : Cube 4 := fun i => n.testBit i.val
def height (v : Cube 4) : ℕ :=
  (if v 3 then (if v 2 then (if v 1 then (if v 0 then 9 else 4) else (if v 0 then 8 else 5)) else (if v 1 then (if v 0 then 12 else 2) else (if v 0 then 13 else 3)))
   else (if v 2 then (if v 1 then (if v 0 then 10 else 0) else (if v 0 then 7 else 6)) else (if v 1 then (if v 0 then 11 else 1) else (if v 0 then 14 else 15))))

def edge (v : Cube 4) (i : Fin 4) := decide (height v < height (flipAt v i))

set_option maxHeartbeats 12000000 in
def exampleCube : AUSO 4 where
  orient := edge
  consistent := by decide +kernel
  rank := height
  rank_lt := by decide +kernel
  rank_mono := fun _ _ h => of_decide_eq_true h
  face_unique_sink := PairCriterion23.faces height edge
    (fun _ _ h => of_decide_eq_true h) (by decide +kernel)

set_option maxHeartbeats 7000000 in
theorem attained : expSteps exampleCube (vertex 14) = 535/96 := by
  have h0 : expSteps exampleCube (vertex 0) = 0 :=
    expSteps_eq_zero_of_card_zero exampleCube (by decide +kernel)
  have h1 : expSteps exampleCube (vertex 1) = 1 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 1) = {0} by decide +kernel]
    norm_num [show flipAt (vertex 1) 0 = vertex 0 by decide +kernel,
      h0]
  have h9 : expSteps exampleCube (vertex 9) = 2 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 9) = {3} by decide +kernel]
    norm_num [show flipAt (vertex 9) 3 = vertex 1 by decide +kernel,
      h1]
  have h11 : expSteps exampleCube (vertex 11) = 3 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 11) = {1} by decide +kernel]
    norm_num [show flipAt (vertex 11) 1 = vertex 9 by decide +kernel,
      h9]
  have h3 : expSteps exampleCube (vertex 3) = 3 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 3) = {1, 3} by decide +kernel]
    norm_num [show (1 : Fin 4) ≠ 3 by decide,
      show flipAt (vertex 3) 1 = vertex 1 by decide +kernel,
      show flipAt (vertex 3) 3 = vertex 11 by decide +kernel,
      h1,
      h11]
  have h7 : expSteps exampleCube (vertex 7) = 4 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 7) = {2} by decide +kernel]
    norm_num [show flipAt (vertex 7) 2 = vertex 3 by decide +kernel,
      h3]
  have h15 : expSteps exampleCube (vertex 15) = 9/2 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 15) = {2, 3} by decide +kernel]
    norm_num [show (2 : Fin 4) ≠ 3 by decide,
      show flipAt (vertex 15) 2 = vertex 11 by decide +kernel,
      show flipAt (vertex 15) 3 = vertex 7 by decide +kernel,
      h11,
      h7]
  have h13 : expSteps exampleCube (vertex 13) = 17/4 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 13) = {1, 2} by decide +kernel]
    norm_num [show (1 : Fin 4) ≠ 2 by decide,
      show flipAt (vertex 13) 1 = vertex 15 by decide +kernel,
      show flipAt (vertex 13) 2 = vertex 9 by decide +kernel,
      h15,
      h9]
  have h5 : expSteps exampleCube (vertex 5) = 49/12 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 5) = {1, 2, 3} by decide +kernel]
    norm_num [show (1 : Fin 4) ≠ 2 by decide,
      show (1 : Fin 4) ≠ 3 by decide,
      show (2 : Fin 4) ≠ 3 by decide,
      show flipAt (vertex 5) 1 = vertex 7 by decide +kernel,
      show flipAt (vertex 5) 2 = vertex 1 by decide +kernel,
      show flipAt (vertex 5) 3 = vertex 13 by decide +kernel,
      h7,
      h1,
      h13]
  have h4 : expSteps exampleCube (vertex 4) = 73/24 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 4) = {0, 2} by decide +kernel]
    norm_num [show (0 : Fin 4) ≠ 2 by decide,
      show flipAt (vertex 4) 0 = vertex 5 by decide +kernel,
      show flipAt (vertex 4) 2 = vertex 0 by decide +kernel,
      h5,
      h0]
  have h12 : expSteps exampleCube (vertex 12) = 223/48 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 12) = {0, 3} by decide +kernel]
    norm_num [show (0 : Fin 4) ≠ 3 by decide,
      show flipAt (vertex 12) 0 = vertex 13 by decide +kernel,
      show flipAt (vertex 12) 3 = vertex 4 by decide +kernel,
      h13,
      h4]
  have h14 : expSteps exampleCube (vertex 14) = 535/96 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 14) = {0, 1} by decide +kernel]
    norm_num [show (0 : Fin 4) ≠ 1 by decide,
      show flipAt (vertex 14) 0 = vertex 15 by decide +kernel,
      show flipAt (vertex 14) 1 = vertex 12 by decide +kernel,
      h15,
      h12]
  exact h14

theorem realised : ∃ (O : AUSO 4) (v : Cube 4), (outIdx O v).card = 2 ∧
    expSteps O v = 535/96 :=
  ⟨exampleCube, vertex 14, by decide +kernel, attained⟩

end PairWitness23
#print axioms PairWitness23.realised

namespace SourceWitness23
open Bio.RandomEdgeAUSO SuffixAUSO

def vertex (n : ℕ) : Cube 4 := fun i => n.testBit i.val
def height (v : Cube 4) : ℕ :=
  (if v 3 then (if v 2 then (if v 1 then (if v 0 then 9 else 12) else (if v 0 then 10 else 11)) else (if v 1 then (if v 0 then 8 else 13) else (if v 0 then 7 else 14)))
   else (if v 2 then (if v 1 then (if v 0 then 0 else 1) else (if v 0 then 4 else 2)) else (if v 1 then (if v 0 then 5 else 3) else (if v 0 then 6 else 15))))

def edge (v : Cube 4) (i : Fin 4) := decide (height v < height (flipAt v i))

set_option maxHeartbeats 12000000 in
def exampleCube : AUSO 4 where
  orient := edge
  consistent := by decide +kernel
  rank := height
  rank_lt := by decide +kernel
  rank_mono := fun _ _ h => of_decide_eq_true h
  face_unique_sink := PairCriterion23.faces height edge
    (fun _ _ h => of_decide_eq_true h) (by decide +kernel)

set_option maxHeartbeats 7000000 in
theorem attained : expSteps exampleCube (vertex 7) = 1183/216 := by
  have h0 : expSteps exampleCube (vertex 0) = 0 :=
    expSteps_eq_zero_of_card_zero exampleCube (by decide +kernel)
  have h8 : expSteps exampleCube (vertex 8) = 1 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 8) = {3} by decide +kernel]
    norm_num [show flipAt (vertex 8) 3 = vertex 0 by decide +kernel,
      h0]
  have h10 : expSteps exampleCube (vertex 10) = 2 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 10) = {1} by decide +kernel]
    norm_num [show flipAt (vertex 10) 1 = vertex 8 by decide +kernel,
      h8]
  have h14 : expSteps exampleCube (vertex 14) = 3 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 14) = {2} by decide +kernel]
    norm_num [show flipAt (vertex 14) 2 = vertex 10 by decide +kernel,
      h10]
  have h12 : expSteps exampleCube (vertex 12) = 3 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 12) = {1, 2} by decide +kernel]
    norm_num [show (1 : Fin 4) ≠ 2 by decide,
      show flipAt (vertex 12) 1 = vertex 14 by decide +kernel,
      show flipAt (vertex 12) 2 = vertex 8 by decide +kernel,
      h14,
      h8]
  have h13 : expSteps exampleCube (vertex 13) = 4 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 13) = {0} by decide +kernel]
    norm_num [show flipAt (vertex 13) 0 = vertex 12 by decide +kernel,
      h12]
  have h15 : expSteps exampleCube (vertex 15) = 9/2 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 15) = {0, 1} by decide +kernel]
    norm_num [show (0 : Fin 4) ≠ 1 by decide,
      show flipAt (vertex 15) 0 = vertex 14 by decide +kernel,
      show flipAt (vertex 15) 1 = vertex 13 by decide +kernel,
      h14,
      h13]
  have h11 : expSteps exampleCube (vertex 11) = 17/4 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 11) = {0, 2} by decide +kernel]
    norm_num [show (0 : Fin 4) ≠ 2 by decide,
      show flipAt (vertex 11) 0 = vertex 10 by decide +kernel,
      show flipAt (vertex 11) 2 = vertex 15 by decide +kernel,
      h10,
      h15]
  have h9 : expSteps exampleCube (vertex 9) = 49/12 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 9) = {0, 1, 2} by decide +kernel]
    norm_num [show (0 : Fin 4) ≠ 1 by decide,
      show (0 : Fin 4) ≠ 2 by decide,
      show (1 : Fin 4) ≠ 2 by decide,
      show flipAt (vertex 9) 0 = vertex 8 by decide +kernel,
      show flipAt (vertex 9) 1 = vertex 11 by decide +kernel,
      show flipAt (vertex 9) 2 = vertex 13 by decide +kernel,
      h8,
      h11,
      h13]
  have h1 : expSteps exampleCube (vertex 1) = 73/24 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 1) = {0, 3} by decide +kernel]
    norm_num [show (0 : Fin 4) ≠ 3 by decide,
      show flipAt (vertex 1) 0 = vertex 0 by decide +kernel,
      show flipAt (vertex 1) 3 = vertex 9 by decide +kernel,
      h0,
      h9]
  have h3 : expSteps exampleCube (vertex 3) = 223/48 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 3) = {1, 3} by decide +kernel]
    norm_num [show (1 : Fin 4) ≠ 3 by decide,
      show flipAt (vertex 3) 1 = vertex 1 by decide +kernel,
      show flipAt (vertex 3) 3 = vertex 11 by decide +kernel,
      h1,
      h11]
  have h5 : expSteps exampleCube (vertex 5) = 217/48 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 5) = {2, 3} by decide +kernel]
    norm_num [show (2 : Fin 4) ≠ 3 by decide,
      show flipAt (vertex 5) 2 = vertex 1 by decide +kernel,
      show flipAt (vertex 5) 3 = vertex 13 by decide +kernel,
      h1,
      h13]
  have h2 : expSteps exampleCube (vertex 2) = 463/144 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 2) = {0, 1, 3} by decide +kernel]
    norm_num [show (0 : Fin 4) ≠ 1 by decide,
      show (0 : Fin 4) ≠ 3 by decide,
      show (1 : Fin 4) ≠ 3 by decide,
      show flipAt (vertex 2) 0 = vertex 3 by decide +kernel,
      show flipAt (vertex 2) 1 = vertex 0 by decide +kernel,
      show flipAt (vertex 2) 3 = vertex 10 by decide +kernel,
      h3,
      h0,
      h10]
  have h4 : expSteps exampleCube (vertex 4) = 505/144 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 4) = {0, 2, 3} by decide +kernel]
    norm_num [show (0 : Fin 4) ≠ 2 by decide,
      show (0 : Fin 4) ≠ 3 by decide,
      show (2 : Fin 4) ≠ 3 by decide,
      show flipAt (vertex 4) 0 = vertex 5 by decide +kernel,
      show flipAt (vertex 4) 2 = vertex 0 by decide +kernel,
      show flipAt (vertex 4) 3 = vertex 12 by decide +kernel,
      h5,
      h0,
      h12]
  have h6 : expSteps exampleCube (vertex 6) = 229/54 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 6) = {1, 2, 3} by decide +kernel]
    norm_num [show (1 : Fin 4) ≠ 2 by decide,
      show (1 : Fin 4) ≠ 3 by decide,
      show (2 : Fin 4) ≠ 3 by decide,
      show flipAt (vertex 6) 1 = vertex 4 by decide +kernel,
      show flipAt (vertex 6) 2 = vertex 2 by decide +kernel,
      show flipAt (vertex 6) 3 = vertex 14 by decide +kernel,
      h4,
      h2,
      h14]
  have h7 : expSteps exampleCube (vertex 7) = 1183/216 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 7) = {0, 1, 2, 3} by decide +kernel]
    norm_num [show (0 : Fin 4) ≠ 1 by decide,
      show (0 : Fin 4) ≠ 2 by decide,
      show (0 : Fin 4) ≠ 3 by decide,
      show (1 : Fin 4) ≠ 2 by decide,
      show (1 : Fin 4) ≠ 3 by decide,
      show (2 : Fin 4) ≠ 3 by decide,
      show flipAt (vertex 7) 0 = vertex 6 by decide +kernel,
      show flipAt (vertex 7) 1 = vertex 5 by decide +kernel,
      show flipAt (vertex 7) 2 = vertex 3 by decide +kernel,
      show flipAt (vertex 7) 3 = vertex 15 by decide +kernel,
      h6,
      h5,
      h3,
      h15]
  exact h7

theorem realised : ∃ (O : AUSO 4) (v : Cube 4), (outIdx O v).card = 4 ∧
    expSteps O v = 1183/216 :=
  ⟨exampleCube, vertex 7, by decide +kernel, attained⟩

end SourceWitness23
#print axioms SourceWitness23.realised
```

### ForcedRun23.lean

```lean
import Sharp22
import Witness23
import Four23A

/- The first k moves are forced exactly when each of their starting
vertices has a unique available edge in the original cube. -/
namespace ForcedRun23
open Finset Bio.RandomEdgeAUSO SuffixAUSO OrderFilter FacetWalk
variable {n : ℕ}

def prefixMoves (O : AUSO n) : ℕ → Cube n → Prop
  | 0, _ => True
  | k+1, x => (outIdx O x).card = 1 ∧
      ∀ i ∈ outIdx O x, prefixMoves O k (flipAt x i)

theorem down (O : AUSO (n+1)) (i : Fin (n+1)) (b : Bool) (r : ℕ)
    (hr : ∀ y, r ≤ idx O y → y i = b) (k : ℕ) (x : Cube n)
    (h : r ≤ idx O (ins i b x)) (p : prefixMoves O k (ins i b x)) :
    prefixMoves (facet O i b) k x := by
  induction k generalizing x with
  | zero => trivial
  | succ k ih =>
    have inside : i ∉ outIdx O (ins i b x) := by
      intro e
      have step := Nat.succ_lt_succ (topoRank_lt_of_orient O ((mem_outIdx_iff _ _ _).mp e))
      have bad := hr _ (le_trans h step.le)
      rw [cross,same] at bad
      cases b <;> contradiction
    rw [prefixMoves,mask O i b x inside,
      card_image_of_injective _ (show Function.Injective i.succAbove from Fin.succAbove_right_injective)] at p
    rw [prefixMoves]
    refine ⟨p.1,?_⟩
    intro j hj
    have edge : O.orient (ins i b x) (i.succAbove j) = true :=
      (mem_outIdx_iff (facet O i b) x j).mp hj
    have step := Nat.succ_lt_succ (topoRank_lt_of_orient O edge)
    apply ih
    · rw [move]
      exact le_trans h step.le
    rw [move]
    exact p.2 _ (mem_image_of_mem _ hj)

theorem dropFirst (O : AUSO (n+1)) (v : Cube (n+1)) (k : ℕ)
    (p : prefixMoves O (k+1) v) :
    ∃ (Q : AUSO n) (u : Cube n), prefixMoves Q k u ∧ expSteps O v = 1 + expSteps Q u := by
  rw [prefixMoves] at p
  have hv := p.1
  obtain ⟨j,hj⟩ := card_eq_one.mp hv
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
      rw [hj,mem_singleton] at e
      exact (mem_erase.mp ha).1 e
    exact (not_lt_of_ge (hy.trans e)) step
  let x := v ∘ j.succAbove
  have hflip : ins j (!(v j)) x = flipAt v j := by
    rw [← cross]
    unfold x
    rw [write]
  refine ⟨facet O j (!(v j)), x, down O j _ _ cut k x (by rw [hflip]) ?_, ?_⟩
  · rw [hflip]
    exact p.2 j (by simp [hj])
  rw [expSteps_bellman _ (by omega : (outIdx O v).card ≠ 0), hj,
    sum_singleton, card_singleton, Nat.cast_one, div_one]
  rw [← FacetWalk.tail O j (!(v j)) _ cut x (by rw [hflip]),hflip]

theorem up (P Q : AUSO n) (k : ℕ) (a : Cube n) (p : prefixMoves Q k a) :
    prefixMoves (stack P Q) k (put true a) := by
  induction k generalizing a with
  | zero => trivial
  | succ k ih =>
    rw [prefixMoves] at p
    rw [prefixMoves,above,card_image_of_injective _ (Fin.succ_injective _)]
    refine ⟨p.1,?_⟩
    intro i hi
    obtain ⟨j,hj,rfl⟩ := mem_image.mp hi
    rw [horizontal,head,tail_put]
    exact ih _ (p.2 j hj)

theorem prepend (Q : AUSO n) (a : Cube n) (k : ℕ) (p : prefixMoves Q k a) :
    ∃ (O : AUSO (n+1)) (v : Cube (n+1)), prefixMoves O (k+1) v ∧
      expSteps O v = 1 + expSteps Q a := by
  let O := stack (flat a) Q
  have h : outIdx O (put false a) = {0} := by
    ext j
    rw [mem_outIdx_iff,mem_singleton]
    change stair (flat a) Q (put false a) j = true ↔ _
    cases j using Fin.cases <;> simp [lamina,flat]
  refine ⟨O,put false a,?_,?_⟩
  · rw [prefixMoves,h,card_singleton]
    refine ⟨rfl,?_⟩
    intro i hi
    have eq := mem_singleton.mp hi
    subst i
    rw [vertical,head,tail_put]
    exact up (flat a) Q k a p
  have hc := congrArg Finset.card h
  rw [card_singleton] at hc
  rw [expSteps_bellman O (by omega : (outIdx O (put false a)).card ≠ 0),h,
    card_singleton,sum_singleton,Nat.cast_one,div_one,vertical,head,tail_put]
  exact congrArg (1 + ·) (preserve (flat a) Q a)

/-- The entire set of attainable means is translated by k. -/
theorem spectrum (n k : ℕ) (r : ℝ) :
    (∃ (O : AUSO (n+k)) (x : Cube (n+k)), prefixMoves O k x ∧ expSteps O x = k + r) ↔
      ∃ (Q : AUSO n) (a : Cube n), expSteps Q a = r := by
  induction k with
  | zero => simp [prefixMoves]
  | succ k ih =>
    constructor
    · rintro ⟨O,x,h,e⟩
      obtain ⟨Q,a,p,t⟩ := dropFirst O x k h
      refine ih.mp ⟨Q,a,p,?_⟩
      rw [Nat.cast_succ] at e
      linarith only [e,t]
    intro h
    obtain ⟨Q,a,p,t⟩ := ih.mpr h
    obtain ⟨O,v,s,e⟩ := prepend Q a k p
    refine ⟨O,v,s,?_⟩
    rw [Nat.cast_succ]
    linarith only [e,t]

theorem extract (n k : ℕ) (O : AUSO (n+k)) (x : Cube (n+k)) (p : prefixMoves O k x) :
    ∃ (Q : AUSO n) (a : Cube n), expSteps O x = k + expSteps Q a := by
  obtain ⟨Q,a,e⟩ := (spectrum n k (expSteps O x - k)).mp ⟨O,x,p,by ring⟩
  exact ⟨Q,a,by linarith only [e]⟩

theorem sharp (k : ℕ) :
    (∀ (O : AUSO (3+k)) (x : Cube (3+k)), prefixMoves O k x → expSteps O x ≤ k + 15/4) ∧
    ∃ (O : AUSO (3+k)) (x : Cube (3+k)), prefixMoves O k x ∧ expSteps O x = k + 15/4 := by
  constructor
  · intro O x p
    obtain ⟨Q,a,e⟩ := extract 3 k O x p
    rw [e]
    exact add_le_add (le_refl _) (Three22.three Q a)
  apply (spectrum 3 k (15/4)).mpr
  exact ⟨SharpThree22.exampleCube,SharpThree22.vertex 6,SharpThree22.attained⟩

theorem four (k : ℕ) :
    (∀ (O : AUSO (4+k)) (x : Cube (4+k)), prefixMoves O k x → expSteps O x ≤ k + 6029/1000) ∧
    ∃ (O : AUSO (4+k)) (x : Cube (4+k)), prefixMoves O k x ∧ expSteps O x = k + 1207/216 := by
  constructor
  · intro O x p
    obtain ⟨Q,a,e⟩ := extract 4 k O x p
    rw [e]
    exact add_le_add (le_refl _) (Four23.four Q a)
  apply (spectrum 4 k (1207/216)).mpr
  exact ⟨Witness23.exampleCube,Witness23.vertex 7,Witness23.attained⟩

end ForcedRun23

#print axioms ForcedRun23.spectrum
#print axioms ForcedRun23.sharp
#print axioms ForcedRun23.four
```

### Four23Degree.lean

```lean
import Facet21End

/- This develops the even-order method from Facet21. The scale 864
represents all target values exactly, and the divisions in the checker
round upward. -/

namespace Exact23
open Facet21

/-- Amounts are measured in units of 1/864. The register stores an
upper bound on a mean, which can become a partial mean if the
current odd row is not finished. -/
abbrev M := ℕ → ℕ

local notation "σ" => 864

def limit (d : ℕ) :=
  if d = 0 then 0
  else if d = 1 then σ * 19 / 4
  else if d = 2 then σ * 535 / 96
  else if d = 3 then σ * 1207 / 216
  else σ * 1183 / 216

def starting : M := fun w => if 0 ∈ nbr w then σ else 0

def avg (a n : ℕ) := (a + (n - 1)) / n
def price (m : M) (g : List ℕ) := σ + avg ((g.map m).sum) g.length
def count (p : List ℕ) (w : ℕ) := (seen p w).length
def rows (p : List ℕ) (v : ℕ) :=
  let t := ((nbr v).map (count p)).sum
  (subs (nbr v)).filter fun g =>
    !g.isEmpty && decide (2 * (g.map (count p)).sum = t + g.length * (g.length-1))

def options (p f : List ℕ) (v : ℕ) :=
  (rows p v).filter fun g => (nbr v).all fun w => !(f.contains w) || g.contains w

def admitted (p f : List ℕ) (v : ℕ) (full : Bool) :=
  let l := options p f v
  if full then l.map (fun g => ([g], g ++ f)) else [(l,f)]

def best (m : M) (l : List (List ℕ)) :=
  (l.map (price m)).foldr max 0

/-- h bounds partial means if all processed incident edges point out.
The new contribution uses only choices in which v is a successor of w.
Without such a choice the partial case is impossible. -/
def openMean (p : List ℕ) (v : ℕ) (m h : M) (l : List (List ℕ)) : M :=
  fun w =>
    if w ∈ nbr v then
      let r := l.filter (fun g => !(g.contains w))
      let k := count p w
      if r.isEmpty then 0 else avg (k*h w + σ + best m r) (k+1)
    else h w

/-- m also covers rows that closed earlier. A completed row retains its
value if the newly processed v can point to w. -/
def adjust (p : List ℕ) (v : ℕ) (m h : M) (l : List (List ℕ)) : M :=
  fun w =>
    if w ∈ nbr v then
      let hold := if l.any (fun g => g.contains w) then m w else 0
      max hold (openMean p v m h l w)
    else m w

/-- Verify the even vertex itself and all odd rows that can close here. -/
def settle (p : List ℕ) (m h : M) (g : List ℕ) :=
  decide (price m g ≤ limit g.length) &&
    g.all (fun w => decide (h w ≤ limit (count p w)))

/-- The least significant hexadecimal digit is the first list entry.
This representation only selects when to branch. Its correctness as
an encoding is irrelevant to certificate soundness. -/
def index : List ℕ → ℕ
  | [] => 0
  | w::l => w + 16 * index l

/-- A true result splits the node by its outgoing set. A false result
takes the maximum over all admissible choices and carries both possibilities
for each odd neighbor. Any branching schedule yields a sound checker. -/
def branch (p f : List ℕ) (v : ℕ) : Bool :=
  let a := index (v::p)
  let b := index f
  if a == 3 then [0].contains b else
  if a == 53 then [2,1,18].contains b else
  if a == 63 then [2,1].contains b else
  if a == 854 then [33,535,17,279].contains b else
  if a == 857 then [33,535,17,279].contains b else
  if a == 860 then [33,535,279].contains b else
  if a == 863 then [33,535,279].contains b else
  if a == 1013 then [27,23].contains b else
  if a == 13676 then [8487,71495].contains b else
  if a == 13679 then [8487,136999,71495,71463].contains b else
  if a == 13722 then [71453].contains b else
  if a == 13724 then [136989,71453].contains b else
  if a == 13727 then [136989,71453].contains b else
  if a == 13769 then [71501].contains b else
  if a == 13775 then [71501].contains b else
  if a == 13814 then [535,4471,71549].contains b else
  if a == 13817 then [535,137085,4471,71549].contains b else
  if a == 13820 then [71549].contains b else
  if a == 16214 then [6935,5911].contains b else
  if a == 16217 then [6935,5911].contains b else
  if a == 218873 then [135799].contains b else
  if a == 218874 then [135799].contains b else
  if a == 219599 then [18292045].contains b else
  if a == 219642 then [35069309,18292093].contains b else
  if a == 219644 then [35069309,18292093,292673469].contains b else
  if a == 220319 then [18304285].contains b else
  if a == 220409 then [18304381].contains b else
  if a == 221033 then [136999].contains b else
  if a == 221034 then [136999].contains b else
  if a == 221082 then [35093789,561500635,1144605,18313691,18316573,293065179].contains b else
  if a == 221084 then [35093789,561500635,1144605,18313691,18316573,293065179].contains b else
  if a == 221129 then [18316621].contains b else
  if a == 259478 then [28406235].contains b else
  if a == 259482 then [1513245,24211931].contains b else
  if a == 259484 then [28406235,1513245,24211931].contains b else
  if a == 3501993 then [556233451].contains b else
  if a == 3536553 then [561148651].contains b else
  if a == 3537324 then [75024685963].contains b else
  if a == 3537354 then [75024685965].contains b else
  false

/-- Store all odd register values once each, so that the bytecode evaluator
does not recursively reconstruct the preceding rows for every lookup. -/
@[noinline] def store (m : M) : M × M :=
  let a := m 1
  let b := m 2
  let c := m 4
  let d := m 7
  let e := m 8
  let f := m 11
  let g := m 13
  let h := m 14
  ⟨fun w =>
    if w = 1 then a else if w = 2 then b else if w = 4 then c else if w = 7 then d
    else if w = 8 then e else if w = 11 then f else if w = 13 then g
    else if w = 14 then h else m w, m⟩

theorem cache_eq (m : M) : (store m).1 = m := by
  funext w
  simp only [store]
  split_ifs <;> simp_all

def scan : ℕ → M → M → List ℕ → List ℕ → List ℕ → Bool
  | 0,_,h,_,p,_ => od.all fun w => decide (h w ≤ limit (count p w))
  | n+1,m,h,f,p,t => t.all fun v => !(gate p v) ||
      (admitted p f v (branch p f v)).all fun q =>
        q.1.isEmpty || (q.1.all (settle p m h) &&
        scan n ((store (adjust p v m h q.1)).1) ((store (openMean p v m h q.1)).1) q.2 (v::p) (t.erase v))

def cert := scan 7 starting starting [] [0] [3,5,6,9,10,12,15]

noncomputable section
variable {x : ℕ → Pt} {v w : ℕ} {p f : List ℕ} {m h : M}

def Bound (x : ℕ → Pt) (v : ℕ) :=
  σ * (x v).e ≤ limit (dest x v).length

/-- Before the first processed incoming edge, a row is open and all
processed neighbors belong to its outgoing set. When it closes we know
its exact degree, so we can check the degree-specific bound. -/
def Ready (x : ℕ → Pt) (p f : List ℕ) (m h : M) : Prop :=
  ∀ w ∈ od, (seen p w ⊆ dest x w →
    w ∉ f ∧ σ * cost x (seen p w) ≤ (count p w : ℝ) * h w) ∧
    (¬seen p w ⊆ dest x w → σ * (x w).e ≤ m w ∧ Bound x w) ∧
    h w ≤ m w

theorem start (hx : Basic x) : Ready x [0] [] starting starting := by
  intro w hw
  have c : w ∈ nbr 0 ↔ 0 ∈ nbr w :=
    ⟨fun h => (ev_adj _ (by decide : 0 ∈ ev) _ h).2,fun h => (od_adj _ hw _ h).2⟩
  by_cases h : w ∈ nbr 0
  · have i := c.mp h
    have f : 0 ∈ dest x w := by
      obtain ⟨a,ha⟩ := List.length_pos_iff_exists_mem.mp
        (List.length_pos_iff.mpr (hx.live w (od_lt _ hw) (od_ne _ hw)))
      obtain ⟨ha',r⟩ := List.mem_filter.mp ha
      have t : (x w).r < (x a).r := of_decide_eq_true r
      refine List.mem_filter.mpr ⟨i,decide_eq_true ?_⟩
      rcases List.mem_cons.mp (show a ∈ 0::[3,5,6,9,10,12,15] from (od_adj _ hw _ ha').1) with rfl|ha
      · exact t
      exact t.trans (hx.high a ha)
    simp [count,seen,h,starting,i,cost,hx.stop,f]
  simp [count,seen,h,cost]

theorem done_odd (hx : Basic x) (hp : p.Nodup) (hs : Ready x p f m h)
    (hw : w ∈ od) (all : dest x w ⊆ p) :
    σ * (x w).e ≤ m w ∧ (h w ≤ limit (count p w) → Bound x w) := by
  by_cases sub : seen p w ⊆ dest x w
  · have hm := ((hs w hw).1 sub).2
    have perm : (seen p w).Perm (dest x w) := by
      apply (List.perm_ext_iff_of_nodup (hp.filter _) ((odd_nd w hw).filter _)).mpr
      intro v
      exact ⟨fun hv => sub hv,fun hv => List.mem_filter.mpr
        ⟨all hv,decide_eq_true (od_adj w hw v (List.mem_filter.mp hv).1).2⟩⟩
    have c : cost x (seen p w) = cost x (dest x w) := (perm.map _).sum_eq
    rw [count,perm.length_eq,c,← hx.bell w (od_lt w hw)] at hm
    have pos := List.length_pos_iff.mpr (hx.live w (od_lt w hw) (od_ne w hw))
    have t : σ * (x w).e ≤ h w := by
      apply le_of_mul_le_mul_left _ (show (0:ℝ) < (dest x w).length by exact_mod_cast pos)
      linarith only [hm]
    refine ⟨t.trans (Nat.cast_le.mpr (hs w hw).2.2),fun e => ?_⟩
    rw [count,perm.length_eq] at e
    exact t.trans (Nat.cast_le.mpr e)
  obtain ⟨a,b⟩ := (hs w hw).2.1 sub
  exact ⟨a,fun _ => b⟩

theorem avg_upper {d : ℕ} (n : ℕ) (hd : 0 < d) :
    (n : ℝ) ≤ (d : ℝ) * (avg n d : ℝ) := by
  have h : n + (d-1) < (avg n d + 1) * d :=
    (Nat.div_lt_iff_lt_mul hd).mp (Nat.lt_succ_self _)
  rw [Nat.add_mul, Nat.one_mul, mul_comm] at h
  exact_mod_cast (show n ≤ d * avg n d by omega)

theorem sum_cost (s : Reg) (g : List ℕ) (h : ∀ a ∈ g, σ * (x a).e ≤ s.m a) :
    σ * cost x g ≤ (g.length : ℝ) * σ + ((g.map s.m).sum : ℝ) := by
  induction g with
  | nil => simp [cost]
  | cons a g ih =>
    have z := ih (fun i hi => h i (List.mem_cons_of_mem _ hi))
    have y := h a (List.mem_cons_self ..)
    simp only [cost,List.map_cons,List.sum_cons,List.length_cons,Nat.cast_add,Nat.cast_one] at z ⊢
    linarith only [y,z]

theorem price_bound (hx : Basic x) (hv : v ∈ ev) (hn : v ≠ 0)
    (hm : ∀ a ∈ dest x v, σ * (x a).e ≤ m a) :
    σ * (x v).e ≤ price m (dest x v) := by
  have pos := List.length_pos_iff.mpr (hx.live _ (ev_lt _ hv) hn)
  have q := avg_upper (((dest x v).map m).sum) pos
  have z := sum_cost ⟨id,m⟩ (dest x v) hm
  dsimp only at z
  rw [← hx.bell v (ev_lt _ hv)] at z
  apply le_of_mul_le_mul_left _ (show (0:ℝ) < (dest x v).length by exact_mod_cast pos)
  unfold price
  simp only [Nat.cast_add,Nat.cast_ofNat]
  linarith only [z,q]

theorem incoming (hw : w ∈ nbr v) {l : List (List ℕ)} {g : List ℕ}
    (hg : g ∈ l) (hn : w ∉ g) :
    (count p w : ℝ) * h w + σ + price m g ≤
      (count (v::p) w : ℝ) * openMean p v m h l w := by
  let r := l.filter fun z => !(z.contains w)
  have mem : g ∈ r := List.mem_filter.mpr ⟨hg,by simp [hn]⟩
  have nonempty : r.isEmpty = false := by
    cases e : r with
    | nil => rw [e] at mem; simp at mem
    | cons => rfl
  have le : price m g ≤ best m r := maxmem (List.mem_map.mpr ⟨_,mem,rfl⟩)
  have hh : count p w * h w + σ + price m g ≤ count p w * h w + σ + best m r :=
    Nat.add_le_add_left le _
  have a := (Nat.cast_le (α := ℝ)).mpr hh
  have b := avg_upper (count p w * h w + σ + best m r) (show 0 < count p w + 1 by omega)
  have z : avg (count p w * h w + σ + best m r) (count p w + 1) = openMean p v m h l w := by
    simp only [openMean,if_pos hw]
    have ne : ¬ r.isEmpty = true := by rw [nonempty]; decide
    exact (if_neg ne).symm
  have c : count (v::p) w = count p w + 1 := by simp [count,seen,hw]
  rw [c,← z]
  simpa only [Nat.cast_add,Nat.cast_mul,Nat.cast_ofNat] using a.trans b

theorem carry (hx : Basic x) (hv : v ∈ ev) (hn : v ≠ 0) (hp : p.Nodup)
    (sub : p ⊆ ev) (order : ∀ u ∈ ev, u ∈ p ↔ (x v).r < (x u).r)
    (hs : Ready x p f m h) (full : Bool) :
    ∃ q ∈ admitted p f v full, q.1 ≠ [] ∧
      (q.1.all (settle p m h) = true →
        Bound x v ∧ Ready x (v::p) q.2 (adjust p v m h q.1) (openMean p v m h q.1)) := by
  have hk (w : ℕ) (hw : w ∈ nbr v) :
      count p w = ((nbr w).filter fun u => decide ((x v).r < (x u).r)).length := by
    have odd := (ev_adj _ hv _ hw).1
    unfold count
    apply List.Perm.length_eq
    apply (List.perm_ext_iff_of_nodup (hp.filter _) ((odd_nd w odd).filter _)).mpr
    intro u
    simp only [List.mem_filter,decide_eq_true_eq]
    constructor
    · rintro ⟨hu,h⟩
      exact ⟨(ev_adj u (sub hu) w h).2,(order u (sub hu)).mp hu⟩
    rintro ⟨hu,h⟩
    have e := od_adj w odd u hu
    exact ⟨(order u e.1).mpr h,e.2⟩
  have doneW (w : ℕ) (hw : w ∈ dest x v) :
      σ * (x w).e ≤ m w ∧ (h w ≤ limit (count p w) → Bound x w) := by
    have odd := (ev_adj _ hv _ (List.mem_filter.mp hw).1).1
    apply done_odd hx hp hs odd
    intro u hu
    apply (order u (od_adj _ odd _ (List.mem_filter.mp hu).1).1).mpr
    exact lt_trans (of_decide_eq_true (List.mem_filter.mp hw).2)
      (of_decide_eq_true (List.mem_filter.mp hu).2)
  have incomingW (w : ℕ) (hw : w ∈ nbr v) (d : w ∉ dest x v) :
      v ∈ dest x w ∧ seen p w ⊆ dest x w := by
    have odd := (ev_adj _ hv _ hw).1
    have nr : (x v).r ≠ (x w).r := fun e =>
      disj _ hv _ odd (hx.inj _ (ev_lt _ hv) _ (od_lt _ odd) e)
    have le : ¬ (x v).r < (x w).r := fun e =>
      d (List.mem_filter.mpr ⟨hw, decide_eq_true e⟩)
    have lt : (x w).r < (x v).r := by omega
    refine ⟨List.mem_filter.mpr ⟨(ev_adj _ hv _ hw).2,decide_eq_true lt⟩,?_⟩
    intro a ha
    obtain ⟨ha,hw'⟩ := List.mem_filter.mp ha
    exact List.mem_filter.mpr ⟨(ev_adj a (sub ha) w (of_decide_eq_true hw')).2,
      decide_eq_true (lt.trans ((order a (sub ha)).mp ha))⟩
  have legal : dest x v ∈ options p f v := by
    apply List.mem_filter.mpr
    constructor
    · refine List.mem_filter.mpr ⟨submem (fun w => decide ((x v).r < (x w).r)) (nbr v),?_⟩
      simp [hx.live v (ev_lt v hv) hn,split_sum hx hv hk]
    apply List.all_eq_true.mpr
    intro w hw
    by_cases d : w ∈ dest x v
    · simp [d]
    have out := ((hs w (ev_adj _ hv _ hw).1).1 (incomingW w hw d).2).1
    simp [out]
  have choice : ∃ q ∈ admitted p f v full, dest x v ∈ q.1 ∧ q.2 ⊆ dest x v ++ f := by
    cases full
    · exact ⟨_,List.mem_singleton_self _,legal,fun _ h => List.mem_append_right _ h⟩
    · exact ⟨_,List.mem_map.mpr ⟨_,legal,rfl⟩,List.mem_singleton_self _,List.Subset.refl _⟩
  obtain ⟨⟨l,t⟩,hq,hg,ht⟩ := choice
  change dest x v ∈ l at hg
  change t ⊆ dest x v ++ f at ht
  have b := price_bound hx hv hn (fun w hw => (doneW w hw).1)
  refine ⟨_,hq,List.ne_nil_of_mem hg,?_⟩
  intro checked
  have ok := Bool.and_eq_true_iff.mp (List.all_eq_true.mp checked _ hg)
  refine ⟨b.trans (Nat.cast_le.mpr (of_decide_eq_true ok.1)),?_⟩
  intro w hw
  by_cases i : w ∈ nbr v
  · have se : seen (v::p) w = v::seen p w := by simp [seen,i]
    have weak : openMean p v m h l w ≤ adjust p v m h l w := by
      simp only [adjust,if_pos i]
      exact le_max_right _ _
    by_cases d : w ∈ dest x v
    · have opp : v ∉ dest x w := fun hx' =>
        (of_decide_eq_true (List.mem_filter.mp d).2).not_gt
          (of_decide_eq_true (List.mem_filter.mp hx').2)
      have a : l.any (fun g => g.contains w) = true :=
        List.any_eq_true.mpr ⟨_,hg,by simp [d]⟩
      have mono : m w ≤ adjust p v m h l w := by
        simp only [adjust,if_pos i,a,if_true]
        exact le_max_left _ _
      exact ⟨fun s => False.elim (opp (s (by rw [se];simp))),
        fun _ => ⟨(doneW w d).1.trans (Nat.cast_le.mpr mono),
          (doneW w d).2 (of_decide_eq_true (List.all_eq_true.mp ok.2 w d))⟩,weak⟩
    obtain ⟨vw,prior⟩ := incomingW w i d
    have all : seen (v::p) w ⊆ dest x w := by
      rw [se]
      exact List.cons_subset.mpr ⟨vw,prior⟩
    obtain ⟨no,small⟩ := (hs w hw).1 prior
    have fresh : w ∉ t := fun e => Or.elim (List.mem_append.mp (ht e)) d no
    refine ⟨fun _ => ⟨fresh,?_⟩,fun e => False.elim (e all),weak⟩
    have z : cost x (seen (v::p) w) = 1 + (x v).e + cost x (seen p w) := by simp [se,cost]
    rw [z]
    change _ ≤ _ * (openMean p v m h l w : ℝ)
    linarith only [b,small,incoming (p := p) (m := m) (h := h) i hg d]
  have nw : w ∉ dest x v := fun d => i (List.mem_filter.mp d).1
  have z : seen (v::p) w = seen p w := by simp [seen,i]
  simp only [count,z,adjust,openMean,if_neg i]
  refine ⟨fun s => ⟨?_,((hs w hw).1 s).2⟩,(hs w hw).2⟩
  exact fun e => Or.elim (List.mem_append.mp (ht e)) nw ((hs w hw).1 s).1

theorem bound_all (hx : Basic x) (l : List ℕ) {n : ℕ} {m h : M} {f : List ℕ} {p t : List ℕ}
    (zero : 0 ∈ p)
    (hs : Ready x p f m h)
    (cover : (p ++ l).Perm ev)
    (cross : ∀ a ∈ l, ∀ b ∈ p, (x a).r < (x b).r)
    (sorted : l.Pairwise fun a b => (x b).r < (x a).r)
    (valid : Allowed p l)
    (perm : l.Perm t)
    (len : n = l.length)
    (run : scan n m h f p t = true) :
    (∀ v ∈ l, Bound x v) ∧ (∀ w ∈ od, Bound x w) := by
  induction l generalizing n m h f p t with
  | nil =>
    rw [List.append_nil] at cover
    have np := (show ev.Nodup by decide).perm cover.symm
    refine ⟨by simp, ?_⟩
    intro w hw
    have sub : dest x w ⊆ p := by
      intro v hv
      exact cover.mem_iff.mpr (od_adj _ hw _ (List.mem_filter.mp hv).1).1
    rw [len,List.length_nil,scan] at run
    exact (done_odd hx np hs hw sub).2 (of_decide_eq_true (List.all_eq_true.mp run w hw))
  | cons v l ih =>
    obtain ⟨hv,rest⟩ := List.cons_perm_iff_perm_erase.mp perm
    obtain ⟨first,later⟩ := List.pairwise_cons.mp sorted
    have vp : v ∈ ev := cover.mem_iff.mp (List.mem_append_right _ (List.mem_cons_self ..))
    have sub : p ⊆ ev := fun _ h => cover.mem_iff.mp (List.mem_append_left _ h)
    have nd : p.Nodup := (List.nodup_append.mp
      ((show ev.Nodup by decide).perm cover.symm)).1
    have after : ∀ u ∈ ev, u ∈ p ↔ (x v).r < (x u).r := by
      intro u hu
      refine ⟨cross v (by simp) u,fun high => ?_⟩
      rcases List.mem_append.mp (cover.mem_iff.mpr hu) with h|h
      · exact h
      rcases List.mem_cons.mp h with rfl|h
      · exact False.elim ((lt_irrefl _) high)
      exact False.elim ((first u h).not_gt high)
    rw [Allowed] at valid
    have yes : gate p v = true := decide_eq_true valid.1
    rw [len,List.length_cons,scan] at run
    have r := List.all_eq_true.mp run v hv
    simp only [yes,Bool.not_true,Bool.false_or] at r
    have hn : v ≠ 0 := by
      intro eq
      subst v
      exact (lt_irrefl _ ((after _ (by decide)).mp zero))
    obtain ⟨q,hq,ne,step⟩ := carry hx vp hn nd sub after hs (branch p f v)
    have z := List.all_eq_true.mp r q hq
    simp only [Bool.or_eq_true,List.isEmpty_iff,ne,false_or,Bool.and_eq_true,cache_eq] at z
    obtain ⟨one,hs'⟩ := step z.1
    have cross' : ∀ a ∈ l, ∀ b ∈ v::p, (x a).r < (x b).r := by
      intro a ha b hb
      rcases List.mem_cons.mp hb with rfl|hb
      · exact first a ha
      exact cross a (List.mem_cons_of_mem _ ha) b hb
    obtain ⟨even,odd⟩ := ih (List.mem_cons_of_mem _ zero) hs' (List.perm_middle.symm.trans cover) cross' later valid.2 rest rfl z.2
    refine ⟨?_,odd⟩
    intro u hu
    rcases List.mem_cons.mp hu with rfl|hu
    · exact one
    exact even u hu

theorem labelled (ok' : cert = true) (hx : Basic x) (i : ℕ) (hi : i < 16) :
    Bound x i := by
  obtain ⟨l,all,sort,ok⟩ := ordered hx
  obtain ⟨a,b⟩ := List.pairwise_cons.mp sort
  have cross : ∀ u ∈ l, ∀ v ∈ [0], (x u).r < (x v).r := by
    intro u hu v hv
    rw [List.mem_singleton.mp hv]
    exact a u hu
  have perm : l.Perm [3,5,6,9,10,12,15] := (List.perm_cons 0).mp all
  have len : 7 = l.length := perm.length_eq.symm
  obtain ⟨e,o⟩ := bound_all hx l (by simp : 0 ∈ [0]) (start hx) all cross b ok perm len ok'
  have cases_i : i ∈ ev ∨ i ∈ od := by
    interval_cases i <;> decide
  rcases cases_i with h|h
  · rcases List.mem_cons.mp (all.mem_iff.mpr h) with rfl|h
    · unfold Bound
      rw [hx.stop,mul_zero]
      positivity
    exact e _ h
  exact o _ h

open Finset Bio.RandomEdgeAUSO SuffixAUSO Facet21.Geometry

theorem four_of_cert (h : cert = true) (O : AUSO 4) (v : Cube 4) :
    σ * expSteps O v ≤ limit (outIdx O v).card := by
  classical
  obtain ⟨p,_,hp⟩ := exists_max_image univ (score O) ⟨Equiv.refl _,mem_univ _⟩
  have best (q) := hp q (mem_univ _)
  have base : Basic (points O p) := by
    refine ⟨rank_inj O p,?_,live O p,fun i _ => bell O p i,
      fun i _ => rect O p i,high O p,mid O p best,low O p best⟩
    change expSteps O (vertex O p 0) = 0
    rw [vertex_zero]
    exact expSteps_eq_zero_of_card_zero O ((card_outIdx_eq_zero_iff O _).mpr rfl)
  let f : Fin 16 → Cube 4 := fun i => vertex O p i.val
  have inj : Function.Injective f :=
    fun i j h => Fin.ext (vertex_inj O p i.isLt j.isLt h)
  have bij := (Fintype.bijective_iff_injective_and_card f).mpr
    ⟨inj,by rw [Fintype.card_fin,card_cube]; decide⟩
  obtain ⟨i,rfl⟩ := bij.surjective v
  change σ * expSteps O (vertex O p i.val) ≤ limit (outIdx O (vertex O p i.val)).card
  have len := sum_dest O p i (fun _ => 1)
  simp [List.map_const'] at len
  have eq' : (outIdx O (vertex O p i)).card = (dest (points O p) i).length := by
    exact_mod_cast len.symm
  rw [eq']
  exact labelled h base i i.isLt

end

#print axioms Exact23.four_of_cert
end Exact23

namespace Exact23
open Bio.RandomEdgeAUSO
variable (table : cert = true)
include table


theorem four (O : AUSO 4) (v : Cube 4) : expSteps O v ≤ 1207/216 := by
  have b := four_of_cert table O v
  have c : limit (outIdx O v).card ≤ 4828 := by
    unfold limit
    split_ifs <;> decide
  have e := b.trans (Nat.cast_le.mpr c)
  norm_num at e
  linarith only [e]

theorem four_one (O : AUSO 4) (v : Cube 4) (h : (outIdx O v).card = 1) :
    expSteps O v ≤ 19/4 := by
  have b := four_of_cert table O v
  rw [h] at b
  norm_num [limit] at b
  linarith only [b]

theorem four_two (O : AUSO 4) (v : Cube 4) (h : (outIdx O v).card = 2) :
    expSteps O v ≤ 535/96 := by
  have b := four_of_cert table O v
  rw [h] at b
  norm_num [limit] at b
  linarith only [b]

theorem four_three (O : AUSO 4) (v : Cube 4) (h : (outIdx O v).card = 3) :
    expSteps O v ≤ 1207/216 := by
  have b := four_of_cert table O v
  rw [h] at b
  norm_num [limit] at b
  linarith only [b]

theorem four_source (O : AUSO 4) (v : Cube 4) (h : (outIdx O v).card = 4) :
    expSteps O v ≤ 1183/216 := by
  have b := four_of_cert table O v
  rw [h] at b
  norm_num [limit] at b
  linarith only [b]

end Exact23

#print axioms Exact23.four
#print axioms Exact23.four_one
#print axioms Exact23.four_two
#print axioms Exact23.four_three
#print axioms Exact23.four_source
```

### Four23Evaluate.lean

```lean
import Four23Degree
#eval Exact23.cert
```

### Four23Kernel.lean

```lean
import Four23Degree


namespace Exact23
open Facet21

/- Split the kernel computation after three additional even vertices.
Nothing here assumes a count or order of branches. Each block covers a
consecutive slice, and the proof checks that the final suffix is empty. -/
structure Frame where
  m : M
  h : M
  f : List ℕ
  p : List ℕ
  t : List ℕ

def passes (n : ℕ) (a : Frame) := scan n a.m a.h a.f a.p a.t
def valid (a : Frame) := a.t.all fun v => !(gate a.p v) ||
  (admitted a.p a.f v (branch a.p a.f v)).all fun q => q.1.all (settle a.p a.m a.h)
def children (a : Frame) : List Frame :=
  (a.t.filter (gate a.p)).flatMap fun v =>
    ((admitted a.p a.f v (branch a.p a.f v)).filter fun q => !q.1.isEmpty).map fun q =>
      ⟨adjust a.p v a.m a.h q.1, openMean a.p v a.m a.h q.1, q.2, v::a.p, a.t.erase v⟩

theorem pass_step {n : ℕ} {a : Frame} (ha : valid a = true)
    (hb : (children a).all (passes n) = true) : passes (n+1) a = true := by
  rw [passes,scan]
  simp only [cache_eq]
  apply List.all_eq_true.mpr
  intro v hv
  by_cases y : gate a.p v = true
  · have r := List.all_eq_true.mp ha v hv
    simp only [y,Bool.not_true,Bool.false_or] at r ⊢
    apply List.all_eq_true.mpr
    intro q hq
    by_cases z : q.1.isEmpty = true
    · simp [z]
    have mem : (⟨adjust a.p v a.m a.h q.1, openMean a.p v a.m a.h q.1, q.2,
        v::a.p, a.t.erase v⟩ : Frame) ∈ children a :=
      List.mem_flatMap.mpr ⟨v,List.mem_filter.mpr ⟨hv,y⟩,List.mem_map.mpr
        ⟨q,List.mem_filter.mpr ⟨hq,by simp [z]⟩,rfl⟩⟩
    exact Bool.or_eq_true_iff.mpr (Or.inr (Bool.and_eq_true_iff.mpr
      ⟨List.all_eq_true.mp r q hq,List.all_eq_true.mp hb _ mem⟩))
  simp [y]

def layer : ℕ → List Frame
  | 0 => [⟨starting,starting,[],[0],[3,5,6,9,10,12,15]⟩]
  | k+1 => (layer k).flatMap children

theorem descend (k n : ℕ) (ha : (layer k).all valid = true)
    (hb : (layer (k+1)).all (passes n) = true) : (layer k).all (passes (n+1)) = true := by
  apply List.all_eq_true.mpr
  intro a ha'
  apply pass_step (List.all_eq_true.mp ha a ha')
  apply List.all_eq_true.mpr
  intro b hb'
  rw [layer] at hb
  exact List.all_eq_true.mp hb b (List.mem_flatMap.mpr ⟨a,ha',hb'⟩)

def segment (i n : ℕ) := (((layer 3).drop i).take n).all (passes 4)
def tailOK (i : ℕ) := ((layer 3).drop i).all (passes 4)

theorem join {i n : ℕ} (a : segment i n = true) (b : tailOK (i+n) = true) :
    tailOK i = true := by
  unfold segment at a
  unfold tailOK at *
  rw [← List.take_append_drop n ((layer 3).drop i),List.all_append,List.drop_drop]
  exact Bool.and_eq_true_iff.mpr ⟨a,b⟩

set_option maxHeartbeats 100000000
set_option maxRecDepth 8000

private theorem slice0 : segment 0 5 = true := by decide +kernel
private theorem slice5 : segment 5 5 = true := by decide +kernel
private theorem slice10 : segment 10 3 = true := by decide +kernel
private theorem slice13 : segment 13 3 = true := by decide +kernel
private theorem slice16 : segment 16 5 = true := by decide +kernel
private theorem slice21 : segment 21 3 = true := by decide +kernel
private theorem slice24 : segment 24 4 = true := by decide +kernel
private theorem slice28 : segment 28 4 = true := by decide +kernel
private theorem slice32 : segment 32 3 = true := by decide +kernel
private theorem slice35 : segment 35 3 = true := by decide +kernel
private theorem slice38 : segment 38 5 = true := by decide +kernel
private theorem slice43 : segment 43 5 = true := by decide +kernel
private theorem slice48 : segment 48 3 = true := by decide +kernel
private theorem slice51 : segment 51 4 = true := by decide +kernel
private theorem slice55 : segment 55 5 = true := by decide +kernel
private theorem slice60 : segment 60 5 = true := by decide +kernel
private theorem slice65 : segment 65 6 = true := by decide +kernel
private theorem slice71 : segment 71 5 = true := by decide +kernel
private theorem slice76 : segment 76 5 = true := by decide +kernel
private theorem slice81 : segment 81 6 = true := by decide +kernel
private theorem last : tailOK 87 = true := by decide +kernel

theorem table : cert = true := by
  have b : tailOK 0 = true :=
    join slice0 <|
    join slice5 <|
    join slice10 <|
    join slice13 <|
    join slice16 <|
    join slice21 <|
    join slice24 <|
    join slice28 <|
    join slice32 <|
    join slice35 <|
    join slice38 <|
    join slice43 <|
    join slice48 <|
    join slice51 <|
    join slice55 <|
    join slice60 <|
    join slice65 <|
    join slice71 <|
    join slice76 <|
    join slice81 <| last
  have v : (layer 0).all (passes 7) = true :=
    descend 0 6 (by decide +kernel) <| descend 1 5 (by decide +kernel) <|
      descend 2 4 (by decide +kernel) b
  simpa only [cert,layer,List.all_cons,List.all_nil,Bool.and_true,passes] using v

end Exact23


namespace SharpFour23
open Bio.RandomEdgeAUSO

theorem four (O : AUSO 4) (v : Cube 4) :
    expSteps O v ≤ 1207/216 := Exact23.four Exact23.table O v

theorem four_one (O : AUSO 4) (v : Cube 4) (h : (outIdx O v).card = 1) :
    expSteps O v ≤ 19/4 := Exact23.four_one Exact23.table O v h

theorem four_two (O : AUSO 4) (v : Cube 4) (h : (outIdx O v).card = 2) :
    expSteps O v ≤ 535/96 := Exact23.four_two Exact23.table O v h

theorem four_three (O : AUSO 4) (v : Cube 4) (h : (outIdx O v).card = 3) :
    expSteps O v ≤ 1207/216 := Exact23.four_three Exact23.table O v h

theorem four_source (O : AUSO 4) (v : Cube 4) (h : (outIdx O v).card = 4) :
    expSteps O v ≤ 1183/216 := Exact23.four_source Exact23.table O v h

end SharpFour23
#print axioms SharpFour23.four
#print axioms SharpFour23.four_two
#print axioms SharpFour23.four_source
```

### Four23Forced.lean

```lean
import Four23Kernel
import Forced21

namespace SharpFour23
open Bio.RandomEdgeAUSO

theorem forced_five (O : AUSO 5) (v : Cube 5) (h : (outIdx O v).card = 1) :
    expSteps O v ≤ 1423/216 := by
  obtain ⟨P,x,e⟩ := FacetWalk.reduce (n := 4) O v h
  rw [e]
  linarith only [four P x]

end SharpFour23

#print axioms Exact23.table
#print axioms SharpFour23.four
#print axioms SharpFour23.four_one
#print axioms SharpFour23.four_two
#print axioms SharpFour23.four_three
#print axioms SharpFour23.four_source
#print axioms SharpFour23.forced_five
```

### LengthLaw23.lean

```lean
import ForcedRun23

/- The probability of first finishing at each length, defined by the
one-step recursion. A sink contributes only at length zero. At a
positive length its empty sum and quotient are both zero. -/
namespace ForcedRun23
open Finset Bio.RandomEdgeAUSO SuffixAUSO OrderFilter FacetWalk
noncomputable section
variable {n : ℕ}

def hit (O : AUSO n) : ℕ → Cube n → ℝ
  | 0, x => if (outIdx O x).card = 0 then 1 else 0
  | t+1, x => (∑ i ∈ outIdx O x, hit O t (flipAt x i)) / (outIdx O x).card

def law (O : AUSO n) (x : Cube n) (t : ℕ) := hit O t x
def delay (f : ℕ → ℝ) : ℕ → ℝ
  | 0 => 0
  | t+1 => f t

def lag : ℕ → (ℕ → ℝ) → ℕ → ℝ
  | 0, f => f
  | k+1, f => delay (lag k f)

theorem oneMove (O : AUSO n) (v : Cube n) (i : Fin n) (h : outIdx O v = {i}) :
    law O v = delay (law O (flipAt v i)) := by
  funext t
  cases t <;> simp [law,delay,hit,h]

theorem lawTail (O : AUSO (n+1)) (i : Fin (n+1)) (b : Bool) (r : ℕ)
    (hr : ∀ y, r ≤ idx O y → y i = b) (x : Cube n) (h : r ≤ idx O (ins i b x)) :
    law O (ins i b x) = law (facet O i b) x := by
  have equal (z : Cube n) (hz : r ≤ idx O (ins i b z)) :
      outIdx O (ins i b z) = (outIdx (facet O i b) z).image i.succAbove := by
    apply mask
    intro e
    have step := Nat.succ_lt_succ (topoRank_lt_of_orient O ((mem_outIdx_iff _ _ _).mp e))
    have bad := hr _ (le_trans hz step.le)
    rw [cross,same] at bad
    cases b <;> contradiction
  have inj : Function.Injective i.succAbove := Fin.succAbove_right_injective
  funext t
  unfold law
  induction t generalizing x with
  | zero =>
    simp only [hit]
    rw [equal x h,card_image_of_injective _ inj]
  | succ t ih =>
    simp only [hit]
    rw [equal x h,card_image_of_injective _ inj,sum_image inj.injOn]
    apply congrArg (fun a : ℝ => a / ((outIdx (facet O i b) x).card : ℝ))
    apply sum_congr rfl
    intro j hj
    have edge : O.orient (ins i b x) (i.succAbove j) = true :=
      (mem_outIdx_iff (facet O i b) x j).mp hj
    have step := Nat.succ_lt_succ (topoRank_lt_of_orient O edge)
    rw [← move] at step ⊢
    exact ih _ (le_trans h step.le)

theorem lawAbove (P Q : AUSO n) (x : Cube n) :
    law (stack P Q) (put true x) = law Q x := by
  funext t
  unfold law
  induction t generalizing x with
  | zero =>
    simp only [hit]
    rw [above,card_image_of_injective _ (Fin.succ_injective _)]
  | succ t ih =>
    simp only [hit]
    rw [above,card_image_of_injective _ (Fin.succ_injective _),
      sum_image (Fin.succ_injective _).injOn]
    simp only [horizontal,head,tail_put,ih]

theorem dropLaw (O : AUSO (n+1)) (v : Cube (n+1)) (k : ℕ)
    (p : prefixMoves O (k+1) v) :
    ∃ (Q : AUSO n) (u : Cube n), prefixMoves Q k u ∧ law O v = delay (law Q u) := by
  rw [prefixMoves] at p
  have hv := p.1
  obtain ⟨j,hj⟩ := card_eq_one.mp hv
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
      rw [hj,mem_singleton] at e
      exact (mem_erase.mp ha).1 e
    exact (not_lt_of_ge (hy.trans e)) step
  let x := v ∘ j.succAbove
  have hflip : ins j (!(v j)) x = flipAt v j := by
    rw [← cross]
    unfold x
    rw [write]
  refine ⟨facet O j (!(v j)), x, down O j _ _ cut k x (by rw [hflip]) ?_, ?_⟩
  · rw [hflip]
    exact p.2 j (by simp [hj])
  rw [oneMove O v j hj, ← lawTail O j (!(v j)) _ cut x (by rw [hflip]),hflip]

theorem addLaw (Q : AUSO n) (a : Cube n) (k : ℕ) (p : prefixMoves Q k a) :
    ∃ (O : AUSO (n+1)) (v : Cube (n+1)), prefixMoves O (k+1) v ∧
      law O v = delay (law Q a) := by
  let O := stack (flat a) Q
  have h : outIdx O (put false a) = {0} := by
    ext j
    rw [mem_outIdx_iff,mem_singleton]
    change stair (flat a) Q (put false a) j = true ↔ _
    cases j using Fin.cases <;> simp [lamina,flat]
  refine ⟨O,put false a,?_,?_⟩
  · rw [prefixMoves,h,card_singleton]
    refine ⟨rfl,?_⟩
    intro i hi
    have eq := mem_singleton.mp hi
    subst i
    rw [vertical,head,tail_put]
    exact up (flat a) Q k a p
  rw [oneMove O _ 0 h,vertical,head,tail_put]
  exact congrArg delay (lawAbove (flat a) Q a)

/-- The same reduction works for the whole length distribution,
including the probability of stopping at each individual time. -/
theorem distributions (n k : ℕ) (g : ℕ → ℝ) :
    (∃ (O : AUSO (n+k)) (v : Cube (n+k)), prefixMoves O k v ∧ law O v = g) ↔
    ∃ (Q : AUSO n) (a : Cube n), lag k (law Q a) = g := by
  induction k generalizing g with
  | zero => simp [prefixMoves,lag]
  | succ k ih =>
    constructor
    · rintro ⟨O,x,p,e⟩
      obtain ⟨R,b,h,t⟩ := dropLaw O x k p
      obtain ⟨Q,a,u⟩ := (ih (law R b)).mp ⟨R,b,h,rfl⟩
      refine ⟨Q,a,?_⟩
      rw [lag,u,← t,e]
    rintro ⟨Q,a,rfl⟩
    obtain ⟨R,b,h,t⟩ := (ih (lag k (law Q a))).mpr ⟨Q,a,rfl⟩
    obtain ⟨O,v,p,e⟩ := addLaw R b k h
    refine ⟨O,v,p,?_⟩
    rw [e,t,lag]

end
end ForcedRun23
#print axioms ForcedRun23.distributions
```

## Supporting material from earlier revisions

The [preceding version](https://github.com/jamesl34j/left-to-solve-biology/blob/b6548c47e3ac1f9a8f0b56b017132e976c98c877/notes/random-edge-auso-semismooth-fitness-landscape/jamesl34j-1.md) preserves the earlier arguments, build instructions and full credits. The historical estimates below use their original parameters. The new results above supersede the corresponding numerical bounds. The pinned [EdgeDegree.lean](https://github.com/jamesl34j/left-to-solve-biology/blob/407184858a5a6ec48b40e3ae84d0f7021e6677ca/proofs/random-edge-auso-semismooth-fitness-landscape.lean) and the following modules are unchanged.

For SuffixCredit, SuffixMixture, TerminalEntropy, BlockBridge, BlockBudget, ThreeWalk and ReverseOrder, use the exact source blocks and build order from the [previous revision](https://github.com/jamesl34j/left-to-solve-biology/blob/b6548c47e3ac1f9a8f0b56b017132e976c98c877/notes/random-edge-auso-semismooth-fitness-landscape/jamesl34j-1.md).

## Dimension four by ordering the even vertices

For every starting vertex in a four-dimensional AUSO, `Facet21.four_sharp` proves an upper bound of 6381/1000 on the expected number of moves. This implies (8/5)^4 = 6.5536. The bound has slack. For example, the much longer exact search in #1067 gives a maximum of 1207/216. The proof here needs no external enumeration.

* Translate the sink to 0 and number the vertices in binary. Choose a coordinate permutation maximizing the topological ranks of 3 and then 5, lexicographically. This puts 3 before the other weight-two vertices in reverse order and 5 before 6, 9 and 10. The antipode 15 is free. The checker can now work through just 210 orders of the seven remaining even vertices. The proof that an order exists uses the rank of the given orientation.
* At the next even vertex v, write k(w) for the number of even neighbors of odd vertex w already processed. If S is the set of outward neighbors of v and d is its size, then twice the sum of k over S is the sum of k over **all** neighbors of v plus d(d−1). In a square through v, a processed opposite corner contributes to the counts of both adjacent neighbors. Two outward edges force the opposite corner to be processed, and two inward edges force it to be unprocessed. A mixed pair cancels from the difference. This proves the test in `split_sum`.
* Keep a rounded upper bound m(w) in thousandths for each odd vertex. Either its expectation is already bounded or all its processed neighbors are successors with total cost at most k(w)m(w). For each outward subset passing the square test, average the m values and add one step. To update a neighbor w that might point into v, bound v again with w excluded. The conditional bound avoids allowing the same edge in both directions. Every integer division rounds conservatively.
* `Geom21` proves the reduction from a cube to these hypotheses. `Facet21End` proves preservation of the bounds, checks the finite tree with Lean's kernel via `decide +kernel`, then applies the result to every vertex.

Rebuild this section as a separate collection of modules with Lean 4.33.1 and the matching Mathlib. Save each block under the indicated filename. With the module directory on LEAN_PATH, compile in the order shown using `lean -j2 -o Name.olean Name.lean`. The final axiom checks report only propext, Classical.choice and Quot.sound.

The small Core21 module reproduces the definitions from @ChaloupeMusic's proposed statement #12 at 60baa70 and just the required lemmas from #696 at 5fafb64, including the AUSO core adapted from @DataCraftsmanAU (#441, #447). Keeping it separate avoids importing the full entropy and price calculations. Do not also import EdgeDegree or the statement in this separate build. The dimension-four argument is by @jamesl34j.

### Core21.lean

```lean
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Piecewise
import Mathlib.Algebra.BigOperators.Group.Finset.Sigma
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.IntervalCases
import Mathlib.Data.Finset.Sort
import Mathlib.Data.Finset.Max
import Mathlib.Data.Fintype.Perm
import Mathlib.Data.Fintype.Pi
import Mathlib.Data.Fin.Tuple.Basic
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.GCongr
import Mathlib.Tactic.Convert
import Mathlib.Data.Fintype.Card
import Mathlib.Data.Finset.Card
import Mathlib.Tactic.FieldSimp
namespace Bio

namespace RandomEdgeAUSO

/-- A vertex of the `n`-cube `{0,1}^n`. -/
abbrev Cube (n : ℕ) := Fin n → Bool

/-- Flip coordinate `i` of a vertex (api: PR #91's `flipv`, renamed per PR #12). -/
def flipAt {n : ℕ} (v : Cube n) (i : Fin n) : Cube n :=
  Function.update v i (!(v i))

/-- `v` is a sink of the face given by the partial assignment `p`
(`none` = free, `some b` = fixed to `b`): it agrees with every fixed
coordinate and has no out-edge at any free coordinate. -/
def IsSinkIn {n : ℕ} (orient : Cube n → Fin n → Bool) (p : Fin n → Option Bool) (v : Cube n) : Prop :=
  (∀ i b, p i = some b → v i = b) ∧ (∀ i, p i = none → orient v i = false)

/-- An acyclic unique sink orientation of the `n`-cube, bundled:
antisymmetry on every edge, a rank strictly increasing along out-edges and
bounded by `2^n` (no loss of generality on the finite cube: any acyclic
orientation admits such a rank, e.g. longest directed path ending at `v`),
and a unique sink in every face. -/
structure AUSO (n : ℕ) where
  orient : Cube n → Fin n → Bool
  consistent : ∀ v i, orient (flipAt v i) i = !(orient v i)
  rank : Cube n → ℕ
  rank_lt : ∀ v, rank v < 2 ^ n
  rank_mono : ∀ v i, orient v i = true → rank v < rank (flipAt v i)
  face_unique_sink : ∀ p : Fin n → Option Bool, ∃! v, IsSinkIn orient p v

/-- Out-neighbour coordinates of `v`: the indices `i` with an out-edge
`v → flipAt v i`. Distinct indices give distinct neighbours, so averaging
over this finset is the uniform Random-Edge choice. -/
def outIdx {n : ℕ} (O : AUSO n) (v : Cube n) : Finset (Fin n) :=
  Finset.univ.filter (fun i => O.orient v i = true)

/-- Fuel recursion for the expected hitting time: `0` at fuel `0` or at a
sink (no out-neighbours), else `1 +` the average over out-neighbours. -/
noncomputable def expAux {n : ℕ} (O : AUSO n) : ℕ → Cube n → ℝ
  | 0, _ => 0
  | k + 1, v =>
      if (outIdx O v).card = 0 then 0
      else 1 + (∑ i ∈ outIdx O v, expAux O k (flipAt v i)) / ((outIdx O v).card : ℝ)

/-- Expected Random-Edge steps from `v` to the sink of `O`, with fuel `2^n`;
adequate by `rank_lt` + `rank_mono` (see module doc). -/
noncomputable def expSteps {n : ℕ} (O : AUSO n) (v : Cube n) : ℝ :=
  expAux O (2 ^ n) v

end RandomEdgeAUSO
end Bio
namespace SuffixAUSO

open Bio.RandomEdgeAUSO

/-! ## Section 1: AUSO Core, Bellman Recursion, Outmap Bijection, Rank, Parity -/

lemma flipAt_self {n : ℕ} (v : Cube n) (i : Fin n) :
    flipAt v i i = !(v i) := by
  simp [flipAt]

lemma flipAt_ne_coord {n : ℕ} (v : Cube n) {i j : Fin n} (h : j ≠ i) :
    flipAt v i j = v j := by
  simp [flipAt, h]

lemma flipAt_involutive {n : ℕ} (v : Cube n) (i : Fin n) :
    flipAt (flipAt v i) i = v := by
  funext j
  by_cases h : j = i
  · subst h; simp [flipAt]
  · simp [flipAt, h]

lemma flipAt_ne {n : ℕ} (v : Cube n) (i : Fin n) :
    flipAt v i ≠ v := by
  intro h
  have := congrFun h i
  simp [flipAt] at this

lemma flipAt_inj {n : ℕ} (v : Cube n) {i j : Fin n}
    (h : flipAt v i = flipAt v j) : i = j := by
  by_contra hne
  have hi := congrFun h i
  simp [flipAt, hne] at hi

lemma flipAt_comm {n : ℕ} (v : Cube n) (i j : Fin n) :
    flipAt (flipAt v i) j = flipAt (flipAt v j) i := by
  funext k
  by_cases h1 : k = i <;> by_cases h2 : k = j
  · subst h1; subst h2; simp [flipAt]
  · subst h1; simp [flipAt, h2]
  · subst h2; simp [flipAt, h1]
  · simp [flipAt, h1, h2]

lemma mem_outIdx_iff {n : ℕ} (O : AUSO n) (v : Cube n) (i : Fin n) :
    i ∈ outIdx O v ↔ O.orient v i = true := by
  simp [outIdx]

lemma expAux_nonneg {n : ℕ} (O : AUSO n) :
    ∀ k v, (0 : ℝ) ≤ expAux O k v
  | 0, _ => le_rfl
  | k + 1, v => by
      simp only [expAux]
      split_ifs
      · exact le_rfl
      · have hsum : (0 : ℝ) ≤ ∑ i ∈ outIdx O v, expAux O k (flipAt v i) :=
          Finset.sum_nonneg (fun i _ => expAux_nonneg O k (flipAt v i))
        positivity

lemma expAux_stable_aux {n : ℕ} (O : AUSO n) :
    ∀ m k v, 2 ^ n - 1 - O.rank v ≤ m → m ≤ k →
      expAux O k v = expAux O m v
  | 0, k, v, hm, _ => by
      have hcard : (outIdx O v).card = 0 := by
        rw [Finset.card_eq_zero, Finset.eq_empty_iff_forall_notMem]
        intro i hi
        have hlt := O.rank_mono v i ((mem_outIdx_iff O v i).mp hi)
        have hlt2 := O.rank_lt (flipAt v i)
        omega
      cases k with
      | zero => rfl
      | succ k' => simp [expAux, hcard]
  | m + 1, k, v, hm, hmk => by
      obtain ⟨k', rfl⟩ : ∃ k', k = k' + 1 := ⟨k - 1, by omega⟩
      simp only [expAux]
      split_ifs with h0
      · rfl
      · congr 1
        congr 1
        apply Finset.sum_congr rfl
        intro i hi
        have hlt := O.rank_mono v i ((mem_outIdx_iff O v i).mp hi)
        have hlt2 := O.rank_lt (flipAt v i)
        exact expAux_stable_aux O m k' (flipAt v i) (by omega) (by omega)

lemma expAux_eq_expSteps {n : ℕ} (O : AUSO n) {k : ℕ} {v : Cube n}
    (hk : 2 ^ n - 1 - O.rank v ≤ k) :
    expAux O k v = expSteps O v := by
  unfold expSteps
  have h1 : 2 ^ n - 1 - O.rank v ≤ 2 ^ n := (Nat.sub_le _ _).trans (Nat.sub_le _ _)
  have hle : k ≤ 2 ^ n ∨ 2 ^ n ≤ k := le_total k (2 ^ n)
  rcases hle with h | h
  · exact (expAux_stable_aux O k (2 ^ n) v hk h).symm
  · exact expAux_stable_aux O (2 ^ n) k v h1 h

lemma expSteps_nonneg {n : ℕ} (O : AUSO n) (v : Cube n) :
    (0 : ℝ) ≤ expSteps O v :=
  expAux_nonneg O (2 ^ n) v

lemma expSteps_eq_zero_of_card_zero {n : ℕ} (O : AUSO n) {v : Cube n}
    (h0 : (outIdx O v).card = 0) :
    expSteps O v = 0 := by
  unfold expSteps
  have hpos : 0 < 2 ^ n := by positivity
  obtain ⟨m, hm⟩ : ∃ m, 2 ^ n = m + 1 := ⟨2 ^ n - 1, by omega⟩
  rw [hm, expAux, if_pos h0]

lemma expSteps_bellman {n : ℕ} (O : AUSO n) {v : Cube n}
    (hne : (outIdx O v).card ≠ 0) :
    expSteps O v =
      1 + (∑ i ∈ outIdx O v, expSteps O (flipAt v i)) / ((outIdx O v).card : ℝ) := by
  have hpos : 0 < 2 ^ n := by positivity
  obtain ⟨m, hm⟩ : ∃ m, 2 ^ n = m + 1 := ⟨2 ^ n - 1, by omega⟩
  change expAux O (2 ^ n) v = _
  rw [hm, expAux, if_neg hne]
  congr 1
  congr 1
  apply Finset.sum_congr rfl
  intro i hi
  have hlt := O.rank_mono v i ((mem_outIdx_iff O v i).mp hi)
  have hlt2 := O.rank_lt (flipAt v i)
  have hlt3 := O.rank_lt v
  exact expAux_eq_expSteps O (k := m) (v := flipAt v i) (by omega)

lemma expSteps_le_rank_gap {n : ℕ} (O : AUSO n) :
    ∀ m v, 2 ^ n - 1 - O.rank v ≤ m → expSteps O v ≤ (m : ℝ)
  | 0, v, hm => by
      have h0 : (outIdx O v).card = 0 := by
        rw [Finset.card_eq_zero, Finset.eq_empty_iff_forall_notMem]
        intro i hi
        have hlt := O.rank_mono v i ((mem_outIdx_iff O v i).mp hi)
        have hlt2 := O.rank_lt (flipAt v i)
        omega
      rw [expSteps_eq_zero_of_card_zero O h0]
      simp
  | m + 1, v, hm => by
      by_cases h0 : (outIdx O v).card = 0
      · rw [expSteps_eq_zero_of_card_zero O h0]
        positivity
      · rw [expSteps_bellman O h0]
        have hpos : (0 : ℝ) < ((outIdx O v).card : ℝ) := Nat.cast_pos.mpr (Nat.pos_of_ne_zero h0)
        have hsum : ∑ i ∈ outIdx O v, expSteps O (flipAt v i) ≤
            ∑ _i ∈ outIdx O v, (m : ℝ) := by
          apply Finset.sum_le_sum
          intro i hi
          have hlt := O.rank_mono v i ((mem_outIdx_iff O v i).mp hi)
          have hlt2 := O.rank_lt (flipAt v i)
          exact expSteps_le_rank_gap O m (flipAt v i) (by omega)
        rw [Finset.sum_const, nsmul_eq_mul] at hsum
        have hdiv : (∑ i ∈ outIdx O v, expSteps O (flipAt v i)) / ((outIdx O v).card : ℝ) ≤ m := by
          rw [div_le_iff₀ hpos]
          linarith
        push_cast
        linarith

lemma expSteps_le_pow_sub_one {n : ℕ} (O : AUSO n) (v : Cube n) :
    expSteps O v ≤ (2 ^ n - 1 : ℕ) :=
  expSteps_le_rank_gap O (2 ^ n - 1) v (by omega)

/-! ### Global sink and Szabó–Welzl partial reversal / outmap bijection -/

def IsUSO {n : ℕ} (orient : Cube n → Fin n → Bool) : Prop :=
  (∀ v i, orient (flipAt v i) i = !(orient v i)) ∧
  (∀ p : Fin n → Option Bool, ∃! v, IsSinkIn orient p v)

lemma uso_of_auso {n : ℕ} (O : AUSO n) : IsUSO O.orient :=
  ⟨O.consistent, O.face_unique_sink⟩

def reverseCoord {n : ℕ} (orient : Cube n → Fin n → Bool) (j : Fin n) :
    Cube n → Fin n → Bool :=
  fun v i => if i = j then !(orient v i) else orient v i

lemma isUSO_reverseCoord {n : ℕ} {orient : Cube n → Fin n → Bool}
    (hU : IsUSO orient) (j : Fin n) : IsUSO (reverseCoord orient j) := by
  refine ⟨?_, ?_⟩
  · intro v i
    simp only [reverseCoord]
    split_ifs with h
    · rw [hU.1 v i]
    · exact hU.1 v i
  · intro p
    cases hpj : p j with
    | some b =>
      obtain ⟨v, hv, huniq⟩ := hU.2 p
      refine ⟨v, ?_, ?_⟩
      · refine ⟨hv.1, fun i hi => ?_⟩
        have hne : i ≠ j := by intro heq; subst heq; rw [hpj] at hi; cases hi
        simp [reverseCoord, hne, hv.2 i hi]
      · intro w hw
        apply huniq w
        refine ⟨hw.1, fun i hi => ?_⟩
        have hne : i ≠ j := by intro heq; subst heq; rw [hpj] at hi; cases hi
        have := hw.2 i hi
        simp [reverseCoord, hne] at this
        exact this
    | none =>
      let p0 : Fin n → Option Bool := Function.update p j (some false)
      let p1 : Fin n → Option Bool := Function.update p j (some true)
      obtain ⟨s0, hs0, hu0⟩ := hU.2 p0
      obtain ⟨s1, hs1, hu1⟩ := hU.2 p1
      obtain ⟨s, hs, hus⟩ := hU.2 p
      have hs0_j : s0 j = false := hs0.1 j false (by simp [p0])
      have hs1_j : s1 j = true := hs1.1 j true (by simp [p1])
      have hs0_ne_s1 : s0 ≠ s1 := by
        intro h; have := congrFun h j; rw [hs0_j, hs1_j] at this; cases this
      have sub_sink : ∀ w, IsSinkIn (reverseCoord orient j) p w ↔
          (w = s0 ∨ w = s1) ∧ orient w j = true := by
        intro w
        constructor
        · intro hw
          have hw_sub : w = s0 ∨ w = s1 := by
            cases hwb : w j
            · left
              apply hu0 w
              refine ⟨fun i b hib => ?_, fun i hi => ?_⟩
              · by_cases hij : i = j
                · subst hij; simp [p0] at hib; subst hib; exact hwb
                · simp [p0, hij] at hib; exact hw.1 i b hib
              · have hij : i ≠ j := by intro h; subst h; simp [p0] at hi
                simp [p0, hij] at hi
                have := hw.2 i hi
                simp [reverseCoord, hij] at this
                exact this
            · right
              apply hu1 w
              refine ⟨fun i b hib => ?_, fun i hi => ?_⟩
              · by_cases hij : i = j
                · subst hij; simp [p1] at hib; subst hib; exact hwb
                · simp [p1, hij] at hib; exact hw.1 i b hib
              · have hij : i ≠ j := by intro h; subst h; simp [p1] at hi
                simp [p1, hij] at hi
                have := hw.2 i hi
                simp [reverseCoord, hij] at this
                exact this
          have hwj := hw.2 j hpj
          simp [reverseCoord] at hwj
          exact ⟨hw_sub, hwj⟩
        · rintro ⟨rfl | rfl, htrue⟩
          · refine ⟨fun i b hib => ?_, fun i hi => ?_⟩
            · have hij : i ≠ j := by intro h; subst h; rw [hpj] at hib; cases hib
              exact hs0.1 i b (by simp [p0, hij, hib])
            · by_cases hij : i = j
              · subst hij; simp [reverseCoord, htrue]
              · simp [reverseCoord, hij, hs0.2 i (by simp [p0, hij, hi])]
          · refine ⟨fun i b hib => ?_, fun i hi => ?_⟩
            · have hij : i ≠ j := by intro h; subst h; rw [hpj] at hib; cases hib
              exact hs1.1 i b (by simp [p1, hij, hib])
            · by_cases hij : i = j
              · subst hij; simp [reverseCoord, htrue]
              · simp [reverseCoord, hij, hs1.2 i (by simp [p1, hij, hi])]
      -- Show exactly one of s0, s1 has orient _ j = true
      have hs_eq : s = s0 ∨ s = s1 := by
        cases hsb : s j
        · left
          apply hu0 s
          refine ⟨fun i b hib => ?_, fun i hi => ?_⟩
          · by_cases hij : i = j
            · subst hij; simp [p0] at hib; subst hib; exact hsb
            · simp [p0, hij] at hib; exact hs.1 i b hib
          · have hij : i ≠ j := by intro h; subst h; simp [p0] at hi
            simp [p0, hij] at hi; exact hs.2 i hi
        · right
          apply hu1 s
          refine ⟨fun i b hib => ?_, fun i hi => ?_⟩
          · by_cases hij : i = j
            · subst hij; simp [p1] at hib; subst hib; exact hsb
            · simp [p1, hij] at hib; exact hs.1 i b hib
          · have hij : i ≠ j := by intro h; subst h; simp [p1] at hi
            simp [p1, hij] at hi; exact hs.2 i hi
      have s0_or_s1_sink : ∀ w, (w = s0 ∨ w = s1) → orient w j = false → w = s := by
        intro w hw hfalse
        apply hus w
        rcases hw with rfl | rfl
        · refine ⟨fun i b hib => ?_, fun i hi => ?_⟩
          · have hij : i ≠ j := by intro h; subst h; rw [hpj] at hib; cases hib
            exact hs0.1 i b (by simp [p0, hij, hib])
          · by_cases hij : i = j
            · subst hij; exact hfalse
            · exact hs0.2 i (by simp [p0, hij, hi])
        · refine ⟨fun i b hib => ?_, fun i hi => ?_⟩
          · have hij : i ≠ j := by intro h; subst h; rw [hpj] at hib; cases hib
            exact hs1.1 i b (by simp [p1, hij, hib])
          · by_cases hij : i = j
            · subst hij; exact hfalse
            · exact hs1.2 i (by simp [p1, hij, hi])
      rcases hs_eq with hss0 | hss1
      · -- s = s0, so orient s0 j = false, and orient s1 j must be true
        have h0f : orient s0 j = false := hss0 ▸ hs.2 j hpj
        have h1t : orient s1 j = true := by
          cases h1 : orient s1 j with
          | true => rfl
          | false =>
            have h1s := s0_or_s1_sink s1 (Or.inr rfl) h1
            exact absurd (h1s.trans hss0).symm hs0_ne_s1
        refine ⟨s1, (sub_sink s1).mpr ⟨Or.inr rfl, h1t⟩, fun w hw => ?_⟩
        obtain ⟨rfl | rfl, hwt⟩ := (sub_sink w).mp hw
        · rw [h0f] at hwt; cases hwt
        · rfl
      · -- s = s1, so orient s1 j = false, and orient s0 j must be true
        have h1f : orient s1 j = false := hss1 ▸ hs.2 j hpj
        have h0t : orient s0 j = true := by
          cases h0 : orient s0 j with
          | true => rfl
          | false =>
            have h0s := s0_or_s1_sink s0 (Or.inl rfl) h0
            exact absurd (h0s.trans hss1) hs0_ne_s1
        refine ⟨s0, (sub_sink s0).mpr ⟨Or.inl rfl, h0t⟩, fun w hw => ?_⟩
        obtain ⟨rfl | rfl, hwt⟩ := (sub_sink w).mp hw
        · rfl
        · rw [h1f] at hwt; cases hwt

def reverseSet {n : ℕ} (orient : Cube n → Fin n → Bool) (S : Finset (Fin n)) :
    Cube n → Fin n → Bool :=
  fun v i => if i ∈ S then !(orient v i) else orient v i

lemma isUSO_reverseSet {n : ℕ} {orient : Cube n → Fin n → Bool}
    (hU : IsUSO orient) (S : Finset (Fin n)) : IsUSO (reverseSet orient S) := by
  classical
  induction S using Finset.induction_on with
  | empty =>
    convert hU using 1
    funext v i; simp [reverseSet]
  | insert j S hj ih =>
    have hstep := isUSO_reverseCoord ih j
    convert hstep using 1
    funext v i
    by_cases hij : i = j
    · subst hij; simp [reverseSet, reverseCoord, hj]
    · simp [reverseSet, reverseCoord, hij]

lemma outIdx_bijective {n : ℕ} (O : AUSO n) :
    Function.Bijective (outIdx O) := by
  classical
  have huniq : ∀ S : Finset (Fin n), ∃! v : Cube n, outIdx O v = S := by
    intro S
    obtain ⟨v, hv, hu⟩ := (isUSO_reverseSet (uso_of_auso O) S).2 (fun _ => none)
    have hiff : ∀ w, IsSinkIn (reverseSet O.orient S) (fun _ => none) w ↔ outIdx O w = S := by
      intro w
      constructor
      · intro hw
        ext i
        rw [mem_outIdx_iff]
        have hi := hw.2 i rfl
        simp only [reverseSet] at hi
        by_cases h : i ∈ S
        · simp [h] at hi
          exact ⟨fun _ => h, fun _ => hi⟩
        · simp [h] at hi
          exact ⟨fun ht => (by rw [hi] at ht; cases ht), fun h' => absurd h' h⟩
      · intro heq
        refine ⟨fun i b h => (by cases h), fun i _ => ?_⟩
        simp only [reverseSet]
        by_cases h : i ∈ S
        · have ht : O.orient w i = true := (mem_outIdx_iff O w i).mp (heq.symm ▸ h)
          simp [h, ht]
        · have hf : O.orient w i = false := by
            cases ho : O.orient w i with
            | false => rfl
            | true => exact absurd (heq ▸ (mem_outIdx_iff O w i).mpr ho) h
          simp [h, hf]
    exact ⟨v, (hiff v).mp hv, fun w hw => hu w ((hiff w).mpr hw)⟩
  refine ⟨?_, ?_⟩
  · intro u v huv
    obtain ⟨w, _, hu⟩ := huniq (outIdx O v)
    exact (hu u huv).trans (hu v rfl).symm
  · intro S
    obtain ⟨v, hv, _⟩ := huniq S
    exact ⟨v, hv⟩

noncomputable def globalSink {n : ℕ} (O : AUSO n) : Cube n :=
  Classical.choose ((outIdx_bijective O).2 ∅)

lemma outIdx_globalSink {n : ℕ} (O : AUSO n) :
    outIdx O (globalSink O) = ∅ :=
  Classical.choose_spec ((outIdx_bijective O).2 ∅)

lemma outIdx_eq_empty_iff {n : ℕ} (O : AUSO n) (v : Cube n) :
    outIdx O v = ∅ ↔ v = globalSink O := by
  constructor
  · intro h
    exact (outIdx_bijective O).1 (h.trans (outIdx_globalSink O).symm)
  · rintro rfl; exact outIdx_globalSink O

lemma card_outIdx_eq_zero_iff {n : ℕ} (O : AUSO n) (v : Cube n) :
    (outIdx O v).card = 0 ↔ v = globalSink O := by
  rw [Finset.card_eq_zero, outIdx_eq_empty_iff]

/-! ### Hypercube parity and bijective topological rank -/

lemma card_cube (n : ℕ) : Fintype.card (Cube n) = 2 ^ n := by
  simp [Cube]

/-- A bijective topological ordering `topoEquiv O : Fin (2 ^ n) ≃ Cube n`
sorted by increasing `O.rank`. -/
noncomputable def topoEquiv {n : ℕ} (O : AUSO n) : Fin (2 ^ n) ≃ Cube n := by
  classical
  let e0 : Cube n ≃ Fin (2 ^ n) := Fintype.equivFinOfCardEq (card_cube n)
  let key : Cube n → ℕ := fun v => O.rank v * 2 ^ n + (e0 v).val
  have hkey_inj : Function.Injective key := by
    intro u v huv
    have hmod : (e0 u).val = (e0 v).val := by
      have := congrArg (· % 2 ^ n) huv
      simp only [key, Nat.mul_add_mod_self_right] at this
      rwa [Nat.mod_eq_of_lt (e0 u).isLt, Nat.mod_eq_of_lt (e0 v).isLt] at this
    exact e0.injective (Fin.ext hmod)
  let S : Finset ℕ := Finset.univ.image key
  have hScard : S.card = 2 ^ n := by
    rw [Finset.card_image_of_injective _ hkey_inj, Finset.card_univ, card_cube]
  let iso := S.orderIsoOfFin hScard
  refine Equiv.ofBijective (fun k : Fin (2 ^ n) =>
    Classical.choose (Finset.mem_image.mp (iso k).2)) ?_
  have hspec : ∀ k, key (Classical.choose (Finset.mem_image.mp (iso k).2)) = (iso k).1 :=
    fun k => (Classical.choose_spec (Finset.mem_image.mp (iso k).2)).2
  constructor
  · intro a b hab
    dsimp only at hab
    have h1 : (iso a).1 = (iso b).1 := by rw [← hspec a, ← hspec b, hab]
    exact iso.injective (Subtype.ext h1)
  · intro v
    have hvS : key v ∈ S := Finset.mem_image_of_mem key (Finset.mem_univ v)
    refine ⟨iso.symm ⟨key v, hvS⟩, ?_⟩
    apply hkey_inj
    rw [hspec]
    simp

noncomputable def topoRank {n : ℕ} (O : AUSO n) (v : Cube n) : Fin (2 ^ n) :=
  (topoEquiv O).symm v

lemma topoRank_lt_of_orient {n : ℕ} (O : AUSO n) {v : Cube n} {i : Fin n}
    (h : O.orient v i = true) :
    (topoRank O v : ℕ) < (topoRank O (flipAt v i) : ℕ) := by
  classical
  -- Unpack the key monotonicity of topoEquiv
  let e0 : Cube n ≃ Fin (2 ^ n) := Fintype.equivFinOfCardEq (card_cube n)
  let key : Cube n → ℕ := fun u => O.rank u * 2 ^ n + (e0 u).val
  have hkey_inj : Function.Injective key := by
    intro u w huw
    have hmod : (e0 u).val = (e0 w).val := by
      have := congrArg (· % 2 ^ n) huw
      simp only [key, Nat.mul_add_mod_self_right] at this
      rwa [Nat.mod_eq_of_lt (e0 u).isLt, Nat.mod_eq_of_lt (e0 w).isLt] at this
    exact e0.injective (Fin.ext hmod)
  let S : Finset ℕ := Finset.univ.image key
  have hScard : S.card = 2 ^ n := by
    rw [Finset.card_image_of_injective _ hkey_inj, Finset.card_univ, card_cube]
  let iso := S.orderIsoOfFin hScard
  have hkey_eq : ∀ k : Fin (2 ^ n), key (topoEquiv O k) = (iso k).1 := by
    intro k
    exact (Classical.choose_spec (Finset.mem_image.mp (iso k).2)).2
  have hlt_key : key v < key (flipAt v i) := by
    have hr := O.rank_mono v i h
    have h1 := (e0 v).isLt
    have h2 := (e0 (flipAt v i)).isLt
    dsimp only [key]
    have hmul : O.rank v * 2 ^ n + 2 ^ n ≤ O.rank (flipAt v i) * 2 ^ n := by
      have := Nat.mul_le_mul_right (2 ^ n) hr
      rwa [Nat.succ_mul] at this
    omega
  have h1 : (iso (topoRank O v)).1 < (iso (topoRank O (flipAt v i))).1 := by
    rw [← hkey_eq, ← hkey_eq]
    simp only [topoRank, Equiv.apply_symm_apply]
    exact hlt_key
  exact Fin.lt_def.mp ((iso.lt_iff_lt).mp (Subtype.mk_lt_mk.mpr h1))

lemma topoRank_globalSink {n : ℕ} (O : AUSO n) :
    (topoRank O (globalSink O) : ℕ) = 2 ^ n - 1 := by
  -- Every vertex v != globalSink has an out-neighbor of strictly larger topoRank,
  -- so the vertex of maximum topoRank must be globalSink.
  have hpos : 0 < 2 ^ n := by positivity
  let vmax := topoEquiv O ⟨2 ^ n - 1, by omega⟩
  have hvmax_rank : (topoRank O vmax : ℕ) = 2 ^ n - 1 := by
    simp [topoRank, vmax]
  have hvmax_sink : vmax = globalSink O := by
    rw [← card_outIdx_eq_zero_iff, Finset.card_eq_zero, Finset.eq_empty_iff_forall_notMem]
    intro i hi
    have hlt := topoRank_lt_of_orient O ((mem_outIdx_iff O vmax i).mp hi)
    have hbound := (topoRank O (flipAt vmax i)).isLt
    omega
  rw [← hvmax_sink, hvmax_rank]


noncomputable section
def idx {n : ℕ} (O : AUSO n) (v : Cube n) := (topoRank O v).val+1

theorem idx_inj {n : ℕ} (O : AUSO n) : Function.Injective (idx O) := by
  intro u v h
  apply (topoEquiv O).symm.injective
  exact Fin.ext (Nat.succ.inj h)

theorem idx_last {n : ℕ} (O : AUSO n) : idx O (globalSink O) = 2^n := by
  unfold idx
  rw [topoRank_globalSink]
  have : 0 < 2^n := by positivity
  omega

end
end SuffixAUSO
namespace SiblingWalk
open Finset Bio.RandomEdgeAUSO SuffixAUSO
theorem separate {n : ℕ} (O : AUSO n) (v w : Cube n) (S : Finset (Fin n))
    (hfix : ∀ i ∉ S, w i = v i) (hori : ∀ i ∈ S, O.orient w i = O.orient v i) :
    w = v := by
  let p : Fin n → Option Bool := fun i => if i ∈ S then none else some (v i)
  obtain ⟨u,_,uniq⟩ := (isUSO_reverseSet (uso_of_auso O) (outIdx O v)).2 p
  have claim (a : Cube n) (ha : ∀ i ∉ S, a i = v i)
      (ho : ∀ i ∈ S, O.orient a i = O.orient v i) : a = u := by
    apply uniq
    constructor
    · intro i b hb
      by_cases hi : i ∈ S
      · simp [p,hi] at hb
      simp [p,hi] at hb
      exact (ha i hi).trans hb
    intro i hi
    have he : i ∈ S := by simpa [p] using hi
    simp only [reverseSet,mem_outIdx_iff,ho i he]
    cases O.orient v i <;> simp
  exact (claim w hfix hori).trans (claim v (fun _ _ => rfl) (fun _ _ => rfl)).symm

theorem back {n : ℕ} (O : AUSO n) {v : Cube n} {i : Fin n} (hi : O.orient v i = false) :
    (topoRank O (flipAt v i)).val < (topoRank O v).val := by
  have h := topoRank_lt_of_orient O (show O.orient (flipAt v i) i = true by
    rw [O.consistent,hi]; rfl)
  rwa [flipAt_involutive] at h

end SiblingWalk
namespace OrderFilter
open Finset Bio.RandomEdgeAUSO SuffixAUSO SiblingWalk
noncomputable section

/-- A vertex pointing outward along a whole face precedes every
vertex of that face. A vertex pointing inward comes after them. -/
theorem extreme {n : ℕ} (O : AUSO n) (v w : Cube n) (S : Finset (Fin n))
    (hfix : ∀ i ∉ S, w i = v i) (b : Bool) (hb : ∀ i ∈ S, O.orient v i = b) :
    if b then idx O v ≤ idx O w else idx O w ≤ idx O v := by
  classical
  let T := univ.filter fun y : Cube n => ∀ i ∉ S, y i = v i
  have hw : w ∈ T := mem_filter.mpr ⟨Finset.mem_univ _, hfix⟩
  have stays (u : Cube n) (hu : u ∈ T) (j : Fin n) (hj : j ∈ S) : flipAt u j ∈ T := by
    refine mem_filter.mpr ⟨Finset.mem_univ _,fun i hi => ?_⟩
    rw [flipAt_ne_coord _ (show i ≠ j by rintro rfl; contradiction)]
    exact (mem_filter.mp hu).2 i hi
  cases b
  · obtain ⟨u,hu,he⟩ := exists_max_image T (idx O) ⟨w,hw⟩
    have e : u = v := by
      apply separate O v u S (mem_filter.mp hu).2
      intro i hi
      rw [hb i hi]
      apply Bool.eq_false_iff.mpr
      intro h
      exact (not_lt_of_ge (he _ (stays u hu i hi)))
        (Nat.succ_lt_succ (topoRank_lt_of_orient O h))
    subst u
    exact he w hw
  obtain ⟨u,hu,he⟩ := exists_min_image T (idx O) ⟨w,hw⟩
  have e : u = v := by
    apply separate O v u S (mem_filter.mp hu).2
    intro i hi
    rw [hb i hi]
    by_contra h
    exact (not_lt_of_ge (he _ (stays u hu i hi)))
      (Nat.succ_lt_succ (back O (Bool.eq_false_iff.mpr h)))
  subst u
  exact he w hw

end
end OrderFilter
```

### Facet21Base.lean

```lean
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Piecewise
import Mathlib.Algebra.BigOperators.Group.Finset.Sigma
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.IntervalCases

namespace Facet21
noncomputable section
structure Pt where
  r : ℕ
  e : ℝ

def nbr (v : ℕ) := [v ^^^ 1, v ^^^ 2, v ^^^ 4, v ^^^ 8]
def ev := [0,3,5,6,9,10,12,15]
def od := [1,2,4,7,8,11,13,14]
def dest (x : ℕ → Pt) (v : ℕ) := (nbr v).filter fun w => decide ((x v).r < (x w).r)
def cost (x : ℕ → Pt) (s : List ℕ) := (s.map fun w => 1 + (x w).e).sum

structure Basic (x : ℕ → Pt) : Prop where
  inj : ∀ v < 16, ∀ w < 16, (x v).r = (x w).r → v = w
  stop : (x 0).e = 0
  live : ∀ v < 16, v ≠ 0 → dest x v ≠ []
  bell : ∀ v < 16, ((dest x v).length : ℝ) * (x v).e = cost x (dest x v)
  rect : ∀ v ∈ ev, ∀ a ∈ nbr v, ∀ b ∈ nbr v, a ≠ b →
    (a ∈ dest x v → b ∈ dest x v → (x v).r < (x (v ^^^ a ^^^ b)).r) ∧
    (a ∉ dest x v → b ∉ dest x v → (x (v ^^^ a ^^^ b)).r < (x v).r)
  high : ∀ v ∈ [3,5,6,9,10,12,15], (x v).r < (x 0).r
  mid : ∀ v ∈ [5,6,9,10,12], (x v).r < (x 3).r
  low : ∀ v ∈ [6,9,10], (x v).r < (x 5).r

end
end Facet21
```

### Facet21Sum.lean

```lean
import Facet21Base

/- Count the processed diagonals of squares twice. At a vertex v, every
square with two outward edges contributes one extra count to the outward
side. Squares with two inward edges contribute none. -/
namespace Facet21
open Finset

private theorem nb_facts : ∀ v ∈ ev, (nbr v).Nodup ∧
    ∀ a ∈ nbr v, (nbr a).Nodup ∧
      (nbr a).toFinset = (nbr v).toFinset.image (fun b => v ^^^ a ^^^ b) ∧
      ∀ b ∈ nbr v, v ^^^ a ^^^ b = v ^^^ b ^^^ a ∧ (a = b → v ^^^ a ^^^ b = v) := by
  decide +kernel

private theorem count_sum (l : List ℕ) (hl : l.Nodup) (p : ℕ → Bool) :
    (l.filter p).length = ∑ i ∈ l.toFinset, if p i then 1 else 0 := by
  rw [List.sum_toFinset _ hl]
  clear hl
  induction l with
  | nil => simp
  | cons a l ih => cases h : p a <;> simp [h, ih, Nat.add_comm]

theorem split_sum {x : ℕ → Pt} (hx : Basic x) {v : ℕ} (hv : v ∈ ev) {k : ℕ → ℕ}
    (hk : ∀ w ∈ nbr v, k w = ((nbr w).filter fun u => decide ((x v).r < (x u).r)).length) :
    2 * ((dest x v).map k).sum = ((nbr v).map k).sum +
      (dest x v).length * ((dest x v).length - 1) := by
  let T := (nbr v).toFinset
  let D := (dest x v).toFinset
  let C (a b : ℕ) : ℕ := if (x v).r < (x (v ^^^ a ^^^ b)).r then 1 else 0
  let J (a : ℕ) : ℕ := if a ∈ D then 1 else 0
  obtain ⟨nt,n⟩ := nb_facts v hv
  have nd : (dest x v).Nodup := nt.filter _
  have sub : D ⊆ T := fun _ ha =>
    List.mem_toFinset.mpr (List.mem_filter.mp (List.mem_toFinset.mp ha)).1
  have row (a : ℕ) (ha : a ∈ T) : k a = ∑ b ∈ T, C a b := by
    have ha' := List.mem_toFinset.mp ha
    rw [hk a ha',count_sum _ (n a ha').1,(n a ha').2.1,sum_image]
    · simp [T,C]
    intro b _ c _ h
    have e := congrArg (fun z => (v ^^^ a) ^^^ z) h
    simpa [← Nat.xor_assoc] using e
  have pair (a : ℕ) (ha : a ∈ T) (b : ℕ) (hb : b ∈ T) :
      J a * C a b + J b * C b a + (if a = b then J a else 0) =
        C a b + J a * J b := by
    have ha' := List.mem_toFinset.mp ha
    have hb' := List.mem_toFinset.mp hb
    obtain ⟨symm,diag⟩ := (n a ha').2.2 b hb'
    unfold C J D
    rw [← symm]
    simp only [List.mem_toFinset]
    by_cases he : a = b
    · subst b
      rw [diag rfl]
      by_cases e : a ∈ dest x v <;> simp [e]
    obtain ⟨hin,hout⟩ := hx.rect v hv a ha' b hb' he
    by_cases a' : a ∈ dest x v <;> by_cases b' : b ∈ dest x v
    · simp [he, a', b', hin a' b']
    · simp [he, a', b']
    · simp [he, a', b']
    · simp [he, a', b', (hout a' b').not_gt]
  have j : ∑ a ∈ T, J a = D.card := by
    simp only [J,← sum_filter,filter_mem_eq_inter,inter_eq_right.mpr sub,sum_const,
      smul_eq_mul,mul_one]
  have t : (∑ a ∈ T, ∑ b ∈ T, C a b) = ∑ a ∈ T, k a :=
    (sum_congr rfl row).symm
  have d : (∑ a ∈ T, ∑ b ∈ T, J a * C a b) = ∑ a ∈ D, k a := by
    simp only [← mul_sum]
    rw [sum_congr (s₂ := T) (g := fun a => J a * k a) rfl
      (fun a ha => congrArg (J a * ·) (row a ha).symm)]
    simp [J, inter_eq_right.mpr sub]
  have e := sum_congr (s₁ := T) rfl (fun a ha =>
    sum_congr (s₁ := T) rfl (fun b hb => pair a ha b hb))
  simp only [sum_add_distrib,sum_ite_eq] at e
  rw [sum_comm (f := fun a b => J b * C b a),d,t] at e
  have diag : (∑ a ∈ T, if a ∈ T then J a else 0) = D.card :=
    (sum_congr rfl (fun a ha => if_pos ha)).trans j
  rw [diag] at e
  have jj : (∑ a ∈ T, ∑ b ∈ T, J a * J b) = D.card * D.card := by
    simp only [← mul_sum, ← sum_mul, j]
  rw [jj] at e
  rw [← List.sum_toFinset _ nd,← List.sum_toFinset _ nt,← List.toFinset_card_of_nodup nd]
  change 2 * ∑ a ∈ D, k a = (∑ a ∈ T, k a) + D.card * (D.card - 1)
  rw [Nat.mul_sub, mul_one]
  have : D.card ≤ D.card * D.card := Nat.le_mul_self _
  omega

#print axioms split_sum
end Facet21
```

### Geom21.lean

```lean
import Core21
import Facet21Base
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Data.Fintype.Perm
import Mathlib.Data.List.Nodup
import Mathlib.Tactic.FinCases

namespace Facet21
open Finset Bio.RandomEdgeAUSO SuffixAUSO
noncomputable section

namespace Geometry

abbrev Perm := Equiv.Perm (Fin 4)

variable (O : AUSO 4) (p : Perm)

/-- Relabel the sink as zero and assign bit i to the ambient direction p i. -/
def vertex (v : ℕ) : Cube 4 := fun j =>
  if v.testBit (p.symm j).val then !(globalSink O j) else globalSink O j

def points (v : ℕ) : Pt := ⟨idx O (vertex O p v),expSteps O (vertex O p v)⟩

theorem vertex_zero : vertex O p 0 = globalSink O := by
  funext j
  simp [vertex]

theorem vertex_inj {v w : ℕ} (hv : v < 16) (hw : w < 16)
    (h : vertex O p v = vertex O p w) : v = w := by
  apply Nat.eq_of_testBit_eq
  intro i
  by_cases hi : i < 4
  · have e := congrFun h (p ⟨i,hi⟩)
    simp only [vertex, Equiv.symm_apply_apply] at e
    cases hv' : v.testBit i <;> cases hw' : w.testBit i <;> simp_all
  have hpow : 16 ≤ 2^i := Nat.pow_le_pow_right (by decide : 0 < 2) (show 4 ≤ i by omega)
  rw [Nat.testBit_lt_two_pow (hv.trans_le hpow),Nat.testBit_lt_two_pow (hw.trans_le hpow)]

theorem rank_inj (v : ℕ) (hv : v < 16) (w : ℕ) (hw : w < 16)
    (h : (points O p v).r = (points O p w).r) : v = w :=
  vertex_inj O p hv hw (idx_inj O h)

theorem covers (u : Cube 4) : ∃ i < 16, expSteps O u = (points O p i).e := by
  let f : Fin 16 → Cube 4 := fun i => vertex O p i.val
  have inj : Function.Injective f :=
    fun i j h => Fin.ext (vertex_inj O p i.isLt j.isLt h)
  have bij := (Fintype.bijective_iff_injective_and_card f).mpr
    ⟨inj,by rw [Fintype.card_fin,card_cube]; decide⟩
  obtain ⟨i,rfl⟩ := bij.surjective u
  exact ⟨i.val,i.isLt,rfl⟩

def toggle (v : ℕ) (i : Fin 4) := v ^^^ (2 ^ i.val)

theorem flip (v : ℕ) (i : Fin 4) :
    vertex O p (toggle v i) = flipAt (vertex O p v) (p i) := by
  funext j
  obtain ⟨k,rfl⟩ := p.surjective j
  by_cases hk : k = i
  · subst k
    rw [flipAt_self]
    cases h : v.testBit i.val <;> simp [vertex,toggle,h]
  rw [flipAt_ne_coord _ (fun h => hk (p.injective h))]
  have ne : i.val ≠ k.val := fun h => hk (Fin.ext h.symm)
  simp [vertex,toggle,ne]

theorem neighbor (v a : ℕ) : a ∈ nbr v ↔ ∃ i, a = toggle v i := by
  simp only [nbr,List.mem_cons,List.not_mem_nil,or_false]
  constructor
  · rintro (rfl|rfl|rfl|rfl)
    · exact ⟨0,rfl⟩
    · exact ⟨1,rfl⟩
    · exact ⟨2,rfl⟩
    exact ⟨3,rfl⟩
  rintro ⟨i,rfl⟩
  fin_cases i
  · exact Or.inl rfl
  · exact Or.inr (Or.inl rfl)
  · exact Or.inr (Or.inr (Or.inl rfl))
  exact Or.inr (Or.inr (Or.inr rfl))

theorem ahead (v : ℕ) (i : Fin 4) :
    (points O p v).r < (points O p (toggle v i)).r ↔ O.orient (vertex O p v) (p i) = true := by
  change idx O (vertex O p v) < idx O (vertex O p (toggle v i)) ↔ _
  rw [flip]
  constructor
  · intro lt
    by_contra h
    have b := SiblingWalk.back O (Bool.eq_false_iff.mpr h)
    exact (not_lt_of_gt b) (Nat.lt_of_succ_lt_succ lt)
  intro h
  exact Nat.succ_lt_succ (topoRank_lt_of_orient O h)

theorem arc (v : ℕ) (i : Fin 4) :
    toggle v i ∈ dest (points O p) v ↔ O.orient (vertex O p v) (p i) = true := by
  rw [dest,List.mem_filter,decide_eq_true_eq,ahead,
    and_iff_right ((neighbor v (toggle v i)).mpr ⟨i,rfl⟩)]

theorem live (v : ℕ) (hv : v < 16) (hne : v ≠ 0) : dest (points O p) v ≠ [] := by
  have ne : vertex O p v ≠ globalSink O := by
    rw [← vertex_zero O p]
    exact fun h => hne (vertex_inj O p hv (by decide) h)
  have hd := mt (card_outIdx_eq_zero_iff O _).mp ne
  obtain ⟨j,hj⟩ := card_pos.mp (Nat.pos_of_ne_zero hd)
  obtain ⟨i,rfl⟩ := p.surjective j
  have h := (arc O p v i).mpr ((mem_outIdx_iff O _ _).mp hj)
  intro e
  rw [e] at h
  contradiction

theorem filter_step (b : ℕ → Bool) (f : ℕ → ℝ) (a : ℕ) (s : List ℕ) :
    (((a :: s).filter b).map f).sum =
      (if b a then f a else 0) + ((s.filter b).map f).sum := by
  cases h : b a <;> simp [h]

theorem sum_dest (v : ℕ) (f : Cube 4 → ℝ) :
    ((dest (points O p) v).map fun w => f (vertex O p w)).sum =
      ∑ j ∈ outIdx O (vertex O p v), f (flipAt (vertex O p v) j) := by
  rw [outIdx,sum_filter,← Equiv.sum_comp p,Fin.sum_univ_four]
  change ((([toggle v 0,toggle v 1,toggle v 2,toggle v 3]).filter
    fun w => decide ((points O p v).r < (points O p w).r)).map
    fun w => f (vertex O p w)).sum = _
  simp only [filter_step,decide_eq_true_eq,ahead,flip,List.filter_nil,List.map_nil,
    List.sum_nil,add_zero,add_assoc]

theorem bell (v : ℕ) :
    ((dest (points O p) v).length : ℝ) * (points O p v).e =
      cost (points O p) (dest (points O p) v) := by
  have len := sum_dest O p v (fun _ => 1)
  simp [List.map_const',List.sum_replicate] at len
  change ((dest (points O p) v).length : ℝ) * expSteps O (vertex O p v) =
    ((dest (points O p) v).map fun w => 1 + expSteps O (vertex O p w)).sum
  rw [sum_dest O p v (fun u => 1 + expSteps O u),sum_add_distrib,sum_const,nsmul_eq_mul,mul_one]
  have eq : ((dest (points O p) v).length : ℝ) = (outIdx O (vertex O p v)).card := by
    exact_mod_cast len
  rw [eq]
  by_cases hd : (outIdx O (vertex O p v)).card = 0
  · rw [card_eq_zero.mp hd]
    simp
  have hp : ((outIdx O (vertex O p v)).card:ℝ) ≠ 0 := by exact_mod_cast hd
  rw [expSteps_bellman O hd,mul_add,mul_one,mul_div_cancel₀ _ hp]

/-- Opposite vertices of a square have a strict order whenever both edges
at the first vertex point the same way. -/
theorem compare_corner (u : Cube 4) (i j : Fin 4) (ne : i ≠ j)
    (b : Bool) (hi : O.orient u i = b) (hj : O.orient u j = b) :
    if b then idx O u < idx O (flipAt (flipAt u i) j)
    else idx O (flipAt (flipAt u i) j) < idx O u := by
  have neq : idx O (flipAt (flipAt u i) j) ≠ idx O u := by
    intro e
    have h := congrArg (fun w => flipAt w j) (idx_inj O e)
    simp only [flipAt_involutive] at h
    exact ne (flipAt_inj u h)
  have hfix (k : Fin 4) (hk : k ∉ ({i,j} : Finset (Fin 4))) :
      flipAt (flipAt u i) j k = u k := by
    simp at hk
    rw [flipAt_ne_coord _ hk.2,flipAt_ne_coord _ hk.1]
  have hb (k : Fin 4) (hk : k ∈ ({i,j} : Finset (Fin 4))) : O.orient u k = b := by
    simp only [mem_insert,mem_singleton] at hk
    rcases hk with rfl|rfl
    · exact hi
    exact hj
  have e := OrderFilter.extreme O u (flipAt (flipAt u i) j) {i,j} hfix b hb
  cases b
  · exact lt_of_le_of_ne e neq
  exact lt_of_le_of_ne e neq.symm

theorem rect (v a : ℕ) (ha : a ∈ nbr v) (b : ℕ) (hb : b ∈ nbr v) (ne : a ≠ b) :
    (a ∈ dest (points O p) v → b ∈ dest (points O p) v →
      (points O p v).r < (points O p (v ^^^ a ^^^ b)).r) ∧
    (a ∉ dest (points O p) v → b ∉ dest (points O p) v →
      (points O p (v ^^^ a ^^^ b)).r < (points O p v).r) := by
  obtain ⟨i,rfl⟩ := (neighbor _ _).mp ha
  obtain ⟨j,rfl⟩ := (neighbor _ _).mp hb
  have hij : p i ≠ p j := fun h => ne (congrArg (toggle v) (p.injective h))
  have eq : v ^^^ toggle v i ^^^ toggle v j = toggle (toggle v i) j := by
    unfold toggle
    rw [← Nat.xor_assoc v v,Nat.xor_self,Nat.zero_xor,
      ← Nat.xor_assoc,Nat.xor_comm _ v]
  rw [arc,arc,eq]
  simp only [points,flip]
  constructor
  · exact fun hi hj => compare_corner O _ _ _ hij true hi hj
  exact fun hi hj => compare_corner O _ _ _ hij false
    (Bool.eq_false_iff.mpr hi) (Bool.eq_false_iff.mpr hj)

theorem high (v : ℕ) (hv : v ∈ [3,5,6,9,10,12,15]) :
    (points O p v).r < (points O p 0).r := by
  have h : v < 16 ∧ v ≠ 0 := by simp at hv; omega
  refine lt_of_le_of_ne ?_ (fun e => h.2 (rank_inj O p _ h.1 _ (by decide) e))
  change idx O (vertex O p v) ≤ idx O (vertex O p 0)
  rw [vertex_zero,idx_last]
  exact (topoRank O _).isLt

/-- The normalized coordinates maximize the rank of 3 and, among ties,
the rank of 5. There are 16 distinct positive ranks. -/
def score := 16 * (points O p 3).r + (points O p 5).r

def Moves (q : Perm) (a b : ℕ) := ∀ i : Fin 4, a.testBit i.val = b.testBit (q i).val

instance (q : Perm) (a b : ℕ) : Decidable (Moves q a b) := by
  unfold Moves
  infer_instance

theorem permute (q : Perm) (a b : ℕ) (h : Moves q a b) :
    (points O (q.trans p) a).r = (points O p b).r := by
  unfold Moves at h
  change idx O (vertex O (q.trans p) a) = idx O (vertex O p b)
  apply congrArg (idx O)
  funext j
  simp only [vertex,Equiv.symm_trans_apply,h,Equiv.apply_symm_apply]

theorem first_move (v : ℕ) (hv : v ∈ [5,6,9,10,12]) :
    v < 16 ∧ v ≠ 3 ∧ ∃ q : Perm, Moves q 3 v := by
  simp only [List.mem_cons,List.not_mem_nil,or_false] at hv
  refine ⟨by omega,by omega,?_⟩
  rcases hv with rfl|rfl|rfl|rfl|rfl
  · exact ⟨Equiv.swap 1 2,by decide⟩
  · exact ⟨Equiv.swap 0 2,by decide⟩
  · exact ⟨Equiv.swap 1 3,by decide⟩
  · exact ⟨Equiv.swap 0 3,by decide⟩
  exact ⟨(Equiv.swap 0 2).trans (Equiv.swap 1 3),by decide⟩

theorem second_move (v : ℕ) (hv : v ∈ [6,9,10]) :
    v < 16 ∧ v ≠ 5 ∧ ∃ q : Perm, Moves q 3 3 ∧ Moves q 5 v := by
  simp only [List.mem_cons,List.not_mem_nil,or_false] at hv
  refine ⟨by omega,by omega,?_⟩
  rcases hv with rfl|rfl|rfl
  · exact ⟨Equiv.swap 0 1,by decide⟩
  · exact ⟨Equiv.swap 2 3,by decide⟩
  exact ⟨(Equiv.swap 0 1).trans (Equiv.swap 2 3),by decide⟩

theorem mid (best : ∀ q, score O q ≤ score O p)
    (v : ℕ) (hv : v ∈ [5,6,9,10,12]) : (points O p v).r < (points O p 3).r := by
  obtain ⟨lt,ne,q,hq⟩ := first_move v hv
  have h := best (q.trans p)
  unfold score at h
  rw [permute O p q _ _ hq] at h
  have b : (points O p 5).r ≤ 16 := (topoRank O _).isLt
  have a : 1 ≤ (points O (q.trans p) 5).r := Nat.succ_pos _
  exact lt_of_le_of_ne (by omega) (fun e => ne (rank_inj O p _ lt _ (by decide) e))

theorem low (best : ∀ q, score O q ≤ score O p)
    (v : ℕ) (hv : v ∈ [6,9,10]) : (points O p v).r < (points O p 5).r := by
  obtain ⟨lt,ne,q,h3,h5⟩ := second_move v hv
  have h := best (q.trans p)
  unfold score at h
  rw [permute O p q _ _ h3,permute O p q _ _ h5] at h
  exact lt_of_le_of_ne (by omega) (fun e => ne (rank_inj O p _ lt _ (by decide) e))

end Geometry

open Geometry

theorem realize (O : AUSO 4) : ∃ x : ℕ → Pt, Basic x ∧
    ∀ v : Cube 4, ∃ i < 16, expSteps O v = (x i).e := by
  classical
  obtain ⟨p,_,hp⟩ := exists_max_image univ (score O) ⟨Equiv.refl _,mem_univ _⟩
  have best (q) := hp q (mem_univ _)
  refine ⟨points O p,⟨rank_inj O p,?_,live O p,fun v _ => bell O p v,
    fun v _ => rect O p v,high O p,mid O p best,low O p best⟩,covers O p⟩
  change expSteps O (vertex O p 0) = 0
  rw [vertex_zero]
  exact expSteps_eq_zero_of_card_zero O ((card_outIdx_eq_zero_iff O _).mpr rfl)

end
end Facet21

#print axioms Facet21.realize

namespace Facet21

/-- The previously sorted vertices include the two required predecessors
whenever the next vertex depends on them. -/
def Allowed : List ℕ → List ℕ → Prop
  | _, [] => True
  | p, v :: t => ((v ∈ [5,6,9,10,12] → 3 ∈ p) ∧ (v ∈ [6,9,10] → 5 ∈ p)) ∧ Allowed (v::p) t

theorem allowed_of_order {x : ℕ → Pt} (hx : Basic x) (p t : List ℕ)
    (hc : ∀ a ∈ ev, a ∈ p ∨ a ∈ t)
    (hp : t.Pairwise (fun v w => (x w).r < (x v).r)) : Allowed p t := by
  induction t generalizing p with
  | nil => exact True.intro
  | cons v t ih =>
    obtain ⟨first,rest⟩ := List.pairwise_cons.mp hp
    have prev (a : ℕ) (ha : a ∈ ev) (lt : (x v).r < (x a).r) : a ∈ p := by
      rcases hc a ha with h|h
      · exact h
      rcases List.mem_cons.mp h with rfl|h
      · exact (lt_irrefl _ lt).elim
      exact (not_lt_of_gt (first a h) lt).elim
    refine ⟨⟨fun h => prev 3 (by decide) (hx.mid v h),
      fun h => prev 5 (by decide) (hx.low v h)⟩,ih (v::p) ?_ rest⟩
    intro a ha
    rcases hc a ha with h|h
    · exact Or.inl (List.mem_cons_of_mem _ h)
    rcases List.mem_cons.mp h with rfl|h
    · exact Or.inl (List.mem_cons_self ..)
    exact Or.inr h

theorem ordered {x : ℕ → Pt} (hx : Basic x) : ∃ t : List ℕ,
    (0::t).Perm ev ∧ (0::t).Pairwise (fun v w => (x w).r < (x v).r) ∧ Allowed [0] t := by
  let s : List ℕ := [3,5,6,9,10,12,15]
  let cmp := fun v w => decide ((x w).r ≤ (x v).r)
  let t := s.mergeSort cmp
  have ht : t.Perm s := List.mergeSort_perm s cmp
  have tr (a b c : ℕ) : cmp a b → cmp b c → cmp a c := by
    simp only [cmp,decide_eq_true_eq]
    exact fun h k => k.trans h
  have tot (a b : ℕ) : cmp a b || cmp b a := by
    simp only [cmp,Bool.or_eq_true,decide_eq_true_eq]
    exact le_total _ _
  have weak : t.Pairwise (fun v w => (x w).r ≤ (x v).r) := by
    simpa only [cmp,decide_eq_true_eq] using List.pairwise_mergeSort (le := cmp) tr tot s
  have diff : t.Pairwise (· ≠ ·) := ht.nodup_iff.mpr (by unfold s; decide)
  have small (a : ℕ) (ha : a ∈ t) : a < 16 := by
    have h := ht.mem_iff.mp ha
    simp [s] at h
    omega
  have strict : t.Pairwise (fun v w => (x w).r < (x v).r) := by
    refine (weak.and diff).imp_of_mem ?_
    intro a b ha hb h
    exact lt_of_le_of_ne h.1 fun e => h.2 (hx.inj a (small _ ha) b (small _ hb) e.symm)
  have all : (0::t).Perm ev := ht.cons 0
  refine ⟨t,all,List.pairwise_cons.mpr ⟨fun v hv => hx.high v (ht.mem_iff.mp hv),strict⟩,
    allowed_of_order hx _ _ ?_ strict⟩
  intro a ha
  rcases List.mem_cons.mp (all.mem_iff.mpr ha) with rfl|h
  · exact Or.inl (List.mem_cons_self ..)
  exact Or.inr h

end Facet21

#print axioms Facet21.ordered
```

### Facet21End.lean

```lean
import Facet21Sum
import Geom21

namespace Facet21

/-!
Process even vertices from largest to smallest topological index. For an odd vertex
w, k w counts processed neighbors and m w records an upper estimate in thousandths.
Either m w already bounds the expectation at w in those units, or the processed
neighbors are all successors and their total cost in thousandths (one step plus
the expectation at each destination) is at most k w * m w. See Good and finished.
-/
def subs : List ℕ → List (List ℕ)
  | [] => [[]]
  | w::t => let l := subs t; l ++ l.map (w :: ·)

structure Reg where
  k : ℕ → ℕ
  m : ℕ → ℕ

def initial : Reg :=
  ⟨fun w => if 0 ∈ nbr w then 1 else 0,fun w => if 0 ∈ nbr w then 1000 else 0⟩

def estimate (s : Reg) (g : List ℕ) :=
  1000 + ((g.map s.m).sum / g.length + 1)

/-- The argument i specifies a neighbor known to point into v. The sentinel
16 gives an unconditional bound. For each possible outgoing subset g we test
the exact count identity from split_sum, then round the mean upwards. -/
def ceilEven (s : Reg) (v : ℕ) (i : ℕ) :=
  let total := ((nbr v).map s.k).sum
  ((subs (nbr v)).map (fun g =>
    if 2 * (g.map s.k).sum = total + g.length * (g.length - 1) ∧ i ∉ g
    then estimate s g else 0)).foldr max 0

/-- In the partial sum case a newly added neighbor v of w contributes one
step plus the conditional bound with w excluded. Taking the maximum preserves
the old estimate if all of w's successors have already been processed. -/
def advance (s : Reg) (v : ℕ) : Reg :=
  ⟨fun w => if w ∈ nbr v then s.k w + 1 else s.k w,
   fun w => if w ∈ nbr v then max (s.m w)
      ((s.k w * s.m w + 1000 + ceilEven s v w) / (s.k w + 1) + 1) else s.m w⟩

def test (s : Reg) (v : ℕ) :=
  decide (ceilEven s v 16 ≤ 6381) && (nbr v).all (fun w => decide ((advance s v).m w ≤ 6381))

/-- The symmetry conditions in Basic leave 210 possible orders. -/
def gate (p : List ℕ) (v : ℕ) :=
  decide ((v ∈ [5,6,9,10,12] → 3 ∈ p) ∧ (v ∈ [6,9,10] → 5 ∈ p))

def verify : ℕ → Reg → List ℕ → List ℕ → Bool
 | 0,_,_,_ => true
 | n+1,s,p,t => t.all fun v => !(gate p v) || (test s v && verify n (advance s v) (v::p) (t.erase v))

def check := verify 7 initial [0] [3,5,6,9,10,12,15]

end Facet21

namespace Facet21
noncomputable section

variable {x : ℕ → Pt} {v w : ℕ} {p : List ℕ} {s : Reg}

theorem ev_lt : ∀ v ∈ ev, v < 16 := by decide
theorem od_lt : ∀ v ∈ od, v < 16 := by decide
theorem od_ne : ∀ v ∈ od, v ≠ 0 := by decide
theorem ev_adj : ∀ v ∈ ev, ∀ w ∈ nbr v, w ∈ od ∧ v ∈ nbr w := by decide
theorem od_adj : ∀ w ∈ od, ∀ v ∈ nbr w, v ∈ ev ∧ w ∈ nbr v := by decide
theorem disj : ∀ v ∈ ev, ∀ w ∈ od, v ≠ w := by decide
theorem odd_nd : ∀ w ∈ od, (nbr w).Nodup := by decide

theorem rounded {d : ℕ} (n : ℕ) (hd : 0 < d) :
    (n : ℝ) ≤ (d : ℝ) * ((n / d + 1 : ℕ) : ℝ) := by
  have h : n < (n / d + 1) * d := (Nat.div_lt_iff_lt_mul hd).mp (Nat.lt_succ_self _)
  rw [mul_comm]
  exact_mod_cast h.le

theorem summed (s : Reg) (g : List ℕ) (h : ∀ a ∈ g, 1000 * (x a).e ≤ s.m a) :
    1000 * cost x g ≤ (g.length : ℝ) * 1000 + ((g.map s.m).sum : ℝ) := by
  induction g with
  | nil => simp [cost]
  | cons a g ih =>
    have z := ih (fun i hi => h i (List.mem_cons_of_mem _ hi))
    have y := h a (List.mem_cons_self ..)
    simp only [cost,List.map_cons,List.sum_cons,List.length_cons,Nat.cast_add,Nat.cast_one] at z ⊢
    linarith only [y,z]

theorem submem (f : ℕ → Bool) (g : List ℕ) : g.filter f ∈ subs g := by
  induction g with
  | nil => simp [subs]
  | cons a g ih =>
    rw [subs,List.filter_cons]
    split
    · exact List.mem_append_right _ (List.mem_map.mpr ⟨_,ih,rfl⟩)
    exact List.mem_append_left _ ih

theorem maxmem {i : ℕ} {g : List ℕ} (h : i ∈ g) : i ≤ g.foldr max 0 := by
  induction g with
  | nil => simp at h
  | cons a g ih =>
    rw [List.foldr_cons]
    rcases List.mem_cons.mp h with rfl|h
    · exact le_max_left _ _
    exact (ih h).trans (le_max_right _ _)

theorem evenBound (hx : Basic x) (hv : v ∈ ev)
    (hk : ∀ w ∈ nbr v, s.k w = ((nbr w).filter fun u => decide ((x v).r < (x u).r)).length)
    (hm : ∀ a ∈ dest x v, 1000 * (x a).e ≤ s.m a) {i : ℕ} (hi : i ∉ dest x v) :
    1000 * (x v).e ≤ ceilEven s v i := by
  by_cases h : v = 0
  · rw [h,hx.stop,mul_zero]
    positivity
  have e : estimate s (dest x v) ≤ ceilEven s v i := by
    apply maxmem
    refine List.mem_map.mpr ⟨_,submem (fun w => decide ((x v).r < (x w).r)) (nbr v),?_⟩
    exact if_pos ⟨split_sum hx hv hk, hi⟩
  apply le_trans _ (Nat.cast_le.mpr e)
  have pos := List.length_pos_iff.mpr (hx.live _ (ev_lt _ hv) h)
  have q := rounded (((dest x v).map s.m).sum) pos
  have z := summed s (dest x v) hm
  rw [← hx.bell v (ev_lt _ hv)] at z
  apply le_of_mul_le_mul_left _ (show (0:ℝ) < (dest x v).length by exact_mod_cast pos)
  unfold estimate
  simp only [Nat.cast_add,Nat.cast_one,Nat.cast_ofNat] at q ⊢
  linarith only [z, q]

def seen (p : List ℕ) (w : ℕ) := p.filter fun u => decide (w ∈ nbr u)

structure Good (x : ℕ → Pt) (p : List ℕ) (s : Reg) : Prop where
  bounded : ∀ w ∈ od, s.m w ≤ 6381
  count : ∀ w ∈ od, s.k w = (seen p w).length
  mass : ∀ w ∈ od, 1000 * (x w).e ≤ s.m w ∨
    (seen p w ⊆ dest x w ∧ 1000 * cost x (seen p w) ≤ (s.k w : ℝ) * s.m w)

theorem finished (hx : Basic x) (hp : p.Nodup) (hs : Good x p s)
    (hw : w ∈ od) (all : dest x w ⊆ p) : 1000 * (x w).e ≤ s.m w := by
  rcases hs.mass w hw with z|⟨sub,h⟩
  · exact z
  have perm : (seen p w).Perm (dest x w) := by
    apply (List.perm_ext_iff_of_nodup (hp.filter _) ((odd_nd w hw).filter _)).mpr
    intro v
    exact ⟨fun hv => sub hv,fun hv => List.mem_filter.mpr
      ⟨all hv,decide_eq_true (od_adj w hw v (List.mem_filter.mp hv).1).2⟩⟩
  have c : cost x (seen p w) = cost x (dest x w) := (perm.map _).sum_eq
  rw [hs.count w hw,perm.length_eq,c,← hx.bell w (od_lt w hw)] at h
  have pos := List.length_pos_iff.mpr (hx.live w (od_lt w hw) (od_ne w hw))
  apply le_of_mul_le_mul_left _ (show (0:ℝ) < (dest x w).length by exact_mod_cast pos)
  linarith only [h]

theorem initialGood (hx : Basic x) : Good x [0] initial := by
  constructor
  · intro w _
    simp only [initial]
    split <;> decide
  · intro w hw
    have c : w ∈ nbr 0 ↔ 0 ∈ nbr w :=
      ⟨fun h => (ev_adj _ (by decide : 0 ∈ ev) _ h).2,fun h => (od_adj _ hw _ h).2⟩
    by_cases h : 0 ∈ nbr w <;> simp [initial,seen,c,h]
  intro w hw
  right
  by_cases h : w ∈ nbr 0
  · have i := (ev_adj _ (by decide : 0 ∈ ev) _ h).2
    have f : 0 ∈ dest x w := by
      obtain ⟨a,ha⟩ := List.length_pos_iff_exists_mem.mp
        (List.length_pos_iff.mpr (hx.live w (od_lt _ hw) (od_ne _ hw)))
      obtain ⟨ha',r⟩ := List.mem_filter.mp ha
      have t : (x w).r < (x a).r := of_decide_eq_true r
      refine List.mem_filter.mpr ⟨i,decide_eq_true ?_⟩
      rcases List.mem_cons.mp (show a ∈ 0::[3,5,6,9,10,12,15] from (od_adj _ hw _ ha').1) with rfl|ha
      · exact t
      exact t.trans (hx.high a ha)
    simp [seen,h,initial,i,cost,hx.stop,f]
  simp [seen,h,cost]; positivity

theorem advanceMass (s : Reg) (v w : ℕ) (hw : w ∈ nbr v) :
    (s.k w : ℝ) * s.m w + 1000 + ceilEven s v w ≤
      ((advance s v).k w : ℝ) * (advance s v).m w := by
  let a := s.k w * s.m w + 1000 + ceilEven s v w
  have r := rounded a (show 0 < s.k w + 1 by omega)
  have m : a / (s.k w + 1) + 1 ≤ (advance s v).m w := by
    simp only [advance,if_pos hw]
    exact le_max_right _ _
  have l := r.trans (mul_le_mul_of_nonneg_left (Nat.cast_le.mpr m) (by positivity))
  simpa only [a,Nat.cast_add,Nat.cast_mul,Nat.cast_ofNat,advance,if_pos hw] using l

end
end Facet21

namespace Facet21
noncomputable section

variable {x : ℕ → Pt} {v w : ℕ} {p : List ℕ} {s : Reg}

/-- Once all later even vertices are processed, each odd successor has its
whole set of successors accounted for. Propagate the bound to one even
vertex, then update all four incident odd registers. -/
theorem step (hx : Basic x) (hv : v ∈ ev) (hp : p.Nodup)
    (sub : p ⊆ ev) (order : ∀ u ∈ ev, u ∈ p ↔ (x v).r < (x u).r)
    (hs : Good x p s) (ht : test s v = true) :
    1000 * (x v).e ≤ 6381 ∧ Good x (v::p) (advance s v) := by
  have count (w : ℕ) (hw : w ∈ nbr v) :
      s.k w = ((nbr w).filter fun u => decide ((x v).r < (x u).r)).length := by
    have odd := (ev_adj _ hv _ hw).1
    rw [hs.count w odd]
    apply List.Perm.length_eq
    apply (List.perm_ext_iff_of_nodup (hp.filter _) ((odd_nd w odd).filter _)).mpr
    intro u
    simp only [List.mem_filter,decide_eq_true_eq]
    constructor
    · rintro ⟨hu,h⟩
      exact ⟨(ev_adj u (sub hu) w h).2,(order u (sub hu)).mp hu⟩
    rintro ⟨hu,h⟩
    have e := od_adj w odd u hu
    exact ⟨(order u e.1).mpr h,e.2⟩
  have doneW (w : ℕ) (hw : w ∈ dest x v) : 1000 * (x w).e ≤ s.m w := by
    have odd := (ev_adj _ hv _ (List.mem_filter.mp hw).1).1
    apply finished hx hp hs odd
    intro u hu
    apply (order u (od_adj _ odd _ (List.mem_filter.mp hu).1).1).mpr
    exact lt_trans (of_decide_eq_true (List.mem_filter.mp hw).2)
      (of_decide_eq_true (List.mem_filter.mp hu).2)
  have h := Bool.and_eq_true_iff.mp ht
  constructor
  · have hn : 16 ∉ dest x v := fun a =>
      lt_irrefl _ (od_lt 16 (ev_adj _ hv _ (List.mem_filter.mp a).1).1)
    have e : (ceilEven s v 16 : ℝ) ≤ 6381 := by
      exact_mod_cast (of_decide_eq_true h.1 : ceilEven s v 16 ≤ 6381)
    exact (evenBound hx hv count doneW hn).trans e
  constructor
  · intro w hw
    by_cases i : w ∈ nbr v
    · exact of_decide_eq_true (List.all_eq_true.mp h.2 w i)
    simpa only [advance,if_neg i] using hs.bounded w hw
  · intro w hw
    by_cases i : w ∈ nbr v <;> simp [seen,advance,i,hs.count w hw]
  intro w hw
  by_cases i : w ∈ nbr v
  · have mono : s.m w ≤ (advance s v).m w := by
      simp only [advance,if_pos i]
      exact le_max_left _ _
    by_cases d : w ∈ dest x v
    · exact Or.inl ((doneW w d).trans (Nat.cast_le.mpr mono))
    rcases hs.mass w hw with e|⟨sub',bound⟩
    · exact Or.inl (e.trans (Nat.cast_le.mpr mono))
    have vw : v ∈ dest x w := by
      have nr : (x v).r ≠ (x w).r := fun e =>
        disj _ hv _ hw (hx.inj _ (ev_lt _ hv) _ (od_lt _ hw) e)
      have le : ¬ (x v).r < (x w).r := fun e =>
        d (List.mem_filter.mpr ⟨i, decide_eq_true e⟩)
      exact List.mem_filter.mpr ⟨(ev_adj _ hv _ i).2,decide_eq_true (by omega)⟩
    have c : seen (v::p) w = v :: seen p w := by simp [seen,i]
    rw [c]
    refine Or.inr ⟨?_,?_⟩
    · intro u hu
      rcases List.mem_cons.mp hu with rfl|hu
      · exact vw
      exact sub' hu
    have e := evenBound hx hv count doneW d
    have z : cost x (v::seen p w) = 1 + (x v).e + cost x (seen p w) := by simp [cost]
    rw [z]
    linarith only [e, bound, advanceMass s v w i]
  simpa [seen,advance,i] using hs.mass w hw

end
end Facet21



namespace Facet21
noncomputable section

variable {x : ℕ → Pt}

theorem sweep (hx : Basic x) (l : List ℕ) {n : ℕ} {s : Reg} {p t : List ℕ}
    (hs : Good x p s)
    (cover : (p ++ l).Perm ev)
    (cross : ∀ a ∈ l, ∀ b ∈ p, (x a).r < (x b).r)
    (sorted : l.Pairwise fun a b => (x b).r < (x a).r)
    (valid : Allowed p l)
    (perm : l.Perm t)
    (len : n = l.length)
    (run : verify n s p t = true) :
    (∀ v ∈ l, 1000 * (x v).e ≤ 6381) ∧ (∀ w ∈ od, 1000 * (x w).e ≤ 6381) := by
  induction l generalizing n s p t with
  | nil =>
    rw [List.append_nil] at cover
    have np := (show ev.Nodup by decide).perm cover.symm
    refine ⟨by simp, ?_⟩
    intro w hw
    have sub : dest x w ⊆ p := by
      intro v hv
      exact cover.mem_iff.mpr (od_adj _ hw _ (List.mem_filter.mp hv).1).1
    exact (finished hx np hs hw sub).trans (by exact_mod_cast hs.bounded _ hw)
  | cons v l ih =>
    obtain ⟨hv,rest⟩ := List.cons_perm_iff_perm_erase.mp perm
    obtain ⟨first,later⟩ := List.pairwise_cons.mp sorted
    have vp : v ∈ ev := cover.mem_iff.mp (List.mem_append_right _ (List.mem_cons_self ..))
    have sub : p ⊆ ev := fun _ h => cover.mem_iff.mp (List.mem_append_left _ h)
    have nd : p.Nodup := (List.nodup_append.mp
      ((show ev.Nodup by decide).perm cover.symm)).1
    have after : ∀ u ∈ ev, u ∈ p ↔ (x v).r < (x u).r := by
      intro u hu
      refine ⟨cross v (by simp) u,fun high => ?_⟩
      rcases List.mem_append.mp (cover.mem_iff.mpr hu) with h|h
      · exact h
      rcases List.mem_cons.mp h with rfl|h
      · exact False.elim ((lt_irrefl _) high)
      exact False.elim ((first u h).not_gt high)
    rw [Allowed] at valid
    have yes : gate p v = true := decide_eq_true valid.1
    rw [len,List.length_cons,verify] at run
    have r := List.all_eq_true.mp run v hv
    simp [yes] at r
    obtain ⟨one,hs'⟩ := step hx vp nd sub after hs r.1
    have cross' : ∀ a ∈ l, ∀ b ∈ v::p, (x a).r < (x b).r := by
      intro a ha b hb
      rcases List.mem_cons.mp hb with rfl|hb
      · exact first a ha
      exact cross a (List.mem_cons_of_mem _ ha) b hb
    obtain ⟨even,odd⟩ := ih hs' (List.perm_middle.symm.trans cover) cross' later valid.2 rest rfl r.2
    refine ⟨?_,odd⟩
    intro u hu
    rcases List.mem_cons.mp hu with rfl|hu
    · exact one
    exact even u hu

theorem sharp_four (cert : check = true) (hx : Basic x) (i : ℕ) (hi : i < 16) :
    (x i).e ≤ (6381/1000:ℝ) := by
  obtain ⟨l,all,sort,ok⟩ := ordered hx
  obtain ⟨a,b⟩ := List.pairwise_cons.mp sort
  have cross : ∀ u ∈ l, ∀ v ∈ [0], (x u).r < (x v).r := by
    intro u hu v hv
    rw [List.mem_singleton.mp hv]
    exact a u hu
  have perm : l.Perm [3,5,6,9,10,12,15] := (List.perm_cons 0).mp all
  have len : 7 = l.length := perm.length_eq.symm
  obtain ⟨e,o⟩ := sweep hx l (initialGood hx) all cross b ok perm len cert
  have ho : i ∈ ev ∨ i ∈ od := by
    interval_cases i <;> decide
  have h : 1000 * (x i).e ≤ 6381 := by
    rcases ho with h|h
    · rcases List.mem_cons.mp (all.mem_iff.mpr h) with rfl|h
      · rw [hx.stop]
        norm_num
      exact e _ h
    exact o _ h
  linarith only [h]

theorem valid_four (cert : check = true) (hx : Basic x) (i : ℕ) (hi : i < 16) :
    (x i).e ≤ (8/5:ℝ)^4 := (sharp_four cert hx i hi).trans (by norm_num)


end
end Facet21

namespace Facet21

set_option maxHeartbeats 100000000 in
set_option maxRecDepth 8000 in
theorem passed : check = true := by decide +kernel

theorem all_points {x : ℕ → Pt} (hx : Basic x) (i : ℕ) (hi : i < 16) :
    (x i).e ≤ (8/5:ℝ)^4 := valid_four passed hx i hi

#print axioms all_points
end Facet21

namespace Facet21
open Bio.RandomEdgeAUSO

theorem four_sharp (O : AUSO 4) (v : Cube 4) : expSteps O v ≤ 6381/1000 := by
  obtain ⟨x,hx,labels⟩ := realize O
  obtain ⟨i,hi,e⟩ := labels v
  rw [e]
  exact sharp_four passed hx i hi

theorem four (O : AUSO 4) (v : Cube 4) : expSteps O v ≤ (8/5:ℝ)^4 :=
  (four_sharp O v).trans (by norm_num)

#print axioms four_sharp
#print axioms four
end Facet21
```

## Exact reduction for one outward edge

Let A(n) denote the set of possible expected lengths for any start in dimension n. The set of possible lengths for starts with just one outward edge in dimension n+1 is **exactly** 1+A(n). In particular any improvement of a universal bound in one dimension immediately gives the corresponding shifted bound on this class of starts.

* For the forward direction the starting vertex is a sink in its own facet. Every other vertex there has a path to this sink. Hence the walk's first step takes it to the opposite facet and no subsequent step can take it back. Restrict the orientation, compress its rank and use the Bellman recurrence on the remaining suffix. This is the argument used in [#696 at f722529](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/696/commits/f72252951458e70ebd20d7d2e45c95ffe10ec684).
* Conversely, put the given orientation on the upper facet. Orient the lower facet toward the desired starting corner, and point all vertical edges upward. In any face crossing the two layers, the unique sink must be the sink of the upper part. Every start in the upper layer retains its old value. The corner immediately below a prescribed starting vertex has exactly one outgoing edge.
* `FacetWalk.spectrum` proves both directions. Combining the forward direction with the preceding four-dimensional theorem gives `FacetWalk.first_five`, an upper bound of 7381/1000 for every degree-one start in dimension five.

Compile the following modules after the preceding five. The final axiom reports for the equivalence, preservation of values and the five-dimensional application contain only propext, Classical.choice and Quot.sound.

### Forced21.lean

```lean
import Core21
/- Restricting Random-Edge to a facet. A degree-one vertex is the sink
of its own facet. The walk after its one obligatory move is exactly
the walk in the opposite facet. -/
namespace FacetWalk
open Finset Bio.RandomEdgeAUSO SuffixAUSO OrderFilter
noncomputable section

def ins {n : ℕ} (i : Fin (n+1)) (b : Bool) (x : Cube n) : Cube (n+1) :=
  Fin.insertNth i b x

@[simp] theorem same {n : ℕ} (i : Fin (n+1)) (b : Bool) (x : Cube n) : ins i b x i = b :=
  by simp [ins]

@[simp] theorem other {n : ℕ} (i : Fin (n+1)) (b : Bool) (x : Cube n) (j : Fin n) :
    ins i b x (i.succAbove j) = x j := by simp [ins]

theorem write {n : ℕ} (i : Fin (n+1)) (v : Cube (n+1)) : ins i (v i) (v ∘ i.succAbove) = v := by
  funext j
  rcases i.eq_self_or_eq_succAbove j with rfl|⟨k,rfl⟩ <;> simp

theorem move {n : ℕ} (i : Fin (n+1)) (b : Bool) (x : Cube n) (j : Fin n) :
    ins i b (flipAt x j) = flipAt (ins i b x) (i.succAbove j) := by
  funext k
  rcases i.eq_self_or_eq_succAbove k with rfl|⟨l,rfl⟩
  · rw [flipAt_ne_coord _ (Fin.succAbove_ne _ _).symm,same,same]
  by_cases e : l = j
  · subst l
    rw [other,flipAt_self,flipAt_self,other]
  rw [other,flipAt_ne_coord _ e,flipAt_ne_coord _ (show i.succAbove l ≠ i.succAbove j from fun h => e (Fin.succAbove_right_injective h)),other]

theorem cross {n : ℕ} (i : Fin (n+1)) (b : Bool) (x : Cube n) :
    flipAt (ins i b x) i = ins i (!b) x := by
  funext j
  rcases i.eq_self_or_eq_succAbove j with rfl|⟨k,rfl⟩
  · rw [flipAt_self,same,same]
  rw [flipAt_ne_coord _ (Fin.succAbove_ne _ _),other,other]


def faceDir {n : ℕ} (O : AUSO (n+1)) (i : Fin (n+1)) (b : Bool) (x : Cube n) (j : Fin n) := O.orient (ins i b x) (i.succAbove j)

theorem lift_sink {n : ℕ} (O : AUSO (n+1)) (i : Fin (n+1)) (b : Bool) (p : Fin n → Option Bool) (x : Cube n) :
    IsSinkIn (faceDir O i b) p x ↔
    IsSinkIn O.orient (Fin.insertNth i (some b) p) (ins i b x) := by
  constructor
  · rintro ⟨f,g⟩
    constructor
    · intro j t h
      rcases i.eq_self_or_eq_succAbove j with rfl|⟨k,rfl⟩
      · rw [Fin.insertNth_apply_same,Option.some.injEq] at h
        exact (same _ _ _).trans h
      rw [Fin.insertNth_apply_succAbove] at h
      exact (other _ _ _ _).trans (f _ _ h)
    intro j h
    rcases i.eq_self_or_eq_succAbove j with rfl|⟨k,rfl⟩
    · simp at h
    rw [Fin.insertNth_apply_succAbove] at h
    exact g _ h
  rintro ⟨f,g⟩
  constructor
  · intro j t h
    rw [← other i b x j]
    exact f _ t (by rw [Fin.insertNth_apply_succAbove,h])
  intro j h
  exact g (i.succAbove j) (by rw [Fin.insertNth_apply_succAbove,h])

def past {n : ℕ} (O : AUSO (n+1)) (i : Fin (n+1)) (b : Bool) (x : Cube n) :=
  univ.filter fun y : Cube n => O.rank (ins i b y) < O.rank (ins i b x)

def facet {n : ℕ} (O : AUSO (n+1)) (i : Fin (n+1)) (b : Bool) : AUSO n where
  orient := faceDir O i b
  consistent x j := by unfold faceDir; rw [move,O.consistent]
  rank x := (past O i b x).card
  rank_lt x := by
    rw [← card_cube,← card_univ]
    apply card_lt_card
    refine ⟨subset_univ _,fun e => ?_⟩
    exact (lt_irrefl _) (mem_filter.mp (e (mem_univ x))).2
  rank_mono x j hj := by
    have a := O.rank_mono (ins i b x) (i.succAbove j) hj
    rw [← move] at a
    apply card_lt_card
    refine ⟨fun y hy => mem_filter.mpr ⟨mem_univ _,((mem_filter.mp hy).2).trans a⟩,?_⟩
    intro e
    have t := e (mem_filter.mpr ⟨mem_univ x,a⟩)
    exact (lt_irrefl _) (mem_filter.mp t).2
  face_unique_sink p := by
    obtain ⟨v,h,unique⟩ := O.face_unique_sink (Fin.insertNth i (some b) p)
    have ve : ins i b (v ∘ i.succAbove) = v := by
      have g := h.1 i b (Fin.insertNth_apply_same _ _ _)
      rw [← g,write]
    refine ⟨v ∘ i.succAbove,(lift_sink O i b p _).mpr (by rw [ve]; exact h),?_⟩
    intro x hx
    have e := unique _ ((lift_sink O i b p _).mp hx)
    funext j
    rw [Function.comp_apply,← e,other]

theorem mask {n : ℕ} (O : AUSO (n+1)) (i : Fin (n+1)) (b : Bool) (x : Cube n) (h : i ∉ outIdx O (ins i b x)) :
    outIdx O (ins i b x) = (outIdx (facet O i b) x).image i.succAbove := by
  ext j
  rcases i.eq_self_or_eq_succAbove j with rfl|⟨k,rfl⟩
  · exact iff_of_false h (by rintro g; obtain ⟨l,_,he⟩ := mem_image.mp g; exact Fin.succAbove_ne _ _ he)
  have e : i.succAbove k ∈ image i.succAbove (outIdx (facet O i b) x) ↔ k ∈ outIdx (facet O i b) x := by
    constructor
    · intro he
      obtain ⟨l,hl,eh⟩ := mem_image.mp he
      rwa [← Fin.succAbove_right_injective eh]
    exact fun h => mem_image_of_mem _ h
  rw [e,mem_outIdx_iff,mem_outIdx_iff]
  rfl

/- A suffix lying in the displayed facet has the same Bellman solution there. -/
theorem tail {n : ℕ} (O : AUSO (n+1)) (i : Fin (n+1)) (b : Bool) (r : ℕ) (hr : ∀ y, r ≤ idx O y → y i = b) (x : Cube n)
    (h : r ≤ idx O (ins i b x)) :
    expSteps O (ins i b x) = expSteps (facet O i b) x := by
  suffices ∀ m : ℕ, ∀ z : Cube n, r ≤ idx O (ins i b z) →
      O.rank (ins i b z) + m ≥ 2^(n+1) →
      expSteps O (ins i b z) = expSteps (facet O i b) z from
    this (2^(n+1)) x h (by omega)
  intro m
  induction m with
  | zero =>
    intro z _ e
    have := O.rank_lt (ins i b z)
    omega
  | succ m ih =>
    intro z hz he
    have inside : i ∉ outIdx O (ins i b z) := by
      intro e
      have step := Nat.succ_lt_succ (topoRank_lt_of_orient O ((mem_outIdx_iff _ _ _).mp e))
      have bad := hr _ (le_trans hz step.le)
      rw [cross,same] at bad
      cases b <;> contradiction
    have ho := mask O i b z inside
    have hc := congrArg Finset.card ho
    rw [card_image_of_injective _ (show Function.Injective i.succAbove from Fin.succAbove_right_injective)] at hc
    by_cases hzero : (outIdx (facet O i b) z).card = 0
    · rw [expSteps_eq_zero_of_card_zero O (hc.trans hzero),
        expSteps_eq_zero_of_card_zero _ hzero]
    rw [expSteps_bellman O (hc.trans_ne hzero), expSteps_bellman _ hzero, hc, ho,
      sum_image (show Function.Injective i.succAbove from Fin.succAbove_right_injective).injOn]
    congr 2
    apply sum_congr rfl
    intro j hj
    have hj' : O.orient (ins i b z) (i.succAbove j) = true :=
      (mem_outIdx_iff (facet O i b) z j).mp hj
    have a := O.rank_mono _ _ hj'
    have c := Nat.succ_lt_succ (topoRank_lt_of_orient O hj')
    rw [← move] at a c ⊢
    exact ih _ (le_trans hz c.le) (by omega)

theorem reduce {n : ℕ} (O : AUSO (n+1)) (v : Cube (n+1)) (hv : (outIdx O v).card = 1) :
    ∃ (P : AUSO n) (x : Cube n), expSteps O v = 1 + expSteps P x := by
  obtain ⟨j,hj⟩ := card_eq_one.mp hv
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
      rw [hj,mem_singleton] at e
      exact (mem_erase.mp ha).1 e
    exact (not_lt_of_ge (hy.trans e)) step
  let x := v ∘ j.succAbove
  have hflip : ins j (!(v j)) x = flipAt v j := by
    rw [← cross]
    unfold x
    rw [write]
  refine ⟨facet O j (!(v j)), x, ?_⟩
  rw [expSteps_bellman _ (by omega : (outIdx O v).card ≠ 0), hj,
    sum_singleton, card_singleton, Nat.cast_one, div_one]
  rw [← tail O j (!(v j)) _ cut x (by rw [hflip]),hflip]

end
end FacetWalk

#print axioms FacetWalk.reduce
```

### Stack21.lean

```lean
import Forced21

/- Every expectation in dimension n is attained, plus one, by a
degree-one vertex one dimension higher. The construction also embeds
the original walk without change for every starting vertex of its
upper facet. -/
namespace FacetWalk
open Finset Bio.RandomEdgeAUSO SuffixAUSO
noncomputable section
variable {n : ℕ}

/-- Flat orientation towards a prescribed corner a. -/
def flat (a : Cube n) : AUSO n where
  orient u j := !(u j == a j)
  consistent u j := by
    rw [flipAt_self]
    cases u j <;> cases a j <;> rfl
  rank u := (univ.filter (fun j => u j = a j)).card
  rank_lt u := by
    have h := (card_le_univ (univ.filter (fun j => u j = a j))).trans_eq (Fintype.card_fin n)
    exact h.trans_lt (Nat.lt_two_pow_self)
  rank_mono u i hi := by
    have ne : u i ≠ a i := by simpa using hi
    apply card_lt_card
    constructor
    · intro j hj
      obtain ⟨hu,e⟩ := mem_filter.mp hj
      exact mem_filter.mpr ⟨hu,(flipAt_ne_coord _ (show j ≠ i by rintro rfl; exact ne e)).trans e⟩
    intro h
    have e : flipAt u i i = a i := by
      rw [flipAt_self]
      cases x : u i <;> cases y : a i <;> simp [x,y] at ne ⊢
    exact ne (mem_filter.mp (h (mem_filter.mpr ⟨mem_univ _,e⟩))).2
  face_unique_sink p := by
    refine ⟨fun j => (p j).getD (a j),⟨?_,?_⟩,?_⟩
    · intro j b h
      simp [h]
    · intro j h
      simp [h]
    intro y hy
    funext j
    cases e : p j with
    | some b => simpa only [Option.getD_some] using hy.1 j b e
    | none => simpa using hy.2 j e

def lower (x : Cube (n+1)) : Cube n := fun j => x j.succ
def put (b : Bool) (x : Cube n) : Cube (n+1) := Fin.cons b x

@[simp] theorem head (b : Bool) (x : Cube n) : put b x 0 = b := by simp [put]
@[simp] theorem tail_put (b : Bool) (x : Cube n) : lower (put b x) = x := by
  funext j
  simp [lower,put]
@[simp] theorem put_tail (x : Cube (n+1)) : put (x 0) (lower x) = x := by
  funext j
  cases j using Fin.cases <;> simp [put,lower]

theorem vertical (x : Cube (n+1)) : flipAt x 0 = put (!(x 0)) (lower x) := by
  funext j
  cases j using Fin.cases
  · rw [flipAt_self,head]
  · simp [flipAt,put,lower]

theorem horizontal (x : Cube (n+1)) (j : Fin n) :
    flipAt x j.succ = put (x 0) (flipAt (lower x) j) := by
  funext k
  cases k using Fin.cases with
  | zero => rw [flipAt_ne_coord _ (Fin.succ_ne_zero j).symm,head]
  | succ i =>
    have h (a : Bool) (u : Cube n) : put a u i.succ = u i := by simp [put]
    rw [h]
    by_cases e : i = j
    · subst j
      rw [flipAt_self,flipAt_self]
      rfl
    rw [flipAt_ne_coord _ (show i.succ ≠ j.succ from fun c => e (Fin.succ_inj.mp c)),
        flipAt_ne_coord _ e]
    rfl

def lamina (P Q : AUSO n) (b : Bool) := if b then Q else P
def stair (P Q : AUSO n) (x : Cube (n+1)) : Fin (n+1) → Bool :=
  Fin.cons (!(x 0)) ((lamina P Q (x 0)).orient (lower x))
@[simp] theorem stair_head (P Q : AUSO n) (x : Cube (n+1)) :
    stair P Q x 0 = !(x 0) := by simp [stair]
@[simp] theorem stair_tail (P Q : AUSO n) (x : Cube (n+1)) (j : Fin n) :
    stair P Q x j.succ = (lamina P Q (x 0)).orient (lower x) j := by simp [stair]

def stack (P Q : AUSO n) : AUSO (n+1) where
  orient := stair P Q
  consistent x j := by
    cases j using Fin.cases with
    | zero => rw [stair_head,stair_head,flipAt_self]
    | succ j => rw [stair_tail,horizontal,head,tail_put,stair_tail,AUSO.consistent]
  rank x := (if x 0 then 2^n else 0) + (lamina P Q (x 0)).rank (lower x)
  rank_lt x := by
    have h := (lamina P Q (x 0)).rank_lt (lower x)
    rw [pow_succ]
    split <;> omega
  rank_mono x j hj := by
    cases j using Fin.cases with
    | zero =>
      have he : x 0 = false := by simpa using hj
      rw [vertical,he,head,tail_put]
      simp only [Bool.not_false, Bool.false_eq_true, if_false, if_true]
      have := (lamina P Q false).rank_lt (lower x)
      omega
    | succ j =>
      rw [stair_tail] at hj
      rw [horizontal,head,tail_put]
      exact Nat.add_lt_add_left ((lamina P Q (x 0)).rank_mono _ _ hj) _
  face_unique_sink p := by
    let b := (p 0).getD true
    let q : Fin n → Option Bool := fun j => p j.succ
    obtain ⟨y,hy,uniq⟩ := (lamina P Q b).face_unique_sink q
    refine ⟨put b y,⟨?_,?_⟩,?_⟩
    · intro i t h
      cases i using Fin.cases with
      | zero => simp [b,h]
      | succ j => simpa [put] using hy.1 j t h
    · intro i h
      cases i using Fin.cases with
      | zero => simp [b,h]
      | succ j => rw [stair_tail,head,tail_put]; exact hy.2 _ h
    intro z hz
    have e : z 0 = b := by
      unfold b
      cases h : p 0 with
      | none => simpa using hz.2 _ h
      | some t => exact hz.1 _ t h
    have f : lower z = y := by
      apply uniq
      refine ⟨fun j t h => hz.1 j.succ t h, ?_⟩
      intro j h
      have a := hz.2 j.succ h
      rw [stair_tail,e] at a
      exact a
    rw [← e,← f,put_tail]

theorem above (P Q : AUSO n) (x : Cube n) :
    outIdx (stack P Q) (put true x) = (outIdx Q x).image Fin.succ := by
  ext j
  cases j using Fin.cases with
  | zero =>
    rw [mem_outIdx_iff]
    change stair P Q (put true x) 0 = true ↔ _
    simp
  | succ i =>
    rw [mem_outIdx_iff,mem_image]
    change stair P Q (put true x) i.succ = true ↔ _
    simp [lamina,mem_outIdx_iff]

theorem preserve (P Q : AUSO n) (x : Cube n) :
    expSteps (stack P Q) (put true x) = expSteps Q x := by
  have run (m : ℕ) (u : Cube n) :
      expAux (stack P Q) m (put true u) = expAux Q m u := by
    induction m generalizing u with
    | zero => rfl
    | succ m ih =>
      simp only [expAux]
      rw [above,card_image_of_injective _ (Fin.succ_injective _),
        sum_image (Fin.succ_injective _).injOn]
      simp only [horizontal,head,tail_put,ih]
  unfold expSteps
  rw [run]
  exact expAux_eq_expSteps Q (by rw [pow_succ]; omega)

/-- Every initial value lifts to a degree-one initial value plus one.
All starts in the opposite facet continue to have their old values. -/
theorem realize (Q : AUSO n) (a : Cube n) :
    ∃ (O : AUSO (n+1)) (x : Cube (n+1)), (outIdx O x).card = 1 ∧
      expSteps O x = 1 + expSteps Q a := by
  let O := stack (flat a) Q
  have h : outIdx O (put false a) = {0} := by
    ext j
    rw [mem_outIdx_iff,mem_singleton]
    change stair (flat a) Q (put false a) j = true ↔ _
    cases j using Fin.cases <;> simp [lamina,flat]
  have hc := congrArg Finset.card h
  rw [card_singleton] at hc
  refine ⟨O,put false a,hc,?_⟩
  rw [expSteps_bellman O (by omega : (outIdx O (put false a)).card ≠ 0),h,
    card_singleton,sum_singleton,Nat.cast_one,div_one,vertical,head,tail_put]
  exact congrArg (1 + ·) (preserve (flat a) Q a)

/-- Exact equality of attainable value sets. -/
theorem spectrum (n : ℕ) (r : ℝ) :
    (∃ (O : AUSO (n+1)) (x : Cube (n+1)), (outIdx O x).card = 1 ∧ expSteps O x = r) ↔
      ∃ (Q : AUSO n) (a : Cube n), 1 + expSteps Q a = r := by
  constructor
  · rintro ⟨O,x,h,e⟩
    obtain ⟨Q,a,t⟩ := reduce O x h
    exact ⟨Q,a,t.symm.trans e⟩
  rintro ⟨Q,a,rfl⟩
  exact realize Q a

end
end FacetWalk

#print axioms FacetWalk.spectrum
#print axioms FacetWalk.preserve
```

### Bridge21.lean

```lean
import Stack21
import Facet21End

namespace FacetWalk
open Bio.RandomEdgeAUSO

/-- Transfer the four-dimensional theorem to every degree-one five-cube start. -/
theorem first_five (O : AUSO 5) (x : Cube 5) (h : (outIdx O x).card = 1) :
    expSteps O x ≤ 7381/1000 := by
  obtain ⟨Q,a,e⟩ := reduce (n := 4) O x h
  rw [e]
  linarith only [Facet21.four_sharp Q a]

end FacetWalk

#print axioms FacetWalk.first_five
```

## A Lean reduction for base 1.59

`Range159.outside` proves the estimate for every n ≤ 4 and every n ≥ 11. `Range159.reduce` gives the implication from the remaining dimensions. These are unconditional and conditional theorems respectively. In particular the checked result for dimension four is now available against the original proposed statement as imported by the earlier full build, as well as against the small standalone copy.

For n ≤ 3 use the bounds 0, 1, 5/2, 4, in order. For n = 4 use `Facet21.four_sharp`. From dimension 11 onward the entropy bound from #696 suffices by induction. The following assembly reproduces the check in a common Lean environment. It uses the original `EdgeDegree` version at 4071848 specified in the previous modules.

1. Build `ThreeWalk` and its prerequisites, then `Facet21Base` and `Facet21Sum`. Save the `Geom21`, `Facet21End`, `Forced21`, `Stack21` and `Bridge21` sources above in the same directory.
2. Save the following fragment as `RangeEnd.lean`. Run the subsequent Python script in that directory. The script joins the existing proofs, avoiding duplicate definitions, and qualifies one namespace to distinguish it from Mathlib's Geometry.
3. Run `lean -j2 -DautoImplicit=false -DwarningAsError=true -o Range159.olean Range159.lean`. The final checks report only propext, Classical.choice and Quot.sound.

### RangeEnd.lean

```lean
namespace Range159
open Bio.RandomEdgeAUSO Real SuffixAUSO

theorem growth (n : ℕ) (hn : 11 ≤ n) :
    log 2 * exp 2 / 5 * ((n:ℝ)+199/200) * (5/4:ℝ)^n ≤ (159/100:ℝ)^n := by
  induction n,hn using Nat.le_induction with
  | base =>
    have h2 : log 2 ≤ 7/10 := by linarith only [log_two_lt_d9]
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
    have a : ((n:ℝ)+1+199/200)*(5/4) ≤ ((n:ℝ)+199/200)*(159/100) := by
      linarith only [nh]
    linarith only [mul_le_mul_of_nonneg_left a
      (show (0:ℝ) ≤ log 2 * exp 2 / 5 * (5/4:ℝ)^n by positivity)]


theorem outside {n : ℕ} (O : AUSO n) (x : Cube n) (r : n ≤ 4 ∨ 11 ≤ n) :
    expSteps O x ≤ (159/100:ℝ)^n := by
  rcases r with h|h
  · interval_cases n
    · exact (expSteps_le_pow_sub_one O x).trans (by norm_num)
    · exact (expSteps_le_pow_sub_one O x).trans (by norm_num)
    · exact (ThreeWalk.two O x).trans (by norm_num)
    · exact (ThreeWalk.three O x).trans (by norm_num)
    exact (Facet21.four_sharp O x).trans (by norm_num)
  exact (TiltNumbers.all_dimensions O x).trans (growth n h)

theorem reduce
    (finite : ∀ m : ℕ, 5 ≤ m → m ≤ 10 → ∀ (P : AUSO m) (v : Cube m),
      expSteps P v ≤ (159/100:ℝ)^m)
    {n : ℕ} (O : AUSO n) (x : Cube n) : expSteps O x ≤ (159/100:ℝ)^n := by
  by_cases h : n ≤ 4 ∨ 11 ≤ n
  · exact outside O x h
  exact finite n (by omega) (by omega) O x

end Range159

#print axioms Range159.outside
#print axioms Range159.reduce
```

### Assemble21.py

```python
from pathlib import Path

# Extract the blocks under each indicated filename first. This combines
# the small-core version with the larger ThreeWalk build without loading
# a second copy of the cube definitions.
def read(s):
    return Path(s+'.lean').read_text(encoding='utf-8')
def body(s):
    t=read(s)
    return t[t.index('namespace Facet21'):].strip()
s = 'import ThreeWalk\nimport Facet21Sum\n\n'
s += body('Geom21').replace('open Geometry','open _root_.Facet21.Geometry')
s += '\n\n'+body('Facet21End')+'\n\n'+read('RangeEnd').strip()+'\n'
for m in ('Forced21','Stack21','Bridge21'):
    s += '\n'+'\n'.join(x for x in read(m).splitlines() if not x.startswith('import ')).strip()+'\n'
Path('Range159.lean').write_bytes(s.encode('utf-8'))
```

## A dimension-five bound for Random-Edge

For every acyclic unique-sink orientation of the five-cube and every starting vertex $u$, the expected number of steps satisfies

$$
E(u)\le \frac{10148}{1000} < (159/100)^5.
$$

This is a computer-assisted proof. The finite calculation in dimension five uses the two standalone integer checkers below. The dimension-four bound and the reduction at outdegree one are proved in Lean by `Facet21.four_sharp` and `FacetWalk.reduce`. The dimension-five calculation itself has not been formalized in Lean.

### Order and symmetry

Write a vertex as the integer given by its five bits. Translate by XOR with the sink, so the sink is 0. Choose a strict topological order in which edges point to higher ranks. Process the 16 even-parity vertices in **decreasing** rank order. All walks end at 0 by acyclicity and uniqueness of the sink, so it comes first. Throughout, “before” means earlier in this processing order.

Every nonzero even vertex has a directed two-edge path to an even vertex before it. Indeed its first step reaches an odd vertex, which cannot be the sink and must have a further step. The two edges use distinct coordinates. The endpoints are two bits apart.

Permute the coordinates so the second processed vertex is 3. The third vertex is two bits from 0 or 3. Its weight is two or four. If its weight is two, its support meets that of 3 in zero or one bit. Permuting inside the pair of bits of 3 and inside its three-bit complement gives the representatives 12 and 5 respectively. If its weight is four it contains both bits of 3 and can be relabeled 15.

We now refine the symmetry reduction to ten cases, each with its own sweep.

* Cases 1 and 2 have prefixes $(0,3,12)$ and $(0,3,15)$ respectively. In both cases require 5 to come before each of 6, 9 and 10. Indeed we can independently swap the bits of values 1 and 2, and those of values 4 and 8. These operations preserve the prefix and act transitively on 5, 6, 9 and 10. Make the first of the four be 5.
* Cases 3 through 10 have prefix $(0,3,5,a)$, with $a$ ranging in order over $6,9,10,12,15,24,27,29$. To see that this list suffices, note that 30 is four bits away from each of 0, 3 and 5. It therefore cannot be fourth. The swap of bits of values 8 and 16 preserves the first three vertices and carries $17,18,20,23$ to $9,10,12,15$ respectively. The listed cases include every other possibility.

### Local constraints at the next even vertex

Let $S$ be the set of even vertices already processed, and let $v\notin S$ be the next one. Denote its five odd neighbors by $w_i=v\oplus 2^i$, for $0\le i<5$. Write $N$ for undirected neighbors and $D$ for outgoing neighbors. Put

$$
 k_i=|N(w_i)\cap S|,\qquad
 T=\{i\mid w_i\in D(v)\}.
$$

The following tests retain the actual nonempty set $T$.

* For $i\in T$, all successors of $w_i$ lie in $S$. Thus $k_i\ge 1$.
* If the opposite corner $v\oplus 2^i\oplus 2^j$ of the square on distinct bits $i,j$ belongs to $S$, at least one of $i,j$ belongs to $T$. Otherwise the two edges of the square enter $v$, making it the square sink. The opposite corner would have smaller rank.
* If the opposite corner is outside $S$, at most one of $i,j$ belongs to $T$. If both edges leave $v$, at least one of the two other neighbors points to the opposite corner, since otherwise the two neighbors would both be sinks of the square. The opposite corner would have larger rank.

The Python checker tests these squares directly. The C checker uses the equivalent identity

$$
 2\sum_{i\in T} k_i=\sum_i k_i+|T|(|T|-1).
$$

Indeed, form a graph on the five coordinates with an edge for each opposite corner in $S$. Its degrees are $k_i$. Subtracting the total degree from twice the degree sum over $T$ gives twice the difference between the number of edges inside $T$ and the number inside its complement. This attains $|T|(|T|-1)$ exactly when $T$ is a clique and its complement an independent set. Those are precisely the two square tests.

### Upper bounds and the update

Use thousandths throughout. Set $e(u)=1000 E(u)$, and write $L=7381$. An outdegree-one vertex has $e(u)\le L$. In fact the vertex is the sink of its facet perpendicular to the one outgoing coordinate. All other vertices of that facet have smaller rank. After the forced move the rest of the walk stays in the opposite four-dimensional facet. The dimension-four bound gives $1000+6381=L$.

For each reached set $S$ store one integer $m(w)$ per odd vertex. Each record must apply to **all** walks and orientations in the given case with that processed set. For $A=N(w)\cap S$ maintain both implications

$$
\begin{aligned}
 D(w)\subseteq A &\implies e(w)\le m(w),\\
 A\subseteq D(w) &\implies
   \sum_{u\in A}(1000+e(u))\le |A|m(w).
\end{aligned}
$$

When $A=D(w)$ these are equivalent by the expectation recurrence. The two sets are nested because both are initial segments of the even neighbors in the processing order. Initially $S=\{0\}$, and $m(w)$ is 1000 for neighbors of 0 and 0 otherwise. This satisfies both implications since every odd vertex is live and all edges at 0 enter it.

For an insertion of $v$, use the following estimate for a **completed** odd row.

$$
 f_i=\begin{cases}
 \min(m(w_i),L) & k_i=1,\\
 m(w_i) & k_i\ne1.
 \end{cases}
$$

For any candidate nonempty $T$ passing the tests, put

$$
 b_T=1001+\left\lfloor\frac{\sum_{i\in T}f_i}{|T|}\right\rfloor,
$$

and replace $b_T$ by $\min(b_T,L)$ if $|T|=1$. For the actual $T$, each $i\in T$ has $D(w_i)\subseteq S$, so $f_i$ bounds $e(w_i)$. With $k_i=1$ the nonempty outgoing set then has size one. The expectation recurrence and upward rounding give $e(v)\le b_T$.

Record every $b_T$ for the overall even bound. Let $a_i$ be the maximum $b_T$ over the candidates **omitting** $i$, or 0 if there are none. Update the five neighbors by

$$
 m'(w_i)=\max\left(f_i,\ 1+\left\lfloor
 \frac{k_i m(w_i)+1000+a_i}{k_i+1}\right\rfloor\right).
$$

All other entries stay unchanged. Here the numerator uses the **uncapped** $m(w_i)$, since a one-term partial sum may be the start of a row of larger outdegree.

To verify the two implications, fix an incident odd vertex.

1. If $v\to w_i$, the odd row was already complete and $f_i$ suffices. The new processed set of neighbors includes $v$, which is outside $D(w_i)$.
2. If $w_i\to v$, all previously processed neighbors have still larger rank than $v$, so they too are successors of $w_i$. The second implication applies to the old partial sum. The actual $T$ omits $i$, so the new term is at most $1000+a_i$. This proves the second implication for the updated record. If the row is now complete, equality of the two sets and the expectation recurrence give the first implication as well.

For each case, start with the singleton record. Try every permitted next vertex, discard an insertion only if there are no candidates, and merge the resulting records for the same set $S\cup\{v\}$ by componentwise maximum. Both implications survive these maxima. Since the actual insertion sequence remains available at every stage, induction proves coverage. At the full set all odd rows are complete, so the maximum final entry bounds every odd start.

### Reproducing the calculation

Save both files and run with Python 3.10 or later, or compile the independent C11 version.

```text
python -I Facet21Tight.py
clang -std=c11 -O2 Facet21Tight.c -o check
./check
```

The Python version uses sets of five-bit vertex names and proceeds one cardinality at a time. The C version indexes each parity class by the high four bits, since parity determines the low bit. Thus flipping bit $i$ changes this index by XOR with $2^i$ shifted right one place. The processed set is a 16-bit mask. Increasing numerical order visits all proper subsets before their supersets. The C implementation checks the range of each narrowed bound. It uses unsigned long long for the final comparison of fifth powers. An update raises the maximum by at most 2002, so the maximum through 15 updates is at most 31030. The arithmetic before narrowing uses unsigned long integers, and even the largest sum of five such estimates is below 156000.

Both programs print the following summaries, with each row followed by all 16 final estimates in increasing order of the odd vertex names. The state counts include the initial and final sets.

| Case | Reached sets | Insertions with a candidate | Largest even bound | Largest final odd bound |
| --- | ---: | ---: | ---: | ---: |
| 1 | 2815 | 13218 | 9289 | 9017 |
| 2 | 2815 | 13218 | 10143 | 9944 |
| 3 | 2942 | 14627 | 10071 | 9969 |
| 4 | 2946 | 14405 | 10148 | 9890 |
| 5 | 2645 | 12661 | 9674 | 9439 |
| 6 | 2645 | 12661 | 9998 | 9812 |
| 7 | 2645 | 12661 | 10133 | 9955 |
| 8 | 2385 | 10910 | 8792 | 8620 |
| 9 | 2385 | 10910 | 9348 | 9126 |
| 10 | 2385 | 10910 | 9869 | 9596 |

The maximum is 10148 in thousandths. Both programs also check $10148\cdot 100^5<1000\cdot 159^5$ by integer arithmetic.

### Facet21Tight.py

```python
"""Integer certificate for dimension five. Run with Python 3.10+.

The only numerical input from lower dimensions is the bound 6381/1000
for dimension four. See Facet21Tight.md for the invariant and coverage.
This version uses explicit square tests and actual five-bit vertex names.
"""

from functools import lru_cache
from itertools import combinations

UNIT = 1000
ONE = UNIT + 6381
EVEN = tuple(v for v in range(32) if v.bit_count() % 2 == 0)
ODD = tuple(w for w in range(32) if w.bit_count() % 2 == 1)
BITS = (1, 2, 4, 8, 16)
NEIGHBORS = {v: tuple(v ^ b for b in BITS) for v in range(32)}
PAIRS = tuple(combinations(range(5), 2))
SUBSETS = tuple(t for d in range(1, 6) for t in combinations(range(5), d))
# Each case gives a fixed initial segment and an optional ordering condition.
# In the two shorter cases 5 must precede each of 6, 9 and 10.
PREFIXES = ((0, 3, 12), (0, 3, 15)) + tuple(
    (0, 3, 5, fourth) for fourth in (6, 9, 10, 12, 15, 24, 27, 29))


@lru_cache(None)
def local_options(diagonals):
    """diagonals[i,j] says the opposite even corner is already processed."""
    k = [0] * 5
    for (i, j), present in zip(PAIRS, diagonals):
        k[i] += present
        k[j] += present
    # Every outgoing odd neighbor needs a processed even successor.
    options = []
    for out in SUBSETS:
        if any(k[i] == 0 for i in out):
            continue
        if all((i in out or j in out) if present else
               (i not in out or j not in out)
               for (i, j), present in zip(PAIRS, diagonals)):
            options.append((out, tuple(i for i in range(5) if i not in out)))
    return k, options


def sweep(prefix):
    # Records are indexed by the set of processed even vertices.
    initial = {w: UNIT if 0 in NEIGHBORS[w] else 0 for w in ODD}
    layer = {frozenset({0}): initial}
    largest_even = 0
    states, transitions = 1, 0
    for size in range(1, 16):
        following = {}
        choices = (prefix[size],) if size < len(prefix) else EVEN
        for seen, record in layer.items():
            for v in choices:
                if v in seen:
                    continue
                if len(prefix) == 3 and v in (6, 9, 10) and 5 not in seen:
                    continue
                k, options = local_options(tuple(
                    (v ^ BITS[i] ^ BITS[j]) in seen for i, j in PAIRS))
                if not options:
                    continue
                transitions += 1
                neighbors = NEIGHBORS[v]
                # Only a completed row may use the degree-one cap.
                finished = [min(record[w], ONE) if k[i] == 1 else record[w]
                            for i, w in enumerate(neighbors)]
                conditional = [0] * 5
                for out, incoming in options:
                    upper = UNIT + 1 + sum(finished[i] for i in out) // len(out)
                    if len(out) == 1:
                        upper = min(upper, ONE)
                    largest_even = max(largest_even, upper)
                    for i in incoming:
                        conditional[i] = max(conditional[i], upper)
                update = record.copy()
                for i, w in enumerate(neighbors):
                    # The partial sum uses the original, uncapped estimate.
                    total = k[i] * record[w] + UNIT + conditional[i]
                    update[w] = max(finished[i], 1 + total // (k[i] + 1))
                key = seen | {v}
                if key in following:
                    old = following[key]
                    for w in ODD:
                        old[w] = max(old[w], update[w])
                else:
                    following[key] = update
        states += len(following)
        layer = following
    final = layer[frozenset(EVEN)]
    return states, transitions, largest_even, tuple(final[w] for w in ODD)


def main():
    for i, case in enumerate(PREFIXES, start=1):
        states, transitions, even, final = sweep(case)
        print(i, states, transitions, even, max(final))
        print(*final)
        if max(even, max(final)) > 10148:
            raise ArithmeticError("certificate bound exceeded")
    if not 10148 * 100**5 < UNIT * 159**5:
        raise ArithmeticError("target comparison failed")
    print("PASS")


if __name__ == "__main__":
    main()
```

### Facet21Tight.c

```c
/* C11 integer cross-check for Facet21Tight.md.
   Use the four high bits of each vertex as the index in its parity class.
   A bit in a state mask denotes a processed even vertex.
   Compile with clang -std=c11 -O2 Facet21Tight.c -o check. */
extern int printf(const char *, ...);

typedef unsigned long Nat;
enum { UNIT = 1000, ONE = 7381, FULL = 65535 };
static unsigned short bound[FULL + 1][16];
static unsigned char reached[FULL + 1];
static Nat adj[16];

static Nat bit(Nat i) { return 1UL << i; }
static Nat size(Nat s) {
    Nat n = 0;
    while (s) { ++n; s &= s - 1; }
    return n;
}
static Nat other(Nat v, Nat i) { return v ^ (bit(i) >> 1); }
static Nat larger(Nat a, Nat b) { return a < b ? b : a; }
static Nat cap(Nat x) { return x < ONE ? x : ONE; }

/* Here the arguments a,b are the original five-bit even vertex names. */
static int prior(Nat s, Nat v, Nat a, Nat b) {
    return v != (b >> 1) || (s & bit(a >> 1));
}
static int allowed(Nat group, Nat s, Nat v) {
    static const Nat fourth[8] = {6,9,10,12,15,24,27,29};
    if (size(s) == 1) return v == (3 >> 1);
    if (size(s) == 2) {
        Nat third = group == 1 ? 12 : group == 2 ? 15 : 5;
        return v == (third >> 1);
    }
    if (group <= 2)
        return prior(s,v,5,6) && prior(s,v,5,9) && prior(s,v,5,10);
    return size(s) != 3 || v == (fourth[group-3] >> 1);
}

static int sweep(Nat group) {
    Nat states = 1, transitions = 0, even = 0, odd = 0;
    for (Nat s = 0; s <= FULL; ++s) reached[s] = 0;
    reached[1] = 1;
    for (Nat w = 0; w < 16; ++w) bound[1][w] = (adj[w] & 1) ? UNIT : 0;
    /* Numeric order visits every proper subset first. */
    for (Nat s = 1; s < FULL; s += 2) {
        if (!reached[s]) continue;
        for (Nat v = 1; v < 16; ++v) {
            if ((s & bit(v)) || !allowed(group,s,v)) continue;
            Nat k[5], done[5], a[5] = {0}, total = 0;
            for (Nat i = 0; i < 5; ++i) {
                Nat w = other(v,i);
                k[i] = size(adj[w] & s);
                total += k[i];
                done[i] = k[i] == 1 ? cap(bound[s][w]) : bound[s][w];
            }
            int any = 0;
            for (Nat out = 1; out < 32; ++out) {
                Nat d = size(out), count = 0, sum = 0;
                int live = 1;
                for (Nat i = 0; i < 5; ++i) if (out & bit(i)) {
                    if (!k[i]) live = 0;
                    count += k[i];
                    sum += done[i];
                }
                /* The split identity tests all ten square constraints. */
                if (!live || 2 * count != total + d * (d - 1)) continue;
                any = 1;
                Nat estimate = UNIT + 1 + sum / d;
                if (d == 1) estimate = cap(estimate);
                even = larger(even,estimate);
                for (Nat i = 0; i < 5; ++i) if (!(out & bit(i)))
                    a[i] = larger(a[i],estimate);
            }
            if (!any) continue;
            ++transitions;
            Nat next = s | bit(v);
            if (!reached[next]) {
                ++states;
                reached[next] = 1;
                for (Nat w = 0; w < 16; ++w) bound[next][w] = 0;
            }
            for (Nat w = 0; w < 16; ++w) if (!(adj[v] & bit(w)))
                bound[next][w] = (unsigned short)larger(bound[next][w],bound[s][w]);
            for (Nat i = 0; i < 5; ++i) {
                Nat w = other(v,i);
                Nat sum = k[i] * bound[s][w] + UNIT + a[i];
                Nat estimate = larger(done[i],1 + sum / (k[i] + 1));
                if (estimate > 65535) return 0;
                bound[next][w] = (unsigned short)larger(bound[next][w],estimate);
            }
        }
    }
    if (!reached[FULL]) return 0;
    for (Nat w = 0; w < 16; ++w) odd = larger(odd,bound[FULL][w]);
    printf("%lu %lu %lu %lu %lu\n",group,states,transitions,even,odd);
    for (Nat w = 0; w < 16; ++w)
        printf("%lu%s",(Nat)bound[FULL][w],w == 15 ? "\n" : " ");
    return even <= 10148 && odd <= 10148;
}

int main(void) {
    for (Nat v = 0; v < 16; ++v)
        for (Nat i = 0; i < 5; ++i) adj[v] |= bit(other(v,i));
    for (Nat group = 1; group <= 10; ++group)
        if (!sweep(group)) return 1;
    if (10148ULL * 10000000000ULL >= 1000ULL * 159 * 159 * 159 * 159 * 159) return 1;
    printf("PASS\n");
    return 0;
}
```

## Random-Edge in dimensions six through ten from a reverse entropy potential

Fix an acyclic orientation of the Boolean n-cube with a unique sink on every face. At each nonsink take a uniformly random outgoing edge. Let E(v) be the expected number of moves to the global sink from v.

The following bounds hold for every starting vertex.

| n | Upper bound on E(v) | Smallest certified margin in the last log comparison |
|---|---:|---:|
| 6 | (1637/1000)^6 | .018316673503 |
| 7 | (1616/1000)^7 | .002429213116 |
| 8 | (1598/1000)^8 | .075872295937 |
| 9 | (1581/1000)^9 | .132686534759 |
| 10 | (1566/1000)^10 | .220672300266 |

This computer-assisted proof uses the same potential and the same six four-vertex cases in all five dimensions. The rest of the calculation checks scalar inequalities. The estimates in dimensions six and seven are weaker than the earlier (8/5)^n calculation with a large search. The new argument has not been formalized in Lean.

The abstract walk is the one in [proposed statement #12](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/12). I build on the cube entropy method credited to [Darby Bailey, desk #13139](https://github.com/darbybailey/left-to-solve-biology/blob/682cf893a0168a0fc5d4552d99e1d9ed4b342e22/notes/random-edge-auso-semismooth-fitness-landscape/darbybailey-1.md), the outmap argument of [#696](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/696/commits/407184858a5a6ec48b40e3ae84d0f7021e6677ca), and the terminal entropy calculation of [#690](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/690). The earlier credits, including DataCraftsmanAU, tgg6956g2z-bot and UplinkDimitri, and the CC BY-SA 4.0 license apply here.

### The method

Take any topological order with edges pointing forward. Build the cube in reverse order, starting at its sink. At each step the existing suffix contains every successor of every vertex in it. Assign vertex v weight 2^E(v). Our potential is the log of the total weight, plus a correction depending on the entropy of the weights and a small term for short suffixes.

Why should entropy help? If the next vertex v has d outgoing directions, the current suffix contains no vertex agreeing with v in all d positions. Yet it contains all d neighbors obtained by flipping just one of those bits. This missing bit pattern forces dependence. A large new weight requires large neighboring weights, which strengthen the dependence estimate. The correction uses this constraint to control how quickly the total weight can grow.

#### Outgoing directions

Write O(v) for the set of outgoing directions of v. The map O is a bijection from vertices to subsets of the axes. For any set T of axes, the vertices with O(v) contained in T are exactly the sinks of the 2^|T| faces obtained by fixing T. Induction over subsets gives exactly one preimage of each set. This argument also applies within any face, so every face has a unique source as well. By acyclicity every vertex in a face reaches its sink and is reachable from its source within that face.

In particular v is the sink of the face on which the bits in O(v) are fixed to those of v. No strictly later vertex can lie in that face. Also, if O(v) is contained in O(u), splice the bits of v on O(v) with those of u elsewhere. This vertex belongs to the outgoing face of u and the incoming face of v. Thus it is reachable from u and can reach v. So no vertex strictly after v has a label containing O(v).

#### One insertion

Take natural logs and put

    L = log 2,    t = 1/2,    w(v) = 2^E(v),
    h(a,b) = (a+b) log(a+b) − a log a − b log b,    c = h(1,t).

Use 0 log 0 = 0. On the current nonempty suffix let W be the sum of weights, τ = 1/W, and p(v) = w(v)/W, extended by zero off the suffix. Define

    D = H(p) − Σ_edges h(p(i),p(j)),
    Φ = log W + P(D) + 1.1 τ.

Here H is Shannon entropy. The nondecreasing piecewise linear function P is specified by the arrays grid and P in the verifier, in units of 10^(−12) after the array multiplications. Use linear interpolation between knots and continue constantly beyond the last knot at 7. We have P(0) = 0.

For X with distribution p, the edge sum in direction i is H(X_i | all other bits), since each edge is a two-point conditional distribution times its mass. Thus the chain rule and conditioning give 0 ≤ D ≤ n log 2 < 6.94.

Suppose we add vertex v with d positive outgoing directions. Put r = w(v)/W and write q_1,...,q_d for the old probabilities of its outgoing neighbors. The walk recurrence gives

    (∏ q_j)^(1/d) = t r = a,     r ≤ 2/d.

The new gap D' satisfies

    (1+r) D' = D + h(1,r) − Σ_j h(r,q_j).                         (1)

Indeed, the entropy changes by splitting the total into the old distribution and the new atom. The new internal edges are exactly those to the d outgoing neighbors. The function z ↦ h(1,exp z) is convex, since its derivative is x log(1+1/x) at x = exp z and increases with x. Jensen gives Σ h(r,q_j) ≥ r d c. For d = 2 write the two masses as

    ℓ = a(1−u),     g = a/(1−u),     0 ≤ u < 1.

Then the edge sum is exactly r times h(1,t(1−u)) + h(1,t/(1−u)). This multiplier increases with u by the same convexity.

An additional bound valid at every stage is

    max w ≤ (W+1)/2.                                                (2)

It holds at the sink of weight 1. The new weight is at most twice the old maximum, so w(v) ≤ W+1. Rearranging proves (2) for the enlarged suffix. In particular r ≤ 1 + τ.

### Nested cuts at an absent bit pattern

The following lemma works for any distribution on a finite Boolean cube. Put

    D(X) = H(X) − Σ_i H(X_i | all other bits).

Choose d ≥ 2 coordinates. Suppose a pattern on those d coordinates has probability zero. Let q_i be nonnegative lower bounds for the probabilities of the patterns obtained from it by flipping just bit i. Outside the d chosen coordinates there are no restrictions. Write a for the geometric mean of the q_i and ρ = a^(1/(d−1)).

For two disjoint events with probabilities b and e, their indicators have mutual information

    ∫_0^b ∫_0^e (1−x−y)^(−1) dy dx ≥ b e / (1−(b+e)/2).             (3)

Integration gives the equality with mutual information, and Jensen gives the bound, also at b+e = 1 by a limit. For any partition of the bits into two groups, D dominates the mutual information of the groups. Indeed the sum of the coordinate conditional entropies in each group is bounded by the conditional entropy of that group given the other group. Data processing allows an arbitrary event on each side.

**One cut.** Partition the d coordinates into sets of sizes k = floor(d/2) and d−k. The events of matching the missing pattern on the two respective sets are mutually exclusive. Each includes the singleton flips of the other group. Their probabilities sum to at least d a and, for some partition, have product at least k(d−k) a². To see the product claim, average the cross products q_i q_j over uniform partitions and choices of one index on each side. Each index has uniform marginal, so the geometric mean is a². Formula (3) gives

    D ≥ k(d−k) a² / (1−d a/2).                                     (4)

**Nested cuts.** We also have

    D ≥ (d−1) a ρ / (1−(a+ρ)/2) ≥ (d−1) a^(d/(d−1)).                (5)

For d = 3 a sharper estimate is

    D ≥ (3a²/2 + 2a sqrt(a(1−a/2))) / (1−a).                       (6)

To prove these, assume a > 0 since otherwise the result follows from D ≥ 0. Relabel the absent pattern as all zeros. For any bit Y, with Z the vector of all other bits, the chain rule gives

    D(Y,Z) = I(Y ; Z) + Σ_b Pr(Y=b) D(Z | Y=b),

where the last D is evaluated under the indicated conditional law.

Choose an ordering of the d coordinates. Write x_i for the q in position i and m_i for the probability that the first i bits in this order are zero, with m_0 = 1. Then m_(d−1) ≥ x_d. Condition on the first i−1 bits being zero. In this conditional law the events that bit i is zero and that all selected bits after i are zero are disjoint. Their probabilities are m_i/m_(i−1) and at least x_i/m_(i−1). Bound the mutual information in the chain rule by (3), using its monotonicity in each argument. Retain the conditional gap only on the zero branch and iterate. This gives

    D ≥ Σ_(i=1)^(d−1) x_i (m_i/m_(i−1)) / [1−(m_i+x_i)/(2m_(i−1))].  (7)

Average (7) over all permutations. Consider the terms across all permutations and all d−1 positions. The geometric mean of x_i is a. The geometric mean of m_i/m_(i−1) is at least ρ, since their product within one order is m_(d−1) ≥ x_d. Thus the geometric mean of the numerators is at least a ρ. The geometric mean of the denominators is at most their arithmetic mean, which is at most 1−(ρ+a)/2 since m_(i−1) ≤ 1. AM–GM on all terms proves (5).

When d = 3 let y be the geometric mean of m_1 over the permutations. The two summands in (7) are

    x_1 m_1 / (1−(m_1+x_1)/2),     x_2 m_2 / (m_1−(m_2+x_2)/2).

For the first, the same numerator and denominator argument gives a mean at least a y/(1−(y+a)/2). For the second, divide numerator and denominator by m_1. The geometric mean of the new numerators is at least a²/y, since m_2 ≥ x_3. The arithmetic mean of the new denominators is at most 1−a/y. Thus the second mean is at least a²/(y−a). Both denominators are positive. Put R = (y−a)/2. Adding 2a to the sum of the two lower bounds and using Cauchy–Schwarz gives

    D+2a ≥ a(2−a)/(1−a−R) + a²/(2R)
         ≥ (sqrt(a(2−a))+a/sqrt(2))² / (1−a).

Subtract 2a to obtain (6).

For the walk, apply the lemma to O(v), with the bits of v as the absent pattern. The individual neighbor probabilities are lower bounds for the singleton pattern probabilities, so a = t r is valid throughout.

### The two smallest positive degrees

#### Degree one

The sole successor j of v has old probability a. We will use the following estimate only for τ ≤ .15. If

    2.414213 a > 1 + τ,                                             (8)

then j itself has degree one. It cannot be the sink, whose probability is τ. If its degree is h ≥ 2, order its h successors by forward topological order. Write z_i for their probabilities in the current suffix. Apply (2) to the suffix starting at the last of these successors. Since j and the first h−1 successors are outside it,

    1 − a + τ ≥ z_1 + ... + z_(h−1) + 2 z_h
               ≥ h t a 2^(1/h) ≥ √2 a.

The second inequality uses the geometric mean t a of the h probabilities. The function h 2^(1/h) increases for h ≥ 2 by differentiation. This contradicts (8), since 1.414213 ≤ √2.

Let i be the sole outgoing bit of j. All vertices strictly after j differ from it on bit i by the sink-face argument. Applying (2) from j onward, the probability b of agreeing with j on bit i is at most b₀ = 1−a+τ. The event of agreeing with j on every other bit has masses a and t a on its two sides. Therefore

    D ≥ h(b,1−b) − h(a,t a) − h(b−a,1−b−t a).                      (9)

For an interval of inputs, first thin the agreement event independently to reduce a to its lower endpoint m, keeping the masses in the ratio 1 to t. This can only lose information. Now increase b to its upper endpoint 1−m+τ_max, provided that endpoint is below 1/(1+t) = 2/3. At fixed m the right side decreases up to b = 2/3, as is seen by differentiating in b. The verifier uses (9) only when (8) and this endpoint condition hold throughout the interval. Otherwise zero suffices.

#### Degree two

Denote the two outgoing bits by A and B, and all other bits by R. In the square through v on these two axes the old masses are 0, ℓ, g and y, where y is opposite v. The opposite vertex belongs to the suffix because v is the source of that square. At least one successor points to the opposite vertex, since otherwise both would be sinks of the square. Apply (2) to the suffix starting at the opposite vertex, which excludes a vertex of mass at least ℓ. Thus

    y ≤ (1−ℓ+τ)/2,     M = ℓ + g + y ≤ min(1,(1+τ)/2 + ℓ/2 + g).   (10)

Write Q_z for the conditional law of (A,B) given R = z, and Q for its marginal law. Denote the particular value R(v) by 0, so p(R = 0) = M. For every z of positive probability the cell agreeing with v on both A and B has probability zero by the sink-face property. Bounding the coordinate contributions from R by H(R | A,B) gives

    D ≥ I((A,B) ; R) + Σ_z p(R=z) I(A ; B | R=z).

The z = 0 contribution of the sum is at least a²/(M−a) by (3) and ℓ + g ≥ 2a. To bound the rest, let δ_z be total variation distance between Q_z and Q_0. Then

    I((A,B) ; R) ≥ 2 M Σ_(z≠0) p(R=z) δ_z².                        (11)

Indeed each relative entropy to Q dominates twice squared total variation to Q. This follows by grouping the positive differences into one event and using the binary relative entropy's second derivative 1/(x(1−x)) ≥ 4 and minimum zero. If b_z is total variation to Q, use δ_z ≤ b_z + b_0 and (b_z+b_0)² ≤ b_z²/M + b_0²/(1−M), then sum. When M = 1 the right side of (11) vanishes.

The conditional mutual information for each z ≠ 0 is at least the product of the two singleton cell probabilities by (3). This product is at least a²/M² − (g/M) δ_z. The total of decreases in the two cells is at most δ_z, and both original probabilities are at most g/M. Completing the square against (11), or retaining zero if stronger, gives

    D ≥ a²/(M−a) + (1−M) a² max(0,M−κ)/M³,
    κ = 1/(8(1−u)²).                                                 (12)

This is the only estimate involving a third scalar variable u.

### Finite inequalities

Use the following fees F and starting allowances B, with F_0 = 0. The degree-ten fee can be zero because a ten-dimensional source never occurs strictly after the start.

| d | F_d | B_d |
|---|---:|---:|
| 1 | .80630 | 0 |
| 2 | .37020 | −1.100 |
| 3 | .14658 | −1.869 |
| 4 | .05780 | −2.268 |
| 5 | .02288 | −2.520 |
| 6 | .00894 | −2.720 |
| 7 | .00390 | −2.900 |
| 8 | .00200 | −3.000 |
| 9 | .00100 | −3.100 |
| 10 | 0 | −3.200 |

For τ ≤ .15 the verifier proves

    log(1+r) + P(D') − P(D) − 1.1 τ r/(1+r) ≤ F_d   for 1 ≤ d ≤ 9,
    log r − L − P(D) ≤ B_d                           for 1 ≤ d ≤ 10. (13)

The first left side equals the change in Φ. For d = 1 the second line follows from r ≤ 2 and P ≥ 0.

For the initial four vertices the graph is connected since each vertex can reach the sink. It is bipartite as a subgraph of the cube. A tree is a star or a path directed toward the sink, with two possible sink positions up to symmetry in each tree. The only other graph is a four-cycle. Its source is opposite or adjacent to the sink. The six lists in four() cover these possibilities. Direct evaluation gives

    Φ ≤ .5583 + Σ F_d,    τ ≤ .15.                                  (14)

The sum counts each of the four vertices once. The verifier uses D = log W − (Σ w log w + Σ_edges h(w_i,w_j))/W. All four expectations in each case are integers. The largest certified upper bound on Φ − Σ F_d is .558200770418.

### Completion

A starting vertex with at most three later vertices has length at most three. Otherwise apply (14) and the first line of (13) up to the suffix strictly after the start. If the start has degree s then s ≥ 1. Define

    C(s) = Σ_(j=0)^(n−s) binomial(n−s,j) F_(s+j).

The suffix has Φ ≤ .5583 + C(0) − C(s). The fees are nonnegative, and the omitted labels include every superset of O(start). Now use the second line of (13) on the start itself, with r = w(start)/W. With b_n the base in the opening table we get

    L(E(start)−1) = log W + log r − L
                   ≤ Φ + B_s
                   ≤ .5583 + C(0) − C(s) + B_s
                   ≤ L(b_n^n−1).

The last comparisons are in budget(). The least margins occur at starting degrees 3, 3, 4, 4 and 5 in dimensions 6, 7, 8, 9 and 10 respectively.

### Replaying the arithmetic

Run `python -I Entropy21unified.py` with Python 3.10 or newer and assertions enabled. The verifier uses only integers and standard library functions.

* Logarithms are reduced by a power of two to the range [1,2]. There the code sums the terms through degree 27 in twice the atanh series for (x−1)/(x+1). With unit 10^(−12), each power is rounded down with error below two units. The initial ratio loses less than one unit, and the next error is bounded by the previous error divided by nine plus 2/3 plus one. The 14 terms lose less than 84 units including coefficient rounding. The remaining tail is bounded by 2/(29 · 3^29 · (1−1/9)), below one unit. The code allows 200 units per reduced logarithm, with the sign of the exponent accounted for separately.
* boxes() covers 0 ≤ τ ≤ .15, 0 ≤ r ≤ 2/d for d ≥ 2 and 0 ≤ r ≤ 1 + τ for d = 1. For d = 2 the imbalance range is [0,1), with the upper half handled using (4) and the lower endpoint in the edge multiplier. A box is accepted only after both applicable tests pass. Otherwise its two closed children are checked.
* D1 performs the interval steps following (9). In D2, use a lower endpoint for a, upper endpoint for κ, and upper bound m on M from (10). The quantity ℓ/2 + g increases with u. On M ≤ 2κ use only the first term of (12), evaluated at min(m,2κ). On M ≥ 2κ both terms decrease with M, so evaluate at m. Indeed the derivative of (1−M)(M−κ)/M³ has the sign of M²−2(1+κ)M+3κ, nonpositive from 2κ to 1 when this interval is nonempty. The code takes the weaker applicable bound, also retaining (4).
* For d ≥ 3 take the maximum of (4) and (5), including (6) at d = 3. All increase in a on 0 ≤ a ≤ 1/d. The function root(x,k) rounds the kth root of a scaled input down by integer bisection.
* For an interval of r, ok() uses a lower bound c₀ on the edge multiplier and an upper tangent to the concave function h(1,r)−c₀ r. Call the resulting upper bound A. By (1), D ≥ −A and D' ≤ (D+A)/(1+r). With the lower endpoint of r in that denominator and the appropriate endpoints in the other terms of (13), it remains to bound the difference of two piecewise linear functions of D. increase() tests the ends of the D interval, each knot, and each preimage of a knot under the affine upper bound on D'. This covers each linear segment. potential() rounds down and is increased by one unit wherever an upper estimate is needed.

The program checks 7,554, 43,360, 2,723, 1,667, 1,189, 2,285, 437, 139, 109 and 9 boxes respectively for degrees one through ten, including boxes subsequently split. These interval arithmetic checks require no orientation data.

### Entropy21unified.py

```python
"""Check the reverse entropy potential in dimensions 6 through 10.
Python 3.10 or newer. No external packages. Keep assertions enabled.
"""
from bisect import bisect_right
from functools import lru_cache
from math import comb


if not __debug__:
    raise RuntimeError("Assertions must be enabled")
S = 10**12


def ceil(x, y):
    return -(-x // y)


def series(x, y):
    """Lower approximation to S log(x/y), within 200 units."""
    assert y <= x <= 2*y
    t = (x-y)*S // (x+y)
    p = t
    z = 0
    for i in range(1, 28, 2):
        z += 2*(p // i)
        p = p*t*t // (S*S)
    return z


L2 = series(2, 1)


@lru_cache(32768)
def logarithm(x):
    """Enclose S log(x/S) by reducing to [1,2]."""
    assert x > 0
    n = x.bit_length() - S.bit_length()
    a = x << max(-n, 0)
    b = S << max(n, 0)
    if a < b:
        a *= 2
        n -= 1
    z = series(a, b)
    return z+n*L2+min(n, 0)*200, z+n*L2+200+max(n, 0)*200


def loglo(x):
    return logarithm(x)[0]


def loghi(x):
    return logarithm(x)[1]


def hlo(x, y):
    assert min(x, y) >= 0
    if x*y == 0:
        return 0
    return ((x+y)*loglo(x+y) - x*loghi(x) - y*loghi(y)) // S


def hhi(x, y):
    assert min(x, y) >= 0
    if x*y == 0:
        return 0
    return ceil((x+y)*loghi(x+y) - x*loglo(x) - y*loglo(y), S)


# The same scaled constants are used in all dimensions.
L = loglo(2*S)
C = hlo(S, S//2)
F = [i*10**7 for i in (0, 80630, 37020, 14658, 5780, 2288, 894, 390, 200, 100, 0)]
B = [i*10**9 for i in (0, 0, -1100, -1869, -2268, -2520, -2720, -2900, -3000, -3100, -3200)]
K = 11*S//10
Q = 5583*S//10000
grid = [x*10**10 for x in (
    0, 3, 6, 9, 12, 15, 18, 21, 25, 28, 32, 35, 40, 45, 50, 55, 60,
    65, 70, 75, 80, 85, 90, 100, 120, 150, 190, 240, 300, 400, 600, 700)]
P = [x*10**7 for x in (
    0, 2546, 5444, 8357, 11587, 13785, 15757, 17568, 19807, 21940,
    28130, 32396, 39507, 45662, 50991, 59024, 61043, 77277, 79167,
    81014, 82794, 84689, 86374, 89724, 95982, 104575, 114785,
    125983, 137690, 154652, 182651, 196651)]
assert len(grid) == len(P) and grid[0] == P[0] == 0
assert all(grid[i] < grid[i+1] and P[i] < P[i+1] for i in range(len(P)-1))
Dmax = 694*S//100
assert 10*loghi(2*S) <= Dmax < grid[-1]


def potential(x):
    """Rounded-down interpolation, constant beyond the last knot."""
    assert x >= 0
    i = bisect_right(grid, x) - 1
    if i == len(grid)-1:
        return P[i]
    return P[i] + (x-grid[i])*(P[i+1]-P[i]) // (grid[i+1]-grid[i])


def increase(A, r, D, bill):
    """Test P((x+A)/(1+r))-P(x) <= bill throughout [max(D,-A), Dmax].
    The formula here is in ordinary units, the implementation uses scale S.
    """
    D = max(D, -A, 0)
    if D > Dmax:
        return True
    den = S+r
    for x in (D, Dmax):
        y = ceil((x+A)*S, den)
        if potential(y)+1-potential(x) > bill:
            return False
    for x, v in zip(grid, P):
        # A knot of the subtracted function, then one of the added function.
        if D < x < Dmax and potential(ceil((x+A)*S, den))+1-v > bill:
            return False
        z = x*den - S*A
        if D*S < z < Dmax*S and v-potential(z//S) > bill:
            return False
    return True


def D1(r, T):
    """Lower bound with r at its lower endpoint and tau at upper T."""
    m = r//2
    if m*2414213 <= 10**6*(S+T):
        return 0
    # Thin the agreement event to m before increasing the facet probability.
    b = S-m+T
    if 3*b >= 2*S:
        return 0
    return hlo(b, S-b) - hhi(m, ceil(m, 2)) - hhi(b-m, S-b-m//2)


def D2(r, s, T, w):
    """The ratio lies in [r,s], tau <= T, imbalance <= w."""
    a = r//2
    base = a*a // (S-a)
    if w >= S//2:
        return base
    v = S-w
    m = min(S, ceil(S+T, 2) + ceil(s*(v*v+2*S*S), 4*v*S))
    k = ceil(S**3, 8*v*v)
    if m <= 2*k:
        return a*a // (m-a)
    # M <= 2k is vacuous if 2k <= 2a < M.
    large = a*a // (m-a) + (S-m)*a*a*(m-k) // m**3
    small = a*a // (2*k-a) if 2*k > 2*a else large
    return max(base, min(small, large))


@lru_cache(None)
def paircost(w):
    v = S-w
    return hlo(S, v//2) + hlo(S, S*S//(2*v))


def root(x, k):
    """Floor of S times the kth root of x/S."""
    lo, hi = 0, S+1
    assert 0 <= x <= S and k >= 1
    while hi-lo > 1:
        m = (lo+hi)//2
        if m**k <= x*S**(k-1):
            lo = m
        else:
            hi = m
    return lo


def ok(d, r, s, T, U, v, w):
    """Certify one closed box [r,s] x [T,U] x [v,w]."""
    if d == 1:
        D = D1(r, U)
    elif d == 2:
        D = D2(r, s, U, w)
    else:
        k = d//2
        a = r//2
        D = 2*k*(d-k)*a*a // (2*S-d*a)
        b = root(a, d-1)
        D = max(D, 2*(d-1)*a*b // (2*S-a-b))
        if d == 3:
            y = root(a*(2*S-a)//(2*S), 2)
            D = max(D, (3*a*a+4*a*y) // (2*(S-a)))
    c = paircost(v) if d == 2 else d*C
    # Tangent to the concave function h(1,x)-cx at an interior or end point.
    m = max(1, (r+s)//2)
    assert r <= m <= s
    A = hhi(S, m) - m*c//S
    derivlo = loglo(S+m) - loghi(m) - c
    derivhi = loghi(S+m) - loglo(m) - c
    A += ceil(max((r-m)*derivlo, (s-m)*derivhi), S)
    bill = F[d] + K*T*r // (S*(S+r)) - loghi(S+s)
    if d < 10 and not increase(A, r, D, bill):
        return False
    if d >= 2 and loghi(s)-L-potential(max(D, -A)) > B[d]:
        return False
    return True


def boxes(d):
    count = 0
    intervals = (range(151) if d == 1 else
                 [0, 1, 5, 18, 60, 150] if d == 2 else [0, 150])
    for a, b in zip(intervals, intervals[1:]):
        T = a*S//1000
        U = b*S//1000
        top = S+U if d == 1 else ceil(2*S, d)
        todo = [(0, top, 0, S//2), (0, top, S//2, S)] if d == 2 else [(0, top, 0, 0)]
        while todo:
            r, s, v, w = todo.pop()
            count += 1
            if ok(d, r, s, T, U, v, w):
                continue
            assert max(s-r, w-v if v < S//2 else 0) > 2, (d, r, s, T, U, v, w)
            if v < S//2 and w-v > 12*(s-r):
                mid = (v+w)//2
                assert v < mid < w
                todo.extend([(r, s, v, mid), (r, s, mid, w)])
            else:
                mid = (r+s)//2
                assert r < mid < s
                todo.extend([(r, mid, v, w), (mid, s, v, w)])
    print("degree", d, "boxes", count, flush=True)


def four():
    # Each tuple lists successors by index in the order of insertion.
    cases = [
        [(), (0,), (0,), (0,)],
        [(), (0,), (0,), (1,)],
        [(), (0,), (1,), (1,)],
        [(), (0,), (1,), (2,)],
        [(), (0,), (0,), (1, 2)],
        [(), (0,), (1,), (0, 2)]]
    worst = 0
    for J in cases:
        E = [0]
        for js in J[1:]:
            u = sum(E[j] for j in js)
            assert u % len(js) == 0
            E.append(1 + u//len(js))
        w = [S*2**e for e in E]
        W = sum(w)
        assert 150*W >= 1000*S
        V = sum(x*loglo(x)//S for x in w)
        V += sum(hlo(x, w[j]) for x, js in zip(w, J) for j in js)
        D = max(0, loghi(W)-V*S//W)
        row = loghi(W) + potential(D) + 1 + ceil(K*S, W) - sum(F[len(js)] for js in J)
        assert row <= Q
        worst = max(row, worst)
    print("four-vertex maximum upper bound scaled by 10^12", worst)


def budget(n, b):
    assert L > 0 and 1414213**2 <= 2*10**12 and B[1] >= 0
    assert all(f >= 0 for f in F)

    def total(s):
        return sum(comb(n-s, j)*F[s+j] for j in range(n-s+1))

    for s in range(1, n+1):
        lhs = total(0) - total(s) + Q + B[s]
        delta = L*(b**n-1000**n) // 1000**n - lhs
        print("n", n, "opening", s, "margin lower bound scaled by 10^12", delta)
        assert delta >= 0


if __name__ == '__main__':
    four()
    for d in range(1, 11):
        boxes(d)
    budget(6, 1637)
    budget(7, 1616)
    budget(8, 1598)
    budget(9, 1581)
    budget(10, 1566)
```

## Extending the reverse entropy argument to the uniform bound

**Claim.** In the abstract model of #12, for every dimension, every acyclic unique-sink orientation of the cube and every starting vertex, the expected number of Random-Edge moves is at most (159/100)^n. This is a computer-assisted argument. The complete claim is not a Lean theorem here.

The cases n ≤ 4 and n ≥ 11 follow from `Range159.outside`. The two integer checkers for dimension five give 10.148. For n = 9, 10 the six terminal types in the preceding argument already suffice. Only n = 6, 7, 8 need a longer terminal segment. All use the same potential and the same table of fees as `Entropy21unified.py`. In particular the slope in the exponential weights is log 2.

### From a terminal segment to all starting vertices

In each dimension choose a reverse topological order as described below. Let A be a processed segment starting at the sink. All successors of a vertex in A are in A. Every expectation computed in A is therefore final. Grow A until the following conditions hold, with the constants Q in the table.

    max_{u in A} E(u) ≤ (159/100)^n,     W ≥ 20/3,
    Φ(A) − Σ_{u in A} F_{d(u)} ≤ Q.

| n | Q | Peak cap used in the traversal | Least margin after the final comparison |
|---|---:|---:|---:|
| 6 | −1.56247 | 16.157819260 | .000009685463 |
| 7 | −1.58039 | 25.690932620 | .000000336411 |
| 8 | −.52579 | 40.848582870 | .000002871418 |

For a start in A the peak check suffices. For any start x outside A, add vertices along the order until immediately before x is added. The sum of weights increases, so (13) applies throughout. The first line of (13) bounds each increase in Φ by the inserted vertex's fee. A source cannot occur strictly after x. With s the outdegree of x, the omitted labels still include all supersets of its outmap. The second line of (13) at x then gives

    L (E(x)−1) ≤ Q + C(0) − C(s) + B_s ≤ L ((159/100)^n − 1).

Thus Q replaces .5583 in the previous completion argument. The final comparison uses exact rational lower bounds for L and all starting degrees. The small positive margins in dimensions six and seven are in log units. The box estimates and the terminal calculation are both rounded outwards.

### Why the traversal covers every orientation

Translate the sink to zero. Among all coordinate permutations and all valid reverse topological orders, take one minimizing the sequence of keys lexicographically. The key of a vertex is its outdegree, then its Hamming weight, then its nonnegative binary label. The implementation uses exactly this ordering.

* Each nonsink has a previously processed neighbor. If a new coordinate occurs, there can be at most one such coordinate since the vertex differs from that neighbor in one bit. The new coordinate must use the lowest unused bit. Otherwise swapping it with that lower bit preserves every earlier key and reduces the new key. The coordinates seen so far consequently form an initial interval.
* For a candidate v at the end of the segment, the outgoing mask D consists exactly of the coordinates leading to processed neighbors. Moving v to just before any earlier vertex after its last neighbor preserves the order constraints. Thus v's key is at least every key after its last neighbor. The first implementation scans back to that neighbor. The replay maintains the right-to-left maxima of the keys in a bit mask, dropping smaller records at each insertion. Among records after the last neighbor, the leftmost gives the maximum.
* In the face varying D, v is the unique source. Every other corner must already have appeared, so the face has size at most the length including v. Conversely no processed vertex agrees with v on all of D, since v is the sink of the complementary face. One checker enumerates the nonempty submasks of D. The other counts old corners of the outgoing face. These tests also appear in the earlier Lean module `ReverseOrder`.

All tests are necessary. A traversed order need not itself extend to an orientation. Such extra paths do not remove an actual order. The initial frontier is the sink's neighbors. An insertion adds its neighbors and removes occupied vertices. Each copy of the frontier is local to that path. If all vertices have been inserted the peak check alone suffices. Both implementations abort on a depth limit or a failed arithmetic check.

### Integer enclosures in the two traversals

Here A denotes the segment, U = 2^20 is the weight unit and S = 10^10 is the logarithm unit. These units differ from those in the Python scalar checks. With h earlier vertices, the stored expectation e, in units of 10^(−9), obeys

    (e−h)/10^9 ≤ E(v) ≤ e/10^9.

This follows by induction since averaging earlier enclosures and rounding the mean up loses less than one extra unit. We store a positive integer mass a with ŵ = a/U. The exponential function in C only proposes this integer. Both programs test

    L_hi e/10^9 ≤ log_lo(ŵ),
    log_hi(ŵ) − ε ≤ L_lo (e−h)/10^9,      ε = 1/25000.

The sink has exact weight one. For every other vertex these inequalities give (1−ε)ŵ ≤ w ≤ ŵ and log w ≥ log ŵ − ε.

To enclose logarithms, normalize a positive integer a ≥ U by 2^k, k = floor(log₂ a). Truncate the mantissa down to a multiple of 2^(−19). The reduced logarithm is the positive atanh series through degree 35 at (x−1)/(x+1), evaluated down using integers. Each power loses less than two units. Indeed the next error is at most the previous error divided by nine plus 2/3 plus one. The 18 summands each lose at most five units including the coefficient rounding. The remaining tail is below one unit. Thus 100 units suffice per reduced logarithm, including log 2. Subtracting the tabulated value at U leaves (k−20) copies of the same lower estimate for log 2, a nonnegative coefficient. The additional mantissa truncation error is at most S/2^19 units. Consequently ERR = 6401 + floor(S/2^19) covers the whole error in log(a/U), including summed masses.

Let Ŵ be the sum of stored weights and let Ĥ be a lower estimate at those weights for

    H = Σ w log w + Σ_edges h(w_i,w_j).

Here h is the two-mass entropy from the preceding argument. Each internal edge contributes exactly once when its tail is inserted. Evaluate its positive term with a lower log and its two subtracted terms with upper logs. Monotonicity and homogeneity of h, together with nonnegativity of the true log weights, imply

    H ≥ (1−ε)(Ĥ − εŴ).

If an individual surrogate log minus ε is negative, zero suffices for the corresponding true diagonal term. When the rounded-down value of Ĥ/Ŵ − ε is nonnegative, division by W ≤ Ŵ is conservative. The implemented upper bound for D uses this inequality and log W ≤ log_hi(Ŵ). The checker interpolates P at that upper endpoint with upward rounding. Only the knots through 6 are needed, and the programs check the range. The correction is bounded by 1.1/((1−ε)Ŵ). Clearing the denominator, the first traversal rounds the remaining fractional term strictly up and the second uses the equivalent strict integer comparison. The positivity test for W also uses (1−ε)Ŵ.

All large integer products involving masses and fixed-point logs use signed 128-bit intermediates. Checked total stored mass is at most 5·10^17. Each log magnitude is below 100 S, and fewer than 70 vertices of degree at most eight are stored per path. Even bounding each edge by the sum of three absolute log products gives a total below 10^33. Table powers use less than 10^30. The smaller products, including the scaled expectation sum, key arithmetic and final bill, fit signed 64-bit integers. The replay uses signed overflow trapping and also checks an ordinary floating-point evaluation at every stop. The integer comparisons support the bound.

### Reproduction

Save the sources below together with `Entropy21unified.py`. The Windows runs used the Clang shipped with Lean 4.33.1. The C sources use compiler support for signed 128-bit integers and bit counts. They declare the small runtime interface directly because this Clang distribution lacks standard headers. The manually declared flush function is used only for progress output. With a full development kit, replace the declarations of printf, fflush, exit, log and exp with the standard stdio.h, stdlib.h and math.h includes for the functions used.

```sh
clang -O3 -Wall -Wextra -std=c11 Suffix21.c -lm -o suffix
clang -O3 -ftrapv -Wall -Wextra -std=c11 Replay21.c -lm -o replay
./suffix > Suffix21.log
./replay > Replay21.log
python -I Compare21.py
```

The Python comparison replays the scalar checks, verifies the C tables, stopping parameters and peak caps against the same rational budget, then compares the numbers of calls and stops at every depth. Use `--tables-only` to check the arithmetic without waiting for the large traversals. The two programs use different candidate representations and face tests. They deliberately share the same mathematical cuts, so agreement is a check on implementation and cannot certify the mathematical coverage argument by itself.

### Counts for base 1.59

| Dimension | Visits | Successful terminal tests | Deepest segment |
|---|---:|---:|---:|
| 6 | 1,164,115,962 | 787,533,066 | 28 |
| 7 | 2,376,146,420 | 1,723,445,953 | 28 |
| 8 | 353,689 | 271,390 | 18 |

The two programs agreed on visits and stops at every depth. Visits count prefixes in these traversals, not distinct orientations. No depth guard fired. To compare a fresh run exactly, the rows below give depth, visits and successful stops, grouped by dimension.

```text
n=6
1 1 0
2 1 0
3 2 0
4 7 0
5 29 0
6 146 0
7 829 0
8 4281 0
9 19959 105
10 87430 6301
11 337236 52194
12 1154659 238180
13 3577755 999062
14 9738732 3273871
15 23570151 9378276
16 50145331 22892058
17 93494811 48775371
18 148475965 87321039
19 196469094 128075311
20 213425620 149852696
21 189502015 142175658
22 132593744 106244442
23 68674526 58514313
24 25796736 22946744
25 6530855 6275060
26 507389 503728
27 8655 8654
28 3 3
n=7
1 1 0
2 1 0
3 2 0
4 7 0
5 29 0
6 146 0
7 829 0
8 5158 96
9 29350 2893
10 140726 22335
11 597589 154192
12 2159500 665993
13 6994256 2614660
14 19815695 8524969
15 49318861 24001066
16 106972690 57817207
17 201005923 120061028
18 319921138 210340848
19 417180222 297341050
20 438509308 331492962
21 372465167 294810970
22 252581130 209271452
23 128345810 111524333
24 46729092 41981373
25 11999729 11461856
26 1334925 1317557
27 39085 39062
28 51 51
n=8
1 1 0
2 1 0
3 2 0
4 7 0
5 29 0
6 146 5
7 765 196
8 2963 1226
9 8821 4246
10 22855 13131
11 47420 29728
12 83563 61567
13 95639 79018
14 64687 57835
15 22006 20234
16 4012 3452
17 734 714
18 38 38
```

### Suffix21.c

```c
/* Short slope-corrected suffix certificate. Clang -O3 -std=c11 Suffix21.c -lm
   No fast-math. exp supplies candidates, checked with integer inequalities. */
extern int printf(const char *, ...);
extern int fflush(void *);
extern void exit(int);
extern double exp(double);
#define CHECK(c) do{if(!(c)){printf("failed at line %d\n",__LINE__);exit(1);}}while(0)
typedef long long I;
typedef unsigned long long Mask;
typedef __int128 Z;
#define B(i) (1ULL<<((i)&63))
#define S 10000000000LL
#define UNIT 1048576LL
#define GRID 19
#define M (1<<GRID)
#define ACC 1000000000LL
#define LIM 70
#define NN 256
#define CH 4

static I table[M],ln2;
static I unitlog(I p,I q){
    I z=S*(p-q)/(p+q),v=0,a=z;
    for(int j=1;j<36;j+=2){
        v+=2*a/j;
        a=(Z)a*z*z/((Z)S*S);
    }
    return v;
}
static I lower(I x){
    CHECK(x>=UNIT);
    int k=63-__builtin_clzll(x);
    return k*ln2+table[(x>>(k-GRID))-M];
}
#define ERR (6401+S/M)
static I w[NN],e[NN],lw[NN],rootlog;
static int n,N,need;
static I threshold;
static const int price[]={0,80630,37020,14658,5780,2288,894,390,200};
static const int grid[]={0,3,6,9,12,15,18,21,25,28,32,35,40,45,50,55,60,65,70,75,80,85,90,100,120,150,190,240,300,400,600};
static const int val[]={0,2546,5444,8357,11587,13785,15757,17568,19807,21940,28130,32396,39507,45662,50991,59024,61043,77277,79167,81014,82794,84689,86374,89724,95982,104575,114785,125983,137690,154652,182651};
static int raw[NN],ord[NN],used[NN],v[LIM],key[LIM];
static Mask adj[NN][CH];
static I calls[LIM],done[LIM],total,largest;

#define MAXW 500000000000000000LL
#define SCALE 100000LL
#define WIDTH 25000LL
/* D is an upper endpoint measured in S units. Interpolate upward. */
static I pot(I D){
    if(D<=0)return 0;
    CHECK(D<=6*S);
    int j=0;
    while(D>grid[j+1]*(S/100))j++;
    I dx=(grid[j+1]-grid[j])*(S/100);
    I dy=(val[j+1]-val[j])*(S/SCALE);
    return val[j]*(S/SCALE)+(I)(((Z)(D-grid[j]*(S/100))*dy+dx-1)/dx);
}
static int enough(I fee,I W,Z H){
    if((Z)W*(WIDTH-1)*3<(Z)20*UNIT*WIDTH)return 0;
    I hi=lower(W)-rootlog+ERR;
    CHECK(H>0&&H<(Z)W*100*S);
    I h=(I)(H/W)-S/WIDTH;
    if(h<0)return 0;
    I D=hi-h*(WIDTH-1)/WIDTH;
    I bill=(fee+need)*(S/SCALE)-hi-pot(D);
    return (Z)bill*W*10 >= (Z)11*S*UNIT+(Z)11*S*UNIT/(WIDTH-1)+1;
}
static void visit(int h,int axes,const Mask front[CH],I fee,I W,Z H,I peak){
    calls[h]++;total++;
    if(total%50000000==0){printf("progress n=%d calls=%lld\n",n,total);fflush(0);}

    CHECK(peak<=threshold);
    if(h>=4&&enough(fee,W,H)){done[h]++;return;}
    CHECK(h<LIM-1);
    for(int k=0;k<(N+63)/64;k++){
        for(Mask can=front[k];can;can&=can-1){
            int i=64*k+__builtin_ctzll(can),a=raw[i];
            if(a>=2*(axes+1))continue;
            int b=0;I sum=0;
            for(int j=1;j<N;j*=2)if(used[a^j]){b|=j;sum+=e[a^j];}
            int d=__builtin_popcount(b);
            CHECK(d);
            if((1<<d)>h+1)continue;
            int ok=1;
            key[h]=d*NN+i;
            for(int j=h-1;j>=1 && __builtin_popcount(v[j]^a)!=1;j--)
                if(key[h]<key[j]){ok=0;break;}
            if(!ok)continue;
            for(int x=b;x;x=(x-1)&b)if(!used[a^x]){ok=0;break;}
            if(!ok)continue;
            for(int j=0;j<h;j++)if(!((v[j]^a)&b)){ok=0;break;}
            if(!ok)continue;

            e[a]=ACC+(sum+d-1)/d;

            double guess=UNIT*1.000016*exp(0.6931471805599453*e[a]/ACC);
            CHECK(guess>0 && guess<5.1e17);
            w[a]=(I)guess+1;
            CHECK(w[a]>=UNIT && w[a]<=MAXW-W);
            lw[a]=lower(w[a])-rootlog;
            CHECK((Z)lw[a]*ACC>=(Z)(ln2+100)*e[a]);
            CHECK((Z)(lw[a]+ERR-S/WIDTH)*ACC<=(Z)ln2*(e[a]-h));
            Z inc=(Z)w[a]*lw[a];
            for(int t=b;t;t&=t-1){
                int y=a^(t&-t);I l=w[y]+w[a];
                inc+=(Z)l*(lower(l)-rootlog)-(Z)w[a]*(lw[a]+ERR)-(Z)w[y]*(lw[y]+ERR);
            }
            used[a]=1;v[h]=a;
            Mask fr[CH]={0};
            for(int j=0;j<(N+63)/64;j++)fr[j]=front[j]|adj[i][j];
            fr[k]&=~B(i);
            for(int j=0;j<h;j++){int r=ord[v[j]];fr[r/64]&=~B(r);}
            visit(h+1,axes|a,fr,fee+price[d],W+w[a],H+inc,peak>e[a]?peak:e[a]);
            used[a]=0;
        }
    }
}

static void run(int dim,int goal,I bound){
    n=dim;N=1<<n;need=goal;threshold=bound;
    for(int j=0;j<LIM;j++)calls[j]=done[j]=0;
    total=largest=0;int z=0;
    for(int j=0;j<=n;j++)for(int a=0;a<N;a++)if(__builtin_popcount(a)==j){ord[a]=z;raw[z++]=a;}
    for(int i=0;i<N;i++){
        w[i]=0;
        for(int j=0;j<CH;j++)adj[i][j]=0;
        for(int j=1;j<N;j*=2){int r=ord[raw[i]^j];adj[i][r/64]|=B(r);}
    }

    used[0]=1;w[0]=UNIT;e[0]=0;lw[0]=0;rootlog=lower(UNIT);
    printf("checking n=%d Q=%d bound=%lld\n",n,need,threshold);fflush(0);
    visit(1,0,adj[0],0,UNIT,0,0);
    for(int j=1;j<LIM;j++)if(calls[j])printf("size=%d visits=%lld stop=%lld\n",j,calls[j],done[j]);
    printf("PASS n=%d total=%lld\n",n,total);fflush(0);
}
int main(void){
    ln2=unitlog(2,1);
    for(int i=0;i<M;i++)table[i]=unitlog(M+i,M);
    run(8,-52579,40848582870LL);
    run(7,-158039,25690932620LL);
    run(6,-156247,16157819260LL);
    return 0;
}
```

### Replay21.c

```c
/* Second replay of the terminal-certificate tree. Same canonical key.
   Compare counts by depth, not traversal order. Build with Clang and
   -ftrapv. No fast-math. The floating check supplements the integer test. */
extern int printf(const char *, ...);
extern int fflush(void *);
extern void exit(int);
extern double log(double);
extern double exp(double);
typedef long long N;
typedef unsigned long long Bits;
typedef __int128 Big;
#define ASSERT(ok) do { if (!(ok)) {printf("FAIL line=%d\n",__LINE__);exit(2);} } while(0)
#define ONE 1048576LL
#define F 1000000000LL
#define Q 10000000000LL
#define COUNT 524288
#define ERR (6401+Q/COUNT)
#define BIT(k) (1ULL<<((k)%64))
#define MAX 52

static N lg[2*COUNT+1], offset;
static N approx(N x){
    ASSERT(x>=ONE);
    unsigned shift=44-__builtin_clzll((Bits)x);
    return lg[x>>shift]+(shift+19)*lg[2*COUNT];
}
static void grid(void){
    for(N j=COUNT;j<=2*COUNT;j++){
        N a=Q*(j-COUNT)/(j+COUNT),p=a;
        for(N d=1;d<=35;d+=2){
            lg[j]+=p*2/d;
            p=(Big)p*a*a/((Big)Q*Q);
        }
        ASSERT(lg[j]<=Q*log((double)j/COUNT)+0.001);
        ASSERT(Q*log((double)j/COUNT)<lg[j]+100);
    }
    offset=approx(ONE);
}

struct Layer {
    Bits available[4],record;
    N fee,mass,worst;
    double direct;
    Big value;
    int axes;
};
static int n,dim,goal;
static N limit;
static const int fee[]={0,80630,37020,14658,5780,2288,894,390,200};
static int list[MAX],key[MAX],dir[MAX];
static unsigned mask[256],taken[256];
static Bits times[256];
static N E[256],mass[256],lmass[256];
static N visited[MAX],ended[MAX],total;
static double slack;
static const N knots[]={0,3,6,9,12,15,18,21,25,28,32,35,40,45,50,55,60,65,70,75,80,85,90,100,120,150,190,240,300,400,600}, prices[]={0,2546,5444,8357,11587,13785,15757,17568,19807,21940,28130,32396,39507,45662,50991,59024,61043,77277,79167,81014,82794,84689,86374,89724,95982,104575,114785,125983,137690,154652,182651};
static N interpolate(N x){
    if(x<=0)return 0;
    int j=1;
    ASSERT(x<=6*Q);
    while(x>knots[j]*(Q/100))j++;
    N hi=knots[j]*(Q/100), lo=knots[j-1]*(Q/100);
    Big num=((Big)(hi-x)*prices[j-1]+(Big)(x-lo)*prices[j])*(Q/100000);
    return (N)((num+hi-lo-1)/(hi-lo));
}
static void search(int h,struct Layer state){
    total++;visited[h]++;
    if(total%100000000==0){
        printf("audit n=%d visited=%lld\n",n,total);fflush(0);
    }
    ASSERT(state.worst<=limit);
    if(h>=4 && (Big)state.mass*3*24999 >= (Big)ONE*500000){
        N m=state.mass,l=approx(m)-offset+ERR,r=(N)(state.value/m)-400000;
        ASSERT(r>0);
        N t=l-r+(r+24999)/25000;
        N charge=l+interpolate(t);
        N rem=(state.fee+goal)*(Q/100000)-charge;
        if((Big)rem*10*m*24999>(Big)11*Q*ONE*25000){
            double W=(double)m/ONE,gap=log(W)-state.direct/m;
            int j=1;
            while(gap*100>knots[j]){j++;ASSERT(j<31);}
            double cost=(prices[j-1]+(prices[j]-prices[j-1])*
                (100*gap-knots[j-1])/(knots[j]-knots[j-1]))/1e5;
            double margin=(state.fee+goal)/1e5-log(W)-cost-1.1/W;
            ASSERT(gap>=-1e-9 && margin>=-1e-9);
            if(margin<slack)slack=margin;
            ended[h]++;return;
        }
    }
    ASSERT(h<MAX-1);
    int span=state.axes<n?2<<state.axes:dim;
    for(int chunk=0;chunk*64<span;chunk++){
        Bits remaining=state.available[chunk];
        if(span<64)remaining&=(1ULL<<span)-1;
        while(remaining){
            int a=64*chunk+__builtin_ctzll(remaining);
            remaining&=remaining-1;
            int D=mask[a],d=__builtin_popcount(D);
            ASSERT(times[a] && !taken[a] && d);
            if((1<<d)>h+1)continue;
            int order=d*4096+__builtin_popcount(a)*256+a;
            /* The leftmost surviving record after the last neighbor
               is the largest key in that nonadjacent suffix. */
            Bits tail=state.record>>(64-__builtin_clzll(times[a]));
            if(tail && order<key[64-__builtin_clzll(times[a])+__builtin_ctzll(tail)])continue;
            int inside=1,valid=1;
            for(int j=0;j<h;j++){
                int x=list[j]^a;
                if(!(x&D)){valid=0;break;}
                inside+=(x&~D)==0;
            }
            if(!valid || inside!=(1<<d))continue;
            /* Cross-check Szabo-Welzl separation for the two full outmaps. */
            for(int j=0;j<h;j++)ASSERT((list[j]^a)&(dir[j]^D));
            N sum=0;
            for(int b=D;b;b&=b-1){
                int u=a^(b&-b);
                ASSERT(taken[u]);sum+=E[u];
            }
            E[a]=F+sum/d+(sum%d!=0);
            struct Layer z=state;
            double guess=exp(0.6931471805599453*E[a]/F)*(ONE*1.000016);
            ASSERT(guess>0 && guess<5.1e17);
            N A=mass[a]=(N)guess+1;
            ASSERT(A>=ONE && A<=500000000000000000LL-z.mass);
            N la=lmass[a]=approx(A)-offset;
            ASSERT((Big)la*F>=(Big)(lg[2*COUNT]+100)*E[a]);
            ASSERT((Big)(la+ERR-400000)*F<=(Big)lg[2*COUNT]*(E[a]-h));
            z.mass+=A; z.fee+=fee[d];
            z.value+=(Big)A*((1-d)*la-d*ERR);
            z.direct+=A*log((double)A/ONE);
            for(int b=D;b;b&=b-1){
                int u=a^(b&-b);N B=mass[u];
                z.value+=(Big)(A+B)*(approx(A+B)-offset)-(Big)B*(lmass[u]+ERR);
                z.direct+=A*log(1.+(double)B/A)+B*log(1.+(double)A/B);
            }
            if(E[a]>z.worst)z.worst=E[a];
            list[h]=a;dir[h]=D;key[h]=order;
            taken[a]=1;
            while(z.record && key[63-__builtin_clzll(z.record)]<order)
                z.record^=BIT(63-__builtin_clzll(z.record));
            z.record|=BIT(h);
            if(a>=(1<<z.axes))z.axes++;
            z.available[chunk]^=BIT(a);
            for(int b=1;b<dim;b<<=1){
                int u=a^b;
                if(taken[u])continue;
                mask[u]|=b;times[u]|=BIT(h);
                z.available[u/64]|=BIT(u);
            }
            search(h+1,z);
            for(int b=1;b<dim;b<<=1){
                int u=a^b;
                if(taken[u])continue;
                mask[u]^=b;times[u]^=BIT(h);
            }
            taken[a]=0;
        }
    }
}
static void check(int size,int g,N target){
    dim=1<<size;n=size;goal=g;limit=target;
    for(int i=0;i<dim;i++){mask[i]=taken[i]=times[i]=0;E[i]=0;}
    for(int i=0;i<MAX;i++)visited[i]=ended[i]=0;
    total=0;slack=1000;
    struct Layer z={0};
    for(int b=1;b<dim;b<<=1){
        mask[b]=b;times[b]=1;z.available[b/64]|=BIT(b);
    }
    taken[0]=1;z.mass=mass[0]=ONE;lmass[0]=0;
    z.value=0;z.direct=0;
    printf("begin n=%d\n",n);fflush(0);
    search(1,z);
    for(int j=1;j<MAX;j++)if(visited[j])
        printf("size=%d calls=%lld stop=%lld\n",j,visited[j],ended[j]);
    printf("REPLAY n=%d total=%lld least_margin=%.11g\n",n,total,slack);fflush(0);
}
int main(void){
    grid();
    check(8,-52579,40848582870LL);
    check(6,-156247,16157819260LL);
    check(7,-158039,25690932620LL);
    return 0;
}
```

### Compare21.py

```python
"""Replay from the folder with all code and the two C logs.
Python 3.10+, with assertions. Use python -I Compare21.py.
"""
from pathlib import Path
from math import comb
import re
import runpy
import sys

if not __debug__:
    raise RuntimeError("enable Python assertions")
here = Path(__file__).resolve().parent
u = runpy.run_path(str(here / 'Entropy21unified.py'), run_name='__main__')
F, B, K, L, S = [u[x] for x in ('F','B','K','L','S')]
assert K * 10 == 11*S and S == 10**12
targets = {6: (-156247,16157819260), 7: (-158039,25690932620),
           8: (-52579,40848582870)}
for filename, names, run in [('Suffix21.c', ('grid','val','price'), 'run'),
                              ('Replay21.c', ('knots','prices','fee'), 'check')]:
    src = (here/filename).read_text(encoding='utf-8')
    for name, values, scale in zip(names,(u['grid'][:31],u['P'][:31],F[:9]),(100,100000,100000)):
        group = re.search(name+r'\[\]\s*=\s*\{([\d, ]+)\}',src).group(1)
        actual = list(map(int,group.split(',')))
        assert [v*S for v in actual] == [v*scale for v in values]
    data = re.findall(r'\b'+run+r'\((\d+),(-?\d+),(\d+)LL\)',src)
    assert sorted(tuple(map(int,a)) for a in data)==[(n,*q) for n,q in targets.items()]
assert u['grid'][30] == 6*S
for n,(q,cap) in targets.items():
    assert cap*100**n < 10**9*159**n
    def C(s):
        return sum(comb(n-s,j)*F[s+j] for j in range(n-s+1))
    margins = [L*(159**n-100**n)//100**n - (C(0)-C(s)+B[s]+q*10**7)
               for s in range(1,n+1)]
    assert min(margins)>0
    print(n,'budget margins in trillionths',*margins)
assert 4*100**3 <= 159**3 and 5*100**2 <= 2*159**2
assert 6381*100**4 < 1000*159**4 and 10148*100**5 < 1000*159**5

def totals(filename):
    rows, counts, d = {}, {}, {}
    for line in (here/filename).read_text(encoding='utf-8').splitlines():
        m = re.fullmatch(r'size=(\d+) (?:visits|calls)=(\d+) stop=(\d+)',line)
        if m:
            h,a,b = map(int,m.groups())
            assert h==len(d)+1 and 0<=b<=a and a>0
            d[h] = (a,b)
        m = re.match(r'(?:PASS|REPLAY) n=(\d+) total=(\d+)',line)
        if m:
            n,t = map(int,m.groups())
            assert n not in rows and d[1]==(1,0) and sum(a for a,b in d.values())==t
            rows[n],counts[n],d = d,t,{}
    assert not d and set(rows)==set(targets)
    return rows,counts
if '--tables-only' not in sys.argv:
    rows,counts = totals('Suffix21.log')
    assert (rows,counts)==totals('Replay21.log')
    for n in sorted(rows):
        print('matched',n,counts[n],'visits',len(rows[n]),'depths')
    print('all rows agree',sum(counts.values()),'visits')
```

### Shorter independent check at base 1.595

For a smaller replay, the identical method also proves the weaker bound (1595/1000)^n. The change affects only n = 6, 7 and 8. Run `python -I Short21.py` in a new directory containing copies of the preceding source files. This produces two C files and a comparison program with the following replacement constants.

| n | Q | Peak cap | Visits | Depths |
|---|---:|---:|---:|---:|
| 6 | −1.34948 | 16.465090580 | 196,994,725 | 25 |
| 7 | −1.18469 | 26.261819480 | 82,143,120 | 23 |
| 8 | .19440 | 41.887602070 | 505 | 10 |

Build `Alt1595.c` and `AltReplay1595.c` with the respective flags above, save standard output to `Alt1595.log` and `AltReplay1595.log`, and run `python -I Compare1595.py`. Both implementations agreed at all 58 depths over 279,138,350 visits. The final budget margins in trillionths were at least 3,935,229, 8,949,117 and 6,096,270 respectively.

### Short21.py

```python
"""Produce the short 1.595 replay from the 1.59 files.
Only the stopping thresholds, final comparisons and filenames change.
"""
from pathlib import Path
if not __debug__:
    raise RuntimeError("enable assertions")
changes = {
    '6,-156247,16157819260':'6,-134948,16465090580',
    '7,-158039,25690932620':'7,-118469,26261819480',
    '8,-52579,40848582870':'8,19440,41887602070'}
for old,new in (('Suffix21','Alt1595'), ('Replay21','AltReplay1595')):
    c = Path(old+'.c').read_text(encoding='utf8')
    for key,val in changes.items():
        assert c.count(key)==1
        c=c.replace(key,val)
    Path(new+'.c').write_bytes(c.encode('utf8'))
p=Path('Compare21.py').read_text(encoding='utf8')
for key,val in changes.items():
    p=p.replace(key[2:],val[2:])
p=p.replace('Suffix21.', 'Alt1595.').replace('Replay21.', 'AltReplay1595.')
p=p.replace('159**','1595**').replace('100**','1000**')
Path('Compare1595.py').write_bytes(p.encode('utf8'))
```

## Lean verification of the reverse budget

Compile `Nested159.lean` after `Range159` and `ReverseOrder`. The theorem `Nested159.arithmetic` verifies every final logarithmic comparison for n = 6 through 10, including the small margin at n = 7. The theorem `Nested159.combine` verifies the implication from the following two external inputs to the base 1.59 bound.

* The dimension-five certificate must give the upper bound 10148/1000 for every start.
* For each orientation in dimensions six through ten there must be a function P and a closed terminal segment satisfying `Nested159.Data`. The fields give the initial peak and potential bounds, one insertion inequality and a starting inequality. The scalar argument above applies to every closed extension of the terminal segment. Indeed, in a closed set every successor has already appeared. The mutual information inequalities and the maximum weight estimate depend only on that induced suffix. A closed set can be put last in a topological order, with any specified ready vertex immediately before it.

The formal proof treats the function P as a parameter. It proves the omission of every outmap containing the start's outmap for arbitrary closed sets, extends a terminal estimate up to the start, counts the remaining fees and carries out the final numerical comparisons. It does not verify the interval subdivisions, terminal traversal or dimension-five dynamic program. Both Lean axiom reports contain only propext, Classical.choice and Quot.sound.

### Nested159.lean

```lean
import Range159
import ReverseOrder
/- A finite budget for a reverse-order potential. The hypotheses of
certificate are precisely the remaining external checks. -/
namespace Nested159
open Finset Real SuffixAUSO Bio.RandomEdgeAUSO ReverseOrder SiblingWalk BlockBudget
noncomputable section
variable {n : ℕ} {O : AUSO n} {B : Finset (Cube n)} {v : Cube n}

theorem whole (h : Closed O B) (hv : v ∈ B) (u : Cube n)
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
        have a := h _ hc' i (backward (mt (mem_outIdx_iff O w i).mp he))
        rw [flipAt_involutive] at a
        exact out a
      intro j hj
      rw [flipAt_ne_coord _ (show j ≠ i by rintro rfl; contradiction),fix j hj]
    exact (not_lt_of_ge (low _ step)) (Nat.succ_lt_succ (back O (Bool.eq_false_iff.mpr he)))
  exact out (idw.symm ▸ hv)

theorem no_superset (h : Closed O B) (hv : v ∉ B) (u : Cube n) (hu : u ∈ B) :
    ¬ outIdx O v ⊆ outIdx O u := by
  intro sub
  let z : Cube n := fun i => if i ∈ outIdx O v then v i else u i
  have hz : z ∈ B := whole h hu z (fun i hi => if_neg (mt (@sub i) hi))
  obtain ⟨i,hi,e⟩ := inward h hv z hz
  exact e (if_pos hi)

def fee : ℕ → ℝ
  | 1 => 80630/100000
  | 2 => 37020/100000
  | 3 => 14658/100000
  | 4 => 5780/100000
  | 5 => 2288/100000
  | 6 => 894/100000
  | 7 => 390/100000
  | 8 => 200/100000
  | 9 => 100/100000
  | _ => 0

def opening : ℕ → ℝ
  | 2 => -(1100/1000)
  | 3 => -(1869/1000)
  | 4 => -(2268/1000)
  | 5 => -(2520/1000)
  | 6 => -(2720/1000)
  | 7 => -(2900/1000)
  | 8 => -(3000/1000)
  | 9 => -(3100/1000)
  | 10 => -(3200/1000)
  | _ => 0

def initial : ℕ → ℝ
  | 6 => -(156247/100000)
  | 7 => -(158039/100000)
  | 8 => -(52579/100000)
  | _ => 5583/10000

theorem charge (h : Closed O B) (hv : v ∉ B) :
    (∑ u ∈ B, fee (degree O u)) ≤ binSum fee n 0 - binSum fee n (degree O v) := by
  classical
  let e := Equiv.ofBijective (outIdx O) (outIdx_bijective O)
  have tot : ∑ u, fee (degree O u) = binSum fee n 0 := by
    have b := by_sets (n := n) ∅ fee
    simpa [degree,e] using (e.sum_comp (fun S => fee S.card)).trans (by simpa using b)
  have omitSum :
      (∑ u, if outIdx O v ⊆ outIdx O u then fee (degree O u) else 0) =
        binSum fee n (degree O v) :=
    (e.sum_comp (fun S => if outIdx O v ⊆ S then fee S.card else 0)).trans (by_sets _ fee)
  have eq : (∑ u ∈ B, fee (degree O u)) =
      ∑ u, if u ∈ B then fee (degree O u) else 0 := by
    rw [← sum_filter,show univ.filter (fun u => u ∈ B) = B by ext; simp]
  rw [eq,← tot,← omitSum,le_sub_iff_add_le,← sum_add_distrib]
  apply sum_le_sum
  intro u _
  have a : 0 ≤ fee (degree O u) := by unfold fee; split <;> norm_num
  by_cases hu : u ∈ B
  · rw [if_pos hu,if_neg (no_superset h hv u hu),add_zero]
  rw [if_neg hu,zero_add]
  split <;> first | exact le_rfl | exact a

set_option maxHeartbeats 18000000 in
theorem arithmetic (m s : ℕ) (hl : 6 ≤ m) (hu : m ≤ 10) (lo : 1 ≤ s) (hi : s ≤ m) :
    initial m + (binSum fee m 0 - binSum fee m s) + opening s ≤
      log 2 * ((159/100:ℝ)^m - 1) := by
  have hlog : (693147180:ℝ)/1000000000 ≤ log 2 := by linarith only [log_two_gt_d9]
  refine le_trans ?_ (mul_le_mul_of_nonneg_right hlog
    (sub_nonneg.mpr (one_le_pow₀ (by norm_num))))
  interval_cases m <;> interval_cases s <;>
    norm_num [initial,opening,binSum,sum_range_succ,fee,Nat.choose]

def weight (O : AUSO n) (x : Cube n) := exp (log 2 * expSteps O x)
def total (O : AUSO n) (A : Finset (Cube n)) := ∑ x ∈ A, weight O x
def mixing (x y : ℝ) := (x+y)*log (x+y) - x*log x - y*log y

/-- For a closed set every internal edge is counted once at its tail. -/
def gap (O : AUSO n) (A : Finset (Cube n)) :=
  log (total O A) - (∑ x ∈ A, (weight O x * log (weight O x) +
    ∑ i ∈ outIdx O x, mixing (weight O x) (weight O (flipAt x i)))) / total O A

def phi (O : AUSO n) (P : ℝ → ℝ) (A : Finset (Cube n)) :=
  log (total O A) + P (gap O A) + 1.1 / total O A

/-- A terminal block is supplied once per orientation. The extension
bounds are required only strictly before the block. -/
structure Data (O : AUSO n) (P : ℝ → ℝ) (B : Finset (Cube n)) : Prop where
  closed : Closed O B
  sink : globalSink O ∈ B
  peak : ∀ x ∈ B, expSteps O x ≤ (159/100:ℝ)^n
  base : phi O P B ≤ initial n + ∑ u ∈ B, fee (degree O u)
  step : ∀ A, B ⊆ A → Closed O A → ∀ y, Ready O A y → degree O y < n →
    phi O P (insert y A) ≤ phi O P A + fee (degree O y)
  start : ∀ A, B ⊆ A → Closed O A → ∀ x, Ready O A x →
    log (weight O x / total O A) - log 2 - P (gap O A) ≤ opening (degree O x)

theorem reach {P : ℝ → ℝ} (z : Data O P B) (x : Cube n) (hx : x ∉ B) :
    ∃ A, B ⊆ A ∧ Closed O A ∧ Ready O A x ∧
      phi O P A ≤ initial n + ∑ u ∈ A, fee (degree O u) := by
  classical
  let T := univ.filter fun A : Finset (Cube n) =>
    B ⊆ A ∧ Closed O A ∧ x ∉ A ∧ phi O P A ≤ initial n + ∑ u ∈ A, fee (degree O u)
  obtain ⟨A,hA,high⟩ := exists_max_image T Finset.card
    ⟨B,mem_filter.mpr ⟨mem_univ _,Subset.rfl,z.closed,hx,z.base⟩⟩
  obtain ⟨sub,c,e,b⟩ := (mem_filter.mp hA).2
  obtain ⟨y,_,r⟩ := exists_ready (O := O) (S := univ)
    (fun _ _ _ _ => mem_univ _) (B := A) (fun h => e (h (mem_univ x)))
  by_cases he : y = x
  · subst y
    exact ⟨A,sub,c,r,b⟩
  have ex : x ∉ insert y A := by simp [Ne.symm he,e]
  have cl := add_ready c r
  have small : degree O y < n := by
    have nt := no_superset cl ex y (mem_insert_self _ _)
    have lt : outIdx O y ⊂ univ :=
      ⟨subset_univ _,fun hu => nt ((subset_univ _).trans hu)⟩
    exact (card_lt_card lt).trans_eq (by rw [card_univ,Fintype.card_fin])
  have good : insert y A ∈ T := by
    refine mem_filter.mpr ⟨mem_univ _,sub.trans (subset_insert _ _),cl,ex,?_⟩
    rw [sum_insert r.1]
    linarith only [b,z.step A sub c y r small]
  have := high _ good
  rw [card_insert_of_notMem r.1] at this
  omega

theorem certificate {P : ℝ → ℝ} (z : Data O P B) (hl : 6 ≤ n) (hu : n ≤ 10)
    (x : Cube n) : expSteps O x ≤ (159/100:ℝ)^n := by
  by_cases hx : x ∈ B
  · exact z.peak x hx
  obtain ⟨A,sub,c,r,b⟩ := reach z x hx
  have hd : 1 ≤ degree O x := by
    apply Nat.pos_of_ne_zero
    intro he
    exact hx (((card_outIdx_eq_zero_iff O x).mp he).symm ▸ z.sink)
  have lim : degree O x ≤ n := (card_le_univ _).trans_eq (Fintype.card_fin n)
  have hw : 0 < total O A := by
    exact sum_pos (fun _ _ => exp_pos _) ⟨globalSink O, sub z.sink⟩
  have st := z.start A sub c x r
  rw [weight,log_div (exp_pos _).ne' hw.ne',log_exp] at st
  have cost := charge c r.1
  have ht := arithmetic n (degree O x) hl hu hd lim
  unfold phi at b
  apply le_of_mul_le_mul_left _ (log_pos (by norm_num : (1:ℝ) < 2))
  linarith only [b,cost,ht,st,show 0 ≤ 1.1 / total O A by positivity]

theorem combine
    (five : ∀ (P : AUSO 5) (u : Cube 5), expSteps P u ≤ 10148/1000)
    (middle : ∀ m : ℕ, 6 ≤ m → m ≤ 10 → ∀ Q : AUSO m, ∃ P A, Data Q P A)
    (O : AUSO n) (x : Cube n) : expSteps O x ≤ (159/100:ℝ)^n := by
  refine Range159.reduce ?_ O x
  intro m hl hu Q u
  by_cases hm : m = 5
  · subst m
    exact (five Q u).trans (by norm_num)
  obtain ⟨_,_,z⟩ := middle m (by omega) hu Q
  exact certificate z (by omega) hu u

end
end Nested159

#print axioms Nested159.arithmetic
#print axioms Nested159.combine
```

## A checked five-cube reduction below ten

For every starting vertex in dimension five the refined computer-assisted bound on the expected length is **9994/1000**. This is an upper bound. It need not be attained. It strengthens the earlier 10148/1000 used in the uniform argument. The earlier proof and both of its programs remain above for comparison.

### What is proved in Lean

`Five22.sound` proves, for **every** finite table and budget B in thousandths, that acceptance by `checkTable` implies the expectation bound B/1000. No assumption about the generation of the table enters this theorem. `Five22.five` specializes the implication to the table generated below and gives both the strict bound of ten and the comparison with (159/100)^5. These implications were checked with only propext, Classical.choice and Quot.sound. The remaining Boolean premise was tested with Lean's evaluator. A successful evaluation is computational evidence and leaves that premise outside the kernel proof. The global estimate remains computer-assisted.

Here is how the pieces fit together.

1. Translate the sink to zero. Choose the permutation maximizing the ranks of vertices 3, 5 and 9 in lexicographic order. The geometry file proves three restrictions. Vertex 3 precedes every other weight-two vertex, 5 precedes 6, 9, 10, 17 and 18, and 9 precedes 17. The other requirements of `Basic` include the square tests, the recurrence and the outdegree-one bound from `FacetWalk.first_five`.
2. Sweep the even vertices in decreasing rank. The two implications for completed rows and partial rows in the earlier dimension-five argument are formalized in `Inv`. A transition must account for the actual list of outgoing neighbors. Its membership among the tested possibilities follows from `step` and `included`. In particular a one-term unfinished sum retains its uncapped value.
3. The checker requires an initial record, checks all records, and rejects a missing child whenever a possible outgoing list survives the tests. Each inserted even vertex is checked against the budget. At a full mask every odd row must meet it as well. `trace_of_check` and `end_of_trace` prove that this covers every start, even if the dictionary contains extra entries.
4. A tag controls which histories are merged. Keep the third even vertex as a tag, adding the fourth if the third is 5 or 15. For prefixes (0,3,5,6), (0,3,5,9) and (0,3,5,15), also retain the fifth vertex. This last refinement and the split at (0,3,15) prevent the largest overestimates from combining. The proof only uses the actual transition between tags. In particular, correctness does not depend on the informal description of these tags or on the count of prefixes.

### Reproduction

Use Lean 4.33.1 and the pinned Mathlib environment from the dimension-four section. In a clean directory save the blocks under their indicated filenames. Build the small-core versions of the prerequisites. The final line of the Lean run prints `(67715, true)`. To keep the evaluator separate from the proof check, one can also run the same source without its last line.

```sh
export LEAN_PATH=".:$LEAN_PATH"
for mod in Core21 Facet21Base Facet21Sum Geom21 Facet21End Forced21 Stack21 Bridge21 \
           FiveBase22 Defs22 Geom22 Order22 Step22 Verify22
do
  lean -j2 -DautoImplicit=false -o "$mod.olean" "$mod.lean" || exit 1
done
python -I Refined22.py
```

The separate Python calculation uses sets and explicit coordinate pairs. It runs the prefixes separately and counts their common initial segments only once. Both runs report 67,715 records. The Python replay reports 53 branches and 300,548 transitions. Six branches cannot reach a full mask. Their partial even bounds are still included. The largest even estimate is 9994, from the prefix (0,3,15,5), and the largest final odd estimate is 9955. This replay provides a cross-check of the implementation and uses the same mathematical argument.

### FiveBase22.lean

```lean
import Bridge21

namespace Five22
noncomputable section
structure Pt where
  r : ℕ
  e : ℝ

def nbr (v : ℕ) := [v ^^^ 1, v ^^^ 2, v ^^^ 4, v ^^^ 8, v ^^^ 16]
def ev := [0,3,5,6,9,10,12,15,17,18,20,23,24,27,29,30]
def od := [1,2,4,7,8,11,13,14,16,19,21,22,25,26,28,31]
def dest (x : ℕ → Pt) (v : ℕ) := (nbr v).filter fun w => decide ((x v).r < (x w).r)
def cost (x : ℕ → Pt) (s : List ℕ) := (s.map fun w => 1 + (x w).e).sum

structure Basic (x : ℕ → Pt) : Prop where
  inj : ∀ v < 32, ∀ w < 32, (x v).r = (x w).r → v = w
  stop : (x 0).e = 0
  live : ∀ v < 32, v ≠ 0 → dest x v ≠ []
  bell : ∀ v < 32, ((dest x v).length : ℝ) * (x v).e = cost x (dest x v)
  rect : ∀ v ∈ ev, ∀ a ∈ nbr v, ∀ b ∈ nbr v, a ≠ b →
    (a ∈ dest x v → b ∈ dest x v → (x v).r < (x (v ^^^ a ^^^ b)).r) ∧
    (a ∉ dest x v → b ∉ dest x v → (x (v ^^^ a ^^^ b)).r < (x v).r)
  high : ∀ v ∈ [3,5,6,9,10,12,15,17,18,20,23,24,27,29,30], (x v).r < (x 0).r
  mid : ∀ v ∈ [5,6,9,10,12,17,18,20,24], (x v).r < (x 3).r
  low : ∀ v ∈ [6,9,10,17,18], (x v).r < (x 5).r
  last : (x 17).r < (x 9).r
  one : ∀ v < 32, (dest x v).length = 1 → (x v).e ≤ 7381/1000

end
end Five22
```

### Defs22.lean

```lean
import FiveBase22
namespace Five22
abbrev Seen := ℕ → Bool
abbrev Row := ℕ → ℕ

def near (S : Seen) (w : ℕ) := (nbr w).filter S
def k (S : Seen) (w : ℕ) := (near S w).length
def cap (S : Seen) (m : Row) (w : ℕ) :=
  if k S w = 1 then min (m w) 7381 else m w
def upper (S : Seen) (m : Row) (t : List ℕ) :=
  let b := 1001 + (t.map (cap S m)).sum / t.length
  if t.length = 1 then min b 7381 else b
def put (S : Seen) (v : ℕ) : Seen := fun u => decide (u = v) || S u
def start : Seen := fun u => decide (u = 0)
def init : Row := fun w => if 0 ∈ nbr w then 1000 else 0

structure Candidate (S : Seen) (v : ℕ) (t : List ℕ) : Prop where
  sub : t.Sublist (nbr v)
  live : t ≠ []
  pos : ∀ w ∈ t, 0 < k S w
  pair : ∀ a ∈ nbr v, ∀ b ∈ nbr v, a ≠ b →
    (a ∈ t → b ∈ t → S (v ^^^ a ^^^ b) = true) ∧
    (a ∉ t → b ∉ t → S (v ^^^ a ^^^ b) = false)

structure Update (S : Seen) (m m' : Row) (v : ℕ) (t : List ℕ) : Prop where
  keep : ∀ w ∈ od, w ∉ nbr v → m w ≤ m' w
  finish : ∀ w ∈ nbr v, cap S m w ≤ m' w
  add : ∀ w ∈ nbr v, w ∉ t →
    1 + (k S w * m w + 1000 + upper S m t) / (k S w + 1) ≤ m' w

end Five22
```

### Geom22.lean

```lean
import FiveBase22

namespace Five22
open Finset Bio.RandomEdgeAUSO SuffixAUSO
noncomputable section

namespace Geometry

abbrev Perm := Equiv.Perm (Fin 5)

variable (O : AUSO 5) (p : Perm)

/-- Relabel the sink as zero and assign bit i to the ambient direction p i. -/
def vertex (v : ℕ) : Cube 5 := fun j =>
  if v.testBit (p.symm j).val then !(globalSink O j) else globalSink O j

def points (v : ℕ) : Pt := ⟨idx O (vertex O p v),expSteps O (vertex O p v)⟩

theorem vertex_zero : vertex O p 0 = globalSink O := by
  funext j
  simp [vertex]

theorem vertex_inj {v w : ℕ} (hv : v < 32) (hw : w < 32)
    (h : vertex O p v = vertex O p w) : v = w := by
  apply Nat.eq_of_testBit_eq
  intro i
  by_cases hi : i < 5
  · have e := congrFun h (p ⟨i,hi⟩)
    simp only [vertex, Equiv.symm_apply_apply] at e
    cases hv' : v.testBit i <;> cases hw' : w.testBit i <;> simp_all
  have hpow : 32 ≤ 2^i := Nat.pow_le_pow_right (by decide : 0 < 2) (show 5 ≤ i by omega)
  rw [Nat.testBit_lt_two_pow (hv.trans_le hpow),Nat.testBit_lt_two_pow (hw.trans_le hpow)]

theorem rank_inj (v : ℕ) (hv : v < 32) (w : ℕ) (hw : w < 32)
    (h : (points O p v).r = (points O p w).r) : v = w :=
  vertex_inj O p hv hw (idx_inj O h)

theorem covers (u : Cube 5) : ∃ i < 32, expSteps O u = (points O p i).e := by
  let f : Fin 32 → Cube 5 := fun i => vertex O p i.val
  have inj : Function.Injective f :=
    fun i j h => Fin.ext (vertex_inj O p i.isLt j.isLt h)
  have bij := (Fintype.bijective_iff_injective_and_card f).mpr
    ⟨inj,by rw [Fintype.card_fin,card_cube]; decide⟩
  obtain ⟨i,rfl⟩ := bij.surjective u
  exact ⟨i.val,i.isLt,rfl⟩

def toggle (v : ℕ) (i : Fin 5) := v ^^^ (2 ^ i.val)

theorem flip (v : ℕ) (i : Fin 5) :
    vertex O p (toggle v i) = flipAt (vertex O p v) (p i) := by
  funext j
  obtain ⟨k,rfl⟩ := p.surjective j
  by_cases hk : k = i
  · subst k
    rw [flipAt_self]
    cases h : v.testBit i.val <;> simp [vertex,toggle,h]
  rw [flipAt_ne_coord _ (fun h => hk (p.injective h))]
  have ne : i.val ≠ k.val := fun h => hk (Fin.ext h.symm)
  simp [vertex,toggle,ne]

theorem neighbor (v a : ℕ) : a ∈ nbr v ↔ ∃ i, a = toggle v i := by
  simp only [nbr,List.mem_cons,List.not_mem_nil,or_false]
  constructor
  · rintro (rfl|rfl|rfl|rfl|rfl)
    · exact ⟨0,rfl⟩
    · exact ⟨1,rfl⟩
    · exact ⟨2,rfl⟩
    · exact ⟨3,rfl⟩
    exact ⟨4,rfl⟩
  rintro ⟨i,rfl⟩
  fin_cases i
  · exact Or.inl rfl
  · exact Or.inr (Or.inl rfl)
  · exact Or.inr (Or.inr (Or.inl rfl))
  · exact Or.inr (Or.inr (Or.inr (Or.inl rfl)))
  exact Or.inr (Or.inr (Or.inr (Or.inr rfl)))

theorem ahead (v : ℕ) (i : Fin 5) :
    (points O p v).r < (points O p (toggle v i)).r ↔ O.orient (vertex O p v) (p i) = true := by
  change idx O (vertex O p v) < idx O (vertex O p (toggle v i)) ↔ _
  rw [flip]
  constructor
  · intro lt
    by_contra h
    have b := SiblingWalk.back O (Bool.eq_false_iff.mpr h)
    exact (not_lt_of_gt b) (Nat.lt_of_succ_lt_succ lt)
  intro h
  exact Nat.succ_lt_succ (topoRank_lt_of_orient O h)

theorem arc (v : ℕ) (i : Fin 5) :
    toggle v i ∈ dest (points O p) v ↔ O.orient (vertex O p v) (p i) = true := by
  rw [dest,List.mem_filter,decide_eq_true_eq,ahead,
    and_iff_right ((neighbor v (toggle v i)).mpr ⟨i,rfl⟩)]

theorem live (v : ℕ) (hv : v < 32) (hne : v ≠ 0) : dest (points O p) v ≠ [] := by
  have ne : vertex O p v ≠ globalSink O := by
    rw [← vertex_zero O p]
    exact fun h => hne (vertex_inj O p hv (by decide) h)
  have hd := mt (card_outIdx_eq_zero_iff O _).mp ne
  obtain ⟨j,hj⟩ := card_pos.mp (Nat.pos_of_ne_zero hd)
  obtain ⟨i,rfl⟩ := p.surjective j
  have h := (arc O p v i).mpr ((mem_outIdx_iff O _ _).mp hj)
  intro e
  rw [e] at h
  contradiction

theorem filter_step (b : ℕ → Bool) (f : ℕ → ℝ) (a : ℕ) (s : List ℕ) :
    (((a :: s).filter b).map f).sum =
      (if b a then f a else 0) + ((s.filter b).map f).sum := by
  cases h : b a <;> simp [h]

theorem sum_dest (v : ℕ) (f : Cube 5 → ℝ) :
    ((dest (points O p) v).map fun w => f (vertex O p w)).sum =
      ∑ j ∈ outIdx O (vertex O p v), f (flipAt (vertex O p v) j) := by
  rw [outIdx,sum_filter,← Equiv.sum_comp p,Fin.sum_univ_five]
  change ((([toggle v 0,toggle v 1,toggle v 2,toggle v 3,toggle v 4]).filter
    fun w => decide ((points O p v).r < (points O p w).r)).map
    fun w => f (vertex O p w)).sum = _
  simp only [filter_step,decide_eq_true_eq,ahead,flip,List.filter_nil,List.map_nil,
    List.sum_nil,add_zero,add_assoc]

theorem length_card (v : ℕ) :
    (dest (points O p) v).length = (outIdx O (vertex O p v)).card := by
  simpa [List.map_const',List.sum_replicate] using sum_dest O p v (fun _ => 1)

theorem one (v : ℕ) (h : (dest (points O p) v).length = 1) :
    (points O p v).e ≤ 7381/1000 :=
  FacetWalk.first_five O (vertex O p v) ((length_card O p v).symm.trans h)

theorem bell (v : ℕ) :
    ((dest (points O p) v).length : ℝ) * (points O p v).e =
      cost (points O p) (dest (points O p) v) := by
  change ((dest (points O p) v).length : ℝ) * expSteps O (vertex O p v) =
    ((dest (points O p) v).map fun w => 1 + expSteps O (vertex O p w)).sum
  rw [sum_dest O p v (fun u => 1 + expSteps O u),sum_add_distrib,sum_const,nsmul_eq_mul,mul_one]
  rw [length_card]
  by_cases hd : (outIdx O (vertex O p v)).card = 0
  · rw [card_eq_zero.mp hd]
    simp
  have hp : ((outIdx O (vertex O p v)).card:ℝ) ≠ 0 := by exact_mod_cast hd
  rw [expSteps_bellman O hd,mul_add,mul_one,mul_div_cancel₀ _ hp]

/-- Opposite vertices of a square have a strict order whenever both edges
at the first vertex point the same way. -/
theorem compare_corner (u : Cube 5) (i j : Fin 5) (ne : i ≠ j)
    (b : Bool) (hi : O.orient u i = b) (hj : O.orient u j = b) :
    if b then idx O u < idx O (flipAt (flipAt u i) j)
    else idx O (flipAt (flipAt u i) j) < idx O u := by
  have neq : idx O (flipAt (flipAt u i) j) ≠ idx O u := by
    intro e
    have h := congrArg (fun w => flipAt w j) (idx_inj O e)
    simp only [flipAt_involutive] at h
    exact ne (flipAt_inj u h)
  have hfix (k : Fin 5) (hk : k ∉ ({i,j} : Finset (Fin 5))) :
      flipAt (flipAt u i) j k = u k := by
    simp at hk
    rw [flipAt_ne_coord _ hk.2,flipAt_ne_coord _ hk.1]
  have hb (k : Fin 5) (hk : k ∈ ({i,j} : Finset (Fin 5))) : O.orient u k = b := by
    simp only [mem_insert,mem_singleton] at hk
    rcases hk with rfl|rfl
    · exact hi
    exact hj
  have e := OrderFilter.extreme O u (flipAt (flipAt u i) j) {i,j} hfix b hb
  cases b
  · exact lt_of_le_of_ne e neq
  exact lt_of_le_of_ne e neq.symm

theorem rect (v a : ℕ) (ha : a ∈ nbr v) (b : ℕ) (hb : b ∈ nbr v) (ne : a ≠ b) :
    (a ∈ dest (points O p) v → b ∈ dest (points O p) v →
      (points O p v).r < (points O p (v ^^^ a ^^^ b)).r) ∧
    (a ∉ dest (points O p) v → b ∉ dest (points O p) v →
      (points O p (v ^^^ a ^^^ b)).r < (points O p v).r) := by
  obtain ⟨i,rfl⟩ := (neighbor _ _).mp ha
  obtain ⟨j,rfl⟩ := (neighbor _ _).mp hb
  have hij : p i ≠ p j := fun h => ne (congrArg (toggle v) (p.injective h))
  have eq : v ^^^ toggle v i ^^^ toggle v j = toggle (toggle v i) j := by
    unfold toggle
    rw [← Nat.xor_assoc v v,Nat.xor_self,Nat.zero_xor,
      ← Nat.xor_assoc,Nat.xor_comm _ v]
  rw [arc,arc,eq]
  simp only [points,flip]
  constructor
  · exact fun hi hj => compare_corner O _ _ _ hij true hi hj
  exact fun hi hj => compare_corner O _ _ _ hij false
    (Bool.eq_false_iff.mpr hi) (Bool.eq_false_iff.mpr hj)

theorem high (v : ℕ) (hv : v ∈ [3,5,6,9,10,12,15,17,18,20,23,24,27,29,30]) :
    (points O p v).r < (points O p 0).r := by
  have h : v < 32 ∧ v ≠ 0 := by simp at hv; omega
  refine lt_of_le_of_ne ?_ (fun e => h.2 (rank_inj O p _ h.1 _ (by decide) e))
  change idx O (vertex O p v) ≤ idx O (vertex O p 0)
  rw [vertex_zero,idx_last]
  exact (topoRank O _).isLt

/-- Maximizing the base-33 score maximizes, in lexicographic order, the
ranks of the vertices labelled 3, 5, and 9, each of which is at most 32. -/
def score := 33 * (33 * (points O p 3).r + (points O p 5).r) + (points O p 9).r

def Moves (q : Perm) (a b : ℕ) := ∀ i : Fin 5, a.testBit i.val = b.testBit (q i).val

instance (q : Perm) (a b : ℕ) : Decidable (Moves q a b) := by
  unfold Moves
  infer_instance

theorem permute (q : Perm) (a b : ℕ) (h : Moves q a b) :
    (points O (q.trans p) a).r = (points O p b).r := by
  unfold Moves at h
  change idx O (vertex O (q.trans p) a) = idx O (vertex O p b)
  apply congrArg (idx O)
  funext j
  simp only [vertex,Equiv.symm_trans_apply,h,Equiv.apply_symm_apply]

theorem first_move (v : ℕ) (hv : v ∈ [5,6,9,10,12,17,18,20,24]) :
    v < 32 ∧ v ≠ 3 ∧ ∃ q : Perm, Moves q 3 v := by
  simp only [List.mem_cons,List.not_mem_nil,or_false] at hv
  refine ⟨by omega,by omega,?_⟩
  rcases hv with rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl
  · exact ⟨Equiv.swap 1 2,by decide⟩
  · exact ⟨Equiv.swap 0 2,by decide⟩
  · exact ⟨Equiv.swap 1 3,by decide⟩
  · exact ⟨Equiv.swap 0 3,by decide⟩
  · exact ⟨(Equiv.swap 0 2).trans (Equiv.swap 1 3),by decide⟩
  · exact ⟨Equiv.swap 1 4,by decide⟩
  · exact ⟨Equiv.swap 0 4,by decide⟩
  · exact ⟨(Equiv.swap 0 2).trans (Equiv.swap 1 4),by decide⟩
  exact ⟨(Equiv.swap 0 3).trans (Equiv.swap 1 4),by decide⟩

theorem second_move (v : ℕ) (hv : v ∈ [6,9,10,17,18]) :
    v < 32 ∧ v ≠ 5 ∧ ∃ q : Perm, Moves q 3 3 ∧ Moves q 5 v := by
  simp only [List.mem_cons,List.not_mem_nil,or_false] at hv
  refine ⟨by omega,by omega,?_⟩
  rcases hv with rfl|rfl|rfl|rfl|rfl
  · exact ⟨Equiv.swap 0 1,by decide⟩
  · exact ⟨Equiv.swap 2 3,by decide⟩
  · exact ⟨(Equiv.swap 0 1).trans (Equiv.swap 2 3),by decide⟩
  · exact ⟨Equiv.swap 2 4,by decide⟩
  exact ⟨(Equiv.swap 0 1).trans (Equiv.swap 2 4),by decide⟩

theorem mid (best : ∀ q, score O q ≤ score O p)
    (v : ℕ) (hv : v ∈ [5,6,9,10,12,17,18,20,24]) : (points O p v).r < (points O p 3).r := by
  obtain ⟨lt,ne,q,hq⟩ := first_move v hv
  have h := best (q.trans p)
  unfold score at h
  rw [permute O p q _ _ hq] at h
  have b : (points O p 5).r ≤ 32 := (topoRank O _).isLt
  have c : (points O p 9).r ≤ 32 := (topoRank O _).isLt
  exact lt_of_le_of_ne (by omega) (fun e => ne (rank_inj O p _ lt _ (by decide) e))

theorem low (best : ∀ q, score O q ≤ score O p)
    (v : ℕ) (hv : v ∈ [6,9,10,17,18]) : (points O p v).r < (points O p 5).r := by
  obtain ⟨lt,ne,q,h3,h5⟩ := second_move v hv
  have h := best (q.trans p)
  unfold score at h
  rw [permute O p q _ _ h3,permute O p q _ _ h5] at h
  have c : (points O p 9).r ≤ 32 := (topoRank O _).isLt
  exact lt_of_le_of_ne (by omega) (fun e => ne (rank_inj O p _ lt _ (by decide) e))

theorem last (best : ∀ q, score O q ≤ score O p) :
    (points O p 17).r < (points O p 9).r := by
  let q : Perm := Equiv.swap 3 4
  have h := best (q.trans p)
  unfold score at h
  rw [permute O p q 3 3 (by unfold q; decide),permute O p q 5 5 (by unfold q; decide),
    permute O p q 9 17 (by unfold q; decide)] at h
  exact lt_of_le_of_ne (by omega) (fun e =>
    (by decide : (17 : ℕ) ≠ 9) (rank_inj O p 17 (by decide) 9 (by decide) e))

end Geometry

open Geometry

theorem realize (O : AUSO 5) : ∃ x : ℕ → Pt, Basic x ∧
    ∀ v : Cube 5, ∃ i < 32, expSteps O v = (x i).e := by
  classical
  obtain ⟨p,_,hp⟩ := exists_max_image univ (score O) ⟨Equiv.refl _,mem_univ _⟩
  have best (q) := hp q (mem_univ _)
  refine ⟨points O p,⟨rank_inj O p,?_,live O p,fun v _ => bell O p v,
    fun v _ => rect O p v,high O p,mid O p best,low O p best,Geometry.last O p best,
    fun v _ => Geometry.one O p v⟩,covers O p⟩
  change expSteps O (vertex O p 0) = 0
  rw [vertex_zero]
  exact expSteps_eq_zero_of_card_zero O ((card_outIdx_eq_zero_iff O _).mpr rfl)

end
end Five22

#print axioms Five22.realize
```

### Order22.lean

```lean
import Defs22

namespace Five22

/-- A row invariant that propagates through the even vertices in descending
rank order and bounds the odd vertices once the row is complete. -/
structure Trace (x : ℕ → Pt) (P : Seen → Row → Prop) (B : ℕ) : Prop where
  first : P start init
  advance : ∀ (S : Seen) (m : Row) (v : ℕ), P S m → v ∈ ev → v ≠ 0 →
    (∀ u ∈ ev, S u = true ↔ (x v).r < (x u).r) →
    1000 * (x v).e ≤ (B : ℝ) ∧ ∃ m', P (put S v) m'
  last : ∀ (S : Seen) (m : Row), P S m → (∀ u ∈ ev, S u = true) →
    ∀ w ∈ od, 1000 * (x w).e ≤ (B : ℝ)

/-- Move the threshold down one rank at a time. Only a rank belonging
to an even vertex requires an update, and injectivity makes it unique. -/
private theorem trace_threshold {x : ℕ → Pt} {P : Seen → Row → Prop} {B : ℕ}
    (hx : Basic x) (h : Trace x P B) (n : ℕ) (hn : n ≤ (x 0).r) :
    ∃ S m, P S m ∧ ∀ u ∈ ev, (S u = true ↔ n ≤ (x u).r) ∧
      (n ≤ (x u).r → 1000 * (x u).e ≤ (B : ℝ)) := by
  induction hn using Nat.decreasingInduction with
  | self =>
    refine ⟨start,init,h.first,?_⟩
    intro u hu
    by_cases hz : u = 0
    · subst u
      simp [start,hx.stop]
    have lt := hx.high u ((List.mem_cons.mp hu).resolve_left hz)
    simp [start,hz,not_le.mpr lt]
  | of_succ n hn ih =>
    obtain ⟨S,m,hm,seen⟩ := ih
    have skip (u : ℕ) (hu : u ∈ ev) (ne : (x u).r ≠ n) :
        (S u = true ↔ n ≤ (x u).r) ∧ (n ≤ (x u).r → 1000 * (x u).e ≤ (B : ℝ)) := by
      rw [show n ≤ (x u).r ↔ n + 1 ≤ (x u).r by omega]
      exact seen u hu
    by_cases hit : ∃ v ∈ ev, (x v).r = n
    · obtain ⟨v,hv,eq⟩ := hit
      have nz : v ≠ 0 := by
        rintro rfl
        exact hn.ne eq.symm
      have later (u : ℕ) (hu : u ∈ ev) : S u = true ↔ (x v).r < (x u).r := by
        rw [eq]
        exact (seen u hu).1
      obtain ⟨bound,m',hm'⟩ := h.advance S m v hm hv nz later
      refine ⟨put S v,m',hm',?_⟩
      intro u hu
      by_cases he : u = v
      · subst u
        simp [put,eq,bound]
      have small : ∀ a ∈ ev, a < 32 := by decide
      have ne : (x u).r ≠ n :=
        fun e => he (hx.inj u (small _ hu) v (small _ hv) (e.trans eq.symm))
      simpa [put,he] using skip u hu ne
    exact ⟨S,m,hm,fun u hu => skip u hu (fun e => hit ⟨u,hu,e⟩)⟩

theorem end_of_trace {x : ℕ → Pt} {P : Seen → Row → Prop} {B : ℕ}
    (hx : Basic x) (h : Trace x P B) (v : ℕ) (hv : v < 32) :
    1000 * (x v).e ≤ (B : ℝ) := by
  obtain ⟨S,m,hm,done⟩ := trace_threshold hx h 0 (Nat.zero_le _)
  have all (u : ℕ) (hu : u ∈ ev) : S u = true := (done u hu).1.mpr (Nat.zero_le _)
  have partition : ∀ a : Fin 32, a.val ∈ ev ∨ a.val ∈ od := by decide
  rcases partition ⟨v,hv⟩ with he|ho
  · exact (done v he).2 (Nat.zero_le _)
  exact h.last S m hm all v ho

end Five22

#print axioms Five22.end_of_trace
```

### Step22.lean

```lean
import Defs22

namespace Five22
noncomputable section

/-- The record has two uses. For a completed odd row it bounds its expectation.
For a row still receiving successors, k times the record bounds the partial
sum of one step plus the expectation at each processed neighbor. All estimates
are in thousandths. -/
def Inv (x : ℕ → Pt) (S : Seen) (m : Row) : Prop :=
  ∀ w ∈ od,
    (dest x w ⊆ near S w → 1000 * (x w).e ≤ (m w : ℝ)) ∧
    (near S w ⊆ dest x w → 1000 * cost x (near S w) ≤ (k S w : ℝ) * (m w : ℝ))

def Cut (x : ℕ → Pt) (S : Seen) (v : ℕ) : Prop :=
  ∀ u ∈ ev, S u = true ↔ (x v).r < (x u).r

namespace RowProof
variable {x : ℕ → Pt} {S : Seen} {m m' : Row} {v w : ℕ}

theorem even_lt : ∀ v ∈ ev, v < 32 := by decide
theorem odd_lt : ∀ w ∈ od, w < 32 := by decide
theorem odd_ne : ∀ w ∈ od, w ≠ 0 := by decide
theorem odd_nd : ∀ w ∈ od, (nbr w).Nodup := by decide +kernel
theorem eo : ∀ v ∈ ev, ∀ w ∈ nbr v, w ∈ od ∧ v ∈ nbr w := by decide +kernel
theorem oe : ∀ w ∈ od, ∀ v ∈ nbr w, v ∈ ev ∧ w ∈ nbr v := by decide +kernel
theorem diagonal : ∀ v ∈ ev, ∀ a ∈ nbr v, ∀ b ∈ nbr v, v ^^^ a ^^^ b ∈ ev := by
  decide +kernel

theorem start_near : ∀ w ∈ od, near start w = if 0 ∈ nbr w then [0] else [] := by
  decide +kernel

/-- If every processed neighbor is a successor, a partial-sum bound also
handles the case in which these are exactly the successors. -/
theorem full_of_mass (hx : Basic x) (hw : w ∈ od) (sub : near S w ⊆ dest x w)
    (mass : 1000 * cost x (near S w) ≤ (k S w : ℝ) * (m w : ℝ))
    (full : dest x w ⊆ near S w) : 1000 * (x w).e ≤ (m w : ℝ) := by
  have perm : (near S w).Perm (dest x w) :=
    (List.perm_ext_iff_of_nodup ((odd_nd w hw).filter _) ((odd_nd w hw).filter _)).mpr
      fun _ => ⟨fun h => sub h, fun h => full h⟩
  have c : cost x (near S w) = cost x (dest x w) := (perm.map _).sum_eq
  rw [k,perm.length_eq,c,← hx.bell w (odd_lt w hw)] at mass
  have pos := List.length_pos_iff.mpr (hx.live w (odd_lt w hw) (odd_ne w hw))
  apply le_of_mul_le_mul_left _ (show (0:ℝ) < (dest x w).length by exact_mod_cast pos)
  linarith only [mass]

theorem rounded {d : ℕ} (n : ℕ) (hd : 0 < d) :
    (n : ℝ) ≤ (d : ℝ) * ((1 + n / d : ℕ) : ℝ) := by
  have h : n < (n / d + 1) * d := (Nat.div_lt_iff_lt_mul hd).mp (Nat.lt_succ_self _)
  rw [Nat.add_comm 1, mul_comm]
  exact_mod_cast h.le

theorem summed (f : Row) (g : List ℕ) (h : ∀ a ∈ g, 1000 * (x a).e ≤ (f a : ℝ)) :
    1000 * cost x g ≤ (g.length : ℝ) * 1000 + ((g.map f).sum : ℝ) := by
  induction g with
  | nil => simp [cost]
  | cons a g ih =>
    have z := ih (fun i hi => h i (List.mem_cons_of_mem _ hi))
    have y := h a (List.mem_cons_self ..)
    simp only [cost,List.map_cons,List.sum_cons,List.length_cons,Nat.cast_add,Nat.cast_one] at z ⊢
    linarith only [y,z]

/-- An outgoing odd neighbor of the current even vertex has already received
all its successors. Only such a completed row uses the degree-one cap. -/
theorem completed (hx : Basic x) (hi : Inv x S m) (hc : Cut x S v)
    (hw : w ∈ od) (hd : w ∈ dest x v) :
    0 < k S w ∧ 1000 * (x w).e ≤ (cap S m w : ℝ) := by
  have sub : dest x w ⊆ near S w := by
    intro u hu
    obtain ⟨n,r⟩ := List.mem_filter.mp hu
    exact List.mem_filter.mpr ⟨n, (hc u (oe w hw u n).1).mpr
      (lt_trans (of_decide_eq_true (List.mem_filter.mp hd).2) (of_decide_eq_true r))⟩
  have pos := List.length_pos_iff.mpr (hx.live w (odd_lt w hw) (odd_ne w hw))
  have le : (dest x w).length ≤ k S w :=
    ((odd_nd w hw).filter _).length_le_of_subset sub
  have old := (hi w hw).1 sub
  refine ⟨pos.trans_le le,?_⟩
  unfold cap
  split
  · rw [Nat.cast_min]
    refine le_min old ?_
    have h := hx.one w (odd_lt w hw) (by omega)
    norm_num
    linarith only [h]
  exact old

theorem row_bound (hx : Basic x) (hi : Inv x S m) (hv : v ∈ ev)
    (hn : v ≠ 0) (hc : Cut x S v) :
    1000 * (x v).e ≤ (upper S m (dest x v) : ℝ) := by
  have h (w : ℕ) (hw : w ∈ dest x v) : 1000 * (x w).e ≤ (cap S m w : ℝ) :=
    (completed hx hi hc (eo v hv w (List.mem_filter.mp hw).1).1 hw).2
  have e : 1000 * (x v).e ≤
      ((1001 + ((dest x v).map (cap S m)).sum / (dest x v).length : ℕ) : ℝ) := by
    have pos := List.length_pos_iff.mpr (hx.live _ (even_lt _ hv) hn)
    have q := rounded (((dest x v).map (cap S m)).sum) pos
    have z := summed (cap S m) (dest x v) h
    rw [← hx.bell v (even_lt _ hv)] at z
    apply le_of_mul_le_mul_left _ (show (0:ℝ) < (dest x v).length by exact_mod_cast pos)
    simp only [Nat.cast_add,Nat.cast_one,Nat.cast_ofNat] at q ⊢
    linarith only [z,q]
  unfold upper
  split
  · rw [Nat.cast_min]
    refine le_min e ?_
    have a := hx.one v (even_lt v hv) (by assumption)
    norm_num
    linarith only [a]
  exact e

theorem actual (hx : Basic x) (hi : Inv x S m) (hv : v ∈ ev)
    (hn : v ≠ 0) (hc : Cut x S v) : Candidate S v (dest x v) := by
  refine ⟨List.filter_sublist,hx.live _ (even_lt v hv) hn,?_,?_⟩
  · intro w hw
    exact (completed hx hi hc (eo v hv w (List.mem_filter.mp hw).1).1 hw).1
  intro a ha b hb ne
  have r := hx.rect v hv a ha b hb ne
  have c := hc _ (diagonal v hv a ha b hb)
  exact ⟨fun h g => c.mpr (r.1 h g),fun h g =>
    Bool.eq_false_iff.mpr (fun e => (r.2 h g).not_gt (c.mp e))⟩

theorem growth (hw : w ∈ od) (hv : v ∈ nbr w) (fresh : S v ≠ true) :
    (near (put S v) w).Perm (v :: near S w) := by
  have nd := odd_nd w hw
  have h : v ∉ near S w := fun e => fresh (List.mem_filter.mp e).2
  apply (List.perm_ext_iff_of_nodup (nd.filter _) (List.nodup_cons.mpr ⟨h,nd.filter _⟩)).mpr
  intro u
  by_cases e : u = v
  · subst u
    simp [near,put,hv]
  simp [near,put,e]

theorem insert_mass (hs : Update S m m' v (dest x v)) (hw : w ∈ nbr v)
    (hd : w ∉ dest x v) (p : (near (put S v) w).Perm (v :: near S w))
    (old : 1000 * cost x (near S w) ≤ (k S w : ℝ) * (m w : ℝ))
    (e : 1000 * (x v).e ≤ (upper S m (dest x v) : ℝ)) :
    1000 * cost x (near (put S v) w) ≤ (k (put S v) w : ℝ) * (m' w : ℝ) := by
  have add := hs.add w hw hd
  have r := rounded (k S w * m w + 1000 + upper S m (dest x v))
    (show 0 < k S w + 1 by omega)
  have l := r.trans (mul_le_mul_of_nonneg_left (Nat.cast_le.mpr add) (by positivity))
  have c : cost x (near (put S v) w) = 1 + (x v).e + cost x (near S w) := by
    have t : cost x (near (put S v) w) = cost x (v :: near S w) := (p.map _).sum_eq
    rw [t]
    simp [cost]
  have len : k (put S v) w = k S w + 1 := p.length_eq
  rw [len,c]
  simp only [Nat.cast_add,Nat.cast_mul,Nat.cast_ofNat,Nat.cast_one] at l ⊢
  linarith only [old,e,l]

end RowProof
open RowProof
variable {x : ℕ → Pt} {S : Seen} {m : Row} {v : ℕ}

theorem initial (hx : Basic x) : Inv x start init := by
  intro w hw
  have sub : near start w ⊆ dest x w := by
    rw [start_near w hw]
    split
    next i =>
      intro u hu
      rw [List.mem_singleton.mp hu]
      obtain ⟨a,ha⟩ := List.length_pos_iff_exists_mem.mp
        (List.length_pos_iff.mpr (hx.live w (odd_lt _ hw) (odd_ne _ hw)))
      obtain ⟨n,r⟩ := List.mem_filter.mp ha
      have t : (x w).r < (x a).r := of_decide_eq_true r
      refine List.mem_filter.mpr ⟨i,decide_eq_true ?_⟩
      rcases List.mem_cons.mp (show a ∈ 0::[3,5,6,9,10,12,15,17,18,20,23,24,27,29,30]
        from (oe _ hw _ n).1) with rfl|ha'
      · exact t
      exact t.trans (hx.high a ha')
    simp
  have mass : 1000 * cost x (near start w) ≤ (k start w : ℝ) * (init w : ℝ) := by
    rw [k,start_near w hw]
    by_cases h : 0 ∈ nbr w <;> simp [init,cost,h,hx.stop]
  exact ⟨full_of_mass hx hw sub mass,fun _ => mass⟩

theorem step (hx : Basic x) (hi : Inv x S m) (hv : v ∈ ev) (hn : v ≠ 0) (hc : Cut x S v) :
    Candidate S v (dest x v) ∧ 1000 * (x v).e ≤ (upper S m (dest x v) : ℝ) ∧
    ∀ m', Update S m m' v (dest x v) → Inv x (put S v) m' := by
  have e := row_bound hx hi hv hn hc
  refine ⟨actual hx hi hv hn hc,e,?_⟩
  intro m' hu w hw
  by_cases adj : w ∈ nbr v
  · have fresh : S v ≠ true := fun h => lt_irrefl _ ((hc v hv).mp h)
    have p := growth hw (eo v hv w adj).2 fresh
    by_cases hd : w ∈ dest x v
    · have f := (completed hx hi hc hw hd).2
      refine ⟨fun _ => f.trans (Nat.cast_le.mpr (hu.finish w adj)),?_⟩
      intro sub
      have a := sub (p.mem_iff.mpr (List.mem_cons_self ..))
      exact False.elim ((of_decide_eq_true (List.mem_filter.mp hd).2 : (x v).r < (x w).r).not_gt
        (of_decide_eq_true (List.mem_filter.mp a).2))
    have lt : (x w).r < (x v).r := by
      have ne : (x v).r ≠ (x w).r := by
        intro eq
        have vw := hx.inj _ (even_lt v hv) _ (odd_lt w hw) eq
        subst w
        exact (show ∀ a ∈ ev, a ∉ nbr a by decide +kernel) v hv adj
      have le : ¬ (x v).r < (x w).r :=
        fun h => hd (List.mem_filter.mpr ⟨adj,decide_eq_true h⟩)
      omega
    have sub : near S w ⊆ dest x w := by
      intro u h
      obtain ⟨n,a⟩ := List.mem_filter.mp h
      exact List.mem_filter.mpr ⟨n,decide_eq_true
        (lt.trans ((hc u (oe w hw u n).1).mp a))⟩
    have sub' : near (put S v) w ⊆ dest x w := by
      intro u h
      rcases List.mem_cons.mp (p.mem_iff.mp h) with rfl|h'
      · exact List.mem_filter.mpr ⟨(eo _ hv _ adj).2,decide_eq_true lt⟩
      exact sub h'
    have mass := insert_mass hu adj hd p ((hi w hw).2 sub) e
    exact ⟨full_of_mass hx hw sub' mass,fun _ => mass⟩
  have same : near (put S v) w = near S w := by
    apply List.filter_congr
    intro u n
    have ne : u ≠ v := by rintro rfl; exact adj (oe w hw _ n).2
    simp [put,ne]
  have mono : (m w : ℝ) ≤ (m' w : ℝ) := Nat.cast_le.mpr (hu.keep w hw adj)
  rw [k,same]
  exact ⟨fun sub => ((hi w hw).1 sub).trans mono,
    fun sub => ((hi w hw).2 sub).trans (mul_le_mul_of_nonneg_left mono (by positivity))⟩

theorem final_odd (_hx : Basic x) (hi : Inv x S m) (hs : ∀ v ∈ ev, S v = true)
    (w : ℕ) (hw : w ∈ od) : 1000 * (x w).e ≤ (m w : ℝ) := by
  apply (hi w hw).1
  intro v h
  have n := (List.mem_filter.mp h).1
  exact List.mem_filter.mpr ⟨n,hs v (oe w hw v n).1⟩

end
end Five22

#print axioms Five22.initial
#print axioms Five22.step
#print axioms Five22.final_odd
```

### Verify22.lean

```lean
import Geom22
import Step22
import Order22
import Defs22
import Std.Data.HashMap.Lemmas

namespace Five22

/-!
A certificate is any finite dictionary, indexed by a tag and a bit mask.
The tag can keep several upper bounds for the same set of processed vertices.
Nothing is assumed about how the dictionary or the tags were constructed.
-/
abbrev Addr := ℕ × ℕ
abbrev Values := Array ℕ
abbrev Table := Std.HashMap Addr Values

def seen (a : Addr) : Seen := Nat.testBit a.2
def readRow (r : Values) : Row := fun w => r[w]?.getD 0

def origin : Addr := (0,1)
def value (a : Addr) (r : Values) : Row := if a = origin then init else readRow r

def next (a : Addr) (v : ℕ) : Addr :=
  let tag := if a.1 = 0 then (if v = 3 then 0 else v)
             else if a.1 = 5 then 32 + v
             else if a.1 ∈ [15,38,41,47] then 64 + 32*a.1 + v
             else a.1
  (tag, a.2 ||| 2 ^ v)

def gate (S : Seen) (v : ℕ) :=
  !S v && (!(decide (v ∈ [5,6,9,10,12,17,18,20,24])) || S 3) &&
    (!(decide (v ∈ [6,9,10,17,18])) || S 5) && (v != 17 || S 9)

def sameSide (S : Seen) (v : ℕ) (t : List ℕ) (b : Bool) :=
  t.all fun i => t.all fun j => i == j || S (v ^^^ i ^^^ j) == b

def options (S : Seen) (v : ℕ) :=
  (Facet21.subs (nbr v)).filter fun t =>
    !t.isEmpty && sameSide S v t true &&
    sameSide S v ((nbr v).filter fun w => decide (w ∉ t)) false &&
    t.all (fun w => decide (0 < k S w))

def validateStep (B : ℕ) (S : Seen) (m m' : Row) (v : ℕ) (ts : List (List ℕ)) :=
  (od.all fun w => decide (w ∈ nbr v ∨ m w ≤ m' w)) &&
  ((nbr v).all fun w => decide (cap S m w ≤ m' w)) &&
  ts.all fun t =>
    let b := upper S m t
    decide (b ≤ B) && (nbr v).all fun w =>
      decide (w ∈ t ∨ 1 + (k S w * m w + 1000 + b) / (k S w + 1) ≤ m' w)

def validateEdge (B : ℕ) (d : Table) (a : Addr) (r : Values) (v : ℕ) :=
  let S := seen a
  if gate S v then
    let ts := options S v
    if ts.isEmpty then true else
      match d[next a v]? with
      | none => false
      | some r' => validateStep B S (value a r) (value (next a v) r') v ts
  else true

def validateNode (B : ℕ) (d : Table) (a : Addr) (r : Values) :=
  (ev.all (validateEdge B d a r)) &&
  (!(ev.all (seen a)) || od.all fun w => decide (value a r w ≤ B))

def checkTable (B : ℕ) (d : Table) :=
  (d[origin]?).isSome &&
  d.toList.all fun p => validateNode B d p.1 p.2

end Five22


namespace Five22
open Bio.RandomEdgeAUSO

theorem origin_seen : seen origin = start := by
  funext u
  change Nat.testBit (2 ^ 0) u = decide (u = 0)
  simp only [Nat.testBit_two_pow,eq_comm (a := 0)]

theorem next_seen (a : Addr) (v : ℕ) : seen (next a v) = put (seen a) v := by
  funext u
  change (a.2 ||| 2 ^ v).testBit u = (decide (u = v) || a.2.testBit u)
  simp only [Nat.testBit_or,Nat.testBit_two_pow,eq_comm (a := v),Bool.or_comm]

variable {x : ℕ → Pt} {S : Seen} {v B : ℕ} {d : Table} {a : Addr} {r : Values}

theorem gate_true (hx : Basic x) (hv : v ∈ ev) (hc : Cut x S v) : gate S v = true := by
  have no : S v = false := Bool.eq_false_iff.mpr fun h => lt_irrefl _ ((hc v hv).mp h)
  have h3 (h : v ∈ [5,6,9,10,12,17,18,20,24]) := (hc 3 (by decide)).mpr (hx.mid v h)
  have h5 (h : v ∈ [6,9,10,17,18]) := (hc 5 (by decide)).mpr (hx.low v h)
  have h9 (h : v = 17) : S 9 = true := (hc 9 (by decide)).mpr (h.symm ▸ hx.last)
  simp only [gate,no,Bool.not_false,Bool.true_and,Bool.and_eq_true,Bool.or_eq_true,
    Bool.not_eq_true',decide_eq_false_iff_not,bne_iff_ne]
  exact ⟨⟨or_iff_not_imp_left.mpr (fun h => h3 (not_not.mp h)),
    or_iff_not_imp_left.mpr (fun h => h5 (not_not.mp h))⟩,
    or_iff_not_imp_left.mpr (fun h => h9 (not_not.mp h))⟩

theorem included (c : Candidate S v (dest x v)) : dest x v ∈ options S v := by
  refine List.mem_filter.mpr ⟨Facet21.submem _ _,?_⟩
  simp only [Bool.and_eq_true, sameSide,List.all_eq_true,Bool.or_eq_true,
    beq_iff_eq, Bool.not_eq_true',List.isEmpty_eq_false_iff,decide_eq_true_eq]
  refine ⟨⟨⟨c.live,?_⟩,?_⟩,c.pos⟩
  · intro i hi j hj
    by_cases ij : i = j
    · exact Or.inl ij
    exact Or.inr ((c.pair i (c.sub.subset hi) j (c.sub.subset hj) ij).1 hi hj)
  · intro i hi j hj
    obtain ⟨mi,ni⟩ := List.mem_filter.mp hi
    obtain ⟨mj,nj⟩ := List.mem_filter.mp hj
    by_cases ij : i = j
    · exact Or.inl ij
    exact Or.inr ((c.pair i mi j mj ij).2 (of_decide_eq_true ni) (of_decide_eq_true nj))

theorem checked_step {m m' : Row} {ts : List (List ℕ)} {t : List ℕ}
    (h : validateStep B S m m' v ts = true) (ht : t ∈ ts) :
    upper S m t ≤ B ∧ Update S m m' v t := by
  simp only [validateStep,Bool.and_eq_true,List.all_eq_true,decide_eq_true_eq] at h
  obtain ⟨b,left⟩ := h.2 t ht
  exact ⟨b,fun w hw n => (h.1.1 w hw).resolve_left n,h.1.2,
    fun w hw n => (left w hw).resolve_left n⟩

theorem checked_edge (h : validateEdge B d a r v = true) (hg : gate (seen a) v = true)
    {t : List ℕ} (ht : t ∈ options (seen a) v) :
    upper (seen a) (value a r) t ≤ B ∧
      ∃ r', d[next a v]? = some r' ∧
        Update (seen a) (value a r) (value (next a v) r') v t := by
  have ne : (options (seen a) v).isEmpty = false :=
    List.isEmpty_eq_false_iff.mpr (List.ne_nil_of_mem ht)
  simp only [validateEdge,hg,ite_true,ne,Bool.false_eq_true,ite_false] at h
  cases he : d[next a v]? with
  | none => simp [he] at h
  | some r' =>
    rw [he] at h
    obtain ⟨b,u⟩ := checked_step h ht
    exact ⟨b,r',rfl,u⟩

def witnessed (x : ℕ → Pt) (d : Table) (S : Seen) (m : Row) :=
  Inv x S m ∧ ∃ a r, d[a]? = some r ∧ S = seen a ∧ m = value a r

theorem trace_of_check (hx : Basic x) (h : checkTable B d = true) :
    Trace x (witnessed x d) B := by
  obtain ⟨first,all⟩ := Bool.and_eq_true_iff.mp h
  have atKey (a : Addr) (r : Values) (he : d[a]? = some r) : validateNode B d a r = true :=
    List.all_eq_true.mp all (a,r) (Std.HashMap.mem_toList_iff_getElem?_eq_some.mpr he)
  constructor
  · obtain ⟨r,hr⟩ := Option.isSome_iff_exists.mp first
    exact ⟨initial hx,origin,r,hr,origin_seen.symm,by simp [value]⟩
  · rintro S m v ⟨hi,a,r,hk,rfl,rfl⟩ hv hn hc
    obtain ⟨c,b,pass⟩ := step hx hi hv hn hc
    have e := List.all_eq_true.mp (Bool.and_eq_true_iff.mp (atKey a r hk)).1 v hv
    obtain ⟨bound,r',he,u⟩ := checked_edge e (gate_true hx hv hc) (included c)
    exact ⟨b.trans (Nat.cast_le.mpr bound),_,pass _ u,next a v,r',he,(next_seen a v).symm,rfl⟩
  · rintro S m ⟨hi,a,r,hk,rfl,rfl⟩ hs w hw
    have f := (Bool.and_eq_true_iff.mp (atKey a r hk)).2
    rw [List.all_eq_true.mpr hs,Bool.not_true,Bool.false_or] at f
    exact (final_odd hx hi hs w hw).trans
      (Nat.cast_le.mpr (of_decide_eq_true (List.all_eq_true.mp f w hw)))

/-- Soundness for any finite certificate and any integer budget, in thousandths. -/
theorem sound (h : checkTable B d = true) (O : AUSO 5) (u : Cube 5) :
    expSteps O u ≤ (B : ℝ) / 1000 := by
  obtain ⟨x,hx,all⟩ := realize O
  obtain ⟨v,hv,e⟩ := all u
  rw [e]
  linarith only [end_of_trace hx (trace_of_check hx h) v hv]

end Five22

#print axioms Five22.sound


namespace Five22

/-- Produce a candidate record. The checker need not trust this algorithm. -/
def suggest (S : Seen) (m : Row) (v : ℕ) (ts : List (List ℕ)) : Values :=
  let bs := ts.map fun t => (t, upper S m t)
  ((List.range 32).map fun w =>
    if w ∈ nbr v then
      let a := bs.foldl (fun a p => if w ∈ p.1 then a else max a p.2) 0
      let l := k S w
      max (cap S m w) (1 + (l * m w + 1000 + a) / (l + 1))
    else m w).toArray

def push (a : Addr) (r : Values) (d : Table) (v : ℕ) : Table :=
  let S := seen a
  if gate S v then
    let ts := options S v
    if ts.isEmpty then d else
      let b := next a v
      let s := suggest S (value a r) v ts
      match d[b]? with
      | none => d.insert b s
      | some u => d.insert b (u.zipWith max s)
  else d

def layer (front : Table) :=
  front.toList.foldl (fun d p => ev.foldl (push p.1 p.2) d) (∅ : Table)

def layers : ℕ → Table → Table → Table
  | 0, _, d => d
  | i+1, front, d =>
    let f := layer front
    layers i f (d.insertMany f.toList)

def build : Table :=
  let d : Table := (∅ : Table).insert origin #[]
  layers 15 d d

def run (B : ℕ) :=
  let d := build
  (d.size, checkTable B d)

end Five22

namespace Five22
open Bio.RandomEdgeAUSO

theorem five (h : checkTable 9994 build = true) (O : AUSO 5) (v : Cube 5) :
    expSteps O v ≤ 9994/1000 ∧ expSteps O v < 10 ∧ expSteps O v ≤ (159/100 : ℝ)^5 := by
  have h' := sound h O v
  norm_num at h'
  exact ⟨by linarith only [h'],by linarith only [h'],by linarith only [h']⟩

end Five22

#print axioms Five22.five
/- Replay with the concrete bound and check the proof dependencies separately. -/
#eval Five22.run 9994
```

### Refined22.py

```python
"""Independent replay of the refined five-cube bound with Python 3.10+.
The presentation and row invariant are in Facet21Tight.md. Here we instead
impose the rank restrictions in FiveBase22.lean and partition by prefixes.
"""

from functools import lru_cache
from itertools import combinations

UNIT = 1000
ONE = UNIT + 6381
EVEN = tuple(v for v in range(32) if v.bit_count() % 2 == 0)
ODD = tuple(w for w in range(32) if w.bit_count() % 2 == 1)
BITS = (1, 2, 4, 8, 16)
NEIGHBORS = {v: tuple(v ^ b for b in BITS) for v in range(32)}
PAIRS = tuple(combinations(range(5), 2))
SUBSETS = tuple(t for d in range(1, 6) for t in combinations(range(5), d))
@lru_cache(None)
def local_options(diagonals):
    """diagonals[i,j] says the opposite even corner is already processed."""
    k = [0] * 5
    for (i, j), present in zip(PAIRS, diagonals):
        k[i] += present
        k[j] += present
    # Every outgoing odd neighbor needs a processed even successor.
    options = []
    for out in SUBSETS:
        if any(k[i] == 0 for i in out):
            continue
        if all((i in out or j in out) if present else
               (i not in out or j not in out)
               for (i, j), present in zip(PAIRS, diagonals)):
            options.append((out, tuple(i for i in range(5) if i not in out)))
    return k, options


def sweep(prefix):
    # Records are indexed by the set of processed even vertices.
    initial = {w: UNIT if 0 in NEIGHBORS[w] else 0 for w in ODD}
    layer = {frozenset({0}): initial}
    largest_even = 0
    states, transitions = 1, 0
    for size in range(1, 16):
        following = {}
        choices = (prefix[size],) if size < len(prefix) else EVEN
        for seen, record in layer.items():
            for v in choices:
                if v in seen:
                    continue
                if ((v in (6,9,10,17,18) and 5 not in seen) or
                    (v == 17 and 9 not in seen) or
                    (v in (5,6,9,10,12,17,18,20,24) and 3 not in seen)):
                    continue
                k, options = local_options(tuple(
                    (v ^ BITS[i] ^ BITS[j]) in seen for i, j in PAIRS))
                if not options:
                    continue
                transitions += 1
                neighbors = NEIGHBORS[v]
                # Only a completed row may use the degree-one cap.
                finished = [min(record[w], ONE) if k[i] == 1 else record[w]
                            for i, w in enumerate(neighbors)]
                conditional = [0] * 5
                for out, incoming in options:
                    upper = UNIT + 1 + sum(finished[i] for i in out) // len(out)
                    if len(out) == 1:
                        upper = min(upper, ONE)
                    largest_even = max(largest_even, upper)
                    for i in incoming:
                        conditional[i] = max(conditional[i], upper)
                update = record.copy()
                for i, w in enumerate(neighbors):
                    # The partial sum uses the original, uncapped estimate.
                    total = k[i] * record[w] + UNIT + conditional[i]
                    update[w] = max(finished[i], 1 + total // (k[i] + 1))
                key = seen | {v}
                if key in following:
                    old = following[key]
                    for w in ODD:
                        old[w] = max(old[w], update[w])
                else:
                    following[key] = update
        states += len(following)
        layer = following
    if not layer:
        return states, transitions, largest_even, (0,)*16
    final = layer[frozenset(EVEN)]
    return states, transitions, largest_even, tuple(final[w] for w in ODD)




def cases(p):
    # Extend to the third vertex, then refine selected branches.
    if len(p) >= 3 and p[2:] not in ((5,), (15,), (5,6), (5,9), (5,15)):
        yield p
        return
    for v in EVEN:
        if v in p:
            continue
        if v in (6,9,10,17,18) and 5 not in p:
            continue
        if v == 17 and 9 not in p:
            continue
        # At least one outgoing odd neighbor needs a processed successor.
        if not any((v ^ u).bit_count() == 2 for u in p):
            continue
        # Include all and only branches that pass the square tests.
        if local_options(tuple((v ^ BITS[i] ^ BITS[j]) in p for i, j in PAIRS))[1]:
            yield from cases(p + (v,))


def main():
    initial = set()
    count = interior = moves = peak = last = 0
    for p in cases((0,3)):
        count += 1
        states, steps, high, row = sweep(p)
        initial.update(p[:i] for i in range(1, len(p)))
        interior += states - len(p) + 1
        moves += steps - len(p) + 1
        peak, last = max(peak, high), max(last, max(row))
        print(*p, ":", states, steps, high, max(row))
    print("prefixes, states, transitions, even, odd")
    print(count, len(initial)+interior, len(initial)-1+moves, peak, last)
    if max(peak, last) > 9994 or not 9994 * 100**5 < UNIT * 159**5:
        raise ArithmeticError("failed")
    print("PASS")


if __name__ == "__main__":
    main()
```

## A uniform bound of 1.588 and a degree-one bound of 1.514

Under the definitions of #12, these computer-assisted bounds hold for every acyclic unique-sink orientation of the n-cube. Write E for the expected number of Random-Edge moves from the chosen vertex.

    E ≤ (1588/1000)^n.
    If exactly one edge leaves the start, E ≤ (1514/1000)^n.

Neither bound is claimed to be tight. The asymptotic subexponential question remains open. The stronger numerical results in this note require computational evidence beyond the standalone proof in #696.

### Proof by dimension

* In dimensions zero and one the number of vertices suffices. In dimension two the maximum is two. Each neighbor of the source either is the sink or has to move to the opposite corner. If both do the latter, that corner is the sink. Otherwise the remaining path from the other neighbor has length at most two. For dimension three, order the distance-two vertices by rank, use the Bellman equations at the other four nonsink vertices and bound each degree-one start by three using its forced step. The Lean argument gives 15/4.
* In dimension four, an odd vertex with one processed neighbor and all its successors processed has outdegree exactly one. Its expectation is at most 1 + 15/4 by the forced step into a three-face. Cap that entry at 4750 in thousandths when estimating a completed row. An incomplete sum must retain its original value. Applying this to the same 210 admissible orders gives 6351/1000, below (1588/1000)^4. `FourFine22.table` checks the enumeration in the kernel. `Range1588.outside` supplies the three-cube proof and covers both outer ranges.
* In dimension five, use `Five22.five` above. The premise is the result of the Boolean table check, which returned true in the evaluator.
* For n = 6, 7, 8 use the same reverse traversal, fees, canonical keys and integer enclosures as in the section on the 1.59 bound. The new argument uses an additional term in the potential once the segment includes every singleton outmap. The table below gives the required terminal thresholds. For n = 9 and 10 retain 1.581 and 1.566 respectively, using the same six initial graph types. For n ≥ 11 use the entropy estimate from the earlier Lean argument.
* With one outgoing edge the expectation is exactly one plus the expectation in the opposite facet. Use the square bound when that facet is two-dimensional, the bounds just obtained for the remaining small dimensions and direct entropy from dimension eleven. `Stages22.one` checks the comparisons and tail induction.

### Terminal bounds for dimensions six through eight

Use the notation of the preceding reverse entropy section and the scalar estimates checked in Entropy21unified.py. It applies to the abstract acyclic unique-sink cube walk. The only graph computation it needs in dimensions six through eight is a terminal segment certificate. The first three rows use the thresholds and size bounds supplied by Suffix21 and its independent replay. The last row uses a tighter terminal calculation in dimension eight.

Write f(A) for the sum of the fees of a suffix A in a topological ordering. Suppose every orientation admits a suffix A with

    |A| ≤ N,     W(A) ≥ 20/3,     Φ(A) − f(A) ≤ Q.

Then every start satisfies E ≤ b^n, with the parameters and least margins in the last logarithmic comparison shown here.

| n | N | Q | b | cap K | m | j | margin |
|---|---:|---:|---:|---:|---:|---:|---:|
| 6 | 28 | −1.56247 | 1.588 | 9.75 | 15 | 1 | .065087854907 |
| 7 | 28 | −1.58039 | 1.588 | 14 | 24 | 0 | .000794326157 |
| 8 | 51 | −.52579 | 1.589 | 22 | 39 | 0 | .002695290048 |
| 8 | 51 | −.66800 | 1.588 | 22 | 39 | 0 | .003382532100 |

In particular, the first three conclusions do not rely on the old peak thresholds. For the final row both new traversals at Q = −.66800 reached at most 19 vertices, within the stated limit of 51. The fee bound uses the allowed maximum of 51.

#### Begin after the last singleton

Here K is a cap on Φ in natural logarithmic units. We have Φ(A) ≤ K by the fee budget. To bound f(A) assign zero to the sink and take the N−1 largest fees among the remaining cube vertices. There are binomial(n,d) copies of F_d, decreasing in d.

Grow A in reverse topological order to the first suffix H including all singleton outmaps and having W ≥ 100. This happens before the source, since the weight of the whole cube except its source is at least 2^(n+1)−3. The original potential inequalities give Φ(H) − f(H) ≤ Q. Also Φ(H) ≤ K. If H = A this was just proved. If its last insertion crosses W = 100, the maximum-weight bound (2) gives W(H) ≤ 201, so Φ(H) ≤ log 201 + P(7) + .011. Otherwise the final insertion is a singleton outmap {i}. Until then no outmap containing i could occur, by the outmap inclusion argument. Thus Φ(H) ≤ Q + C_(n−1)(0) + F_1, where C_n(s) counts the fees of all labels containing a given s-set. Both upper estimates are at most K.

Every vertex of H therefore has E ≤ K/L < m+1 ≤ b^n, where L = log 2. Every remaining insertion has degree at least two.

#### A two-step bound on the insertion ratio

For an insertion or start v of degree d ≥ 3 after H, order its outgoing neighbors u_1,...,u_d forward in topological order. Put q_i = w(u_i)/W and let d_i be the outdegree of u_i. Then d_i ≥ d−i. Indeed every later sibling must differ from u_i on at least one of the outgoing axes of u_i, since u_i is the sink of the face fixing these axes. Of the two differing axes, the axis back to v is incoming. The other one is thus outgoing and distinct for each later sibling.

The outgoing neighbors of the u_i are all at distance two from v. Each belongs to the current suffix and occurs for at most two indices i. By the walk recurrence and arithmetic-geometric mean inequality the sum of their normalized weights for index i is at least d_i q_i/2. It follows that

    Σ_i d_i q_i/2 ≤ 2(1 − Σ_i q_i).

Put a_i = max(1,d−i). Replacing d_i by a_i can cost at most the sink term q_d = 1/W if u_d is the sink. Hence Σ_i (4+a_i) q_i ≤ 4.01. Applying arithmetic-geometric mean once more and using the geometric mean r/2 of the q_i yields

    (d r)^d ∏_i (4+a_i) ≤ 8.02^d.                                   (A)

#### Increase the correction with W

Let J_0 through J_3 be the piecewise linear functions tabulated in Better22.py on the same grid as P, continued constantly on the right. J_0 is zero. They vanish through D = .12, increase weakly with the index and lie in [0,.163]. Each P+J_i is nondecreasing. Put h = .8 and interpolate the values J_i(D) linearly at times i h to define J(D,t), using constant extension at both ends. On H and all subsequent suffixes use

    t = j h + log W − K,       Ψ = Φ + J(D,t).

At H the added cost is at most max J_j. This is .0076608 in dimension six and zero in the other rows.

For each insertion of degree 2 through 7 let z = log(1+r), so 0 ≤ z < h. The supplementary scalar check for D' ≥ .12 is

    z + P(D') + J(D',t+z) − P(D) − J(D,t) ≤ F_d.                    (B)

When D' ≤ .12 the new correction is zero and the original bound suffices. In all cases Ψ increases by at most F_d, since the term 1.1/W decreases. This range of degrees covers every insertion strictly after a given start because the source cannot be later than the start.

#### A starting vertex

Suppose a start outside H has E > b^n and degree s. Immediately before inserting it we have

    Ψ ≤ Q + max J_j + C_n(0) − C_n(s)

by omission of all labels containing the starting outmap. Put g_3 = g_4 = .157, g_5 = .050 and set the remaining g_s to zero. When g_s > 0 we have W ≥ s 2^(E−1) ≥ 3 · 2^m by arithmetic-geometric mean. The table ensures mL + log 3 ≥ K + (3−j)h. Thus t ≥ 3h, and the supplementary starting check is

    log r − L − P(D) − J_3(D) ≤ B_s − g_s.                          (C)

For the other degrees the original starting bound and Ψ ≥ Φ suffice. Consequently

    L(E−1) ≤ Ψ + B_s − g_s ≤ L(b^n−1),

a contradiction.

#### Verifying the scalar checks

Place Better22.py beside Entropy21unified.py and run it with Python 3.10 or later and assertions enabled, in addition to the original potential checks. The supplemental verifier uses the same enclosures for D and the gap increment A in (1) with τ ≤ .01. It restricts the ratio interval by (A) for d ≥ 3. Checks (B) and (C) use 1684, 2217, 1691, 1073, 2115 and 453 boxes for degrees two through seven, respectively.

For a ratio interval [r₀,r₁], use y = (D+A)/(1+r₀) as an upper bound on D'. Take z at its upper bound from r₁. These replacements are conservative by monotonicity of P+J in the gap and of J in time. For fixed gaps it suffices to test time t at ih and (i+1)h−z for i = 0,1,2. These are the interior breakpoints. Earlier times are bounded by the check at zero and later times by the check at 3h−z, using monotonicity in time. In code let a,b denote J_i at D,y and c,d denote J_(i+1) there. The two increases to charge beyond P(y)−P(D) and z are

    b−a + (z/h)(d−b),       d−c + (z/h)(c−a).

For each such time the expression is piecewise linear in D. Check interval endpoints, knots and inverse images of knots, restricting to y ≥ .12 with cutoff rounded down. The old argument is rounded down, the new one up. Monotonicity of P+J at fixed time makes these roundings safe. The verifier rounds each spline value down and allows two extra scaled units for the new P and J together, since the interpolation in time is a convex combination. If the remaining allowance already exceeds .163 the crude bound suffices. For (C), monotonicity of P+J_3 permits using just the gap lower bound. All final budgets use the original rational logarithm bounds.

### Replay and proof scope

The six- and seven-dimensional traversals are reused unchanged. For dimension eight both programs use Q = −.66800, with the same growth and pruning rules. The two implementations agree at every depth, including the number of stops. The total of 3,541,466,876 counts visits to partial orders. It is not a count of distinct orientations.

| n | Q | Visits | Maximum size reached |
|---|---:|---:|---:|
| 6 | −1.56247 | 1,164,115,962 | 28 |
| 7 | −1.58039 | 2,376,146,420 | 28 |
| 8 | −.66800 | 1,204,494 | 19 |

`Stages22.combine` and `Stages22.one` use the same two premises.

1. The concrete `Five22.checkTable 9994 Five22.build` is true. Reproduce the evaluation with the preceding five-cube instructions.
2. For dimensions six through ten there exist functions and a segment satisfying `Stages22.Data`. In dimensions six to eight take P and J above and the extended suffix H. The initial budget includes the maximum cost of the starting stage. The launch inequality is needed only when the starting expectation exceeds the target. In dimensions nine and ten J is unused and the six initial types give the segment. The interval analysis and traversal coverage in the mathematical argument supply these data. They remain outside the kernel proof.

`Stages22.bill` proves the final rational and logarithmic comparisons for the 40 dimension and degree pairs. The combined Lean file uses the pinned definitions, including the same earlier version of EdgeDegree specified in the 1.59 section. Build `Nested159` first. Save the indicated modules and blocks in the same folder with the earlier input files. The assembly script combines the small proofs with the earlier definitions and leaves the separate evaluator invocation in Verify22. Use the pinned Lean environment.

```sh
python -I AssembleFine22.py
lean -j2 -DautoImplicit=false -o FineBase22.olean FineBase22.lean
lean -j2 -DautoImplicit=false -o Stages22.olean Stages22.lean
lean -j2 -DautoImplicit=false -o Finish22.olean Finish22.lean
```

For the numerical checks use the earlier Suffix21, Replay21 and Compare21 sources, their full logs, and Entropy21unified.py. Save Better22.py and Retest22.py from below. The generation step derives the new C programs directly from the earlier blocks. Only the dimension choices, threshold and peak cap in the calls change. The peak cap is not needed for the new argument. Use assertions and ordinary floating-point semantics.

```sh
python -I Retest22.py --generate
clang -O3 -Wall -Wextra -std=c11 EightSuffix21.c -lm -o check1
clang -O3 -Wall -Wextra -std=c11 -ftrapv EightReplay21.c -lm -o check2
./check1 > EightSuffix21.log
./check2 > EightReplay21.log
python -I Retest22.py
```

### Better22.py

```python
"""Terminal-cut improvement for dimensions six through eight.
Run beside Entropy21unified.py with Python 3.10+, assertions enabled.
"""
from bisect import bisect_right
from math import comb
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from Entropy21unified import (
    S, B, F, P, K, L, C, grid, potential, ceil, loglo, loghi,
    D2, paircost, root, hhi,
)

if not __debug__:
    raise RuntimeError("Assertions must be enabled")


J=[
 [0]*32,
 [0, 0, 0, 0, 0, 0, 17, 295, 798, 676] + [0]*22,
 [0, 0, 0, 0, 0, 2414, 4604, 6727, 7238, 7076, 3536, 1302, 0, 0, 0, 0, 513] + [0]*15,
 [0, 0, 0, 0, 0, 2414, 4604, 7783, 13089, 16043, 16276, 16276, 16137, 16276, 16210, 11024, 11537] + [0]*15
]
J=[[x*10**7*96//100 for x in j] for j in J]
for j in J:
    assert len(j)==len(P)==len(grid) and max(j)<=163*S//1000
    assert all(P[i]+j[i]<=P[i+1]+j[i+1] for i in range(len(P)-1))
    assert all(v>=0 and (x>12*S//100 or v==0) for x,v in zip(grid,j))
for i in range(3):assert all(a<=b for a,b in zip(J[i],J[i+1]))
Dmax=555*S//100
assert 8*loghi(2*S)<=Dmax
gain={3:157*S//1000,4:157*S//1000,5:50*S//1000}
step=8*S//10
assert loghi(2*S)<step
assert all(F[j]>=F[j+1] for j in range(1,8))

def adj(x, j=J[-1]):
    i=bisect_right(grid,x)-1
    return j[i] if i==len(grid)-1 else j[i] + (x-grid[i])*(j[i+1]-j[i])//(grid[i+1]-grid[i])

def increase(A,r,s,D,bill):
    den=S+r
    D=max(D,0,12*den//100-A)
    if D>Dmax:return True
    z=loghi(S+s)
    def at(x,y):
        slack=bill+potential(x)-potential(y)-2
        if slack>=163*S//1000:return True
        a=b=0
        for j in J[1:]:
            c=adj(x,j)
            d=adj(y,j)
            if (b-a-slack)*step+z*(d-b)>0 or (d-c-slack)*step+z*(c-a)>0:return False
            a,b=c,d
        return True
    if not at(D,ceil((D+A)*S,den)) or not at(Dmax,ceil((Dmax+A)*S,den)):return False
    for x in grid:
        if D<x<Dmax and not at(x,ceil((x+A)*S,den)):return False
        q=x*den-S*A
        if D*S<q<Dmax*S and not at(q//S,x):return False
    return True

def ok(d, r, s, v, w):
    """Same gap lower estimates as Entropy21unified.py with W >= 100."""
    if d == 2:
        D = D2(r, s, S//100, w)
    else:
        k = d//2
        a = r//2
        D = 2*k*(d-k)*a*a // (2*S-d*a)
        b = root(a, d-1)
        D = max(D, 2*(d-1)*a*b // (2*S-a-b))
        if d == 3:
            y = root(a*(2*S-a)//(2*S), 2)
            D = max(D, (3*a*a+4*a*y) // (2*(S-a)))
    c = paircost(v) if d == 2 else d*C
    m = max(1, (r+s)//2)
    assert r <= m <= s
    A = hhi(S, m) - m*c//S
    derivlo = loglo(S+m) - loghi(m) - c
    derivhi = loghi(S+m) - loglo(m) - c
    A += ceil(max((r-m)*derivlo, (s-m)*derivhi), S)
    bill = F[d] - loghi(S+s)
    if not increase(A, r, s, D, bill):
        return False
    x = max(D, -A)
    if d in gain and loghi(s)-L-potential(x)-adj(x) > B[d]-gain[d]:
        return False
    return True


def boxes(d):
    count = 0
    top = ceil(2*S, d)
    if d>=3:
        from math import prod
        factor=prod(4+max(1,j) for j in range(d))
        while ((top-10**8)*d*100)**d * factor >= (802*S)**d:top-=10**8
        assert (top*d*100)**d * factor >= (802*S)**d
    todo = [(0, top, 0, S//2), (0, top, S//2, S)] if d == 2 else [(0, top, 0, 0)]
    while todo:
        r, s, v, w = todo.pop()
        count += 1
        if ok(d, r, s, v, w):
            continue
        assert max(s-r, w-v if v < S//2 else 0) > 5, (d, r, s, v, w)
        if v < S//2 and w-v > 12*(s-r):
            mid = (v+w)//2
            assert v < mid < w
            todo.extend([(r, s, v, mid), (r, s, mid, w)])
        else:
            mid = (r+s)//2
            assert r < mid < s
            todo.extend([(r, mid, v, w), (mid, s, v, w)])
    print("degree", d, "boxes", count)


def total(n, s):
    return sum(comb(n-s, i)*F[s+i] for i in range(n-s+1))




def budget(n, size, cap, m, price, stage, base):
    """The cap is on Phi in natural log units. The base is scaled by 1000."""
    Q = price*S//100000
    T = base**n
    unit = 1000**n
    assert T >= (m+1)*unit
    assert cap < (m+1)*L
    assert cap + (3-stage)*step <= m*L + loglo(3*S)
    assert 2**(n+1)-3 >= 100 and size < 2**n
    assert loghi(201*S)+P[-1]+ceil(K, 100) <= cap
    assert total(n-1, 0)+F[1]+Q <= cap
    rem = size-1
    cost = 0
    for d in range(1,n+1):
        count = min(comb(n,d),rem)
        cost += count*F[d]
        rem -= count
    assert rem == 0 and cost+Q <= cap
    margins = [L*(T-unit)//unit - Q - max(J[stage]) - total(n,0)
               + total(n,s) - B[s] + gain.get(s,0) for s in range(1,n+1)]
    assert min(margins) >= 0
    print("dimension", n, "base in thousandths", base,
          "least margin scaled by 10^12", min(margins))

if __name__ == "__main__":
    for d in range(2,8):
        boxes(d)
    budget(6, 28, 975*S//100, 15, -156247, 1, 1588)
    budget(7, 28, 14*S, 24, -158039, 0, 1588)
    budget(8, 51, 22*S, 39, -52579, 0, 1589)
    budget(8, 51, 22*S, 39, -66800, 0, 1588)
```

### Retest22.py

```python
"""Replay the 1.588 argument beside the 1.59 source files and logs."""
from pathlib import Path
import re, runpy, sys

if not __debug__:
    raise RuntimeError("assertions required")
here=Path(__file__).resolve().parent
for name,cmd in [('Suffix21','run'),('Replay21','check')]:
    source=(here/(name+'.c')).read_text(encoding='utf8')
    source,count=re.subn(r'    '+cmd+r'\([67],-?\d+,\d+LL\);\n','',source)
    assert count==2 and source.count('-52579,40848582870LL')==1
    source=source.replace('-52579,40848582870LL','-66800,40643507268LL')
    out=here/('Eight'+name+'.c')
    if out.exists() and out.read_text(encoding='utf8')!=source:
        raise FileExistsError(out)
    if not out.exists():
        out.write_text(source,encoding='utf8',newline='\n')

def totals(filename,targets):
    rows, counts, d = {}, {}, {}
    for line in (here/filename).read_text(encoding='utf-8').splitlines():
        m = re.fullmatch(r'size=(\d+) (?:visits|calls)=(\d+) stop=(\d+)',line)
        if m:
            h,a,b = map(int,m.groups())
            assert h==len(d)+1 and 0<=b<=a and a>0
            d[h] = (a,b)
        m = re.match(r'(?:PASS|REPLAY) n=(\d+) total=(\d+)',line)
        if m:
            n,t = map(int,m.groups())
            assert n not in rows and d[1]==(1,0) and sum(a for a,b in d.values())==t
            rows[n],counts[n],d = d,t,{}
    assert not d and set(rows)==set(targets)
    return rows,counts

if "--generate" not in sys.argv:
    runpy.run_path(str(here/'Compare21.py'),run_name='__main__')
    runpy.run_path(str(here/'Better22.py'),run_name='__main__')
    rows,counts=totals('Suffix21.log',{6,7,8})
    assert (rows,counts)==totals('Replay21.log',{6,7,8})
    eight,cnt=totals('EightSuffix21.log',{8})
    assert (eight,cnt)==totals('EightReplay21.log',{8})
    rows[8],counts[8]=eight[8],cnt[8]
    for n,N in [(6,28),(7,28),(8,51)]:
        assert max(rows[n])<=N
        print(n,counts[n],max(rows[n]))
    assert 6351*1000**4 < 1000*1588**4
    assert 9994*1000**5 < 1000*1588**5
    print('Matched',sum(counts.values()),'visits and',sum(map(len,rows.values())),'depths.')
```

### FourFine22.lean

```lean
import Bridge21

namespace FourFine22
open Facet21
noncomputable section

/-- When the odd row is complete and has just one processed neighbor, its
degree is one. The forced first step then leaves a walk in a three-face.
This cap applies only to completed values, never to partial sums. -/
def cap (s : Reg) (w : ℕ) :=
  if s.k w = 1 then min (s.m w) 4750 else s.m w

def price (s : Reg) (g : List ℕ) :=
  1000 + ((g.map (cap s)).sum / g.length + 1)

/-- The argument i specifies a neighbor known to point into v. The sentinel
16 gives an unconditional bound. For each possible outgoing subset g we test
the exact count identity from split_sum, then round the mean upwards. -/
def process (s : Reg) (v : ℕ) (i : ℕ) :=
  let total := ((nbr v).map s.k).sum
  ((subs (nbr v)).map (fun g =>
    if 2 * (g.map s.k).sum = total + g.length * (g.length - 1) ∧ i ∉ g
    then price s g else 0)).foldr max 0

/-- In the partial sum case a newly added neighbor v of w contributes one
step plus the conditional bound with w excluded. Taking the maximum preserves
the old estimate if all of w's successors have already been processed. -/
def update (s : Reg) (v : ℕ) : Reg :=
  ⟨fun w => if w ∈ nbr v then s.k w + 1 else s.k w,
   fun w => if w ∈ nbr v then max (s.m w)
      ((s.k w * s.m w + 1000 + process s v w) / (s.k w + 1) + 1) else s.m w⟩

def valid (s : Reg) (v : ℕ) :=
  decide (process s v 16 ≤ 6351) && (nbr v).all (fun w => decide ((update s v).m w ≤ 6351))

def scan : ℕ → Reg → List ℕ → List ℕ → Bool
 | 0,_,_,_ => true
 | n+1,s,p,t => t.all fun v => !(gate p v) || (valid s v && scan n (update s v) (v::p) (t.erase v))

def certify := scan 7 initial [0] [3,5,6,9,10,12,15]

variable {x : ℕ → Pt} {v w : ℕ} {p : List ℕ} {s : Reg}

def One (x : ℕ → Pt) := ∀ w < 16, (dest x w).length = 1 → (x w).e ≤ 19/4

theorem done_cap (hx : Basic x) (one : One x) (hp : p.Nodup)
    (hs : Good x p s) (hw : w ∈ od) (all : dest x w ⊆ p) :
    1000 * (x w).e ≤ (cap s w : ℝ) := by
  have h := finished hx hp hs hw all
  unfold cap
  split
  next e =>
    have sub : dest x w ⊆ seen p w := by
      intro u hu
      exact List.mem_filter.mpr
        ⟨all hu,decide_eq_true (od_adj w hw u (List.mem_filter.mp hu).1).2⟩
    have le : (dest x w).length ≤ (seen p w).length :=
      ((odd_nd w hw).filter _).length_le_of_subset sub
    have pos := List.length_pos_iff.mpr (hx.live _ (od_lt _ hw) (od_ne _ hw))
    rw [hs.count w hw] at e
    rw [Nat.cast_min]
    refine le_min h ?_
    have a := one w (od_lt w hw) (by omega)
    norm_num
    linarith only [a]
  exact h

theorem even_bound (hx : Basic x) (hv : v ∈ ev)
    (hk : ∀ w ∈ nbr v, s.k w = ((nbr w).filter fun u => decide ((x v).r < (x u).r)).length)
    (hm : ∀ a ∈ dest x v, 1000 * (x a).e ≤ cap s a) {i : ℕ} (hi : i ∉ dest x v) :
    1000 * (x v).e ≤ process s v i := by
  by_cases h : v = 0
  · rw [h,hx.stop,mul_zero]
    positivity
  have e : price s (dest x v) ≤ process s v i := by
    apply maxmem
    refine List.mem_map.mpr ⟨_,submem (fun w => decide ((x v).r < (x w).r)) (nbr v),?_⟩
    exact if_pos ⟨split_sum hx hv hk, hi⟩
  apply le_trans _ (Nat.cast_le.mpr e)
  have pos := List.length_pos_iff.mpr (hx.live _ (ev_lt _ hv) h)
  have q := rounded (((dest x v).map (cap s)).sum) pos
  have z := summed ⟨s.k,cap s⟩ (dest x v) hm
  dsimp only at z
  rw [← hx.bell v (ev_lt _ hv)] at z
  apply le_of_mul_le_mul_left _ (show (0:ℝ) < (dest x v).length by exact_mod_cast pos)
  unfold price
  simp only [Nat.cast_add,Nat.cast_one,Nat.cast_ofNat] at q ⊢
  linarith only [z, q]

theorem advance_bound (s : Reg) (v w : ℕ) (hw : w ∈ nbr v) :
    (s.k w : ℝ) * s.m w + 1000 + process s v w ≤
      ((update s v).k w : ℝ) * (update s v).m w := by
  let a := s.k w * s.m w + 1000 + process s v w
  have r := rounded a (show 0 < s.k w + 1 by omega)
  have m : a / (s.k w + 1) + 1 ≤ (update s v).m w := by
    simp only [update,if_pos hw]
    exact le_max_right _ _
  have l := r.trans (mul_le_mul_of_nonneg_left (Nat.cast_le.mpr m) (by positivity))
  simpa only [a,Nat.cast_add,Nat.cast_mul,Nat.cast_ofNat,update,if_pos hw] using l

def Strong (x : ℕ → Pt) (p : List ℕ) (s : Reg) : Prop :=
  Good x p s ∧ ∀ w ∈ od, s.m w ≤ 6351

theorem start (hx : Basic x) : Strong x [0] initial := by
  refine ⟨initialGood hx,?_⟩
  intro w _
  simp only [initial]
  split <;> decide

/-- Once all later even vertices are processed, each odd successor has its
whole set of successors accounted for. Propagate the bound to one even
vertex, then update all four incident odd registers. -/
theorem carry (hx : Basic x) (one : One x) (hv : v ∈ ev) (hp : p.Nodup)
    (sub : p ⊆ ev) (order : ∀ u ∈ ev, u ∈ p ↔ (x v).r < (x u).r)
    (hstrong : Strong x p s) (ht : valid s v = true) :
    1000 * (x v).e ≤ 6351 ∧ Strong x (v::p) (update s v) := by
  obtain ⟨hs,prev⟩ := hstrong
  have count (w : ℕ) (hw : w ∈ nbr v) :
      s.k w = ((nbr w).filter fun u => decide ((x v).r < (x u).r)).length := by
    have odd := (ev_adj _ hv _ hw).1
    rw [hs.count w odd]
    apply List.Perm.length_eq
    apply (List.perm_ext_iff_of_nodup (hp.filter _) ((odd_nd w odd).filter _)).mpr
    intro u
    simp only [List.mem_filter,decide_eq_true_eq]
    constructor
    · rintro ⟨hu,h⟩
      exact ⟨(ev_adj u (sub hu) w h).2,(order u (sub hu)).mp hu⟩
    rintro ⟨hu,h⟩
    have e := od_adj w odd u hu
    exact ⟨(order u e.1).mpr h,e.2⟩
  have doneW (w : ℕ) (hw : w ∈ dest x v) : 1000 * (x w).e ≤ cap s w := by
    have odd := (ev_adj _ hv _ (List.mem_filter.mp hw).1).1
    apply done_cap hx one hp hs odd
    intro u hu
    apply (order u (od_adj _ odd _ (List.mem_filter.mp hu).1).1).mpr
    exact lt_trans (of_decide_eq_true (List.mem_filter.mp hw).2)
      (of_decide_eq_true (List.mem_filter.mp hu).2)
  have h := Bool.and_eq_true_iff.mp ht
  constructor
  · have hn : 16 ∉ dest x v := fun a =>
      lt_irrefl _ (od_lt 16 (ev_adj _ hv _ (List.mem_filter.mp a).1).1)
    have e : (process s v 16 : ℝ) ≤ 6351 := by
      exact_mod_cast (of_decide_eq_true h.1 : process s v 16 ≤ 6351)
    exact (even_bound hx hv count doneW hn).trans e
  have bound : ∀ w ∈ od, (update s v).m w ≤ 6351 := by
    intro w hw
    by_cases i : w ∈ nbr v
    · exact of_decide_eq_true (List.all_eq_true.mp h.2 w i)
    simpa only [update,if_neg i] using prev w hw
  refine ⟨⟨fun w hw => (bound w hw).trans (by decide),?_,?_⟩,bound⟩
  · intro w hw
    by_cases i : w ∈ nbr v <;> simp [seen,update,i,hs.count w hw]
  intro w hw
  by_cases i : w ∈ nbr v
  · have mono : s.m w ≤ (update s v).m w := by
      simp only [update,if_pos i]
      exact le_max_left _ _
    by_cases d : w ∈ dest x v
    · have le : cap s w ≤ s.m w := by
        unfold cap
        split
        · exact min_le_left _ _
        exact le_rfl
      exact Or.inl ((doneW w d).trans (Nat.cast_le.mpr (le.trans mono)))
    rcases hs.mass w hw with e|⟨sub',bound⟩
    · exact Or.inl (e.trans (Nat.cast_le.mpr mono))
    have vw : v ∈ dest x w := by
      have nr : (x v).r ≠ (x w).r := fun e =>
        disj _ hv _ hw (hx.inj _ (ev_lt _ hv) _ (od_lt _ hw) e)
      have le : ¬ (x v).r < (x w).r := fun e =>
        d (List.mem_filter.mpr ⟨i, decide_eq_true e⟩)
      exact List.mem_filter.mpr ⟨(ev_adj _ hv _ i).2,decide_eq_true (by omega)⟩
    have c : seen (v::p) w = v :: seen p w := by simp [seen,i]
    rw [c]
    refine Or.inr ⟨?_,?_⟩
    · intro u hu
      rcases List.mem_cons.mp hu with rfl|hu
      · exact vw
      exact sub' hu
    have e := even_bound hx hv count doneW d
    have z : cost x (v::seen p w) = 1 + (x v).e + cost x (seen p w) := by simp [cost]
    rw [z]
    linarith only [e, bound, advance_bound s v w i]
  simpa [seen,update,i] using hs.mass w hw

theorem bound_all (hx : Basic x) (ho : One x) (l : List ℕ) {n : ℕ} {s : Reg} {p t : List ℕ}
    (hs : Strong x p s)
    (cover : (p ++ l).Perm ev)
    (cross : ∀ a ∈ l, ∀ b ∈ p, (x a).r < (x b).r)
    (sorted : l.Pairwise fun a b => (x b).r < (x a).r)
    (valid : Allowed p l)
    (perm : l.Perm t)
    (len : n = l.length)
    (run : scan n s p t = true) :
    (∀ v ∈ l, 1000 * (x v).e ≤ 6351) ∧ (∀ w ∈ od, 1000 * (x w).e ≤ 6351) := by
  induction l generalizing n s p t with
  | nil =>
    rw [List.append_nil] at cover
    have np := (show ev.Nodup by decide).perm cover.symm
    refine ⟨by simp, ?_⟩
    intro w hw
    have sub : dest x w ⊆ p := by
      intro v hv
      exact cover.mem_iff.mpr (od_adj _ hw _ (List.mem_filter.mp hv).1).1
    exact (finished hx np hs.1 hw sub).trans (by exact_mod_cast hs.2 _ hw)
  | cons v l ih =>
    obtain ⟨hv,rest⟩ := List.cons_perm_iff_perm_erase.mp perm
    obtain ⟨first,later⟩ := List.pairwise_cons.mp sorted
    have vp : v ∈ ev := cover.mem_iff.mp (List.mem_append_right _ (List.mem_cons_self ..))
    have sub : p ⊆ ev := fun _ h => cover.mem_iff.mp (List.mem_append_left _ h)
    have nd : p.Nodup := (List.nodup_append.mp
      ((show ev.Nodup by decide).perm cover.symm)).1
    have after : ∀ u ∈ ev, u ∈ p ↔ (x v).r < (x u).r := by
      intro u hu
      refine ⟨cross v (by simp) u,fun high => ?_⟩
      rcases List.mem_append.mp (cover.mem_iff.mpr hu) with h|h
      · exact h
      rcases List.mem_cons.mp h with rfl|h
      · exact False.elim ((lt_irrefl _) high)
      exact False.elim ((first u h).not_gt high)
    rw [Allowed] at valid
    have yes : gate p v = true := decide_eq_true valid.1
    rw [len,List.length_cons,scan] at run
    have r := List.all_eq_true.mp run v hv
    simp [yes] at r
    obtain ⟨one,hs'⟩ := carry hx ho vp nd sub after hs r.1
    have cross' : ∀ a ∈ l, ∀ b ∈ v::p, (x a).r < (x b).r := by
      intro a ha b hb
      rcases List.mem_cons.mp hb with rfl|hb
      · exact first a ha
      exact cross a (List.mem_cons_of_mem _ ha) b hb
    obtain ⟨even,odd⟩ := ih hs' (List.perm_middle.symm.trans cover) cross' later valid.2 rest rfl r.2
    refine ⟨?_,odd⟩
    intro u hu
    rcases List.mem_cons.mp hu with rfl|hu
    · exact one
    exact even u hu

theorem labelled (cert : certify = true) (hx : Basic x) (ho : One x) (i : ℕ) (hi : i < 16) :
    (x i).e ≤ (6351/1000:ℝ) := by
  obtain ⟨l,all,sort,ok⟩ := ordered hx
  obtain ⟨a,b⟩ := List.pairwise_cons.mp sort
  have cross : ∀ u ∈ l, ∀ v ∈ [0], (x u).r < (x v).r := by
    intro u hu v hv
    rw [List.mem_singleton.mp hv]
    exact a u hu
  have perm : l.Perm [3,5,6,9,10,12,15] := (List.perm_cons 0).mp all
  have len : 7 = l.length := perm.length_eq.symm
  obtain ⟨e,o⟩ := bound_all hx ho l (start hx) all cross b ok perm len cert
  have cases_i : i ∈ ev ∨ i ∈ od := by
    interval_cases i <;> decide
  have h : 1000 * (x i).e ≤ 6351 := by
    rcases cases_i with h|h
    · rcases List.mem_cons.mp (all.mem_iff.mpr h) with rfl|h
      · rw [hx.stop]
        norm_num
      exact e _ h
    exact o _ h
  linarith only [h]

set_option maxHeartbeats 100000000 in
set_option maxRecDepth 8000 in
theorem table : certify = true := by decide +kernel

open Finset Bio.RandomEdgeAUSO SuffixAUSO Facet21.Geometry

/-- A uniform estimate in dimension three gives a cap for each degree-one row
in dimension four, in any labeling of the four-cube. -/
theorem one_of_three (O : AUSO 4) (p : Equiv.Perm (Fin 4))
    (h3 : ∀ (P : AUSO 3) (y : Cube 3), expSteps P y ≤ 15/4) :
    One (points O p) := by
  intro i _ hd
  have len := sum_dest O p i (fun _ => 1)
  simp [List.map_const',hd] at len
  have card : (outIdx O (vertex O p i)).card = 1 := by exact_mod_cast len.symm
  obtain ⟨P,y,eq⟩ := FacetWalk.reduce (n := 3) O (vertex O p i) card
  change expSteps O (vertex O p i) ≤ 19/4
  rw [eq]
  linarith only [h3 P y]

theorem four (O : AUSO 4) (v : Cube 4)
    (h3 : ∀ (P : AUSO 3) (y : Cube 3), expSteps P y ≤ 15/4) :
    expSteps O v ≤ 6351/1000 := by
  classical
  obtain ⟨p,_,hp⟩ := exists_max_image univ (score O) ⟨Equiv.refl _,mem_univ _⟩
  have best (q) := hp q (mem_univ _)
  have base : Basic (points O p) := by
    refine ⟨rank_inj O p,?_,live O p,fun i _ => bell O p i,
      fun i _ => rect O p i,high O p,mid O p best,low O p best⟩
    change expSteps O (vertex O p 0) = 0
    rw [vertex_zero]
    exact expSteps_eq_zero_of_card_zero O ((card_outIdx_eq_zero_iff O _).mpr rfl)
  obtain ⟨i,hi,eq⟩ := covers O p v
  rw [eq]
  exact labelled table base (one_of_three O p h3) i hi

end
end FourFine22

#print axioms FourFine22.four
```

### AssembleFine22.py

```python
"""Assemble FineBase22.lean alongside Nested159.lean and the earlier sources.
Put the source blocks in one folder before running this script.
"""
from pathlib import Path
import re

root = Path(__file__).resolve().parent
def read(n):
    return (root/(n+".lean")).read_text(encoding="utf-8")

s = "import Nested159\nimport Std.Data.HashMap.Lemmas\n\n"
for n in ["FourFine22","FiveBase22","Defs22","Geom22","Order22","Step22","Verify22"]:
    part = re.sub(r"^import .+\n","",read(n),flags=re.M)
    if n == 'Geom22':
        part = part.replace('open Geometry\n','open Five22.Geometry\n')
    s += part.split("/- Replay with the concrete")[0].strip()+"\n\n"
s += "\n"
f = root/"FineBase22.lean"
if f.exists() and read("FineBase22").strip() != s.strip():
    raise FileExistsError(f)
if not f.exists():
    f.write_text(s,encoding="utf-8",newline="\n")
```

### Stages22.lean

```lean
import FineBase22

namespace Stages22
open Finset Real SuffixAUSO Bio.RandomEdgeAUSO ReverseOrder SiblingWalk BlockBudget Nested159
noncomputable section
variable {n : ℕ} {O : AUSO n} {B : Finset (Cube n)} {J : ℝ → ℝ → ℝ}

def base (m : ℕ) : ℝ :=
  if m = 9 then 1581/1000 else if m = 10 then 1566/1000 else 1588/1000

def budget : ℕ → ℝ
  | 6 => -(156247/100000) + 76608/10000000
  | 7 => -(158039/100000)
  | 8 => -(66800/100000)
  | _ => 5583/10000

def launch (m s : ℕ) :=
  opening s - (if m ≤ 8 then
    if s = 3 ∨ s = 4 then 157/1000 else if s = 5 then 50/1000 else 0
    else 0)

set_option maxHeartbeats 20000000 in
theorem bill (m s : ℕ) (hl : 6 ≤ m) (hu : m ≤ 10) (lo : 1 ≤ s) (hi : s ≤ m) :
    budget m + (binSum fee m 0 - binSum fee m s) + launch m s ≤
      log 2 * (base m ^ m - 1) := by
  have hlog : (693147180:ℝ)/1000000000 ≤ log 2 := by linarith only [log_two_gt_d9]
  refine le_trans ?_ (mul_le_mul_of_nonneg_right hlog
    (sub_nonneg.mpr (one_le_pow₀ (by unfold base; split_ifs <;> norm_num))))
  interval_cases m <;> interval_cases s <;>
    norm_num [base,budget,launch,opening,binSum,sum_range_succ,fee,Nat.choose]

def correction (O : AUSO n) (J : ℝ → ℝ → ℝ) (A : Finset (Cube n)) :=
  if n ≤ 8 then
    J (gap O A) (log (total O A) - (if n = 6 then 895/100 else if n = 7 then 14 else 22))
  else 0

def potential (O : AUSO n) (P : ℝ → ℝ) (J : ℝ → ℝ → ℝ) (A : Finset (Cube n)) :=
  phi O P A + correction O J A

/-- In dimensions six to eight B is the extended suffix containing
all singleton labels. J is the supplementary function of gap and time. -/
structure Data (O : AUSO n) (P : ℝ → ℝ) (J : ℝ → ℝ → ℝ) (B : Finset (Cube n)) : Prop where
  closed : Closed O B
  sink : globalSink O ∈ B
  peak : ∀ x ∈ B, expSteps O x ≤ base n ^ n
  initialBlock : potential O P J B ≤ budget n + ∑ u ∈ B, fee (degree O u)
  step : ∀ A, B ⊆ A → Closed O A → ∀ y, Ready O A y → degree O y < n →
    potential O P J (insert y A) ≤ potential O P J A + fee (degree O y)
  start : ∀ A, B ⊆ A → Closed O A → ∀ x, Ready O A x →
    base n ^ n < expSteps O x →
    log (weight O x / total O A) - log 2 - P (gap O A) - correction O J A ≤
      launch n (degree O x)

theorem reach {P : ℝ → ℝ} (z : Data O P J B) (x : Cube n) (hx : x ∉ B) :
    ∃ A, B ⊆ A ∧ Closed O A ∧ Ready O A x ∧
      potential O P J A ≤ budget n + ∑ u ∈ A, fee (degree O u) := by
  classical
  let T := univ.filter fun A : Finset (Cube n) =>
    B ⊆ A ∧ Closed O A ∧ x ∉ A ∧ potential O P J A ≤ budget n + ∑ u ∈ A, fee (degree O u)
  obtain ⟨A,hA,high⟩ := exists_max_image T Finset.card
    ⟨B,mem_filter.mpr ⟨mem_univ _,Subset.rfl,z.closed,hx,z.initialBlock⟩⟩
  obtain ⟨sub,c,e,b⟩ := (mem_filter.mp hA).2
  obtain ⟨y,_,r⟩ := exists_ready (O := O) (S := univ)
    (fun _ _ _ _ => mem_univ _) (B := A) (fun h => e (h (mem_univ x)))
  by_cases he : y = x
  · subst y
    exact ⟨A,sub,c,r,b⟩
  have ex : x ∉ insert y A := by simp [Ne.symm he,e]
  have cl := add_ready c r
  have small : degree O y < n := by
    have nt := no_superset cl ex y (mem_insert_self _ _)
    have lt : outIdx O y ⊂ univ :=
      ⟨subset_univ _,fun hu => nt ((subset_univ _).trans hu)⟩
    exact (card_lt_card lt).trans_eq (by rw [card_univ,Fintype.card_fin])
  have good : insert y A ∈ T := by
    refine mem_filter.mpr ⟨mem_univ _,sub.trans (subset_insert _ _),cl,ex,?_⟩
    rw [sum_insert r.1]
    linarith only [b,z.step A sub c y r small]
  have := high _ good
  rw [card_insert_of_notMem r.1] at this
  omega

theorem certificate {P : ℝ → ℝ} (z : Data O P J B) (hl : 6 ≤ n) (hu : n ≤ 10)
    (x : Cube n) : expSteps O x ≤ base n ^ n := by
  by_cases hx : x ∈ B
  · exact z.peak x hx
  obtain ⟨A,sub,c,r,b⟩ := reach z x hx
  have hd : 1 ≤ degree O x := by
    apply Nat.pos_of_ne_zero
    intro he
    exact hx (((card_outIdx_eq_zero_iff O x).mp he).symm ▸ z.sink)
  have lim : degree O x ≤ n := (card_le_univ _).trans_eq (Fintype.card_fin n)
  have hw : 0 < total O A := by
    exact sum_pos (fun _ _ => exp_pos _) ⟨globalSink O, sub z.sink⟩
  by_contra! high
  have st := z.start A sub c x r high
  rw [weight,log_div (exp_pos _).ne' hw.ne',log_exp] at st
  have cost := charge c r.1
  have ht := bill n (degree O x) hl hu hd lim
  apply (not_le_of_gt high)
  unfold potential phi at b
  apply le_of_mul_le_mul_left _ (log_pos (by norm_num : (1:ℝ) < 2))
  linarith only [b,cost,ht,st,show 0 ≤ 1.1 / total O A by positivity]

end
end Stages22

#print axioms Stages22.bill
#print axioms Stages22.certificate
```

### Finish22.lean

```lean
import Stages22

namespace Three22
open Finset Bio.RandomEdgeAUSO SuffixAUSO
noncomputable section

/-- Each nonsink of a square other than its source has one outgoing edge. -/
theorem side (O : AUSO 2) (v : Cube 2) (i j : Fin 2) (ne : i ≠ j)
    (hi : i ∈ outIdx O v) :
    outIdx O (flipAt v i) = ∅ ∨ outIdx O (flipAt v i) = {j} := by
  have rev : i ∉ outIdx O (flipAt v i) := by
    rw [mem_outIdx_iff,O.consistent,(mem_outIdx_iff O _ _).mp hi]
    decide
  by_cases hj : j ∈ outIdx O (flipAt v i)
  · right
    ext k
    rw [mem_singleton]
    rcases (show k = i ∨ k = j by omega) with rfl|rfl
    · exact iff_of_false rev ne
    exact iff_of_true hj rfl
  left
  apply eq_empty_iff_forall_notMem.mpr
  intro k
  rcases (show k = i ∨ k = j by omega) with rfl|rfl
  · exact rev
  exact hj

theorem single_square (O : AUSO 2) (v : Cube 2) (h : (outIdx O v).card = 1) :
    expSteps O v ≤ 2 := by
  obtain ⟨P,u,e⟩ := FacetWalk.reduce (n := 1) O v h
  have a := expSteps_le_pow_sub_one P u
  norm_num at a
  linarith only [a,e]

theorem square (O : AUSO 2) (v : Cube 2) : expSteps O v ≤ 2 := by
  by_cases h0 : (outIdx O v).card = 0
  · rw [expSteps_eq_zero_of_card_zero O h0]
    norm_num
  by_cases h1 : (outIdx O v).card = 1
  · exact single_square O v h1
  have all : outIdx O v = univ := eq_of_subset_of_card_le (subset_univ _) (by
    rw [card_univ,Fintype.card_fin]; omega)
  have stop (u : Cube 2) (e : outIdx O u = ∅) : expSteps O u = 0 :=
    expSteps_eq_zero_of_card_zero O (card_eq_zero.mpr e)
  have step (u : Cube 2) (i : Fin 2) (e : outIdx O u = {i}) :
      expSteps O u = 1 + expSteps O (flipAt u i) := by
    rw [expSteps_bellman O (by simp [e]),e,sum_singleton,card_singleton,Nat.cast_one,div_one]
  have bound (u : Cube 2) (i : Fin 2) (e : outIdx O u = {i}) : expSteps O u ≤ 2 :=
    single_square O u (by simp [e])
  have a := side O v 0 1 (by decide) (by simp [all])
  have b := side O v 1 0 (by decide) (by simp [all])
  rw [expSteps_bellman O h0,all,Fin.sum_univ_two,card_univ,Fintype.card_fin]
  push_cast
  rcases a with a|a <;> rcases b with b|b
  · rw [stop _ a,stop _ b]; norm_num
  · linarith only [stop _ a,bound _ _ b]
  · linarith only [bound _ _ a,stop _ b]
  have e : outIdx O (flipAt (flipAt v 0) 1) = ∅ := by
    apply eq_empty_iff_forall_notMem.mpr
    intro i
    rcases (show i = 0 ∨ i = 1 by omega) with rfl|rfl
    · rw [flipAt_comm,mem_outIdx_iff,O.consistent]
      simp [(mem_outIdx_iff O (flipAt v 1) 0).mp (by rw [b]; simp)]
    rw [mem_outIdx_iff,O.consistent]
    simp [(mem_outIdx_iff O (flipAt v 0) 1).mp (by rw [a]; simp)]
  rw [step _ _ a,step _ _ b,flipAt_comm v 1 0,stop _ e]
  norm_num

theorem single (O : AUSO 3) (v : Cube 3) (h : (outIdx O v).card = 1) :
    expSteps O v ≤ 3 := by
  obtain ⟨P,u,e⟩ := FacetWalk.reduce (n := 2) O v h
  linarith only [square P u,e]

end
end Three22

namespace Three22
open Finset Bio.RandomEdgeAUSO SuffixAUSO
noncomputable section

structure Pt where
  r : ℕ
  e : ℝ

def due (x y : Pt) := if x.r < y.r then x.e - 1 - y.e else 0

structure Row (x a b c : Pt) : Prop where
  live : x.r < a.r ∨ x.r < b.r ∨ x.r < c.r
  balance : due x a + due x b + due x c = 0
  only_last : a.r ≤ x.r → b.r ≤ x.r → x.e ≤ 3

def Near (a x y : Pt) := a.e - 1 + due a x + due a y = 0

variable {x y z a b c u : Pt}

theorem cap {M : ℝ} (row : Row x a b c)
    (ha : x.r < a.r → a.e ≤ M) (hb : x.r < b.r → b.e ≤ M)
    (hc : x.r < c.r → c.e ≤ M) : x.e ≤ 1+M := by
  have h := row.2
  unfold due at h
  have live := row.1
  split_ifs at h <;> grind

theorem old (h : Near a x y) (p : x.r < a.r) (q : y.r ≤ x.r) : a.e ≤ 1 := by
  unfold Near due at h
  rw [if_neg (show ¬ a.r < x.r by omega),if_neg (show ¬ a.r < y.r by omega)] at h
  linarith only [h]

theorem middle (h : Near a x y) (p : y.r < a.r) (hx : x.e ≤ 2) : a.e ≤ 2 := by
  unfold Near due at h
  rw [if_neg (show ¬ a.r < y.r by omega)] at h
  split at h <;> linarith only [h,hx]

theorem near_bound (h : Near a x y) (hx : x.e ≤ 15/4) (hy : y.e ≤ 15/4) :
    a.e ≤ 15/4 := by
  unfold Near due at h
  split_ifs at h <;> linarith only [h,hx,hy]

theorem lower_side {M : ℝ} (h : Near a x y) (p : y.r < a.r) (hx : x.e ≤ M)
    (hm : 0 ≤ M) : a.e ≤ 1 + M/2 := by
  unfold Near due at h
  rw [if_neg (show ¬ a.r < y.r by omega)] at h
  split at h <;> linarith only [h,hx,hm]

/-- When the last neighbor has the largest allowance, the degree-one
estimate precludes taking its full cost plus one. -/
theorem third {M : ℝ} (row : Row x a b c)
    (lo : 1 ≤ M) (hi : M ≤ 3)
    (ha : x.r < a.r → a.e ≤ M) (hb : x.r < b.r → b.e ≤ M)
    (hc : x.r < c.r → c.e ≤ 3) : x.e ≤ 1+(M+3)/2 := by
  have e := row.balance
  unfold due at e
  by_cases i : x.r < a.r
  · rw [if_pos i] at e
    by_cases j : x.r < b.r
    · rw [if_pos j] at e
      split at e
      next k => linarith only [e,ha i,hb j,hc k,hi]
      linarith only [e,ha i,hb j,hi]
    rw [if_neg j] at e
    split at e
    next k => linarith only [e,ha i,hc k]
    linarith only [e,ha i,hi]
  rw [if_neg i] at e
  by_cases j : x.r < b.r
  · rw [if_pos j] at e
    split at e
    next k => linarith only [e,hb j,hc k]
    linarith only [e,hb j,hi]
  linarith only [row.only_last (le_of_not_gt i) (le_of_not_gt j),lo]

theorem early {M B C : ℝ} (row : Row x a b c)
    (i : x.r < a.r) (ha : a.e ≤ 1)
    (hb : x.r < b.r → b.e ≤ B) (hc : x.r < c.r → c.e ≤ C)
    (e₁ : 2 ≤ M) (e₂ : 3+B ≤ 2*M) (e₃ : 3+C ≤ 2*M) (e₄ : 4+B+C ≤ 3*M) :
    x.e ≤ M := by
  have e := row.balance
  unfold due at e
  rw [if_pos i] at e
  by_cases j : x.r < b.r
  · rw [if_pos j] at e
    split at e
    next k => linarith only [e,ha,hb j,hc k,e₄]
    linarith only [e,ha,hb j,e₂]
  rw [if_neg j] at e
  split at e
  next k => linarith only [e,ha,hc k,e₃]
  linarith only [e,ha,e₁]

end
end Three22

namespace Three22
open Finset Bio.RandomEdgeAUSO SuffixAUSO
noncomputable section

abbrev V := Cube 3
abbrev I := Fin 3

def point (O : AUSO 3) (v : V) : Pt := ⟨idx O v,expSteps O v⟩

theorem arrow (O : AUSO 3) (v : V) (i : I) :
    (point O v).r < (point O (flipAt v i)).r ↔ i ∈ outIdx O v := by
  change idx O v < idx O (flipAt v i) ↔ _
  rw [mem_outIdx_iff]
  constructor
  · intro h
    by_contra he
    have rev : O.orient (flipAt v i) i = true := by
      rw [O.consistent,Bool.eq_false_iff.mpr he]
      rfl
    have b := topoRank_lt_of_orient O rev
    rw [flipAt_involutive] at b
    exact (not_lt_of_gt b) (Nat.lt_of_succ_lt_succ h)
  intro h
  exact Nat.succ_lt_succ (topoRank_lt_of_orient O h)

theorem covers (i j k : I) (ij : i ≠ j) (ik : i ≠ k) (jk : j ≠ k) :
    (univ : Finset I) = {i,j,k} := by
  symm
  apply eq_of_subset_of_card_le (subset_univ _)
  simp [ij,ik,jk,I]

theorem equation (O : AUSO 3) (v : V) (i j k : I) (ij : i ≠ j) (ik : i ≠ k)
    (jk : j ≠ k) (ne : v ≠ globalSink O) :
    Row (point O v) (point O (flipAt v i)) (point O (flipAt v j)) (point O (flipAt v k)) := by
  have hd : (outIdx O v).card ≠ 0 := mt (card_outIdx_eq_zero_iff O v).mp ne
  have all := covers i j k ij ik jk
  constructor
  · obtain ⟨l,hl⟩ := card_pos.mp (Nat.pos_of_ne_zero hd)
    have hh : l ∈ ({i,j,k} : Finset I) := all ▸ mem_univ l
    simp only [mem_insert,mem_singleton] at hh
    rw [arrow,arrow,arrow]
    rcases hh with rfl|rfl|rfl <;> tauto
  · have z : ∑ l : I, due (point O v) (point O (flipAt v l)) = 0 := by
      simp_rw [due,arrow]
      rw [← sum_filter,show (univ.filter (fun l => l ∈ outIdx O v)) = outIdx O v by ext; simp]
      simp only [point]
      rw [sum_sub_distrib,sum_const,nsmul_eq_mul]
      have pos : ((outIdx O v).card:ℝ) ≠ 0 := by exact_mod_cast hd
      rw [expSteps_bellman O hd,add_sub_cancel_left,mul_div_cancel₀ _ pos,sub_self]
    rw [all,sum_insert (by simp [ij,ik]),sum_insert (by simp [jk]),sum_singleton,← add_assoc] at z
    exact z
  intro h₁ h₂
  apply single O v
  have ni := mt (arrow O v i).mpr (not_lt.mpr h₁)
  have nj := mt (arrow O v j).mpr (not_lt.mpr h₂)
  have sub : outIdx O v ⊆ {k} := by
    intro l hl
    have hh : l ∈ ({i,j,k} : Finset I) := all ▸ mem_univ l
    simp only [mem_insert,mem_singleton] at hh
    rcases hh with rfl|rfl|rfl
    · exact (ni hl).elim
    · exact (nj hl).elim
    exact mem_singleton_self _
  have h := card_le_card sub
  rw [card_singleton] at h
  omega

def opposite (v : V) : V := fun i => !(v i)

theorem other (s : V) (i j k : I) (ij : i ≠ j) (ik : i ≠ k) (jk : j ≠ k) :
    flipAt (flipAt s i) j = flipAt (opposite s) k := by
  funext l
  have h : l ∈ ({i,j,k} : Finset I) := by rw [← covers i j k ij ik jk]; exact mem_univ l
  simp only [mem_insert,mem_singleton] at h
  rcases h with rfl|rfl|rfl <;> simp [flipAt,opposite,ij,ik,jk,Ne.symm ij,Ne.symm ik,Ne.symm jk]

theorem far (s : V) (i : I) : flipAt (opposite s) i ≠ s := by
  obtain ⟨j,hj⟩ := exists_ne i
  intro he
  have h := congrFun he j
  rw [flipAt_ne_coord _ hj] at h
  simp [opposite] at h

end
end Three22

namespace Three22
open Finset Bio.RandomEdgeAUSO SuffixAUSO
noncomputable section

def layer1 (O : AUSO 3) (i : I) := point O (flipAt (globalSink O) i)
def layer2 (O : AUSO 3) (i : I) := point O (flipAt (opposite (globalSink O)) i)
def top (O : AUSO 3) := point O (opposite (globalSink O))

theorem sink_angle (O : AUSO 3) (i j k : I) (ij : i ≠ j) (ik : i ≠ k) (jk : j ≠ k) :
    Near (layer1 O i) (layer2 O j) (layer2 O k) := by
  let s := globalSink O
  have ne := flipAt_ne s i
  have e := (equation O (flipAt s i) i k j ik ij jk.symm ne).2
  rw [flipAt_involutive,other s i k j ik ij jk.symm,other s i j k ij ik jk] at e
  have hs : (point O (flipAt s i)).r < (point O s).r := by
    change idx O _ < idx O (globalSink O)
    apply lt_of_le_of_ne
    · rw [idx_last]
      exact (topoRank O _).isLt
    exact fun he => ne (idx_inj O he)
  have stop : expSteps O s = 0 :=
    expSteps_eq_zero_of_card_zero O ((card_outIdx_eq_zero_iff O s).mpr rfl)
  rw [due,if_pos hs,show (point O s).e = 0 from stop,sub_zero] at e
  exact e

theorem far_row (O : AUSO 3) (i j k : I) (ij : i ≠ j) (ik : i ≠ k) (jk : j ≠ k) :
    Row (layer2 O i) (layer1 O j) (layer1 O k) (top O) := by
  let s := globalSink O
  have e := equation O _ k j i jk.symm ik.symm ij.symm (far s i)
  rw [flipAt_involutive,other (opposite s) i k j ik ij jk.symm,
    other (opposite s) i j k ij ik jk,show opposite (opposite s) = s by funext l; simp [opposite]] at e
  exact e

theorem corner_row (O : AUSO 3) (i j k : I) (ij : i ≠ j) (ik : i ≠ k) (jk : j ≠ k) :
    Row (top O) (layer2 O i) (layer2 O j) (layer2 O k) := by
  have ne : opposite (globalSink O) ≠ globalSink O := by
    intro h
    have e := congrFun h 0
    simp [opposite] at e
  exact equation O _ i j k ij ik jk ne

theorem choose_order (f : I → ℕ) :
    ∃ i j k : I, i ≠ j ∧ i ≠ k ∧ j ≠ k ∧ f j ≤ f i ∧ f k ≤ f j := by
  by_cases xy : f 1 ≤ f 0
  · by_cases yz : f 2 ≤ f 1
    · exact ⟨0,1,2,by decide,by decide,by decide,xy,yz⟩
    by_cases xz : f 2 ≤ f 0
    · exact ⟨0,2,1,by decide,by decide,by decide,xz,by omega⟩
    exact ⟨2,0,1,by decide,by decide,by decide,by omega,xy⟩
  by_cases xz : f 2 ≤ f 0
  · exact ⟨1,0,2,by decide,by decide,by decide,by omega,xz⟩
  by_cases yz : f 2 ≤ f 1
  · exact ⟨1,2,0,by decide,by decide,by decide,yz,by omega⟩
  exact ⟨2,1,0,by decide,by decide,by decide,by omega,by omega⟩

end
end Three22

namespace Three22
open Finset Bio.RandomEdgeAUSO SuffixAUSO
noncomputable section

theorem cover (s v : V) : v = s ∨ v = opposite s ∨
    (∃ i : I, v = flipAt s i) ∨ (∃ i : I, v = flipAt (opposite s) i) := by
  have bits (i : I) : v i = s i ∨ v i = !(s i) := by
    cases v i <;> cases s i <;> decide
  have ext (w : V) (a : v 0 = w 0) (b : v 1 = w 1) (c : v 2 = w 2) : v = w := by
    funext i
    fin_cases i
    · exact a
    · exact b
    exact c
  rcases bits 0 with a|a <;> rcases bits 1 with b|b <;> rcases bits 2 with c|c
  · exact Or.inl (ext _ a b c)
  · right; right; left; use 2
    apply ext <;> simp [flipAt,a,b,c]
  · right; right; left; use 1
    apply ext <;> simp [flipAt,a,b,c]
  · right; right; right; use 0
    apply ext <;> simp [flipAt,opposite,a,b,c]
  · right; right; left; use 0
    apply ext <;> simp [flipAt,a,b,c]
  · right; right; right; use 1
    apply ext <;> simp [flipAt,opposite,a,b,c]
  · right; right; right; use 2
    apply ext <;> simp [flipAt,opposite,a,b,c]
  exact Or.inr (Or.inl (ext _ a b c))

end
end Three22

namespace Three22
open Finset Bio.RandomEdgeAUSO SuffixAUSO
noncomputable section

/-- The vertices x,y,z at distance two from the sink are in decreasing
rank order. The sink's neighbors a,b,c touch the pairs xy,xz,yz. The
opposite vertex u is adjacent to x,y,z. -/
theorem three_rows {x y z a b c u : Pt} (xy : y.r ≤ x.r) (yz : z.r ≤ y.r)
    (ha : Near a x y) (hb : Near b x z) (hc : Near c y z)
    (rx : Row x a b u) (ry : Row y a c u) (rz : Row z b c u) (ru : Row u x y z) :
    x.e ≤ 15/4 ∧ y.e ≤ 15/4 ∧ z.e ≤ 15/4 ∧ a.e ≤ 15/4 ∧
    b.e ≤ 15/4 ∧ c.e ≤ 15/4 ∧ u.e ≤ 15/4 := by
  have ux : u.r < x.r := by have := ru.live; omega
  have x2 : x.e ≤ 2 := by
    have h := cap (M := 1) rx (fun p => old ha p xy)
      (fun p => old hb p (yz.trans xy)) (fun _ => by omega)
    linarith only [h]
  have a2 := fun p => middle ha p x2
  have b2 := fun p => middle hb p x2
  have c1 := fun p => old hc p yz
  have uy (p : y.r < u.r) : u.e ≤ 3 := by
    have h := cap (M := 2) ru (fun _ => x2) (fun _ => by omega) (fun _ => by omega)
    linarith only [h]
  have y35 : y.e ≤ 7/2 := by
    have t := third (M := 2) ry (by norm_num) (by norm_num) a2
      (fun p => by linarith only [c1 p]) uy
    linarith only [t]
  have y3 (p : u.r ≤ y.r) : y.e ≤ 3 := by
    have h := cap (M := 2) ry a2 (fun q => by linarith only [c1 q]) (fun _ => by omega)
    linarith only [h]
  have u35 (p : z.r < u.r) : u.e ≤ 7/2 := by
    have e := ru.balance
    unfold due at e
    rw [if_pos ux,if_neg (not_lt_of_gt p)] at e
    split at e
    next q => linarith only [e,x2,y3 q.le]
    linarith only [e,x2]
  suffices both : z.e ≤ 15/4 ∧ (u.r ≤ z.r → y.e + z.e ≤ 25/4) by
    have hx : x.e ≤ 15/4 := by linarith only [x2]
    have hy : y.e ≤ 15/4 := by linarith only [y35]
    refine ⟨hx,hy,both.1,near_bound ha hx hy,near_bound hb hx both.1,
      near_bound hc hy both.1,?_⟩
    by_cases p : z.r < u.r
    · linarith only [u35 p]
    have e := ru.balance
    unfold due at e
    rw [if_pos ux] at e
    by_cases q : u.r < z.r
    · rw [if_pos q,if_pos (q.trans_le yz)] at e
      linarith only [e,x2,both.2 q.le]
    rw [if_neg q] at e
    split at e
    next g => linarith only [e,x2,y3 g.le]
    linarith only [e,x2]
  -- At least one of a,b follows x and hence goes directly to the sink.
  by_cases p : x.r < b.r
  · have zb := (yz.trans xy).trans_lt p
    have b1 := old hb p (yz.trans xy)
    constructor
    · exact early (M := 15/4) (B := 11/4) (C := 7/2) rz zb b1
        (fun q => by linarith only [lower_side hc q y35 (by norm_num)]) u35
        (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    intro q
    have z3 := early (M := 3) (B := 11/4) (C := 0) rz zb b1
      (fun g => by linarith only [lower_side hc g y35 (by norm_num)]) (fun _ => by omega)
      (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    linarith only [y3 (q.trans yz),z3]
  have xa : x.r < a.r := by have := rx.live; omega
  have a1 := old ha xa xy
  have bound := early (M := 3) (B := 1) (C := 3) ry (xy.trans_lt xa) a1 c1 uy
    (by norm_num) (by norm_num) (by norm_num) (by norm_num)
  have y2 (p : u.r ≤ y.r) : y.e ≤ 2 := by
    have h := cap (M := 1) ry (fun _ => a1) c1 (fun _ => by omega)
    linarith only [h]
  have uz (q : z.r < u.r) : u.e ≤ 3 := by
    have h := cap (M := 2) ru (fun _ => x2) (fun g => y2 g.le) (fun _ => by omega)
    linarith only [h]
  have zmax : z.e ≤ 15/4 := by
    have h := third (M := 5/2) rz (by norm_num) (by norm_num)
      (fun q => by linarith only [b2 q])
      (fun q => by linarith only [lower_side hc q bound (by norm_num)]) uz
    linarith only [h]
  exact ⟨zmax,fun g => by linarith only [zmax,y2 (g.trans yz)]⟩

theorem three (O : AUSO 3) (v : V) : expSteps O v ≤ 15/4 := by
  obtain ⟨i,j,k,ij,ik,jk,xy,yz⟩ := choose_order (fun i => (layer2 O i).r)
  have ah := sink_angle O k i j ik.symm jk.symm ij
  have bh := sink_angle O j i k ij.symm jk ik
  have ch := sink_angle O i j k ij ik jk
  obtain ⟨x,y,z,a,b,c,u⟩ := three_rows xy yz ah bh ch
    (far_row O i k j ik ij jk.symm) (far_row O j k i jk ij.symm ik.symm)
    (far_row O k j i jk.symm ik.symm ij.symm) (corner_row O i j k ij ik jk)
  have labels (l : I) : l = i ∨ l = j ∨ l = k := by
    have h : l ∈ ({i,j,k} : Finset I) := by rw [← covers i j k ij ik jk]; exact mem_univ l
    simpa only [mem_insert,mem_singleton] using h
  rcases cover (globalSink O) v with rfl|rfl|⟨l,rfl⟩|⟨l,rfl⟩
  · rw [expSteps_eq_zero_of_card_zero O ((card_outIdx_eq_zero_iff O _).mpr rfl)]
    norm_num
  · exact u
  · rcases labels l with rfl|rfl|rfl
    · exact c
    · exact b
    exact a
  rcases labels l with rfl|rfl|rfl
  · exact x
  · exact y
  exact z

/-- A degree-one vertex must enter the opposite three-dimensional facet. -/
theorem first_four (O : AUSO 4) (v : Cube 4) (h : (outIdx O v).card = 1) :
    expSteps O v ≤ 19/4 := by
  obtain ⟨P,u,e⟩ := FacetWalk.reduce (n := 3) O v h
  linarith only [three P u,e]

end
end Three22

#print axioms Three22.square
#print axioms Three22.three
#print axioms Three22.first_four

namespace Range1588
open Bio.RandomEdgeAUSO Real SuffixAUSO

theorem growth (n : ℕ) (hn : 11 ≤ n) :
    log 2 * exp 2 / 5 * ((n:ℝ)+199/200) * (5/4:ℝ)^n ≤ (1588/1000:ℝ)^n := by
  induction n,hn using Nat.le_induction with
  | base =>
    have h2 : log 2 ≤ 7/10 := by linarith only [log_two_lt_d9]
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
    have a : ((n:ℝ)+1+199/200)*(5/4) ≤ ((n:ℝ)+199/200)*(1588/1000) := by
      linarith only [nh]
    linarith only [mul_le_mul_of_nonneg_left a
      (show (0:ℝ) ≤ log 2 * exp 2 / 5 * (5/4:ℝ)^n by positivity)]


theorem outside {n : ℕ} (O : AUSO n) (x : Cube n) (r : n ≤ 4 ∨ 11 ≤ n) :
    expSteps O x ≤ (1588/1000:ℝ)^n := by
  rcases r with h|h
  · interval_cases n
    · exact (expSteps_le_pow_sub_one O x).trans (by norm_num)
    · exact (expSteps_le_pow_sub_one O x).trans (by norm_num)
    · exact (Three22.square O x).trans (by norm_num)
    · exact (Three22.three O x).trans (by norm_num)
    exact (FourFine22.four O x Three22.three).trans (by norm_num)
  exact (TiltNumbers.all_dimensions O x).trans (growth n h)

theorem reduce
    (finite : ∀ m : ℕ, 5 ≤ m → m ≤ 10 → ∀ (P : AUSO m) (v : Cube m),
      expSteps P v ≤ (1588/1000:ℝ)^m)
    {n : ℕ} (O : AUSO n) (x : Cube n) : expSteps O x ≤ (1588/1000:ℝ)^n := by
  by_cases h : n ≤ 4 ∨ 11 ≤ n
  · exact outside O x h
  exact finite n (by omega) (by omega) O x

end Range1588

#print axioms Range1588.outside
#print axioms Range1588.reduce


namespace Stages22
open Finset Real SuffixAUSO Bio.RandomEdgeAUSO ReverseOrder SiblingWalk BlockBudget Nested159
noncomputable section
variable {n : ℕ}

theorem combine
    (five : Five22.checkTable 9994 Five22.build = true)
    (middle : ∀ m : ℕ, 6 ≤ m → m ≤ 10 → ∀ Q : AUSO m, ∃ P J A, Data Q P J A)
    (O : AUSO n) (x : Cube n) : expSteps O x ≤ (1588/1000:ℝ)^n := by
  refine Range1588.reduce ?_ O x
  intro m hl hu Q u
  by_cases hm : m = 5
  · subst m
    exact ((Five22.five five Q u).1).trans (by norm_num)
  obtain ⟨_,_,_,z⟩ := middle m (by omega) hu Q
  refine (certificate z (by omega) hu u).trans (pow_le_pow_left₀ ?_ ?_ _)
  · unfold base; split_ifs <;> norm_num
  · unfold base; split_ifs <;> norm_num

theorem after_eleven (n : ℕ) (hn : 11 ≤ n) :
    1 + log 2 * exp 2 / 5 * ((n:ℝ)+199/200) * (5/4:ℝ)^n ≤ (1514/1000:ℝ)^(n+1) := by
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
    have en : (11:ℝ) ≤ n := by exact_mod_cast hn
    rw [pow_succ (5/4:ℝ),pow_succ (1514/1000:ℝ) (n+1)]
    refine le_trans ?_ (mul_le_mul_of_nonneg_right ih (by norm_num))
    push_cast
    have a : ((n:ℝ)+1+199/200)*(5/4) ≤ ((n:ℝ)+199/200)*(1514/1000) := by
      linarith only [en]
    linarith only [mul_le_mul_of_nonneg_left a
      (show (0:ℝ) ≤ log 2 * exp 2 / 5 * (5/4:ℝ)^n by positivity)]

/-- The first move is forced. In the remaining facet use the sharper
bounds in dimensions nine and ten before entering the asymptotic range. -/
theorem one
    (five : Five22.checkTable 9994 Five22.build = true)
    (middle : ∀ m : ℕ, 6 ≤ m → m ≤ 10 → ∀ Q : AUSO m, ∃ P J A, Data Q P J A)
    (O : AUSO n) (x : Cube n) (h : (outIdx O x).card = 1) :
    expSteps O x ≤ (1514/1000:ℝ)^n := by
  cases n with
  | zero =>
    have hu := (Finset.card_le_univ (outIdx O x)).trans_eq (Fintype.card_fin 0)
    omega
  | succ n =>
    obtain ⟨P,v,e⟩ := FacetWalk.reduce O x h
    rw [e]
    by_cases hl : n ≤ 1
    · refine (add_le_add (le_refl (1:ℝ)) (expSteps_le_pow_sub_one P v)).trans ?_
      interval_cases n <;> norm_num
    by_cases ht : n = 2
    · subst n
      exact (add_le_add (le_refl (1:ℝ)) (Three22.square P v)).trans (by norm_num)
    by_cases hm : n ≤ 5
    · have low : 3 ≤ n := by omega
      refine (add_le_add (le_refl (1:ℝ)) (combine five middle P v)).trans ?_
      interval_cases n <;> norm_num
    by_cases hu : n ≤ 10
    · have lo : 6 ≤ n := by omega
      obtain ⟨_,_,_,z⟩ := middle n lo hu P
      refine (add_le_add (le_refl (1:ℝ)) (certificate z lo hu v)).trans ?_
      interval_cases n <;> norm_num [base]
    exact (add_le_add (le_refl (1:ℝ)) (TiltNumbers.all_dimensions P v)).trans
      (after_eleven n (by omega))

end
end Stages22

#print axioms Stages22.combine
#print axioms Stages22.one
```

### Exact maxima in two small cases

The three-cube bound is attained. Number the vertices by the sum of their bit values 1, 2 and 4. Direct each edge toward the earlier vertex in

    0, 1, 5, 7, 3, 2, 6, 4.

The rank increases along each edge. The kernel checks the unique sink condition for every face. From 6 the two choices are 7 and 2, with expectations 3 and 5/2. Thus the mean from 6 is 1 + (3 + 5/2)/2 = 15/4. Together with `Three22.three`, this proves the exact maximum. The degree-one correspondence `FacetWalk.spectrum` then realizes 19/4 in dimension four and the reduction proves the matching upper bound for that class.

In particular, if E ≤ c^n is required for all n with no prefactor, even restricting the start to degree two forces c³ ≥ 15/4 and c > 1.5536. This small example gives no asymptotic lower bound. Build `Sharp22.lean` after `Finish22.lean`. The three statements `sharp_three`, `sharp_forced` and `floor_base` are unconditional.

### Sharp22.lean

```lean
import Finish22

namespace SharpThree22
open Bio.RandomEdgeAUSO SuffixAUSO
def vertex (n : ℕ) : Cube 3 := fun i => n.testBit i.val
def height (v : Cube 3) : ℕ :=
  if v 2 then (if v 1 then (if v 0 then 4 else 1) else (if v 0 then 5 else 0))
  else if v 1 then (if v 0 then 3 else 2) else (if v 0 then 6 else 7)

def edge (v : Cube 3) (i : Fin 3) := decide (height v < height (flipAt v i))

set_option maxHeartbeats 5000000 in
def exampleCube : AUSO 3 where
  orient := edge
  consistent := by decide +kernel
  rank := height
  rank_lt := by decide +kernel
  rank_mono := fun _ _ h => of_decide_eq_true h
  face_unique_sink := by
    simp only [ExistsUnique,IsSinkIn]
    decide +kernel

theorem attained : expSteps exampleCube (vertex 6) = 15/4 := by
  have h0 : expSteps exampleCube (vertex 0) = 0 :=
    expSteps_eq_zero_of_card_zero exampleCube (by decide +kernel)
  have h1 : expSteps exampleCube (vertex 1) = 1 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 1) = {0} by decide +kernel]
    norm_num [show flipAt (vertex 1) 0 = vertex 0 by decide +kernel,h0]
  have h5 : expSteps exampleCube (vertex 5) = 2 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 5) = {2} by decide +kernel]
    norm_num [show flipAt (vertex 5) 2 = vertex 1 by decide +kernel,h1]
  have h7 : expSteps exampleCube (vertex 7) = 3 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 7) = {1} by decide +kernel]
    norm_num [show flipAt (vertex 7) 1 = vertex 5 by decide +kernel,h5]
  have h3 : expSteps exampleCube (vertex 3) = 3 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 3) = {1,2} by decide +kernel]
    norm_num [show (1 : Fin 3) ≠ 2 by decide,show flipAt (vertex 3) 1 = vertex 1 by decide +kernel,
      show flipAt (vertex 3) 2 = vertex 7 by decide +kernel,h1,h7]
  have h2 : expSteps exampleCube (vertex 2) = 5/2 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 2) = {0,1} by decide +kernel]
    norm_num [show flipAt (vertex 2) 0 = vertex 3 by decide +kernel,
      show flipAt (vertex 2) 1 = vertex 0 by decide +kernel,h3,h0]
  have h6 : expSteps exampleCube (vertex 6) = 15/4 := by
    rw [expSteps_bellman exampleCube (by decide +kernel),
      show outIdx exampleCube (vertex 6) = {0,2} by decide +kernel]
    norm_num [show (0 : Fin 3) ≠ 2 by decide,show flipAt (vertex 6) 0 = vertex 7 by decide +kernel,
      show flipAt (vertex 6) 2 = vertex 2 by decide +kernel,h7,h2]
  exact h6

theorem sharp_three :
    (∀ (O : AUSO 3) (v : Cube 3), expSteps O v ≤ 15/4) ∧
      ∃ (O : AUSO 3) (v : Cube 3), (outIdx O v).card = 2 ∧ expSteps O v = 15/4 :=
  ⟨Three22.three,exampleCube,vertex 6,by decide +kernel,attained⟩

theorem sharp_forced :
    (∀ (O : AUSO 4) (v : Cube 4), (outIdx O v).card = 1 → expSteps O v ≤ 19/4) ∧
      ∃ (O : AUSO 4) (v : Cube 4), (outIdx O v).card = 1 ∧ expSteps O v = 19/4 := by
  refine ⟨Three22.first_four,(FacetWalk.spectrum 3 (19/4)).mpr ?_⟩
  exact ⟨exampleCube,vertex 6,by rw [attained]; norm_num⟩

/-- Any uniform exponential bound without a prefactor must have
a base strictly larger than 1.5536, even restricted to degree two. -/
theorem floor_base (c : ℝ) (h : ∀ (n : ℕ) (O : AUSO n) (v : Cube n),
    (outIdx O v).card = 2 → expSteps O v ≤ c^n) : 15536/10000 < c := by
  have u := h 3 exampleCube (vertex 6) (by decide +kernel)
  rw [attained] at u
  by_contra! le
  have lower : 0 ≤ c := by
    by_contra! neg
    have z := mul_nonpos_of_nonneg_of_nonpos (sq_nonneg c) neg.le
    linarith only [z,u]
  have upper := pow_le_pow_left₀ lower le 3
  linarith only [u,upper]

end SharpThree22

#print axioms SharpThree22.attained

#print axioms SharpThree22.sharp_three
#print axioms SharpThree22.sharp_forced
#print axioms SharpThree22.floor_base
```
