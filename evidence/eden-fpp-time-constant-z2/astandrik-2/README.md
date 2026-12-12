# Two retained sites behind the front in exponential first-passage percolation

For independent mean-one exponential passage times on the undirected nearest-neighbor bonds of the square lattice, I obtain

    μ(e₁) ≤ 43642235 / 100000000 = 0.43642235.

This is an upper bound for the almost sure limit of T(0,(n,0))/n. The lower endpoint 0.30 in the claim is inherited from [Alm and Parviainen, 2002](https://doi.org/10.1017/S0963548302005266), [article II, Table 4](https://www2.math.uu.se/~robert/completelic.pdf#page=30), which reports 0.300282. This computation concerns the upper endpoint only.

I build on the [twelve-row comparison of @lucasfreund2-cmd, PR 375](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/375) and the [single conditional site of @aaroncaoyiran258, desk 4748](https://github.com/aaroncaoyiran258/left-to-solve-biology/tree/2c8ad4522b14b58f39098dc1049a41a8d52e6a18/evidence/eden-fpp-time-constant-z2/aaroncaoyiran258-1), [revised in 4798](https://github.com/aaroncaoyiran258/left-to-solve-biology/tree/13d5a5c603026f62309b638170feb182bed77539/evidence/eden-fpp-time-constant-z2/aaroncaoyiran258-2). The previous conditional comparison gives 0.43684855.

I retain an extra backing site at certain flanks with two or more leaders. On this enlarged state space I track two further sites together, including the possibility of reaching one from the other. A compact encoding needs only one 32-bit word per active target slot. I also give a finite-distance bound using individual arrow times.

## Realizing the labels in the plane

Use independent rate-one Poisson clocks on both directions of every bond. A ring out of a reached vertex can reach its neighbor. At each boundary bond exactly one direction matters, so the active outward waiting times are independent exponentials. The reached set has the undirected exponential first-passage law. After k vertices have been reached its birth rate is at most 4k, ruling out explosion.

Our process selects just some of these arrows. Let X be its rightmost column. A pair (lag i, row j) records an actual reached representative at column X−i and row residue j modulo 12, up to a common rotation and reflection. Distinct labels are distinct vertices. A selected vertical arrow always moves to the physical neighbor of its source, including across the seam of the residue labels. Its endpoint need not be near other rows' representatives. We retain it even if the full process reached it earlier. All our arrows have distinct source-direction pairs. By the strong Markov property they have fresh independent residual waiting times. This justifies using a cyclic representation while walking on the plane.

Begin at the origin and use four east arrows along its row, retaining all five sites. Every leader (a row represented at lag 0) has an east arrow advancing X by one. On an advance all existing lags increase by one and the advancing row is rotated to row zero. Any other retained arrival is internal. It preserves X. No decision uses future arrows.

## Ordinary states

Each nonempty row keeps its minimum lag. Empty rows have infinite minimum. The table specifies the ordinary records. Additional optional sites are kept only when available. A backed leader has lag 1 as well as lag 0.

| Phase | Minima | Largest lag | Additional records |
| --- | --- | ---: | --- |
| G | One leader and no row starting at 1 | 4 | Leader lags 1 and 2, also lag 3 if one neighbor starts at 2 and the other beyond 3, or lags 3 and 4 if one starts at 3 and the other is empty. A neighbor starting at 2 may keep lag 3 if its outer neighbor starts beyond 3. |
| O | One leader and some row starting at 1 | 3 | Leader lag 1, also lag 2 if one neighbor starts at 1 and the other beyond 2. A row starting at 1 can keep lag 2 when either neighbor starts beyond 2. |
| T | Two leaders | 3 | Each leader keeps lag 1 when present. It may keep lag 2 if it lacks lag 1 or if adjacent to the other leader with its outside neighbor beyond 2. Follows the flank rule below. |
| M | At least three leaders | 2 | Each leader keeps lag 1 when present. Follows the flank rule below. |

For a nonempty row with minimum i let j be the least of the two neighboring minima and the phase limit. If i < j, restore every lag from i through j. Denote the entire ordinary set after restoration, including the flank rule, by R.

**Flank rule.** In T consider four consecutive rows A, B, F, E in either order, with A and B leaders, F starting at 1 and E starting at 3 or empty. In M require B a leader, F starting at 1 and E empty, without a test on A. Keep lag 2 of F. If B is backed, store a bit for whether the site is present, and admit arrows to fill it if absent. If B is unbacked its presence can be inferred.

If the configuration first arises because B becomes an unbacked leader, B previously had minimum at least 2. F already started at 1 and E was still beyond 2. Thus the old run in F included lag 2. If F first acquires lag 1 and neither neighbor has lag 1, its ordinary source must be lag 2 in F. Otherwise the site persists. The exact test below is decisive even for arrows from the two extra sites or a change of phase.

**Inductive check.** The seed decodes to precisely the five stated sites. The function `allowed_sites` lists absent sites at smaller lags than the current minimum within the phase limit and refillable backing positions. These are disjoint from R. For each ordinary target with a positive rate in any condition, including an advance, let Y be R with the new arrival, in the coordinates after any shift and rotation. The program encodes Y as a destination word t, restores its ordinary set, and checks R(t) ⊆ Y before any reanchoring. It neither relies on an extra representative to reconstruct a mandatory bit nor assumes any unrecorded site has been reached. Thus even a candidate word that cannot arise from the seed is harmless. Only closure of the realized paths is needed.


## Removing impossible pairs

Here "outside" means the two neighbors just outside a consecutive pair. The following restrictions reduce the number of ordinary words enough that even a transition granting *both* extra positions can be represented in a 32-bit entry.

* **O.** Two consecutive minima at most 1 with outside minima greater than 2 must have lag 2 in at least one of the two rows. This includes pairs of lag-one rows away from the leader.
* **G.** If the leader and a neighboring minimum 2 have outside minima greater than 3, at least one of them must have lag 3.
* **T.** Consider adjacent leaders. If one lacks lag 1 and the other has an outside neighbor beyond 2, the latter leader must have lag 2. If both have lag 1 and both outside neighbors are beyond 2, at least one of the leaders must have lag 2.

These restrictions follow the way runs are created. Every connected run of leaders contains a backed leader. A leader created without a lag-one predecessor can only come from a neighboring leader. Every new advance starts with a backed leader. An advance from T or M that produces the isolated O pair shifts a two-leader run by one lag. At least one of those leaders supplies the required site. If one member of the O pair first reaches lag 1 internally, the other already had both neighbors at lag at least 2 and carried lag 2. In a transition from G the original leader always carries lag 2.

An advance from O to G shifts this same rule by one. If the neighbor of the G leader first reaches lag 2 internally, the leader already had lag 3 by restoration. For T, a newly unbacked second leader previously started at lag at least 2, so the first leader with a sufficiently distant outside neighbor already held lag 2. If the second leader was backed at creation, the O pair rule applies. Filling the lag-one site of a previously unbacked leader preserves the other leader's required site. Within each phase the row minima cannot increase, so the outside tests also held before the move wherever the relevant pair already existed.

The implementation does not require the converse that all remaining words are reachable. It tests that the seed is in the enumeration, that every effective destination round-trips through its address and has a stored symmetry witness, and that every lift is physically supported, including on extra-only arrows. This finite closure check is sufficient even if the filtering rules are incomplete.

## Two extra positions

For each canonical word take up to two positions that are absent from R, within the cutoff, outside the ordinary target set and adjacent to some ordinary target. Missing lag-zero positions are always ordinary targets. The heuristic score for a site of lag i, with a neighbors in R and u neighbors in the ordinary target set, is

    12(5−i) + 3a + 2u − 6 · 1{the row is a leader}.

Choose the two highest scores, breaking ties by smaller lag then row. This choice is deterministic and needs no claim of optimality. For a state s, let j in {0,1,2,3} record which of these positions have certified physical representatives. Bits 1 and 2 mean the first and the second positions. A nonexistent position is inert. Its bit starts clear and can never be set.

The same graph of ordinary targets serves all four conditions. In addition to ordinary arrows, we may fill either missing position from any adjacent ordinary source. If exactly one position is present and the two positions are adjacent, that one supplies one further arrow into the missing position. Each present position also contributes a unit arrow to each adjacent ordinary target. It cannot itself advance. All of these statements refer to the outgoing arrows of distinct representatives, so there is no assumption that two different incoming arrows have the same physical endpoint.

### Relabelling

The lookup in `enumerate_phase` tries reflections and allowable rotations of a word. It stores both the canonical state index and the map sending canonical row i to ε(i−j) modulo 12. An anchor is a backed leader. In G and O it is unique. In T either backed leader can serve. M with an explicit flank bit uses the orientation starting with the consecutive digits 4,5,0 for a backed leader, a marked flank and an empty row. If there are several such triples any one will do. In M the preliminary reanchoring of the destination must also be inverted, sending row i to anchor + sign·i. Both positions use the **same** map. This avoids silently making a different choice when several heuristic scores tie. Multiple witnesses for a symmetric word are harmless. Each is a physical relabelling of its ordinary set.

After an advance by row j, the old extra position (i,r) has coordinates (i+1,r−j). For an internal arrival its coordinates do not change. The two destination positions are mapped back to this frame as above. If a desired position belongs to Y its bit can be given regardless of the incoming condition. Otherwise it can copy the source bit whose position maps exactly to it. Otherwise it is absent. If both are given, both bits are set. Dropping available sites is always allowed. The code checks the two requested positions are outside the restored ordinary set. By induction on selected events, every bit used on a realized path is supported by a physical vertex.

### Encoding

Each output bit has four possible origins (absent, given, copy bit 1, copy bit 2). The two distinct positions cannot both copy the same source. Thus 16−2 = 14 transfer patterns suffice, including the case in which both are given. For each source word, a target slot specifies one arrival label or one advancing row. Each active slot has r ordinary arrows and zero or one arrow from each extra position, with combined multiplicity between 1 and 4. Distinct slots may have the same canonical destination and are counted separately. This yields 4+4+4+3 = 15 multiplicity patterns. The code stores

    210 · destination index + pattern number

for all conditions at once. The two tables `FLAGS` and `RATES` decode each entry for each source condition. If a destination is accessible only through a currently absent site, its rate for this condition is zero.

## Integer certificate

A sweep takes old integer prices V to new integer prices W with scale S = 10⁸. Write a,b for the numbers of ordinary arrows into the first and second extra positions, u,w for the numbers of exits from them into ordinary targets, and χ in {0,1} for their adjacency. Let d be the sum of ordinary rates, including at least one advance. Put

    Pⱼ = S + Σₑ rate(e,j) C(e,j),

where C uses the flag pattern above. It is the old V at an advance and the new W at any other ordinary arrival. All divisions below are rounded up.

    W₃ = ceil(P₃ / (d+u+w))
    W₁ = ceil((P₁ + (b+χ)W₃) / (d+u+b+χ))
    W₂ = ceil((P₂ + (a+χ)W₃) / (d+w+a+χ))
    W₀ = ceil((P₀ + aW₁ + bW₂) / (d+a+b)).

The denominators are the numbers of available distinct arrows. Among k arrows the next one is uniform and takes mean time 1/k. Between ordinary arrivals there are at most two fills, and a fill increases the set of occupied bits. The phases are processed M,T,O,G, in descending rank within a phase. For every ordinary arrival the code checks that the destination is strictly before the current batch if internal and in the current or a later batch on advancement. All four columns are read before any are replaced. This permits evaluation in one array.

In particular, given any starting state s, let Y₁ be the waiting time for the next advance and t the next state, including the two bits. Induction over the internal order and the three possible numbers of missing bits gives

    E[S Y₁ + V(t) | s] ≤ W(s).

Write B = maxₛ (W(s)−V(s)) over the four copies of every word. Summing the conditional inequalities gives an expected cost at most (nB + max V − min V)/S for n advances.

### Preparing V

Only the last sweep is the certificate. No convergence or spectral estimate is assumed. The first sweeps choose V using a common shift and occasional corrections. On a corrected sweep let g be the first entry of the new table. In O and G add

    ceil(k(W₀(s) − g − V₀(s))/2)

to all four shifted entries, with k given by four repetitions of (0,1,3) followed by three zeros. Zero means no correction. These changes are delayed until the whole sweep is finished. We reset M and T on such a sweep. Every advance lands in O or G. After T, no remaining batch reads M, which is checked from the actual destinations. Hence, during preparation, we can use the space previously occupied by M for the correction. The final three sweeps are ordinary, with only a common shift after each. On the last sweep B and the ranges below are taken before shifting.


## From the restricted process to the axial constant

Run a block of four initial east arrows and n further advances from a single reached site. The block ends at a reached site at horizontal displacement n+4. The number of selected arrows in a block is deterministically bounded, since internal ordinary destinations strictly decrease in batch order and at most two fills precede each ordinary arrival. In particular its vertical displacement is bounded in absolute value by some Hₙ.

Restart at the last site and independently reflect the whole policy vertically with probability one half in each block. Translation invariance and fresh clocks imply independent, mean-zero vertical displacements. The expected absolute displacement after k blocks is at most Hₙ√k. Follow fresh vertical arrows back to row zero. Consequently,

    E T(0,(k(n+4),0)) ≤ k [4+(nB+max V−min V)/S] + Hₙ√k.

Divide by k(n+4). With n fixed, send k to infinity and apply Fatou's lemma to the nonnegative passage times with their known almost sure axial limit. Then let n grow to get μ(e₁) ≤ B/S. This argument uses the plane throughout.

## A sharper upper tail at finite distance

Here Tₙ denotes the first arrival **anywhere on the vertical line** x=n. This part is supplemental. It uses the same discrete certificate and no mixing assumption. Define

    b = B/S,
    D = (max W − min W)/S,
    L = (max W − min_{O,G} W)/S,
    K = max(1, D, L+b).

In the last sweep the minimum, maximum and minimum over O and G are respectively 43642179, 131949445 and 78951035. Thus D = 0.88307266 and L = 0.52998410. For n ≥ 4 put

    mₙ = 4p + L + (n−4)b,             p = 65/81,
    Cₙ = 4p(1−p/2) + L²/2 + (n−4)b(L+b/2).

The finite-distance conclusions are

    E Tₙ ≤ mₙ,
    P(Tₙ ≥ mₙ + 2√(Cₙ x) + Kx) ≤ exp(−x)       (x > 0).

For example, at one million columns the probability of arriving at or after 439230 is at most exp(−6) < 1/400. This improves the upper threshold in [PR 398](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/398), using both the tighter certificate and an exponential comparison at an individual arrow.

**Exponential comparison.** Let h(s) = (W(s)−min W)/S. At a state s, write d for the total outgoing rate in the selected condition, counting fills. Let Aₑ be the indicator of an advance, and tₑ the state at the head of arrow e. Combining the rounded prices with W−V ≤ B on advances gives

    1 + Σₑ [ h(tₑ) − b Aₑ ] ≤ d h(s).

Fix 0 < λ < 1/K. Put ψ(s) = 1 − λ(D−h(s)) and ρ = 1 − λb/(1−λL). Both are positive. All advances end in O or G, so ψ(tₑ) ≥ 1−λL on an advance. Expanding the preceding inequality gives

    Σₑ ρ^(Aₑ) ψ(tₑ) ≤ d ψ(s) − λ ≤ (d−λ) ψ(s).

Indeed the factor ρ subtracts at least λb for each advance and ψ(s) ≤ 1. The waiting time until the next event is exponential of rate d and independent of the winning arrow. Each arrow contributes its tilted value divided by d−λ. Iterating to r advances therefore bounds the expectation of exp(λ·elapsed time) times ρʳ and the terminal ψ by the initial ψ. The internal order makes this a finite induction at fixed r. The terminal ψ is at least 1−λL, including for r=0 because the seed is in G. The initial ψ is at most 1.

**Getting started.** For the four initial steps, one may keep the same five vertices and change how each next one is reached. Starting afresh after each step, race the paths east, north-east-south, and south-east-north, where each word denotes a sequence of unit moves. These paths to the same neighbor are edge-disjoint. The time U of their first success has survival function

    P(U>t) = exp(−3t)(1+t+t²/2)².

Integration gives E U = 65/81 = p. The always available direct arrow bounds the conditional residual expectation by 1. Integrating E[(U−t)₊] ≤ P(U>t) against t^(j−2)/(j−2)! for j≥2 shows E[Uʲ]/j! ≤ E[U^(j−1)]/(j−1)!. Thus E exp(λU) ≤ 1+pλ/(1−λ). Intermediate sites on the racing paths may be forgotten. The successive trials and the rest of the restricted process use fresh clocks.

Combining the two comparisons,

    E exp(λTₙ) ≤ [(1−(1−p)λ)/(1−λ)]⁴ · (1−λL)⁻¹
                 · [(1−λL)/(1−λ(L+b))]^(n−4).

For 0 ≤ a ≤ z ≤ K the coefficient of λʲ in log((1−aλ)/(1−zλ)) is the integral of t^(j−1) from a to z. For j≥2 it is at most K^(j−2)(z²−a²)/2. The linear coefficient gives mₙ. The remaining terms give log E exp(λ(Tₙ−mₙ)) ≤ Cₙ λ²/(1−Kλ). Use the derivative at 0 for the mean and Markov's inequality at λ = √x/(√Cₙ+K√x) for the tail. The example uses only rational arithmetic by testing 439230 > mₙ+6K and (439230−mₙ−6K)² ≥ 24 Cₙ. The first 16 terms in the series for exp(6) exceed 400.


## Bounds on integer sizes

The six-bit row masks include the temporary shift of a lag-four site to lag five. The four raw address counts for G, O, T and M are respectively

    35·4⁹,    5¹¹ + 8·5⁹,    9·4¹⁰ + 2·26·58·4⁶,    5¹¹ + 6⁹.

The adjacent T triples have 58 choices, 26 of them with a backed anchor. The two orientations are distinguished. A marked M word starts with 4,5,0 after reanchoring, leaving nine base-six digits. Direct address round trips are checked. The coefficient arrays, all address calculations and the sparse-table ranks fit signed 32 bits. The largest symmetry code is 23, placed above 25 index bits. Small digits, masks, ranks per row, heuristic scores, auxiliary position labels and multiplicities used in signed 8-bit arrays have magnitude below 128. Total ranks are summed in a wider type. A target word is at most 210·18335325−1 = 3850418249, within unsigned 32 bits. Its decoded flat index is at most 4·18335325−1.

Every batch contains at most 24,000 states and each of them has at most 72 possible target slots before discarding zero-rate slots. Batch sums and offsets fit signed 32 bits. The entry and exit counts per extra site are at most four, χ is a bit and their combined record uses 13 bits. The ordinary rate is in [1,96], with the observed maximum 46. The total rate in a condition is at most 105.

Table entries are verified within [−2S,2S]. Each slot multiplies a price by at most four before the reduction, so the signed 32-bit products have magnitude at most 8S. Sums and numerators are signed 64-bit. Before rounding each conditional average is bounded by the largest magnitude of any price read plus S divided by its denominator. More directly, W₃ is bounded by 3S and the corresponding numerator for W₁ or W₂ is bounded by S + 2S(d+u) + 3S(b+χ) or its other-site counterpart. Since d≥1 the rounded result still has magnitude at most 3S. The same argument applies to W₀. Thus all numerators including rounding are smaller than 240S in magnitude. The division (q+l−1)//l is the upward integer quotient for either sign of q and l>0.

A preparation residual has magnitude at most 6S. The scaled correction is computed in signed 64 bits. Even before the next range assertion the resulting value has magnitude at most 4S+9S, within signed 32 bits. At width twelve the old M storage provides 14,429,476 signed cells for 8,748,756 residuals. The program uses a separate temporary array on small widths.

## Reproduction and scope

Run `python3 -I run.py` with NumPy 2.2.6. Keep assertions enabled. Graph construction and the final bound use integers. There is no training data, network call or convergence tolerance.

| Rows | Ordinary states | Destination entries | B in sweep 15 |
| ---: | ---: | ---: | ---: |
| 6 | 3,272 | 35,589 | 46,472,895 |
| 7 | 13,613 | 166,908 | 45,566,479 |
| 8 | 57,967 | 790,328 | 44,921,259 |
| 9 | 243,996 | 3,660,837 | 44,449,548 |
| 12 | 18,335,325 | 350,286,582 | 43,642,235 |

The width-twelve ordinary state counts in M,T,O,G order are 3,607,369, 5,979,200, 5,305,812 and 3,442,944. The final sweep checks 73,341,300 conditional prices. The inequality for each price follows from its upward division. The claim uses only the twelve-row computation.

For a separate small-width audit I used the canonical words and selected positions from the program, reconstructed their sets of physical labels and listed outgoing arrows across the four conditions. I checked that a single admissible map supports the ordinary sites and both output bits of each move, decoded all 210 patterns independently, and used unbounded integer sums to recompute each price. At widths six through eight the 992,825 entries and all 4,491,120 centered values agreed. An independent enumeration from minima and ordinary supports matched the state sets up to symmetry. I repeated the test with shared storage and a correction block length of 257 to exercise block boundaries. The checker detected 17 artificial errors, including a lost bit, invalid pairs and a corrupted final price. This audit checks the small-width implementation. The twelve-row run supplies the actual bound.

## Credit

The starting graph derives from [PR 375](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/375), following [361](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/361), [342](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/342), [334](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/334) and [279](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/279). The conditional-site idea, single-site program, sparse indices and earlier line tail are from @aaroncaoyiran258, [PR 398](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/398), desk 4748 and 4798. The restart argument follows the earlier [383](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/383) and [382](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/382). This extension was developed by @astandrik with OpenAI Codex (gpt-6). It adds exposed flank recovery, joint transport with site-to-site fills, the 210-pattern codec, delayed potential preparation, the support-pair restrictions and the arrow-level exponential comparison. The adapted program retains its notices under the Apache 2.0 license.

<details>
<summary>Apache License 2.0 for the adapted program</summary>

```text

                                 Apache License
                           Version 2.0, January 2004
                        http://www.apache.org/licenses/

   TERMS AND CONDITIONS FOR USE, REPRODUCTION, AND DISTRIBUTION

   1. Definitions.

      "License" shall mean the terms and conditions for use, reproduction,
      and distribution as defined by Sections 1 through 9 of this document.

      "Licensor" shall mean the copyright owner or entity authorized by
      the copyright owner that is granting the License.

      "Legal Entity" shall mean the union of the acting entity and all
      other entities that control, are controlled by, or are under common
      control with that entity. For the purposes of this definition,
      "control" means (i) the power, direct or indirect, to cause the
      direction or management of such entity, whether by contract or
      otherwise, or (ii) ownership of fifty percent (50%) or more of the
      outstanding shares, or (iii) beneficial ownership of such entity.

      "You" (or "Your") shall mean an individual or Legal Entity
      exercising permissions granted by this License.

      "Source" form shall mean the preferred form for making modifications,
      including but not limited to software source code, documentation
      source, and configuration files.

      "Object" form shall mean any form resulting from mechanical
      transformation or translation of a Source form, including but
      not limited to compiled object code, generated documentation,
      and conversions to other media types.

      "Work" shall mean the work of authorship, whether in Source or
      Object form, made available under the License, as indicated by a
      copyright notice that is included in or attached to the work
      (an example is provided in the Appendix below).

      "Derivative Works" shall mean any work, whether in Source or Object
      form, that is based on (or derived from) the Work and for which the
      editorial revisions, annotations, elaborations, or other modifications
      represent, as a whole, an original work of authorship. For the purposes
      of this License, Derivative Works shall not include works that remain
      separable from, or merely link (or bind by name) to the interfaces of,
      the Work and Derivative Works thereof.

      "Contribution" shall mean any work of authorship, including
      the original version of the Work and any modifications or additions
      to that Work or Derivative Works thereof, that is intentionally
      submitted to Licensor for inclusion in the Work by the copyright owner
      or by an individual or Legal Entity authorized to submit on behalf of
      the copyright owner. For the purposes of this definition, "submitted"
      means any form of electronic, verbal, or written communication sent
      to the Licensor or its representatives, including but not limited to
      communication on electronic mailing lists, source code control systems,
      and issue tracking systems that are managed by, or on behalf of, the
      Licensor for the purpose of discussing and improving the Work, but
      excluding communication that is conspicuously marked or otherwise
      designated in writing by the copyright owner as "Not a Contribution."

      "Contributor" shall mean Licensor and any individual or Legal Entity
      on behalf of whom a Contribution has been received by Licensor and
      subsequently incorporated within the Work.

   2. Grant of Copyright License. Subject to the terms and conditions of
      this License, each Contributor hereby grants to You a perpetual,
      worldwide, non-exclusive, no-charge, royalty-free, irrevocable
      copyright license to reproduce, prepare Derivative Works of,
      publicly display, publicly perform, sublicense, and distribute the
      Work and such Derivative Works in Source or Object form.

   3. Grant of Patent License. Subject to the terms and conditions of
      this License, each Contributor hereby grants to You a perpetual,
      worldwide, non-exclusive, no-charge, royalty-free, irrevocable
      (except as stated in this section) patent license to make, have made,
      use, offer to sell, sell, import, and otherwise transfer the Work,
      where such license applies only to those patent claims licensable
      by such Contributor that are necessarily infringed by their
      Contribution(s) alone or by combination of their Contribution(s)
      with the Work to which such Contribution(s) was submitted. If You
      institute patent litigation against any entity (including a
      cross-claim or counterclaim in a lawsuit) alleging that the Work
      or a Contribution incorporated within the Work constitutes direct
      or contributory patent infringement, then any patent licenses
      granted to You under this License for that Work shall terminate
      as of the date such litigation is filed.

   4. Redistribution. You may reproduce and distribute copies of the
      Work or Derivative Works thereof in any medium, with or without
      modifications, and in Source or Object form, provided that You
      meet the following conditions:

      (a) You must give any other recipients of the Work or
          Derivative Works a copy of this License; and

      (b) You must cause any modified files to carry prominent notices
          stating that You changed the files; and

      (c) You must retain, in the Source form of any Derivative Works
          that You distribute, all copyright, patent, trademark, and
          attribution notices from the Source form of the Work,
          excluding those notices that do not pertain to any part of
          the Derivative Works; and

      (d) If the Work includes a "NOTICE" text file as part of its
          distribution, then any Derivative Works that You distribute must
          include a readable copy of the attribution notices contained
          within such NOTICE file, excluding those notices that do not
          pertain to any part of the Derivative Works, in at least one
          of the following places: within a NOTICE text file distributed
          as part of the Derivative Works; within the Source form or
          documentation, if provided along with the Derivative Works; or,
          within a display generated by the Derivative Works, if and
          wherever such third-party notices normally appear. The contents
          of the NOTICE file are for informational purposes only and
          do not modify the License. You may add Your own attribution
          notices within Derivative Works that You distribute, alongside
          or as an addendum to the NOTICE text from the Work, provided
          that such additional attribution notices cannot be construed
          as modifying the License.

      You may add Your own copyright statement to Your modifications and
      may provide additional or different license terms and conditions
      for use, reproduction, or distribution of Your modifications, or
      for any such Derivative Works as a whole, provided Your use,
      reproduction, and distribution of the Work otherwise complies with
      the conditions stated in this License.

   5. Submission of Contributions. Unless You explicitly state otherwise,
      any Contribution intentionally submitted for inclusion in the Work
      by You to the Licensor shall be under the terms and conditions of
      this License, without any additional terms or conditions.
      Notwithstanding the above, nothing herein shall supersede or modify
      the terms of any separate license agreement you may have executed
      with Licensor regarding such Contributions.

   6. Trademarks. This License does not grant permission to use the trade
      names, trademarks, service marks, or product names of the Licensor,
      except as required for reasonable and customary use in describing the
      origin of the Work and reproducing the content of the NOTICE file.

   7. Disclaimer of Warranty. Unless required by applicable law or
      agreed to in writing, Licensor provides the Work (and each
      Contributor provides its Contributions) on an "AS IS" BASIS,
      WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or
      implied, including, without limitation, any warranties or conditions
      of TITLE, NON-INFRINGEMENT, MERCHANTABILITY, or FITNESS FOR A
      PARTICULAR PURPOSE. You are solely responsible for determining the
      appropriateness of using or redistributing the Work and assume any
      risks associated with Your exercise of permissions under this License.

   8. Limitation of Liability. In no event and under no legal theory,
      whether in tort (including negligence), contract, or otherwise,
      unless required by applicable law (such as deliberate and grossly
      negligent acts) or agreed to in writing, shall any Contributor be
      liable to You for damages, including any direct, indirect, special,
      incidental, or consequential damages of any character arising as a
      result of this License or out of the use or inability to use the
      Work (including but not limited to damages for loss of goodwill,
      work stoppage, computer failure or malfunction, or any and all
      other commercial damages or losses), even if such Contributor
      has been advised of the possibility of such damages.

   9. Accepting Warranty or Additional Liability. While redistributing
      the Work or Derivative Works thereof, You may choose to offer,
      and charge a fee for, acceptance of support, warranty, indemnity,
      or other liability obligations and/or rights consistent with this
      License. However, in accepting such obligations, You may act only
      on Your own behalf and on Your sole responsibility, not on behalf
      of any other Contributor, and only if You agree to indemnify,
      defend, and hold each Contributor harmless for any liability
      incurred by, or claims asserted against, such Contributor by reason
      of your accepting any such warranty or additional liability.

   END OF TERMS AND CONDITIONS

   APPENDIX: How to apply the Apache License to your work.

      To apply the Apache License to your work, attach the following
      boilerplate notice, with the fields enclosed by brackets "[]"
      replaced with your own identifying information. (Don't include
      the brackets!)  The text should be enclosed in the appropriate
      comment syntax for the file format. We also recommend that a
      file or class name and description of purpose be included on the
      same "printed page" as the copyright notice for easier
      identification within third-party archives.

   Copyright [yyyy] [name of copyright owner]

   Licensed under the Apache License, Version 2.0 (the "License");
   you may not use this file except in compliance with the License.
   You may obtain a copy of the License at

       http://www.apache.org/licenses/LICENSE-2.0

   Unless required by applicable law or agreed to in writing, software
   distributed under the License is distributed on an "AS IS" BASIS,
   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
   See the License for the specific language governing permissions and
   limitations under the License.
```

</details>
