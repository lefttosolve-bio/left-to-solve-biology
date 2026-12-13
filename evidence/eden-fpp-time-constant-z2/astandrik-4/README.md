# A single certificate for both axial bounds in exponential first-passage percolation

On the undirected nearest-neighbor square lattice with independent rate-one exponential bond times, let μ(e₁) be the almost sure limit of T(0,(n,0))/n. I obtain

    0.3841000191 ≤ μ(e₁) ≤ 0.436422080.

Both endpoints are checked by the same run. No previously published numerical bound is used as an endpoint. This improves the enclosure in [PR 398](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/398), the lower endpoint in [PR 411](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/411), and the upper endpoint in [PR 409](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/409). No closed form is claimed. These are mathematical statements about the specified stochastic model.

## How to verify

Run `python3 -I run.py` with NumPy 2.2.6. Assertions must be enabled. The last line has two fraction strings. All search steps merely propose finite witnesses. Integer arithmetic, explicit upper rounding and a rational lower estimate on a logarithm give the reported interval. The upper calculation runs first to release its graph before constructing the lower tables. The notation, including the scale S, restarts in each part.

The two separate programs in desk note #5159 give 0.3840601505 and 0.436422080. The present lower bound is stronger. This unified program uses a different signed correction table, found by extrapolating at fixed times. Its maxima and array hashes below apply to this program alone. The alphabet for the inherited numeric seed encodes 13 bytes as sixteen base-92 digits, checked against the exact original XZ SHA-256 digest before decompression. The string contains data only. It is never executed.

# Upper bound by retaining two optional sites

The upper calculation builds on my [earlier twelve-row graph](https://github.com/astandrik/left-to-solve-biology/tree/5a69ab7c972c1e827e643cac4367dd08ea793b42/evidence/eden-fpp-time-constant-z2/astandrik-2). I group work on the same target lag, keep the same output positions, widen weighted products, use twenty sweeps at scale 10⁹, and take the final maximum over column-start states. This reuses the physical graph of that version.

I build on the [twelve-row comparison of @lucasfreund2-cmd, PR 375](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/375) and the [single conditional site of @aaroncaoyiran258, desk 4748](https://github.com/aaroncaoyiran258/left-to-solve-biology/tree/2c8ad4522b14b58f39098dc1049a41a8d52e6a18/evidence/eden-fpp-time-constant-z2/aaroncaoyiran258-1), [revised in 4798](https://github.com/aaroncaoyiran258/left-to-solve-biology/tree/13d5a5c603026f62309b638170feb182bed77539/evidence/eden-fpp-time-constant-z2/aaroncaoyiran258-2). The previous conditional comparison gives 0.43684855.

I retain an extra backing site at certain flanks with two or more leaders. On this enlarged state space I track two further sites together, including the possibility of reaching one from the other. A compact encoding needs only one 32-bit word per active target slot.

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

A sweep takes old integer prices V to new integer prices W with scale S = 10⁹. Write a,b for the numbers of ordinary arrows into the first and second extra positions, u,w for the numbers of exits from them into ordinary targets, and χ in {0,1} for their adjacency. Let d be the sum of ordinary rates, including at least one advance. Put

    Pⱼ = S + Σₑ rate(e,j) C(e,j),

where C uses the flag pattern above. It is the old V at an advance and the new W at any other ordinary arrival. All divisions below are rounded up.

    W₃ = ceil(P₃ / (d+u+w))
    W₁ = ceil((P₁ + (b+χ)W₃) / (d+u+b+χ))
    W₂ = ceil((P₂ + (a+χ)W₃) / (d+w+a+χ))
    W₀ = ceil((P₀ + aW₁ + bW₂) / (d+a+b)).

The denominators are the numbers of available distinct arrows. Among k arrows the next one is uniform and takes mean time 1/k. Between ordinary arrivals there are at most two fills, and a fill increases the set of occupied bits. The phases are processed M,T,O,G, in descending rank within a phase. For every ordinary arrival the code checks that the destination is strictly before the current batch if internal and in the current or a later batch on advancement. All four columns are read before any are replaced. This permits evaluation in one array.

In particular, given any starting state s, let Y₁ be the waiting time for the next advance and t the next state, including the two bits. Induction over the internal order and the three possible numbers of missing bits gives

    E[S Y₁ + V(t) | s] ≤ W(s).

Write B = maxₛ (W(s)−V(s)) over the four copies of every O and G word. This covers the starting seed and every destination of an advance, even when the previous state was in M or T. The price inequalities for internal arrows are still checked everywhere. Summing the conditional inequalities gives an expected cost at most (nB + max V − min V)/S for n advances.

### Preparing V

Only the last sweep is the certificate. No convergence or spectral estimate is assumed. The first sweeps choose V using a common shift and occasional corrections. On a corrected sweep let g be the first entry of the new table. In O and G add

    ceil(k(W₀(s) − g − V₀(s))/2)

to all four shifted entries, with k given by five repetitions of (0,1,3) followed by five zeros. Zero means no correction. These changes are delayed until the whole sweep is finished. We reset M and T on such a sweep. Every advance lands in O or G. After T, no remaining batch reads M, which is checked from the actual destinations. Hence, during preparation, we can use the space previously occupied by M for the correction. The final five sweeps are ordinary, with only a common shift after each. On the last sweep B and the printed ranges are taken before shifting.


## From the restricted process to the axial constant

Run a block of four initial east arrows and n further advances from a single reached site. The block ends at a reached site at horizontal displacement n+4. The number of selected arrows in a block is deterministically bounded, since internal ordinary destinations strictly decrease in batch order and at most two fills precede each ordinary arrival. In particular its vertical displacement is bounded in absolute value by some Hₙ.

Restart at the last site and independently reflect the whole policy vertically with probability one half in each block. Translation invariance and fresh clocks imply independent, mean-zero vertical displacements. The expected absolute displacement after k blocks is at most Hₙ√k. Follow fresh vertical arrows back to row zero. Consequently,

    E T(0,(k(n+4),0)) ≤ k [4+(nB+max V−min V)/S] + Hₙ√k.

Divide by k(n+4). With n fixed, send k to infinity and apply Fatou's lemma to the nonnegative passage times with their known almost sure axial limit. Then let n grow to get μ(e₁) ≤ B/S. This argument uses the plane throughout.

## Bounds on integer sizes

The six-bit row masks include the temporary shift of a lag-four site to lag five. The four raw address counts for G, O, T and M are respectively

    35·4⁹,    5¹¹ + 8·5⁹,    9·4¹⁰ + 2·26·58·4⁶,    5¹¹ + 6⁹.

The adjacent T triples have 58 choices, 26 of them with a backed anchor. The two orientations are distinguished. A marked M word starts with 4,5,0 after reanchoring, leaving nine base-six digits. Direct address round trips are checked. The coefficient arrays, all address calculations and the sparse-table ranks fit signed 32 bits. The largest symmetry code is 23, placed above 25 index bits. Small digits, masks, ranks per row, heuristic scores, auxiliary position labels and multiplicities used in signed 8-bit arrays have magnitude below 128. Total ranks are summed in a wider type. A target word is at most 210·18335325−1 = 3850418249, within unsigned 32 bits. Its decoded flat index is at most 4·18335325−1.

Every batch contains at most 24,000 states and each of them has at most 72 possible target slots before discarding zero-rate slots. Batch sums and offsets fit signed 32 bits. The entry and exit counts per extra site are at most four, χ is a bit and their combined record uses 13 bits. The ordinary rate is in [1,96], with the observed maximum 46. The total rate in a condition is at most 105.

Table entries are verified within [−2S,2S]. Each slot multiplies a price by at most four before the reduction, so the signed 64-bit products have magnitude at most 8S. Sums and numerators are signed 64-bit. Before rounding each conditional average is bounded by the largest magnitude of any price read plus S divided by its denominator. More directly, W₃ is bounded by 3S and the corresponding numerator for W₁ or W₂ is bounded by S + 2S(d+u) + 3S(b+χ) or its other-site counterpart. Since d≥1 the rounded result still has magnitude at most 3S. The same argument applies to W₀. Thus all numerators including rounding are smaller than 240S in magnitude. The division (q+l−1)//l is the upward integer quotient for either sign of q and l>0.

A preparation residual has magnitude at most 6S. The scaled correction is computed in signed 64 bits. The temporary value has magnitude at most 4S+9S in signed 64 bits. Every stored residual and every new proposal are checked to lie within ±2S before assignment to signed 32-bit storage. For an ordinary shift the minimum and maximum are checked before the in-place subtraction. At width twelve the old M storage provides 14,429,476 signed cells for 8,748,756 residuals. The program uses a separate temporary array on small widths.

## Reproduction and scope

Run `python3 -I run.py` with NumPy 2.2.6. Keep assertions enabled. Graph construction and the final bound use integers. There is no training data, network call or convergence tolerance.

At width 12 the graph has 18,335,325 words and 350,286,582 target entries. The counts in M,T,O,G order are 3,607,369, 5,979,200, 5,305,812 and 3,442,944. Each sweep evaluates 73,341,300 conditional prices. The final start-state test ranges over 34,995,024 entries. It yields B=436,422,080. The separately implemented scalar C++ test at zero tilt verifies each final inequality and gives the same B.

# Lower bound from potentials at two window sizes

This version lowers the test rate after changing the signed proposal. The lower proof builds on [desk #5068](https://github.com/astandrik/left-to-solve-biology/tree/6e55092af8a7bc8367c6bd41607583c71baaf3ce/evidence/eden-fpp-time-constant-z2/astandrik-3) and [PR 398 by @aaroncaoyiran258](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/398). The gain for the signed update follows [PR 411 by @TheBeems](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/411). I use 1.374 to generate the proposal, then recompute the fine residual envelope and every signed inequality at the smaller rate c=1.3736858. Only this last pair of scans is used for acceptance.

Here is also a finite-distance statement. Let Tₙ be the first arrival from the origin anywhere on the vertical line x=n, q=59/100, θ=−log q and c=1.3736858. For all positive integers n,

    E exp(−c Tₙ) ≤ qⁿ,       P(Tₙ ≤ t) ≤ exp(ct) qⁿ,       E Tₙ ≥ nθ/c.

## New idea

A potential on six rows can afford detailed relative heights, but loses information about which seventh row caused a local violation. Extending an entire six-row potential to seven rows and reducing the height cutoff damaged the estimates. I keep both resolutions. The fine potential is evaluated on six rows with lags up to 13. At the final test rate c it **fails** the separate drift test. I retain a signed upper bound on this failure for every coarser seven-row configuration. A second potential on seven rows with lags up to 8 absorbs the remaining errors. It may have either sign.

The program thus needs two smaller enumerations, instead of a seven-row potential with fourteen possible lags in every row. The second test has to preserve the factor one half, the correct exponential normalization of each overlapping window and the sign in the infinite-gap estimate.

## The comparison chain

Fix n>0. Restrict paths to the box [−N,n] × [−N,N] with N≥4. Give both orientations of each internal bond independent Poisson clocks of rate one. A ring out of a reached vertex reaches its neighbor. Only one direction is usable at the current boundary of the reached set, and the remaining clocks are fresh. This gives the exponential undirected passage law.

Put integer heights Hᵢ on the same rows, adding a cyclic seam. Row i covers the half-line up to and including Hᵢ. A row increases by one at rate one. For each adjacent row j and every height a with Hᵢ < a ≤ Hⱼ, it can also jump to a at rate one. Use the east clocks at the covering heights and the vertical clocks in the corresponding columns. Supply additional independent clocks outside the box and along the seam. If H₀≥0 initially, each discovery by the box process is already covered or produces the required covering transition. In particular a west arrow cannot escape a covered half-line. Hence the first time σ any height is at least n is bounded above by the box passage time to the line.

For a fixed deterministic start below n the stopped chain has finite state space, since no coordinate decreases. Unit east jumps alone ensure finite σ almost surely. For a start already reaching n, set σ=0. Denote the generator before stopping by L.

## Windows and cancellation

For a window u of length r and cutoff D, let M(u) be its maximum, and let xᵢ = min(D,M(u)−uᵢ). Thus x has at least one zero. For r=6 take D=13 and tables g,f. For r=7 take D=8 and tables h,j. Write a,b for the respective potential and transfer tables in either calculation. Set

    Gᵣ(u) = exp(θM(u)) a(x),     Jᵣ(u) = exp(θM(u)) b(x).

The check requires that a is symmetric and b antisymmetric under reversal. Let Vᵣ be the sum of Gᵣ over all forward cyclic windows. Let Iᵣ(u) be the sum of changes to Gᵣ under all unit increases and vertical jumps internal to that window. Let Xᵣ(u,z) be its total change from arrivals in its last row from an exterior row at height z. Use

    Eᵣ(u,z) = Iᵣ(u) + 2Xᵣ(u,z) − c Gᵣ(u) + Jᵣ(u)
    Aᵣ(v) = Eᵣ((v₀,…,vᵣ₋₁),vᵣ) + Eᵣ((vᵣ,…,v₁),v₀).

Summing Aᵣ over cyclic (r+1)-blocks gives 2(LVᵣ−cVᵣ). Each window occurs in both orientations. Transfers cancel, internal changes appear twice, and both exterior inputs have coefficient two.

On each seven-row word u with coarse profile x the first scan constructs a reversal-invariant integer R(x) satisfying

    A₆(u) ≤ exp(θM(u)) R(x).                                    (1)

For each eight-row block v let u and w be its first and last seven rows. The second scan checks

    A₇(v) + [exp(θM(u)) R(x(u)) + exp(θM(w)) R(x(w))]/2 ≤ 0.     (2)

Upon summation every seven-row word contributes twice with a half factor. Equations (1) and (2) therefore give L(V₆+V₇) ≤ c(V₆+V₇).

This sum V is positive uniformly over profiles with H₀≥0. Distribute each six-window value equally between the two containing seven-windows. At least one of the two six-windows inside a seven-window has its full maximum. Its share alone is at least exp(θM) min(g)/2. With S=10¹⁰ the program checks min(g)>S/5 on normalized words and h≥−S/10. Each seven-window, including its two shares, contributes at least exp(θM)(min(g)/2+min(h))>0.


## Stopping and passage to the plane

For this fixed cycle take the infimum I of V over starts with H₀≥0. The preceding argument bounds I away from zero and the all-zero start gives a finite upper bound. After stopping, rotate a highest row to row zero and subtract n from all heights. The resulting profile belongs to the defining set for I. Translation multiplies both components by the same exponential, so V at stopping is at least exp(θn) I. The finite-state generator inequality gives a nonnegative supermartingale exp(−c(t∧σ)) V(H(t∧σ)). Fatou's lemma and the covering property imply

    E exp(−c T_box) ≤ E exp(−c σ) ≤ qⁿ V(H(0))/I.

The distribution of the box time is independent of our chosen initial height profile. Take the infimum over these starts. A minimum need not be attained. On common undirected edge weights the box times decrease to Tₙ as N grows, because every finite path first reaching the line fits into some such box. Bounded convergence gives the claimed transform. Markov's inequality gives the early tail and Jensen's inequality gives the mean. For any b<θ/c the probabilities of reaching (n,0) by bn are summable, since the point lies on the line. Apply Borel–Cantelli for a countable sequence of b increasing to θ/c and the given almost sure axial limit. This proves μ(e₁) ≥ θ/c.

## The finite test for one window size

For either r we give the test in units exp(θM) where M is the maximum of the window being discussed. Clipping is coordinatewise to the relevant D. Start U(x) at b(x)−c a(x). For r=7 add ceil(R(x)/2) to this initial value. Include the following contributions.

* For each zero lag i, add a(x′)/q − a(x), where x′ raises every other lag by one and keeps the selected lag zero.
* For 0<xᵢ<D, add the change in a upon subtracting one from xᵢ. At xᵢ=D use the maximum of this change and zero. A true lag larger than D would make no change.
* For each adjacent source row j inside the window, sum the changes obtained by setting xᵢ to each integer in [xⱼ,xᵢ). Vertical arrivals whose new lag is still ≥D contribute zero.

Define W(x,t) by adding twice the corresponding exterior sum into the last row from a neighbor at lag t. All terms below are upper bounds for the true drift. No monotonicity of either potential table is assumed.

**Equal maxima.** For each x containing zero and each t from 0 to D, form y=(t,xᵣ₋₁,…,x₁). If y contains zero, the value to bound is

    W(x,t) + W(y,x₀).

There are (D+1)^(r+1) − 2(D+1)D^r + D^(r+1) such pairs. At the signed level the test of whether y is a normalized word uses its lags rather than the sign of the table.

**Unequal maxima.** Reflect so that the last height is m≥1 above the maximum of the first window. Denote the clipped words by

    Pₘ=(x₀+m,…,xᵣ₋₂+m,0),    Yₘ=(0,xᵣ₋₁+m,…,x₁+m).

After division by the exponential of the higher maximum, the bound is Hₘ. It is given by

    Z₀ = W(x,0),
    Zₘ = q Zₘ₋₁ + 2[a(Pₘ)−qᵐ a(x)],
    Hₘ = Zₘ + W(Yₘ,min(D,x₀+m)).

The first term includes the arrivals up to the old maximum. The recurrence adds each higher arrival, one at a time, in the new units. In particular R(x)/2 of the lower window is discounted by qᵐ in (2), and the corresponding term for Yₘ is not discounted.

**Unbounded gaps.** Once m≥D, the high profile is p=(0,D,…,D), its exterior contribution is zero and Pₘ is the reversal of p. With H∞=U(p)+2a(p)/(1−q), continuing the real-valued bounding recurrence without any additional rounding after D gives

    H_{D+k}=qᵏ H_D + (1−qᵏ) H∞ − 2k q^(D+k) a(x),     k≥0.       (3)

In the upper bound obtained from (3), H_D and H∞ may be replaced by their separately rounded upper bounds because both coefficients are nonnegative. Equation (3) does not assert equality for a continued rounded recurrence.

## Passing the defect between resolutions

In the first scan store the maximum over every fine case leading to a coarse word. For equal maxima this is the coarse clipping of (x,t). For unequal maxima it is the coarse clipping of (x₀+m,…,x₅+m,0). Because the coarse cutoff is below 13, the fine clipping has no effect on these indices. Include the reverse of every case by maximizing with the reflected array. The implementation checks the resulting support equals exactly the set of normalized coarse words.

All m≥13 have the same coarse index (8,…,8,0) up to reflection. Since g is positive, (3) bounds this entire family by max(H₁₃,H∞). Include ceil(H∞) at this index. The resulting R satisfies (1) even if H∞ is positive. Rejecting a positive value at this stage would lose the purpose of the construction.

For the second scan (2) requires the actual nonpositive bound. With m₋=max(0,−min h), it suffices to check all finite H₁,…,H_D and

    (1−q) H∞ + 2 m₋ q^(D+1) ≤ 0.                              (4)

Indeed k qᵏ(1−q) ≤ q(1−qᵏ) by comparison with the geometric sum. The second term of (4) pays for the worst possible positive contribution of the last term of (3). Omitting it merely because the six-row table is positive would be incorrect.


## Proposals and acceptance

Run `python3 -I run.py` with NumPy 2.2.6. No external data or random sampling are needed. The starting compressed data come from [PR 366](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/366) via [PR 382](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/382) and PR 398. Search, including the inherited six-row schedules, only proposes integer arrays. The verifier regenerates the coordinates and every inequality independently of the search indices.

The second search starts h and j at zero. I use a correction gain of 0.76 as in the parameter search of @TheBeems (#4992, #5016, PR 411), with negative update clipping at −0.0044. The proof uses two table sizes, with every final local bound nonpositive. While I also tested cyclic summation following #4967, the present certificate does not need an allowance for positive final defects. It takes 300 updates on the signed defect. At a positive normalized gap-m error, the amount assigned to the lower and higher orientations is in ratio q^(2m) to 1, normalized so the sum with weights qᵐ and 1 is the error. This gives less responsibility to an exponentially suppressed window. I also reduce the update denominator at the isolated leading profile. These choices do not enter the acceptance conditions.

In the signed search the first 264 steps form 22 blocks of 12. In each block save the values of both arrays after step 4. After step 12, for each array replace its current value by itself plus twice the difference from the saved value. Keep the lower floor of −0.1 for the potential. Then use 36 ordinary steps. Intermediate errors can be positive. The final integer test is independent of every extrapolation decision.

During search only, I replace repeated high-side updates by a maximum over suffixes. When the first lag is zero all suffixes occur. For each positive first lag the same list of suffixes containing a zero occurs. First combine equal suffixes over all possible first lags. The destination for a gap m then depends on the suffix alone, reversed and clipped by x ↦ min(D,x+m). For each coordinate, entries from D−m through D share their destination, so their maximum is enough. An entire suffix contracts to a single destination for m=D. No such shortcuts are used by the integer verifier. The accumulator for the shifted equal-maxima indices uses views of one padded array.

Let Q=59 and P=100. Each table entry is an integer. The upward term a(x′)/q is rounded up. We subtract floor(c a(x)), take an upper integer half of R, and iterate the following bounds with floor division even for negative values.

    low ← floor(Q low / P)
    Z   ← ceil(Q Z / P) + 2(a(Pₘ)−low).

Starting at low=a(x), this yields low≤qᵐa(x), hence the signed Z remains an upper bound. The integer called tail in the code equals (P−Q)U(p)+2P a(p). For seven rows the final test is

    tail · P^D + 2 m₋ Q^(D+1) ≤ 0,

which is exactly (4) after clearing denominators.

The checks establish |g|≤16S, |h|≤S and both transfer magnitudes ≤64S. Only g and h are multiplied by the rate numerator. Since c<2, their absolute products are below 3.2·10¹⁸. On six rows there are six east terms, at most 5·13 vertical terms and at most 26 weighted external terms. Each such increment has magnitude at most 16S/q+1, so |W|<3000S. The extra gap terms in Z have sum of absolute values below 4·16S/(1−q) plus rounding. On seven rows the stored residual is checked within ±10¹⁴. Its half contributes at most 5000S. The other terms use seven east moves, at most 6·8 internal and 2·8 weighted external moves with increments bounded by 3S. Both |W| and |Z| are below 6000S. Thus the sentinel −10¹⁶ lies below all actual tests. Products by Q or P in these recurrences fit signed 64 bits. All addresses, including the sparse search maps, fit signed 32 bits. The largest power and the last signed-tail expression use Python integers.

| Scan | Profiles | Equal maxima | Unequal maxima | Largest equal test | Largest unequal test |
| --- | ---: | ---: | ---: | ---: | ---: |
| Six rows | 2,702,727 | 33,011,369 | 35,135,451 | 93070236 | 64622710 |
| Seven rows | 2,685,817 | 22,075,201 | 21,486,536 | -1458183 | -3124196 |

The minimum of g is 2404428911. The minimum of h is -1000000000. The integer test for (4) is -752122872690122000000000. Positive entries on the first line are allowed only because the second line pays for their actual upper bounds.

To convert the rate to a lower bound, use the first 32 positive terms in θ=2 Σ_{j≥0} (41/159)^(2j+1)/(2j+1). The program evaluates them as fractions, divides by c and rounds down to ten decimal places.

## Array checksums

For this run the little-endian signed 64-bit arrays in order g, f, h, j gave the following SHA-256 digests. The proof uses the inequalities directly.

    8a67e10fdf1807f70ab36d3d51a5ed600eacea0f6a9b35a8fc760814fa5860ce
    107ce4bffbfb0b68db9b7ead321aba1bd52f5fc148ee419f54b8452c9635efef
    1b800b1ba9179b15d2c4d2c6ea09f3350a730439ac2ef0a83d3b3eceefeb2cf6
    7a286b7919120b95b0f6161f8c1f741783eedb8bbc64716345574d4f0999c758

## Credit

The starting graph derives from [PR 375](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/375), following [361](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/361), [342](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/342), [334](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/334) and [279](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/279). The conditional-site idea, single-site program, sparse indices and earlier line tail are from @aaroncaoyiran258, [PR 398](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/398), desk 4748 and 4798. The restart argument follows the earlier [383](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/383) and [382](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/382). This extension was developed by @astandrik with OpenAI Codex (gpt-6). It adds exposed flank recovery, joint transport with site-to-site fills, the 210-pattern codec, delayed potential preparation, the support-pair restrictions and the higher-precision clock comparison. The adapted program retains its notices under the Apache 2.0 license.

I adapted the proposal and integer scanner of @aaroncaoyiran258 at [13d5a5c6](https://github.com/aaroncaoyiran258/left-to-solve-biology/tree/13d5a5c603026f62309b638170feb182bed77539/evidence/eden-fpp-time-constant-z2/aaroncaoyiran258-2). Its stopping comparison follows @TheBeems in [PR 382](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/382), extending [PR 383](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/383), [PR 366](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/366), [PR 345](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/345), [PR 331](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/331) and [PR 327](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/327). The fine and coarse residual construction, seven-row signed update, analytic sign correction, combined integer test and earlier three-column comparison are by @astandrik using OpenAI Codex (gpt-6). An earlier [depth-seven version](https://github.com/astandrik/left-to-solve-biology/tree/b12df28e833587c0059fba1c838360fac326d1f0/evidence/eden-fpp-time-constant-z2/astandrik-3) gives 0.3835655292. The subsequent depth-eight witness on 2340786b used c=1.375. I used the 1.374 run as a proposal and lowered the acceptance rate to 1.3736858. The smaller-rate check here uses new signed arrays. Related desk notes include #4386, #4504, #4748, #4796, #4798, #4839, #4881, #4938, #4948, #4959, #4967, #4992, #5016, #5068 and #5159.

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
