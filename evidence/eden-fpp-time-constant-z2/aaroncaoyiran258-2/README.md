# A tighter interval for the axial exponential first-passage time constant

Let the edges of the undirected square lattice have independent rate-one exponential passage times. For the limit μ of the shortest travel time from (0,0) to (n,0), divided by n, this computation gives

    0.3830025522 ≤ μ ≤ 0.43684855.

The two comparisons are independent. One fills gaps in a growing cluster, giving a process that can spread faster. The other keeps restricted paths with known reached sites, giving a process that can spread more slowly. Their certified rates enclose μ. Neither comparison assumes a value for μ.

| Endpoint | Earlier proposal | This calculation | Inward movement |
|---|---:|---:|---:|
| Lower | [0.3828821531](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/382) | 0.3830025522 | 0.0001203991 |
| Upper | [0.437746159590](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/375) | 0.43684855 | 0.000897609590 |

The width decreases from 0.054864006490 to 0.0538459978, about 1.86 percent. The problem asks for an improvement to either bound. The exact constant remains unknown.

Run `python3 -I run.py` with Python 3.12, NumPy 2.2.6 and assertions enabled. No external files or network are needed. The program checks and frees the lower tables before constructing the graph for the upper bound. The only inputs to the final comparison are exact rational endpoints.

# Part I. Lower bound

The program verifies a stronger finite-distance statement. Let Tₙ be the first arrival from the origin to any site on the vertical line at horizontal coordinate n. With q = 59/100, θ = −log q and c = 13776220/10000000, for every n ≥ 1 and every t ≥ 0,

    E[exp(−c Tₙ)] ≤ qⁿ,     P(Tₙ ≤ t) ≤ exp(ct) qⁿ,     E[Tₙ] ≥ n θ/c.

## What changed

The [six-row calculation in PR 382](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/382) reports 0.3828821531. Its potential identifies the two highest lag levels. Here the final potential has fourteen distinct levels, 0 through 13. The search increases the resolved depth in stages and uses five-row lookup tables for unequal maxima. The check takes the more expensive of the two possible east moves at a saturated coordinate. Each seven-row block passes on its own.

## Coupling and stopping

In the box [−N,n] × [−N,N] with N ≥ 4, start from the origin. On each directed nearest-neighbor edge run an independent rate-one Poisson clock. A ring from a reached site reaches its other endpoint. The law of the set of reached sites is the exponential undirected bond law. At the boundary of the set each undirected edge has just one usable direction. Independent exponential residual times give the same rates after every arrival.

On the same rows with an added cyclic seam take integer heights Hᵢ. Row i covers all sites up to and including Hᵢ. Each Hᵢ increases by one at rate one. A neighbor j supplies a rate-one jump to each integer a with Hᵢ < a ≤ Hⱼ. Couple the moves to the east arrows from each row's rightmost site and the vertical arrows at column a. Add fresh arrows for the seam and sites outside the box. If H₀ ≥ 0 initially, every box discovery either lies in an already covered half-line or triggers a covering move. A westward discovery cannot pass the right edge of a covered row. Hence the first time σ that any height reaches or exceeds n is at most the box line-hitting time.

The stopped height chain has finitely many states for every deterministic start below n. Its minimum never decreases and its maximum before stopping is less than n. East moves alone ensure σ is finite almost surely. Starts already at or beyond n have σ = 0.

## From the potential to a line-hitting bound

For a window u of six consecutive heights put M = max u and xⱼ = min(13,M−uⱼ) for j = 0,…,5. For the two integer tables checked by the program put

    G(u) = exp(θM) g(x),     J(u) = exp(θM) f(x),     V(H) = Σᵤ G(u).

The sum is over all forward windows on the cycle. The table g is positive and unchanged by reversal. The table f changes sign. We verify LV ≤ cV for the height generator L below.

For each fixed cycle let I be the infimum of V over all integer profiles with H₀ ≥ 0. One window containing row zero gives I ≥ min g > 0, and an all-zero profile gives finiteness. At σ rotate a highest row to index zero and subtract n from every height. The result is in the defining class of I. Thus V(H(σ)) ≥ exp(θn) I. The stopped nonnegative supermartingale exp(−c(t∧σ)) V(H(t∧σ)) and Fatou's lemma imply

    E[exp(−c T_box)] ≤ E[exp(−c σ)] ≤ qⁿ V(H(0))/I.

The left side is independent of the chosen height profile. Infimizing over the initial profile removes the prefactor. On a common set of undirected edge weights the box times decrease to Tₙ as N increases, since each finite path first reaching the line fits in some box. Bounded convergence proves the transform bound. Markov's inequality and Jensen's inequality give the stated consequences. For any b < θ/c, the probabilities of reaching (n,0) by bn are summable. Borel-Cantelli and the axial limit imply μ ≥ θ/c.

## The local check

Let I₀(u) be the sum of increments of G from the six east moves and all vertical moves with both rows in u. Let X(u,z) be the sum of increments from the exterior row at height z into the last row. Define

    E(u,z) = I₀(u) + 2X(u,z) − cG(u) + J(u)
    A(a₀,…,a₆) = E((a₀,…,a₅),a₆) + E((a₆,…,a₁),a₀).

The sum of A over cyclic seven-row blocks equals 2(LV−cV). Each window occurs once in either direction. J cancels, the internal moves occur twice, and each exterior source occurs with weight two. It suffices to bound every A above by zero.

Divide by exp(θM) for a given window. Start U(x) at f(x)−cg(x). For every zero lag add g(x′)/q−g(x), where x′ keeps this zero and raises all the other lags by one up to D = 13. At a positive lag j below D add g(x with xⱼ decreased by one)−g(x). At lag D take the maximum of that increment and zero. The true lag can equal D, giving the first increment, or exceed D, giving zero. No monotonicity of g is assumed.

For every adjacent source k and target j in the window add the changes from replacing xⱼ by each lag in [xₖ,xⱼ). Vertical moves with destination lag at least D leave the clipped profile unchanged and contribute zero. Define W(x,t) by adding to U twice the corresponding sum for target 5 with start lag t, for 0 ≤ t ≤ D. An empty sum contributes zero. These are upper bounds on the normalized costs.

### Two windows with the same maximum

Enumerate every length-six word x with a zero and every exterior lag t from 0 to D. If y = (t,x₅,…,x₁) contains a zero, an upper bound on normalized A is

    W(x,t) + W(y,x₀).

There are 14⁶−13⁶ = 2,702,727 profiles and 14⁷−2·14·13⁶+13⁷ = 33,011,369 such pairs. The checker masks out precisely the y with g(y) = 0, since it first checks that g is positive at all and only normalized words. It also checks the count.

### Two windows with unequal maxima

By reflection take the rightmost row to be m ≥ 1 levels above the first window. Clip each coordinate in the next two words to D.

    Pₛ = (x₀+s,…,x₄+s,0),     Yₘ = (0,x₅+m,…,x₁+m).

After division by the exponential of the higher maximum, the bound is

    Hₘ = qᵐ W(x,0) + 2 Σₛ₌₁ᵐ [qᵐ⁻ˢ g(Pₛ) − qᵐ g(x)]
         + W(Yₘ,min(D,x₀+m)).

Each term of the sum is one extra possible arrival above the lower maximum. With Z₀ = W(x,0), the first two terms together satisfy Zₘ = q Zₘ₋₁ + 2[g(Pₘ)−qᵐ g(x)]. The program checks 13 · 2,702,727 = 35,135,451 inequalities for 1 ≤ m ≤ D.

For m ≥ D the high profile is p = (0,D,D,D,D,D), its exterior contributes nothing, and Pₘ is the reversal of p. With H∞ = U(p)+2g(p)/(1−q), direct iteration gives

    H_{D+k} = qᵏ H_D + (1−qᵏ) H∞ − 2k q^{D+k} g(x)    for k ≥ 0.

The check includes (100−59) H∞ ≤ 0. Positivity of g now proves the result for arbitrarily large gaps.

## Reproduction and arithmetic

All starting data are embedded. This revision of [candidate 4748](https://github.com/aaroncaoyiran258/left-to-solve-biology/commit/2c8ad4522b14b58f39098dc1049a41a8d52e6a18) reuses coordinate maps and evaluates the table search in batches of at most 48,000 profiles. The integer audit regenerates its own indices. Its code and the entire upper calculation are unchanged. Three stages propose tables on lags 0 through 11, 12 and 13, respectively. Each enlargement initially duplicates the previous boundary layer and then allows the new entries to move independently. The paired residuals adjust a symmetric table and an antisymmetric transfer. The search stores provisional costs in single precision and updates the tables in double precision. Floating-point arithmetic is used only to propose the two arrays. Rounding to integers with scale S = 10¹⁰ finishes the search. Any two arrays passing the separate function `audit` suffice for the theorem. No convergence rate or floating-point accuracy is required.

The checker verifies all signs, ranges and reversal identities. It computes exterior terms in batches of at most 150,000 profiles from the prefix sums of the last coordinate. It recomputes every upward cost by integer prefix sums. It rounds g(x′)/q up, subtracts floor(cg), propagates a lower bound on qᵐg by flooring each multiplication, and rounds qZ up even for negative Z. Thus every reported maximum is an upper enclosure. The tail test clears its positive denominator. The endpoint uses the first 32 positive terms of 2 atanh((100−59)/(100+59)) as a rational lower bound on θ, divides by c, and rounds down to a multiple of 10⁻¹⁰.

In the lower-bound routines S is named `SCALE_LO` in the combined code. The array tests give 0 < g ≤ 16S on valid profiles and |f| ≤ 64S. The six east costs have magnitude below 28S each. The 65 possible internal vertical terms and the 26 exterior terms with multiplicity have magnitude at most 16S each. Accordingly |W| < 2000S and |Z| < 3000S, including rounding. A prefix has at most fourteen entries. The largest product in the rate subtraction is below 2·10⁷·16S = 3.2·10¹⁸. All these operations, including multiplication by 59 and 100, fit signed 64 bits. The initial maximum −10¹⁶ lies below every valid pair value. The address ranges, including the length-seven words and the search jump lists, fit signed 32 bits. The final series and scalar tail arithmetic use unbounded Python integers.

## Lower-bound provenance

The comparison, transfers and seeds build on [PR 327](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/327), [PR 331](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/331), [PR 345](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/345), [PR 366](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/366), [PR 383](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/383) and [PR 382](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/382). The seed is @keiichisince1986-bot's PR 366 data as distributed in PR 382. The decoder is adapted from the work of @astandrik and the PR 382 revision. The infimum argument and large-gap summation follow those proposals and the discussion of desk notes 3430, 4386, 4491 and 4504. The deeper staged computation, integer checker and supplementary separate implementation were developed locally with OpenAI Codex.

# Part II. Upper bound

## Idea

The old comparison drops many sites behind a row's leading site. A dropped site can still have a useful arrow into the next row. Here each ordinary state designates at most one extra position and has two conditional costs, according to whether we have a reached representative there. A move can preserve the extra position, reveal a new one by relabelling the ordinary sites, or forget it. The occupied and unoccupied recursions use the same graph of ordinary targets. This captures paths that take several intervening moves before the additional site is used.

## Why a finite graph gives a path in the plane

Attach independent rate-one Poisson processes to both orientations of each edge. A ring out of a reached site can reach its neighbor. This construction has the law of growth for independent undirected exponential passage times. On any boundary edge only the outward clock is relevant, its residual time is exponential, and the active edges have independent residual times. With k sites in the full reached set the discovery rate is at most 4k, so there is no explosion.

Let X be the largest column of a restricted growth process. A label (l,i) means a reached representative at column X−l with row residue i modulo twelve, after a common rotation and possible reflection of the residue labels. Representatives with different labels are distinct. A step out of any selected representative uses the actual physical edge in that direction. In particular a step across the cyclic seam has a real neighbor with the desired residue. The physical endpoint is a valid representative even if the full process reached it earlier. At most one clock per source and direction is ever counted. At every stopping time the selected clocks are fresh by strong Markov. All choices below use only the current history.

Begin with the origin and four successive east arrows in its row. This has mean cost four and realizes the initial state of five sites in one row. An east arrow from a leading site increases X by one. All other selected arrivals keep X fixed. When X increases, add one to old lags, rotate the advancing row to residue zero, and include the new site at lag zero.

## Ordinary positions and legal targets

A row keeps its minimum lag m, with an empty row treated as having infinite minimum. A leader is a row with minimum zero. The following table describes the ordinary representation used by the program. Optional positions are retained only when available.

| Phase | Leaders and minima | Cutoff | Additional records |
|---|---|---:|---|
| G | One leader, no minimum of one | 4 | Leader lags 1 and 2. Leader lag 3 when one neighbor starts at 2 and the other beyond 3. Leader lag 4 when one starts at 3 and the other is empty. A neighboring row starting at 2 may retain lag 3 if the next row is beyond 3. |
| O | One leader, some minimum of one | 3 | Leader lag 1. Leader lag 2 if one neighbor starts at 1 and the other beyond 2. A row starting at 1 may retain lag 2 when a neighbor is beyond 2. |
| T | Exactly two leaders | 3 | A leader keeps lag 1 when present. A leader missing lag 1 may keep lag 2. A leader with lag 1 may keep lag 2 when adjacent to its fellow leader and its other neighbor is beyond 2. |
| M | At least three leaders | 2 | A leader keeps lag 1 when present. |

For each nonempty row let h be the smaller of the cutoff and the two neighboring minima. If m < h, include the whole run from m through h. Call the resulting set R(s). The program checks this operation by induction. It checks the initial run directly and checks every transition before applying symmetry. If Y is R(s) together with the target, translated and rotated as necessary, and the resulting ordinary state is t, then R(t) must be contained in Y. In particular the lag 3 needed to support a deep leader in G must already be available.

The ordinary targets comprise all strictly earlier lags in each row within the cutoff, plus missing optional backing sites under the rules above. The code lists these in `allowed_sites`. No represented position is an ordinary target. Every leader has an advancing east arrow. One target can be reached from several different sources. Each directed edge contributes its own unit of rate.

## Extra position and the symmetry map

Among absent sites within the cutoff, take only those outside the ordinary target set with an ordinary target as a neighbor. For each candidate let a be its number of ordinary reached neighbors, b its number of ordinary target neighbors, and l its lag. Choose a maximizer of

    12(5−l) + 3a + 2b − 6 · 1{its row is a leader}.

Ties are broken by smaller lag and then by smaller row in the canonical word. This ranking is a search choice. Validity requires only the eligibility condition. A state with no candidate has a = b = 0 and identical conditional costs.

A position is represented by an actual site when the extra flag is set. When the flag is clear we can wait for one of the a incoming arrows to fill that position. When the flag is set we can also use its b arrows into ordinary targets. Neither the extra position nor its arrows add a leader at zero lag for free. In fact every missing lag-zero position is an ordinary target, which is checked.

We quotient by reflection and permitted rotations, always anchoring at a leader backed at lag 1. In G and O the unique leader fixes the rotation. In T and M all eligible anchors are tried. For a canonical choice (l,i), a rotation by j and orientation ε in {−1,1} give the tag (l, ε(i−j) mod 12) on that image. Storing this tag in the lookup table is essential. Recomputing a tie after reflection could designate a different position. If a word has several symmetries the table can choose any map witnessing that orbit. Repeated assignments are checked to have the same state index.

For each effective transition let H be the incoming image of the source extra, with the same translation and rotation as all other sites. Let h′ denote the extra position of the destination in these coordinates. The destination flag is known true in either of the following circumstances.

* h′ belongs to Y. Then the ordinary representatives supply it in either source condition.
* The source flag was set and H = h′. Then its representative survives the move.

The tag must be outside the destination's ordinary set. The code checks this property and the availability of all required ordinary sites for each transition. Other sites may be dropped. Consequently every flagged state reached in this computation has a physical realization in the original growth.

## Two first-step inequalities

Use S = 10⁸. Let V₀ and V₁ be integer potentials for the two conditions at the start of the next column. An ordinary target e, including an advance, has rₑ ordinary arrows and δₑ ∈ {0,1} extra arrows. Write d = Σ rₑ and b = Σ δₑ. For source condition j let Cⱼ(e) denote the cost of the certified destination, with its flag determined as above. This is the new cost in the same sweep for an internal target and the old potential for an advance.

In each ordinary state first compute the cost of using a known extra. Then compute the cost when the extra is absent. Finally permit a known extra to be discarded.

    Z = ceil((S + Σₑ (rₑ + δₑ) C₁(e)) / (d + b))
    W₀ = ceil((S + Σₑ rₑ C₀(e) + a Z) / (d + a))
    W₁ = min(W₀, Z).

With the extra present, the holding time has mean 1/(d+b). Each directed arrow has probability 1/(d+b) of being next. Without it there are d+a arrows. The a arrows that first reach the extra lead to the already computed policy costing at most Z/S. Thus the second equation uses Z before taking the minimum, avoiding a circular reference. The minimum in the last equation describes an available decision. All ceilings are upward, including for negative numerators.

The program processes M, T, O, G in this order and uses descending rank within a phase, as in PR 375. It checks that every non-advancing destination is in a strictly earlier batch. Every advance leads to a batch that has yet to be overwritten, possibly the same batch. Both conditional destination arrays are read before either source array is overwritten. These explicit index checks establish the induction and allow one in-place array with no second copy of G.

It follows that Wⱼ/S bounds expected time until the next advance plus expected terminal potential V/S. Let B be the maximum of Wⱼ(s)−Vⱼ(s) over both conditions and all ordinary states. Applying the inequality successively for n advances telescopes the potentials. The expected duration is at most

    (n B + max V − min V) / S.

One sweep with any V suffices. The first 44 sweeps select V, subtracting a common constant after each sweep. The 45th supplies the stated B. No convergence assumption enters the proof.

## From the advancing column to the axial point

Start a block at a single reached site, take the four east steps and then n advances as above. End at the advanced site, so the horizontal displacement is exactly n+4. Since internal transitions strictly decrease the state index and each state admits at most one extra fill before departure, there is a deterministic finite bound Cₙ on the number of arrows in a block and hence on its vertical displacement.

At each restart independently choose whether to reflect the entire policy vertically, with probability one half. Translation invariance and fresh future clocks give independent block displacements of mean zero in the vertical direction. After k blocks the expected absolute vertical displacement is at most Cₙ√k by the second moment bound. Following fresh vertical arrows back to row zero costs at most this much in expectation. Hence

    E T(0,(k(n+4),0)) ≤ k [4 + (nB + max V − min V)/S] + Cₙ√k.

Divide by k(n+4), let k tend to infinity and apply Fatou's lemma to the nonnegative times with their known axial limit. Letting n tend to infinity gives μ ≤ B/S.

## Reproduction and arithmetic

The program constructs 19,479,956 ordinary states and tests 371,735,401 destination entries. No data downloads or random trials are involved.

The masks use at most six bits on translation. The largest address space has 5¹¹ + 8·5⁹ entries. All address expressions fit signed 32 bits. For the large phases a validity bitmap and the number of preceding valid addresses replace the full lookup. A membership test followed by the population count of the lower bits gives the exact rank in the compacted table. The state index is below 2²⁵ and each symmetry tag is at most 60, fitting together in a signed 32-bit integer. The edge words encode the destination, two flag bits, one extra arrow bit and up to four ordinary arrows. They fit an unsigned 32-bit integer. The destination pool length is checked exactly.

Counts are at most 96 with at most four extra entries or exits. All nonempty rows of the graph have d ≥ 1. Batch offsets use signed 32-bit sums of at most 24,000 lengths below 128. The potential array is signed 32-bit with values checked in [−2S,2S]. Even the centering subtraction is within [−4S,4S]. Each arrow multiplicity including the extra arrow is at most four, so products before reduction have magnitude at most 8S. The reductions use signed 64-bit arithmetic. The denominators are at most 100. The provisional Z is bounded in magnitude by 3S since d+b ≥ 1. Including the term aZ, all numerators are smaller in magnitude than 220S. Python integers handle final endpoint formatting.

## Upper-bound checks and provenance

A separate small-width audit interprets representatives as explicit sets of (lag, row) pairs, enumerates arrows from their physical neighbors and checks that some rotation or reflection supports both successor conditions for each packed entry. It recomputes the recursions with unbounded Python integers, with no centering. At widths six, seven and eight the 45th sweep gives 46482217, 45581295 and 44941929 respectively, matching the packed program. These checks test the implementation. The bound itself uses the full width-twelve run.

A second, full-width C++ audit checks physical feasibility directly from represented sites, proposed transitions and a proposed terminal potential. It computes the rates from the four grid neighbors. For each of the 371,735,401 entries it finds a single dihedral relabelling supporting both successor conditions. Using separate arrays for the old potential and the current costs, it verifies the last 38,959,912 conditional inequalities and obtains 43,684,855 as the maximum increase in scaled cost. The optional C++ checks are supplementary. The self-contained Python certificate requires only the packages listed above. Both implementations were developed by the same author.

The comparison and ordinary records are adapted from [PR 375](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/375) by @lucasfreund2-cmd, extending [PR 361](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/361), [PR 342](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/342), [PR 334](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/334) and [PR 279](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/279). The source preserves the prior attribution and license notice. The extra site, its transport by symmetry, the conditional recursions, the compressed lookup and the auxiliary audit were developed locally with OpenAI Codex. The block restart argument is adapted from [PR 382](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/382). Relevant desk notes include 3827, 4081 and 4333.

# Supplement. Arrival at a vertical line

Write Tₙ for the **first arrival anywhere on the line x = n**. This differs from the travel time to the point (n, 0). The two computational bounds above imply a finite-distance statement using the same tables. Model time is measured in units of the mean edge time.

For every integer n ≥ 4,

    0.3830025522 n ≤ E[Tₙ] ≤ 0.43684855 n + 3.14022556.

For example, at distance **one million columns**, the first arrival is between **382,998 and 441,047** model time units with probability **greater than 99.5%**. This is a probability bound for a random arrival time. The interval for the constant μ in the main result is deterministic.

## The two tails

Use the constants

    a = 0.3830025522,   c = 1.377622,   b = 0.43684855,
    d = 0.88761976,     K = 1 + d,
    mₙ = 4 + (n−4)b + d,
    Cₙ = 2 + d(K−d/2) + (n−4)b(K−b/2).

For any x > 0, each event below has probability at most exp(−x).

    Tₙ ≤ an − x/c
    Tₙ ≥ mₙ + 2√(Cₙx) + Kx

Thus the joint interval has coverage at least 1 − 2 exp(−x) for each fixed n. The example uses x = 6. The first sixteen terms in the exponential series already give exp(6) > 400. For the example one may compute the lower threshold with rational arithmetic and bound the square root in the upper threshold by squaring both sides after subtracting mₙ + Kx. The finite-distance consequence is additional to the interval in claim.json.

## Proof

**Early arrival.** The lower certificate proves E[exp(−cTₙ)] ≤ (59/100)ⁿ and −log(59/100) ≥ ca. Markov's inequality gives the early tail, and Jensen's inequality gives the lower mean bound.

**Expected time for a single advance.** In the upper calculation let V denote the two-condition integer potential before sweep 45 and W its output before centring. Include the extra-site condition in the state s. For the policy selected in this sweep, write Y for the next column's waiting time and s′ for the successor state. With S = 10⁸, the checked first-step inequalities imply, conditionally on the entire history at the start of the advance,

    E[Y + V(s′)/S] ≤ W(s)/S,      W(s) − V(s) ≤ bS.

The last sweep has minimum 43,684,854 and maximum 132,446,830. Put h(s) = (W(s) − min W)/S, so that 0 ≤ h ≤ d. Applying the second inequality at the destination in the first gives

    E[Y + h(s′)] ≤ b + h(s).

Four initial east moves cost four in expectation. Summing over n−4 further advances cancels the intermediate h terms. The final correction costs at most d. The true arrival time is no larger than the time taken by this restricted process. This proves the upper mean bound.

**Waiting times.** While a column advance is pending, every allowed state has at least one leader with an active east arrow of rate one. Internal moves preserve the leading column. The instantaneous total rate of advance is always at least one. By the memoryless property the conditional residual waiting time, given the history before an advance, is dominated by a mean-one exponential. This implies

    E[(Y−t)₊] ≤ P(Y>t)    for t ≥ 0.

All expectations here can also be conditioned on the history at the start of the advance. Integrating against t^(k−2)/(k−2)! for each k ≥ 2 gives

    E[Yᵏ]/k! ≤ E[Yᵏ⁻¹]/(k−1)! ≤ E[Y].

Consequently E[exp(λY) − 1] ≤ λ E[Y]/(1−λ) for 0 < λ < 1.

**Exponential bound.** For 0 < λ < 1/K set r = λ/(1−Kλ). The identity (1+rd)λ/(1−λ) = r implies

    E[exp(λY)(1+r h(s′))]
    ≤ 1 + r E[h(s′)] + (1+rd) E[exp(λY)−1]
    ≤ 1 + r E[Y + h(s′)]
    ≤ (1+rb)(1+r h(s)).

This argument allows dependence between the waiting time and the new state. Iterating the conditional bound, using h ≥ 0 at the last state and h ≤ d at the first, and including the four independent initial exponential steps gives

    E[exp(λTₙ)] ≤ (1−λ)⁻⁴ (1+rd) (1+rb)^(n−4).

For z equal to b or d, expand log(1+rz) as log(1−(K−z)λ) − log(1−Kλ). The coefficient of λ is z. For k ≥ 2 the coefficient of λᵏ is the integral of t^(k−1) from K−z to K. It is at most K^(k−2) z(K−z/2). Similarly, the terms of degree two and above in −4 log(1−λ) sum to at most 2λ²/(1−Kλ). It follows that

    log E[exp(λ(Tₙ−mₙ))] ≤ Cₙ λ²/(1−Kλ).

Apply Markov's inequality with λ = √x/(√Cₙ + K√x) to obtain the stated late tail. The two-sided conclusion uses the union bound.

## License notice for the adapted upper-bound program

The upper calculation adapts the Apache-2.0 program credited above. The source header identifies the earlier contributions and the changes made here. This notice concerns that program. The numerical starting data for the lower calculation are credited separately in Part I.

<details>
<summary>Apache License, Version 2.0</summary>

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
