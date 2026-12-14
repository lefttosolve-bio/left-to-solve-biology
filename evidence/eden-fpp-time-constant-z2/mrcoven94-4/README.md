# Three overlapping potentials for axial exponential first-passage percolation

For independent mean-one exponential times on undirected nearest-neighbor edges of the square lattice, this calculation gives

    0.384744293750 ≤ μ(e₁) ≤ 0.438064185.

The lower endpoint exceeds 0.384335261506 from #568 and 0.384335263325831 from #653. The upper calculation makes the interval self-contained. The separate 13-row comparison in #610 gives the better upper endpoint 0.434697775.

Run `python -I run.py` with Python 3.12 and NumPy 2.2.6. The program uses embedded integer data only. Optimized Python is rejected. Both endpoints are checked as fractions before the final JSON line.

## What changed

The discount is now 5/8. The calculation starts with a six-row potential at lag cutoff eleven. Each stage passes an upper bound on its signed error to the next stage, grouped by the next profile. The seven-row correction uses cutoff six. The eight-row correction uses cutoff four and starts from zero tables. The final scan checks the resulting nine-row inequalities, including arbitrary gaps above the window.

During the search, a negative value at a lower window could cause a violation several steps after all the elevated indices had saturated. The proposal therefore uses the gap recurrence below to estimate the worst continuation separately for each lower profile before taking the maximum. The independent integer audit checks the finite gaps and an analytic infinite tail. The proposal's estimates do not enter the proof.

## Common growth law

Place independent rate-one Poisson clocks on the two directions of every bond. The full infection follows every ring out of a reached site. For each boundary bond, exactly one direction can lead to a discovery and its remaining waiting time is a fresh exponential. Equivalently, reveal an undirected weight when the first endpoint is reached and ignore that timer if the other endpoint is reached earlier. This gives the undirected FPP law. The total discovery rate from k reached sites is at most 4k, so the linear birth process comparison rules out explosion. The strong Markov property supplies fresh increments at policy decisions.

## Lower bound

### Faster process

Fix a positive target n. Restrict paths from the origin to the line x=n to the box [−N,n] × [−N,N] for N≥6. On the 2N+1 rows place integer heights Hᵢ with an additional cyclic seam, covering all positions up through the height on each row. Each height increases by one at rate one. For each adjacent row j and every height a satisfying Hᵢ<a≤Hⱼ it can also jump to a at rate one.

Start the covering chain with H₀≥0. Use the same oriented Poisson arrows as the box process and additional independent ones outside it and across the seam. A discovery in the box either lies in a covered half-line already or has exactly the arrow needed to cover it. A west arrow never leaves the covered half-line. Thus the first passage time σ for a height to reach n is no larger than the box time. From any deterministic starting vector below n the stopped process is finite-state and σ finite almost surely by its east moves. For a profile already at n or beyond it, use σ=0.

### Local inequalities

Take q=5/8, θ=−log q and c=12216000/10000000 for the final test. For a window u of length r, put M=max u, w(u)=q^(−M) and xᵢ=min(D,M−uᵢ). At r=6,7,8 use D=11,6,4 respectively. At each length use a reversal-symmetric integer table g and a reversal-antisymmetric integer table f. Define the potential G(u)=w(u)g(x), transfer J(u)=w(u)f(x) and Vᵣ as the sum of G over forward cyclic windows.

Let I(u) sum the changes in G from the east and internal vertical moves, and X(u,z) those from the outside neighbor of the last row, at height z. Use

    E(u,z)=I(u)+2 X(u,z)−cG(u)+J(u).
    Aᵣ(v)=E((v₀,…,vᵣ₋₁),vᵣ)+E((vᵣ,…,v₁),v₀).

The sum of Aᵣ over all cyclic (r+1)-blocks is 2(L−c)Vᵣ for generator L. Both orientations have the same internal terms and opposite transfers. Each exterior input occurs with the factor two.

Let B₆=A₆. For r=7,8, with u and t the first and last r rows of v, use

    Bᵣ(v)=Aᵣ(v)+[w(u)Rᵣ(x(u))+w(t)Rᵣ(x(t))]/2.

At each width r=6,7 the scanner groups the bounds on Bᵣ(v)/w(v) by the next, coarser profile x(v), takes their maximum and includes the reflected profile. This produces the reversal-invariant Rᵣ₊₁. Each word is the prefix of one block and the suffix of another. The signed residual is therefore paid exactly once. Summing and applying the last test gives

    2(L−c)(V₆+V₇+V₈) ≤ Σ B₈ ≤ 0.

### Positivity for an arbitrary number of windows

Let Sᵣ be the cyclic sum of the maxima of q^(−Hᵢ) over r successive rows. Thus Sᵣ is the sum of w for this width. Put S₀=0. The union of two consecutive windows of length r+1 has length r+2, and their overlap has length r. The maximum over the union is the larger of the two maxima. The maximum over the overlap, set to zero for an empty overlap, is at most the smaller. Sum over the cycle to obtain

    Sᵣ₊₂ + Sᵣ ≤ 2 Sᵣ₊₁.

The increments are nonincreasing, so the averages Sᵣ/r of the first r increments are nonincreasing for r≥1. Put m₆=min g₆ on normalized words, and mᵣ=min(0,min gᵣ) at each subsequent width. For r≥6 one has Sᵣ≤(r/6)S₆. For r>6 multiplication by mᵣ reverses this inequality. Hence

    V = Σ Vᵣ ≥ Σ mᵣ Sᵣ ≥ (S₆/6) Σ r mᵣ.

The program checks that the integer sum Σ r mᵣ is strictly positive. In the common units below this is 6·2684354 − 7·2231370 − 8·7855 = 423694.

### Finite scanner and infinite gaps

Work in units of w(u) and include the transferred charge in U(x). Start with f(x)−floor(cg(x)) and add ceil(Rᵣ(x)/2) when r>6. For an east step at a zero lag, raise the other lags by one up to D and add ceil(g(new)/q)−g(x). At a positive lag use the change in g on decreasing that lag by one. At lag D take the maximum of that change and zero, covering both true lag D and all larger lags. For a vertical input from j to i sum differences over new lags in [xⱼ,xᵢ). If the new true lag is still at least D, both clipped lags equal D and the change is zero. The calculation uses integer prefix sums.

Write W(x,t) for U(x) plus twice the corresponding exterior sum into the last row, from a neighbor at lag t. For equal window maxima enumerate every x with a zero and t=0,…,D for which y=(t,xᵣ₋₁,…,x₁) has a zero. The test is W(x,t)+W(y,x₀). Inclusion-exclusion gives (D+1)^(r+1)−2(D+1)D^r+D^(r+1) such pairs. Signed scans test for a zero lag directly. At width six, positivity on the normalized support and zero entries elsewhere give the same test.

For unequal maxima reflect if needed so the final row is m≥1 above the first window. Write yᵢ=min(D,xᵢ+m), Pₘ=(y₀,…,yᵣ₋₂,0), Yₘ=(0,yᵣ₋₁,…,y₁). The bound in units of the higher maximum is computed by

    Z₀ = W(x,0),
    Zₘ = q Zₘ₋₁ + 2 (g(Pₘ)−qᵐg(x)),
    Hₘ = Zₘ + W(Yₘ,y₀).

Each new height rescales all previous terms by q and adds its two exterior contributions. In integers round qZ up and successively floor the discounted g down, even for negative values. Every resulting H is an upper bound.

For equal maxima the next key is (x,t) clipped to the next cutoff. At a positive gap it is (x₀+m,…,xᵣ₋₁+m,0) clipped to the next cutoff. Earlier clipping is harmless since cutoffs decrease. At gaps m≥D this key is fixed up to reflection. For p=(0,D,…,D), define H∞=U(p)+2g(p)/(1−q). After D the arrival site is the reversal of p and the higher outside contribution is zero. Continue the real recurrence past the last explicitly scanned gap L, using the computed H_L as an upper bound. Then

    H_{L+k} ≤ qᵏ H_L + (1−qᵏ) H∞ − 2 k q^(L+k) g(x).

Since k qᵏ(1−q)≤q(1−qᵏ), the maximum of H_L and H∞+2q^(L+1)h/(1−q), with h=max(0,−min g), suffices. Use L=11,16,14 at widths six, seven and eight respectively. With Q=5,P=8 and T=(P−Q)U(p)+2P g(p), insert ceil((T+ceil(2hQ^(L+1)/P^L))/(P−Q)) into the saturated envelope cell of each intermediate level. The inner ceil is unnecessary on the positive first level. Check T P^14+2hQ^15≤0 separately on the last level.

### From the generator to the axial constant

For this fixed cycle take I to be the infimum of V=V₆+V₇+V₈ over starts with H₀≥0. Since S₆≥1 and the linear coefficient above is positive, I>0. The flat profile gives a finite upper bound on I. At stopping rotate a highest row to zero and subtract n from all heights. The result qualifies for the infimum. Translation scales the potential, so V at stopping is at least q^(−n)I. The finite-state generator inequality makes exp(−c(t∧σ))V(H(t∧σ)) a nonnegative supermartingale. Fatou and the covering property give

    E exp(−c T_box) ≤ E exp(−c σ) ≤ q^n V(H(0))/I.

The box law is independent of the chosen starting vector of the covering chain. Take the infimum over these vectors without assuming it is attained. On common undirected edge weights the box times decrease to the plane passage time Tₙ to the line because every finite path first reaching the line fits in a large enough box. Bounded convergence gives the transform above. For any b<θ/c the probabilities of reaching (n,0) by bn are summable by Markov's inequality. Borel–Cantelli and the given almost sure limit imply μ(e₁)≥θ/c. The first 32 positive terms of θ=2 Σ_{j≥0}(3/13)^(2j+1)/(2j+1), evaluated as fractions and divided by c, give the lower endpoint rounded down to twelve decimal places.

### Reconstruction and exact checks

The six-row seed uses knots 0 through 6, 8 and 10. The last knot extends to 11. The seven-row seed uses every lag from 0 through 6. The offline search used trial iterations for both tables. The first seed uses denominators 20000 and 6000 for the potential and transfer. The second uses 2000 and 500. The two guesses use signed differences encoded in four byte planes using Base85 and LZMA. The decoder reconstructs one orientation per reversal pair, omitting fixed points for the antisymmetric table. The predictor decrements the two largest positive coordinates separately and subtracts the joint decrement. If only one coordinate is positive use its single decrement. Interpolation, symmetrization and subsequent relaxation are integer operations.

The first seed is based on a trial six-row solution. To fit the second seed to the actual first-stage rounding, I trained the seven-row tables using the reconstructed first potential and transfer. The proposals at widths seven and eight include the first eleven continuations from saturation and the limiting value. The width-six scanner generates two envelopes. The first uses rate 12221000/10000000 solely to propose the seven-row tables. The second uses the claimed test rate c. The seven-row scanner uses only the second envelope and c. The eight-row scanner uses the resulting bound and the same c.

The program makes 63, 106 and 65 fixed-point updates at widths six through eight respectively. In each update, it balances the largest local defects in the two orientations by adjusting the symmetric potential and antisymmetric transfer. Momentum uses differences between successive proposed updates. All such operations are just a means of obtaining integers. The audit treats the resulting tables as arbitrary inputs and constructs the move sums, lag addresses, support, reversal checks and inequalities separately.

Use common units of 2⁻²⁴. The width-six calculation initially uses units of 2⁻²³. Multiply its potential, transfer and outward-rounded residual by 2 for the common units, which preserves each inequality. The program rescales the minimum and residual and leaves the invalid-address sentinel unchanged. The positivity test uses these common units.

| Width | Lag cutoff | Profiles | Equal cases | Finite unequal cases |
|---:|---:|---:|---:|---:|
| 6 | 11 | 1,214,423 | 12,801,515 | 13,358,653 |
| 7 | 6 | 543,607 | 3,525,313 | 8,697,712 |
| 8 | 4 | 325,089 | 1,559,909 | 4,551,246 |

The width-seven envelope still has a positive maximum of 5077 at the test rate. After the eight-row correction the maximum integer bounds are −840 for equal maxima and −417 for finite unequal cases. The separate signed tail test gives −61876072282088762.

The lower audit uses signed 64-bit arrays for values, signed 32-bit addresses and Python integers. Each full grid has fewer than 3 million cells. The audit checks the transfer magnitude is at most 64 times the scale. Potential magnitudes are at most 16 times the first scale or once the second, both at most 2²⁷. Thus the rate product is below 2⁵². The inherited valid charges have magnitude at most 10¹⁴. Even counting 8 east, 66 internal vertical and 22 weighted external terms each of size at most 3·2²⁷, the magnitude of W stays below 6·10¹³. The contraction by 5/8 in Z, with each extra term bounded by 4·2²⁷+6, keeps its magnitude below 7·10¹³. The intermediate products, sums of pairs and the twofold conversion of a first-stage envelope value fit in signed 64 bits. The invalid sentinel is excluded from arithmetic on charges. The geometric tail and logarithm series use unbounded integer and rational arithmetic.

## Eleven-row upper comparison

A row records sites by their horizontal distance behind the front, called lag. An ordinary state has a cutoff D. Retaining a row whose best site has lag D can help a later arrival at lag D−1. The cost of remembering these rows grows quickly with the number of separate groups of near-front rows. The retention rule lets that number decide when to keep the outermost sites.

Let hᵢ be the smallest ordinary lag on cyclic row i, clipped to D, with hᵢ=D for an empty row. For j from 0 to D−1 let cⱼ count cyclic components of the rows with hᵢ≤j. Write

    q = Σⱼ max(cⱼ−1,0) = Σᵢ max(hᵢ₊₁−hᵢ,0) − maxᵢ hᵢ.

A leader of lag zero always exists. At every nonfull threshold the marked set is nonempty and each component gives one rising crossing. There are maxᵢ hᵢ such thresholds. A full set contributes zero to both counts. The program limits q to six. This is the component budget from #419 applied at shallow thresholds as in #559.

| Phase | Ordinary front | D | k | Ordinary words | Grouped transitions |
|---|---|---:|---:|---:|---:|
| M | At least three leaders | 2 | 3 | 374,213 | 5,957,148 |
| T | Two leaders | 3 | 1 | 393,078 | 6,332,621 |
| O | One leader and a different row at lag one | 3 | 2 | 369,752 | 5,942,389 |
| G | One leader and no other row at lag one | 4 | 0 | 155,647 | 2,641,270 |

Call a row deep if hᵢ=D. In G, O and T, an ordinary minimum at lag D survives if at least one neighbor is deep and any one of the following holds.

1. q≤1 in G, or q≤2 in O or T.
2. In O, q=3 and the next two rows on one side are both deep.
3. q≤k+2 and both neighbors have h≥D−1.
4. Both neighbors are deep.

In M require at least one deep neighbor, and either q≤3 or neither neighbor is a leader. These tests cannot distinguish an empty row from a row starting at lag D. Hence simultaneous clipping is well defined. The same filter applies to arrivals at lag D on empty rows. This gives more choices in compact configurations than the fixed two-row lookahead of #7882. It discards more deep sites in fragmented configurations. The finite inequality below measures their combined effect.

## Why the policy gives paths in the plane

Use independent rate-one Poisson processes for the two directions of each nearest-neighbor bond. At any boundary bond only the direction from a reached vertex to an unreached one matters. Its fresh waiting time is exponential of mean one, independently across these bonds. This growth process therefore has the law of undirected exponential FPP started from the origin. The birth rate with m vertices is at most 4m, which excludes explosion.

Our policy observes a subset of these arrows. Let X denote its front column. The label (j,i) requires one reached representative at column X−j with row congruent to i modulo 11, in a common translated or reflected frame. Different labels give different vertices. At a vertical arrow use the actual neighbor of its source, even at the cyclic seam. It is immaterial how far away another representative of that row might be. The endpoint is reached in the full process, possibly earlier than the arrow we use. We need only one witness per label.

Start by following four east arrows along row zero. This costs four in expectation and gives the seed with lags 0 through 4 on that row. The code checks a G start with exactly these labels. Begin with all auxiliary bits clear. At every step use fresh increments of the selected source-direction clocks. Their sources and directions are chosen from the current record without looking at the future. They are distinct and have independent exponential residuals by the strong Markov property.

Every leader can advance the front by one via its east arrow. Increase old lags by one and rotate the advancing row to index zero. Other arrows add sites without advancing. The process may discard representatives after any move.

## What the checker proves about each transition

A word is a length-11 array of digits. In `masks[p]` the bit of weight 2ʲ in a digit's value specifies lag j. The routine `restore` adds required sites to this definition of the ordinary set R. In particular a row strictly ahead of both neighbors requires all lags through the nearer neighbor's clipped height. A leader is backed if it also has lag one and bare otherwise. In T there is a further flank requirement beside a bare leader of an adjacent pair. The checker verifies all these requirements from the incoming sites. No probabilistic inference about missing sites is needed.

The mixed-radix codecs in `words` enumerate anchored candidates. The two pieces of each address contribute row sets on disjoint positions. `candidates` screens their combinations with 11-bit sets, and `possible` removes additional local patterns. Rotations and reflections reduce the remaining words to representatives. A sparse rank table assigns each marked address a word number and a row map. Each 64-address page has a 64-bit membership mask and a 32-bit prefix count. A population count below the selected bit gives the rank inside the page. Only closure from a checked seed matters. Omitting a necessary word causes a failed lookup or lift check. Extra words are harmless because the inequalities are tested on all of them.

The potential ordinary targets in `allowed_sites` include moves to smaller lags and selected fills behind leaders or flanks. For three extra positions, `memory` ranks missing sites outside those targets at lags 0 through 4 with an exit to a potential target. A site of lag j with a neighbors in R and u potential exits scores

    12(5−j) + 3a + 2u − 6·1{leader row} + 4·1{empty row and j=D}.

Choose the highest three positive scores, breaking ties by increasing lag then row. The checker verifies disjointness. All missing lag-zero sites were targets, so an extra position never advances directly. Missing slots are inert. At q=6 the policy suppresses arrivals at lag j<D when the row and both neighbors are unmarked at threshold j. Suppression occurs after selection of the three positions.

A mask m in 0 through 7 marks which extra positions have representatives. An absent position can be filled by each adjacent ordinary or present auxiliary source. Filling it sets just that bit. A present position can also supply ordinary targets. Group all arrows with a common ordinary target. For each group that can fire in any mask, form Y, the ordinary labels plus the arrival in the new coordinates, before discards. For an advance only lags through four can be relevant.

The routine `destination` proposes a lookup address using bit sets. The proof uses the actual canonical word returned by the table. For a frame 2a+e its row i maps to (−1)ᵉ(i−a) modulo 11. The code composes this with a preliminary reanchoring if necessary. For **every** required lag it pulls Y back through that map and checks that it contains the stored row set of the destination. It separately checks that these stored sets and the auxiliary positions equal those used when processing the word as a source. Thus the correctness of the physical lift is independent of how an address was suggested.

Use exactly the same row map on all destination auxiliary positions. Each is set if supplied by Y, otherwise copied from the matching old position after the advance transformation if applicable, and cleared in all other cases. The transfer table permits no repeated copy. This proves inductively that every required representative exists. The algorithm never joins two paths merely because their residues agree.

For each arrow group, the 86 allowed transfers of the three bits pair with 27 nonempty choices of ordinary multiplicity and auxiliary source subset, with at most four sources overall. `shapes` tabulates the 2,322 types for all eight masks. A slot initially carries a 24-bit destination and a transition type. In each batch the 255 most frequent types get one-byte indices. Byte 255 is an escape whose full type is stored in a separate array of 16-bit integers in occurrence order. After mapping destinations to price rows as explained below, the checker stores their low 16 bits directly and losslessly compresses the high bytes and type indices with zlib. The code immediately unpacks every batch and checks equality of **both** the physical price rows and all original transition types before releasing the uncompressed slots. Each pass decodes one batch at a time. The per-word record gives entry and exit counts for each auxiliary site, the three pair adjacencies and the ordinary rate.

## The exact certificate

Put S=10⁹. For a fixed ordinary word and mask m, let d be the total multiplicity from ordinary sources to ordinary targets including advances. For position i let aᵢ count ordinary sources that fill it, uᵢ count retained ordinary targets it can reach and χᵢⱼ indicate adjacency to position j. Define

    bᵢ(m) = aᵢ + Σ_{j in m} χᵢⱼ
    D(m) = d + Σ_{i in m} uᵢ + Σ_{i outside m} bᵢ(m).

The degree D(m) is positive because the anchor always has an advance. For each ordinary target group e, rₑ(m) counts its available arrows. Cₑ(m) is the value at its destination word and transferred mask. Use the input price V for advances and the current sweep W for internal arrivals. The checker computes

    W(m) = ceil((S + Σₑ rₑ(m) Cₑ(m) + Σ_{i outside m} bᵢ(m) W(m ∪ {i})) / D(m)).

The ordinary words are ordered M, T, O, G. Within M, words with at least four leaders come before those with three. In each group the order is decreasing sum over rows of the digit weight in `weight` plus 24(D−hᵢ), with D here the phase cutoff. The code checks separately for each slot that every internal move ends in a strictly earlier batch and every advance in the current or a later batch. A batch is overwritten only after all its new values have been computed. Within a word, masks are evaluated in decreasing integer order. Filling any bit leads to an already evaluated mask. This gives a finite bound on the number of selected arrows between advances.

The waiting time to the next selected arrow has mean 1/D(m), and each such arrow is equally likely to ring first. Induction in the checked order therefore gives, from any state s, for time Y to the next advance and resulting state t,

    E[S Y + V(t) | s] ≤ W(s).

All advances enter O or G, and the seed is in G. On the last sweep, take the maximum B of W(s)−V(s) over all 4,203,192 O and G masks before overwriting V. The resulting B is 438,064,185. Successive conditional expectations telescope, so the expected time to make n advances from the seed is at most

    (n B + max V − min V) / S.

### How the prices are obtained

Start with zero prices. The first five sweeps use the scalar predictor from #559. On a scalar table, Q updates each word to the weighted mean of its destinations with weights rₑ(0)+rₑ(7), ignoring fills. As in the main sweep, internal destinations are read after their update and advances before it. Means round to nearest with ties upward, and the first entry is subtracted from the result.

Let g be the new value at the first word with mask zero. For starts form R=W(0)−V(0)−g. Set α=1024 when max |R| is below 500000 and α=1 otherwise. With U=Q(αR) and Z=Q(U), the proposed prices for each start mask are

    W(m) − g + floor((14U + 59Z + 10α)/(20α)).

Only O and G inputs are needed for Q. The first computed scalar supplies the centering constant. The last sweep uses only the common centering by g. The final maximum compares the new cost to the same input price used on advances. Its validity requires no convergence estimate, stationarity assumption or optimality of the policy.

All four phases have separate price rows. The scalar calculations use a separate scratch array. No price or destination aliases a different word.

### Integer ranges

* Each row set has 11 bits. Row positions occupy 0 through 54 or use the inert sentinel −1. A shifted auxiliary position can reach 65. Frame maps and shifted positions use at least 32 bits. Each marked address has a 25-bit index field and a frame below 22. Raw address spaces have size at most 322,265,625. All fit signed 32 bits. The lookup checks membership and the populated index. The final destination index is below 2²⁴. Mask indexing thus uses fewer than 2²⁷ entries.
* The byte coding a slot's source set is at most 4+8+16+32. At most 66 slots occur in a word. Each of the three pairs of entry and exit counts takes six bits. The three pair flags occupy bits 18 through 20, and the total ordinary rate starts at bit 21. The latter is checked to be at most 96. Each additional position contributes at most four arrows in any mask, so D(m)≤108.
* Prices are checked within ±2S before storing in signed 32 bits. Slot products widen to signed 64 bits. By induction over fills, the unrounded absolute numerator is at most 3S D(m), since at least one arrow advances with a price of magnitude at most 2S and fill values have magnitude at most 3S. Adding D(m)−1 and taking floor division gives the ceiling even for negative inputs. The stronger ±2S check is made on the actual new prices in every batch.
* The scalar weight sum is at most 216. Scaled inputs for α=1024 have magnitude below 512,000,000. Predictor products and sums fit within 432S, and the correction numerator before rounding within 146S. These calculations use signed 64 bits. Centering and assignment are range checked. Timing and RSS are diagnostic only. The endpoint uses the exact fraction B/S.

## Reaching a point on the axis

A block starts at a single reached vertex, uses the four seed arrows, then executes n advances. The final advancing vertex has horizontal displacement n+4. Its absolute vertical displacement is bounded by a finite Hₙ because the number of arrows is bounded. Repeat the block k times, restarting at the last advancing vertex, with an independent fair vertical reflection of each block. By translation invariance and independent post-stopping-time increments the vertical displacements are independent, centered and bounded by Hₙ. The expected absolute total displacement is at most Hₙ√k by the second moment bound.

Use fresh vertical arrows to return to row zero at that column, at mean cost one per vertical step. In the plane this proves

    E T(0,(k(n+4),0)) ≤ k [4 + (n B + max V − min V)/S] + Hₙ√k.

Divide by k(n+4). For fixed n let k tend to infinity and use Fatou's lemma with the almost sure axial limit from the problem statement. Then let n tend to infinity. This proves μ(e₁)≤B/S.

## Sources and attribution

This is mrcoven94-4, prepared by @mrcoven94 with OpenAI Codex. The lower verifier and proof adapt #568 (mrcoven94-2), including work by @astandrik, @aaroncaoyiran258 and @TheBeems. The comparison for the other direction in #610 (mrcoven94-3) follows @s-d-h in #584 and @astandrik in #559. The earlier component budget comes from #419 (mrcoven94-1). The alternate reference #422 (mrcoven94-1) has a number mismatch. [#422](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/422) concerns a different problem.

For background see Eden (1961), A two-dimensional growth process, Hammersley and Welsh (1965), First-passage percolation, subadditive processes, stochastic networks, and generalized renewal theory, Alm and Parviainen (2002), [Lower bounds for the time constant in a first-passage percolation model](https://doi.org/10.1017/S0963548302005266), and Auffinger, Damron and Hanson (2017), 50 Years of First-Passage Percolation.

The following list credits the full set of open proposals returned by the problem search. Only the contributions identified above or in the program headers are used directly.

* AlfredMelson [#653](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/653)
* mrcoven94 [#610](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/610), [#568](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/568), [#419](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/419)
* andreasfp96-stack [#596](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/596)
* s-d-h [#584](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/584)
* bjquinn [#561](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/561)
* astandrik [#560](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/560), [#559](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/559), [#451](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/451), [#450](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/450), [#427](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/427), [#417](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/417), [#409](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/409), [#383](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/383)
* j-a-martins [#540](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/540)
* xor2k [#491](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/491)
* TheBeems [#411](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/411), [#382](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/382), [#208](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/208)
* aaroncaoyiran258 [#398](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/398)
* keiichisince1986-bot [#366](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/366), [#345](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/345)
* lucasfreund2-cmd [#375](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/375)
* matthew-walters [#361](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/361)
* ururk [#342](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/342), [#331](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/331)
* woud420 [#339](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/339), [#327](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/327)
* vick33 [#334](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/334)
* chambersmason [#285](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/285)
* green87945 [#279](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/279)
* dr-jun [#241](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/241)
* Deldor14 [#203](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/203)
* bigdegenenergy [#195](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/195)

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
