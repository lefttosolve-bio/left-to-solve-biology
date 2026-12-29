# Axial exponential first-passage percolation on the square lattice

For independent mean-one exponential passage times on undirected nearest-neighbor edges, the certificate gives

    0.384335261506 ≤ μ(e₁) ≤ 0.444363502.

Here μ(e₁) is the almost sure limit of T(0,(n,0))/n. This submission improves the lower endpoint of [PR 561](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/561) by 0.000001175766. The upper calculation is included for a standalone interval. [PR 559](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/559) has a stronger separate upper result of 0.434953314.

## The new lower certificate

At q = 59/100 I keep the six through nine row proposals from [PR 451](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/451). I solve for a sparse pair of ten-row tables at c = 13728450/10⁷. There are 5,569 stored ten-row words up to reversal among 989,527 normalized words. All omitted entries are zero. No inequality is omitted.

I used an offline cutting-plane linear program. Each active reversal orbit has a potential variable and, except on palindromes, a transfer variable. For a fixed window, all terms are affine except the capped east steps, each a maximum of two affine terms. Thus any violated inequality has a linear witness obtained by fixing the maximizing branch at each capped step. I scanned for violations, added such rows and the coordinates they involved, and solved again using positive and negative parts with a weighted absolute-value objective. The search can add only a subset of violated rows in a round. This biases the search toward short tables and gives no optimality claim. After rounding, the verifier rebuilds every local inequality, including the maximum over both branches, and handles the infinite gaps separately. The LP and its tolerances play no role in acceptance.

Run `python3 -I /work/run.py` with Python 3.12 and NumPy. Optimized Python is rejected. The only input is the embedded data. The iteration at smaller widths uses floating point to propose tables. Acceptance treats the resulting arrays as arbitrary integers, verifies their domains and symmetries, and checks the final rate with integer arithmetic. All endpoint comparisons use fractions.

## Common growth law

Place independent rate-one Poisson clocks on the two directions of every bond. The full infection follows every ring out of a reached site. For each boundary bond, exactly one direction can lead to a discovery and its remaining waiting time is a fresh exponential. Equivalently, reveal an undirected weight when the first endpoint is reached and ignore that timer if the other endpoint is reached earlier. This gives the undirected FPP law. The total discovery rate from k reached sites is at most 4k, so the linear birth process comparison rules out explosion. The strong Markov property supplies fresh increments at policy decisions.

## Lower bound

### Faster process

Fix a positive target n. Restrict paths from the origin to the line x=n to the box [−N,n] × [−N,N] for N≥6. On the 2N+1 rows place integer heights Hᵢ with an additional cyclic seam, covering all positions up through the height on each row. Each height increases by one at rate one. For each adjacent row j and every height a satisfying Hᵢ<a≤Hⱼ it can also jump to a at rate one.

Start the covering chain with H₀≥0. Use the same oriented Poisson arrows as the box process and additional independent ones outside it and across the seam. A discovery in the box either lies in a covered half-line already or has exactly the arrow needed to cover it. A west arrow never leaves the covered half-line. Thus the first passage time σ for a height to reach n is no larger than the box time. From any deterministic starting vector below n the stopped process is finite-state and σ finite almost surely by its east moves. For a profile already at n or beyond it, use σ=0.

### Local inequalities

Take q=59/100, θ=−log q and c=274569/200000 for the final test. For a window u of length r, put M=max u, w(u)=q^(−M) and xᵢ=min(D,M−uᵢ). At r=6,…,10 use D=13,8,5,4,3 respectively. At each length use a reversal-symmetric integer table g and a reversal-antisymmetric integer table f. Define the potential G(u)=w(u)g(x), transfer J(u)=w(u)f(x) and Vᵣ as the sum of G over forward cyclic windows.

Let I(u) sum the changes in G from the east and internal vertical moves, and X(u,z) those from the outside neighbor of the last row, at height z. Use

    E(u,z)=I(u)+2 X(u,z)−cG(u)+J(u).
    Aᵣ(v)=E((v₀,…,vᵣ₋₁),vᵣ)+E((vᵣ,…,v₁),v₀).

The sum of Aᵣ over all cyclic (r+1)-blocks is 2(L−c)Vᵣ for generator L. Both orientations have the same internal terms and opposite transfers. Each exterior input occurs with the factor two.

Let B₆=A₆. For r=7,…,10, with u and t the first and last r rows of v, use

    Bᵣ(v)=Aᵣ(v)+[w(u)Rᵣ(x(u))+w(t)Rᵣ(x(t))]/2.

At each width r=6,…,9 the scanner groups the bounds on Bᵣ(v)/w(v) by the next, coarser profile x(v), takes their maximum and includes the reflected profile. This produces the reversal-invariant Rᵣ₊₁. Each word is the prefix of one block and the suffix of another. The signed residual is therefore paid exactly once. Summing and applying the last test gives

    2(L−c)(V₆+V₇+V₈+V₉+V₁₀) ≤ Σ B₁₀ ≤ 0.

### Positivity for an arbitrary number of windows

Let Sᵣ be the cyclic sum of the maxima of q^(−Hᵢ) over r successive rows. Thus Sᵣ is the sum of w for this width. Put S₀=0. The union of two consecutive windows of length r+1 has length r+2, and their overlap has length r. The maximum over the union is the larger of the two maxima. The maximum over the overlap, set to zero for an empty overlap, is at most the smaller. Sum over the cycle to obtain

    Sᵣ₊₂ + Sᵣ ≤ 2 Sᵣ₊₁.

The increments are nonincreasing, so the averages Sᵣ/r of the first r increments are nonincreasing for r≥1. Put m₆=min g₆ on normalized words, and mᵣ=min(0,min gᵣ) at each subsequent width. For r≥6 one has Sᵣ≤(r/6)S₆. For r>6 multiplication by mᵣ reverses this inequality. Hence

    V = Σ Vᵣ ≥ Σ mᵣ Sᵣ ≥ (S₆/6) Σ r mᵣ.

The program checks that the integer sum Σ r mᵣ is strictly positive.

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

Since k qᵏ(1−q)≤q(1−qᵏ), the maximum of H_L and H∞+2q^(L+1)h/(1−q), with h=max(0,−min g), suffices. Use L=D for widths 6,7 and L=D+10 for widths 8,9,10. With Q=59,P=100 and T=(P−Q)U(p)+2P g(p), insert ceil((T+ceil(2hQ^(L+1)/P^L))/(P−Q)) into the saturated envelope cell of each intermediate level. The inner ceil is unnecessary on the positive first level. Check T P^13+2hQ^14≤0 separately on the last level.

### From the generator to the axial constant

For this fixed cycle take I to be the infimum of V=V₆+V₇+V₈+V₉+V₁₀ over starts with H₀≥0. Since S₆≥1 and the linear coefficient above is positive, I>0. The flat profile gives a finite upper bound on I. At stopping rotate a highest row to zero and subtract n from all heights. The result qualifies for the infimum. Translation scales the potential, so V at stopping is at least q^(−n)I. The finite-state generator inequality makes exp(−c(t∧σ))V(H(t∧σ)) a nonnegative supermartingale. Fatou and the covering property give

    E exp(−c T_box) ≤ E exp(−c σ) ≤ q^n V(H(0))/I.

The box law is independent of the chosen starting vector of the covering chain. Take the infimum over these vectors without assuming it is attained. On common undirected edge weights the box times decrease to the plane passage time Tₙ to the line because every finite path first reaching the line fits in a large enough box. Bounded convergence gives the transform above. For any b<θ/c the probabilities of reaching (n,0) by bn are summable by Markov's inequality. Borel–Cantelli and the given almost sure limit imply μ(e₁)≥θ/c. The first 32 positive terms of θ=2 Σ_{j≥0}(41/159)^(2j+1)/(2j+1), evaluated as fractions and divided by c, give the lower endpoint rounded down to twelve decimal places.

### Data, rounding and integer ranges

The compressed data in `SEED` supply only an initial guess for g₆ and f₆. The inherited grid has knots 0 through 6, 8 and 10 in each coordinate. Requantization uses units 1/40000 and 1/16000, respectively. Only profiles with a zero are needed. Store one representative per reversal pair and omit antisymmetric fixed points. The predictor on the two largest coordinates uses the two single decrements minus the double decrement, or a single neighbor if only one coordinate is positive. The decoder reads zigzag differences in four byte planes (base85 and LZMA), reconstructs by increasing index, and interpolates. The two streams together have 9⁶−8⁶ entries.

The seed decoder bounds the decompressed length, verifies the end of the compressed stream, and checks the reconstructed values have absolute value below 10⁷ before interpolation. The decoder and finite shape checks guard the proposal. Once the six-row seed is expanded the lag cutoffs are 11, 12 and 13 in succession. The next three levels start at zero. The first three rates below guide the iteration. At each width the code computes the internal jumps once and uses separate arrays for the rates, with each rate's own drift, inherited charges, outward rounding and maximum. At width ten only the final rate remains.

| Width | Proposal rate | Steps | Negative clip | Floor | Gain | Momentum | Final steps with momentum 0.10 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 7 | 1.3741 | 204 | 0.0044 | −0.10 | 0.76 | 0.72 | 22 |
| 8 | 1.373 | 180 | 0.0012 | −0.01 | 0.76 | 0.72 | 22 |
| 9 | 1.37288 | 215 | 0.00025 | −0.0048 | 0.72 | 0.72 | 22 |

The width-ten block consists of three length-matched streams. Base85 and LZMA decode to four byte planes per stream. Each stream holds signed little-endian 32-bit integers. The first gives an absolute address and subsequent positive address differences. The other two store the potential and transfer values directly. Summation is in signed 64 bits, with fewer than 10⁶ terms of magnitude at most 2³¹. Each address must be normalized and no greater than its reversal. Reflection copies the potential and negates the transfer after widening to 64 bits. At palindromes the transfer must already be zero. Decompressed length and stream termination are checked. Subsequent checks are identical to those for a dense pair.

Let S=10¹⁰. On the first grid g₆>S/5 for normalized words and 0≤g₆≤16S everywhere. The other grids satisfy −S/2≤gᵣ≤S. All transfers have |f|≤64S. Each incoming envelope has absolute value at most 10¹⁴ on valid words. Its sentinel −10¹⁶ is excluded there. The product of g and the rate numerator is below 3.2·10¹⁸ in absolute value. There are at most 10 east, 9·13 internal and 2·13 weighted exterior changes with absolute value at most 48S. Thus |W|≤96S+5·10¹³+1+153·48S<1.3·10¹⁴. By the geometric recurrence |Z|<1.3·10¹⁴, including the accumulated downward rounding of discounted g by less than 1/(1−q). Even 59Z+99 is below 8·10¹⁵ in absolute value. All array addresses fit signed 32 bits. The largest full profile grid has 14⁶ entries. Tail products and the logarithm calculation use unbounded integers.

The finite case counts at the final rate are as follows. Reusing the saturated indices beyond D is valid because every raised digit has already reached D. Only the discount and the recurrence continue changing.

| Rows | D | Profiles | Equal cases | Unequal finite cases |
| ---: | ---: | ---: | ---: | ---: |
| 6 | 13 | 2,702,727 | 33,011,369 | 35,135,451 |
| 7 | 8 | 2,685,817 | 22,075,201 | 21,486,536 |
| 8 | 5 | 1,288,991 | 7,343,321 | 19,334,865 |
| 9 | 4 | 1,690,981 | 8,192,761 | 23,673,734 |
| 10 | 3 | 989,527 | 3,899,059 | 12,863,851 |

## Upper bound

### A policy on the plane

Start with four east rings in succession along one row from the origin. Keep all five sites. Write X for the rightmost column reached by the policy. A record (i,j) stands for one reached vertex at column X−i and row residue j modulo 9 in a common rotated or reflected frame. Distinct records represent distinct sites. Each selected arrow uses the actual neighbor of the representative, even across a residue seam. Different arrows into the same label can end at different physical sites. We keep the endpoint of the winning arrow. If the full infection reached it earlier, it remains available.

All active arrows have different source and direction pairs. Their residual times at a policy decision are independent unit exponentials by the strong Markov property. Ignoring other arrows and discarding records is allowed because every recorded site stays reached. A leader has a lag-zero record. Each leader offers an east arrow that advances X, increments all old lags and rotates that leader to row zero. Other selected arrows preserve X.

### Ordinary records

The following table gives the phase, ordinary lag limit and possible row masks in digit order. Bit i means lag i. The row minimum is its smallest recorded lag, with empty rows beyond the limit. A backed leader also has lag one.

| Phase | Condition | Limit | Masks |
|---|---|---:|---|
| G | One leader, no minimum one | 4 | 0,16,8,4,12,7,15,31 |
| O | One leader, some minimum one | 3 | 0,8,4,2,6,3,7 |
| T | Two leaders | 3 | 0,8,4,2,1,5,3,7,6 |
| M | Three or more leaders | 2 | 0,4,2,1,3,6 |

The code in `encode` selects the retained digits. For example, G keeps the first three sites of its leader and can keep two more if one neighbor starts at three and the other is empty. In T and M a row starting at one may carry lag two beside a backed leader. To obtain the ordinary set R, `restore` extends a nonempty row through the smaller of the two neighboring minima and the limit if this is beyond its minimum. It also fills lag two for a singleton lag-one row F in these cyclic patterns, in either orientation.

* In T the rows are leader, unbacked leader, F, then empty or starting at three.
* In M they are unbacked leader, F, then empty.

The program directly checks every restoration used in a move. This makes even the inferred records subject to the same physical test as the explicit bits.

The routine `possible` filters ordinary words using leader, flank and backing restrictions. We further limit how fragmented the occupied rows can be. For each threshold j from zero to the phase limit form the cyclic set of rows with minimum ≤ j. Charge one per component beyond the first. The sum of charges must be at most six. With empty minima set to limit+1, this sum equals

    Σᵢ max(0,mᵢ − mᵢ₋₁) − maxᵢ mᵢ.

Indeed the positive differences count boundary crossings over all thresholds. Each threshold below the largest minimum has a nonempty proper set because some minimum is zero. A full set contributes zero charge.

Ordinary internal targets include sites ahead of the minimum through the phase limit and refillable missing backing or flank sites specified in `allowed_sites`. At the charge limit we suppress a target at lag j if its row and both neighbors are all absent at threshold j. This suppression also applies to arrows from optional sites. The proof needs only closure under retained moves. It does not assume these filters describe the full reachable set.

### Deeper optional sites

Before suppression, choose up to two sites outside R and outside the ordinary target set that neighbor some ordinary target. We now allow lags zero through four in every phase. In an empty row require a nonempty neighboring row. In particular a lag-three representative can survive in M despite its ordinary limit of two. All missing lag-zero sites are ordinary targets, so optional sites cannot advance. Rank by decreasing

    12(5−lag) + 3(number of neighbors in R)
      + 2(number of neighboring targets) − 6(indicator of leader row),

then smaller lag and smaller canonical row. Two bits specify which sites have representatives. Unused positions start and stay clear. Either missing site can be filled from any ordinary neighbor or the other site when present and adjacent. Each present site supplies one arrow to each adjacent unsuppressed ordinary target. Ordinary arrows into those targets use all neighboring sources in R.

### Verification of every move

The initial G address zero restores exactly the five seed sites. For every effective ordinary target or advance, including those possible only from an optional site, form Y from R and the arrival in the new frame. The program restores the encoded destination and tests that its entire ordinary set is contained in Y. It also requires a valid lookup in the destination phase. This is the induction step for R. In particular, an optional origin need only support its outgoing arrow.

The lookup enumerates anchored words up to reflection and permitted rotations, retaining a witness for each image. Anchors are backed leaders. A marked M word is first oriented to start with digits 4,5,0. In the lookup frame canonical row i maps to ε(i−a) modulo 9 for stored sign ε and anchor a. Undo any preliminary M orientation as well. Both requested optional positions use this same map. Existing optional sites on an advance by row j have new coordinates (lag+1,row−j). They stay put on an internal arrival. A requested site is given if in Y, otherwise copied if it matches a previous optional position, otherwise absent. Both requested sites are checked disjoint from the restored ordinary set. Thus all new bits have actual representatives, even with symmetry ties.

The address maps are injective on the tested domains. G uses a unique code for the leader and its two neighbors, followed by six base-four digits. O uses anchor 5 and eight base-five digits or anchor 6 and one of eight ordered neighbor pairs followed by six base-five digits. The latter pair has one digit in {3,4} and one in {0,1}. M uses anchor 4 and eight base-five digits or the fixed marked prefix and six base-six digits. The encoder and range tests enforce these domains. T separates adjacent and separated leaders and explicitly decodes each target address back to the original word. The enumeration checks inverse addresses on admissible inputs. Sparse lookup uses the number of set bits before a valid address as its rank. The stored witness is always an actual image of the canonical word.

Each bit has four origins (absent, given, copy first, copy second). Excluding two ways to duplicate a copied site leaves 14 patterns. A target has r ordinary sources and a subset of the two optional sources, with total between one and four. There are 4+4+4+3=15 such patterns. One slot packs 210 times the destination index plus the joint pattern. Separate arrivals leading to the same index still have separate slots. Decoding for any source condition gives the exact rate and next two bits, including rate zero when no required source is present.

### A temporary third site

The extra race uses one more reached representative. At the start of each decision, consider labels at lags zero through four outside the restored set, the two optional positions and the ordinary target list before suppression. For each unsuppressed internal target already having a slot, inspect all adjacent such labels. Let h be the largest number of ordinary neighbors of any of these labels, or zero when there are none. Choose a target with h positive by smallest lag then largest h, breaking ties by slot order. Choose any maximizing adjacent label as the temporary site. If no target qualifies, set h to zero and disable the race. This is what the four shifted arrays in `best` compute. A positive value can only refer to an internal slot. That slot may have rate zero in the current optional condition. The temporary representative itself will support its outgoing arrow.

There are h distinct ordinary arrows to the temporary site. Upon the first such arrival, enable one arrow from it into the chosen target, using the physical endpoint of the winning arrival. The other arrows into the temporary site are then ignored. On any ordinary transition or permanent optional fill forget this temporary record. Ordinary destinations were checked using only the old ordinary records, the incoming site and permitted optional copies. Thus the same destination is valid regardless of which representative supplied that arrow. None of the additional clocks coincides with a previously selected one. One can also elect to ignore this entire extra race.

### Integer price inequality

Use units S = 10⁹. Let V be the supplied price at the start of a column and W the price being computed. An advance uses the old V. An ordinary internal move uses the new W. Write d for the number of ordinary arrows to slots including advances, a and b for entry rates from ordinary sites to the two optional sites, u and w for their numbers of exits to slots, and χ for their adjacency indicator. For mask j of the permanent optional sites let

    Pⱼ = S + Σₑ rate(e,j) C(e,j),

where C is the appropriate destination price including any copied or supplied bits. Let Eⱼ be C for the chosen extra exit. In the case h = 0 the value of Eⱼ is immaterial. For a numerator P including the extra terms for optional fills, and a base degree d′, use

    F = ceil((P + Eⱼ)/(d′ + 1)),
    raceⱼ(P,d′) = min(ceil(P/d′), ceil((P + h F)/(d′ + h))).

The checker evaluates

    W₃ = race₃(P₃, d+u+w),
    W₁ = race₁(P₁+(b+χ) W₃, d+u+b+χ),
    W₂ = race₂(P₂+(a+χ) W₃, d+w+a+χ),
    W₀ = race₀(P₀+a W₁+b W₂, d+a+b).

Indeed k distinct active arrows give a uniform winner and mean wait 1/k. The first expression F bounds the time plus terminal price when the temporary site is present. The two choices in the minimum are implementable before the next ring, using the current word and mask only. The second choice includes h possible arrivals into that site. All ceilings round upward for signed inputs. For an unused optional position, entry, exit and adjacency rates vanish and no bit for that position can be supplied or copied.

The checker processes phases M,T,O,G in that order, in batches of descending weight. Every slot is tested for the following order. An ordinary internal destination precedes the batch. An advance reaches this or a later batch, in G or O. All reads precede overwriting the batch. Thus the indicated old and new prices are available. There are at most two optional fills per word and at most one temporary fill between successive decisions. Induction over batches and masks proves that for Y the time until the next advance, starting at s and ending at t,

    E[S Y + V(t) | s] ≤ W(s).

Every advance leaves a single leader with the previous front behind it. The destination is G if there was one leader and O otherwise. Let B be the largest W−V over all four conditions of G and O. The initial five-site seed qualifies too. Summing conditional expectations for n advances cancels all intermediate prices. The expected time is at most (nB + max V − min V)/S.

### Return to the axis

For fixed n run a block with the four seed arrows and n advances. The last arrival has horizontal displacement n+4. Its vertical displacement is bounded by a finite Hₙ since the event count is deterministically bounded by the batch and fill order. Restart at that arrival with fresh future clocks. Independently choose the vertical orientation by a fair coin at the start of each block. Translation invariance, reflection symmetry and the strong Markov property give independent centered vertical increments. After k blocks the expected absolute vertical displacement is at most Hₙ√k by the second moment bound. Return to row zero using successive vertical arrows, each taking mean time one. Consequently

    E T(0,(k(n+4),0)) ≤ k [4 + (nB+max V−min V)/S] + Hₙ√k.

Divide by k(n+4) and let k grow for fixed n. Fatou's lemma and the given almost sure limit bound μ by the limiting right side. Sending n to infinity gives μ ≤ B/S.

### Upper arithmetic

There are 40,908 M words, 79,492 T words, 66,921 O words and 53,400 G words. The checker tests the total 240,721 words and 3,578,940 slots. Row masks including shifts use at most six bits. Scores are at most 80, component counts at most 45, slot counts at most 54 and labels between −1 and 44. Signed bytes suffice. Sparse ranks and addresses are signed 32-bit integers. Even temporary base-five and base-six polynomials are below 10⁸. Lookup frames from 0 to 17 above 25 index bits fit that type. The largest packed slot is below 210·240721 and fits unsigned 32 bits. Flat price indices are below 962,884. The four counts a,b,u,w fit three bits each. With χ and three more bits for h ≤ 4, the record fits unsigned 16 bits. The relative slot index fits a byte. Within a batch all offsets are below 24000·54.

Stored prices lie within ±2S. Prices are widened to signed 64 bits before multiplication by a rate of at most four. The base degree d lies between 1 and 96. Adding the optional arrows gives at most 105. Each direct quotient, filled price and race result has magnitude at most 3S. For this induction, d ≥ 1 supplies at least one successor bounded by 2S, leaving S of room for the holding term even when other prices are bounded by 3S. Both choices preserve the bound through the ceiling. With at most 109 arrows, even a numerator with all prices at 3S, including rounding, is below 329S in magnitude. The code uses (x+k−1)//k for either sign of x and k positive.

From zero use three repetitions of (0,1,3) and two final zeros. For a nonzero step j the proposal adds ceil(j times the mask-zero residual divided by two) to each of the four shifted starting prices in that word. The shift is the first new mask-zero price. Prices outside the starting phases can be reset as future internal values are recomputed first. Differences and proposals use signed 64 bits. Before range checks their magnitudes are at most 6S and 13S respectively. All stored updates are checked within ±2S. The final maximum is measured before shifting. No convergence is required.

## Audit results

At c = 1.372845 the successive maximum charges are 115,350,368, 19,416,697, 2,153,067 and 363,454. The positivity numerator is 10,802,714,827. At width ten the worst equal and unequal tests are −66 and −70, and the cleared tail is −292201659982097420421027303479334. The final upper sweep gives B = 444,363,502.

## Credits and changes

Modified for @mrcoven94 with OpenAI Codex. This adapts the program and proof of @astandrik's [PR 451](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/451), including the signed envelopes, positivity estimate and boundary recurrence. [PR 419](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/419) by @mrcoven94 contributed the compressed seed, shortened search, momentum update and eight-row transfer. [PR 560](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/560) by @astandrik demonstrates recomputing the envelopes at a smaller rate. [PR 540](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/540) by @j-a-martins further refines the last level. [PR 561](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/561) by @bjquinn uses a sparse eleven-row correction and is the lower benchmark. [PR 559](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/559) by @astandrik is the thirteen-residue upper benchmark. Its graph is separate. The nine-row upper graph and proof adapt PR 419, with a temporary third site and a price comparison for the extra race. Earlier upper contributions include @astandrik, @lucasfreund2-cmd, @aaroncaoyiran258, green87945, rajsqr, vick33, ururk and matthew-walters. The restart argument credits [PR 383](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/383) by @astandrik.

The earlier work includes @astandrik's PRs 417 and 427, @aaroncaoyiran258's [PR 398](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/398), @TheBeems's stopping argument in [PR 382](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/382) and PR 411, the seed from PR 366, and PRs 327, 331 and 345. Source notices are retained for the inherited versions. The principal changes here are the sparse LP witness, shared traversal with separate rate calculations and the new exact endpoint checks.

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
