# Axial exponential first passage percolation

The certified interval is **[0.3841379943, 0.436283336]**. Relative to the supplied desk submission #5182, the lower endpoint increases by 0.0000379752 and the upper endpoint decreases by 0.000138744.

The lower certificate carries the signed error of a seven-row comparison into a third potential on eight rows. It treats ten additional height gaps explicitly on this last level. The upper certificate limits fragmentation of the row minima and lets both optional sites extend beyond the ordinary lag cutoff. This changes which plane arrows can be used. The graph has fewer states than the supplied twelve-row graph.

The certificate concerns the almost sure limit of T(0,(n,0))/n for independent mean-one exponential edge times. Both comparisons use independent rate-one Poisson clocks for the two directions of each bond. At a boundary bond only its outward clock matters, and future increments are independent of the past. Thus successive discoveries have the undirected exponential FPP law. Growth from one vertex is nonexplosive by comparison with the linear birth process of rates 4k.

## Lower bound

### A faster growth process

Fix n > 0. Use the box [−N,n] × [−N,N] and add a cyclic seam only in the comparison process, with 2N+1 > 9. In each row i maintain a half-line of covered sites through integer height Hᵢ. Its end moves east by one at rate one. For each neighboring row j there is also one unit rate jump to each integer in (Hᵢ,Hⱼ]. Use the physical clocks on the indicated edges, adding independent clocks outside the box and at the seam. If H₀ ≥ 0 initially, the box infection stays covered. A west move stays inside a half-line, and any escaping east or vertical move triggers a covering jump. The first time σ that some height reaches or exceeds n is therefore no later than the box passage time to the line. For any fixed start below n, this stopped height chain has finite state space, and σ is finite almost surely by the east clocks.

### Local terms and transfer

Use q = 59/100, θ = −log q, and c = RATE/10⁷ in the final audit. A window u of r consecutive heights has maximum M, weight w(u) = q^(−M) and lag profile xᵢ = min(D,M−uᵢ). At each width the code supplies integers g(x), symmetric under reversal, and f(x), antisymmetric. Write G(u) = w(u)g(x) and J(u) = w(u)f(x). Let Vᵣ be the sum of G over all translated r-windows around the cycle.

Let I(u) sum changes of G under east and internal vertical jumps, and X(u,z) sum changes from the exterior row of height z into the last row. Define

    E(u,z) = I(u) + 2 X(u,z) − c G(u) + J(u).
    Aᵣ(v) = E((v₀,…,vᵣ₋₁),vᵣ) + E((vᵣ,…,v₁),v₀).

Summing Aᵣ over (r+1)-windows gives 2(L−c)Vᵣ for generator L. The two orientations cancel J, count internal changes twice and include both exterior inputs with coefficient two.

For the first scan set B₆ = A₆. At subsequent widths put

    Bᵣ(v) = Aᵣ(v) + (w(u) Rᵣ(x(u)) + w(t) Rᵣ(x(t)))/2,

where u and t are the prefix and suffix of length r. The scans at widths 6 and 7 compute an envelope Rᵣ₊₁ by taking maxima of upward bounds on Bᵣ(v)/w(v) among words with the same next profile, including reversals. Width 8 verifies B₈ ≤ 0. Every window occurs in two longer windows, once on each side. The half coefficients therefore give

    2(L−c)(V₆+V₇+V₈) ≤ Σ B₈ ≤ 0.

The sign of each intermediate envelope is retained. For example, the sum of B₆ is bounded above by the sum of wR₇. Adding the sum of A₇ then gives at most the sum of B₇. This explains why a positive maximum at an intermediate level is allowed. To check positivity, split each six-window equally over its two extensions and do the same with the resulting seven-window terms. At least one subwindow contains a maximum at each split. Thus each eight-window including its inherited shares contributes at least

    w(v) [min(g₆)/4 + min(0,min(g₇))/2 + min(0,min(g₈))].

The code checks this coefficient is positive. In particular the intermediate lower coefficient min(g₆)/2 + min(0,min(g₇)) is positive, as needed at the second split. This also gives a strictly positive lower bound for V = V₆+V₇+V₈ whenever H₀ ≥ 0.

### Exhaustive finite inequalities

All local computations below are in units of the relevant window weight. Start U(x) at f(x) − floor(c g(x)), adding ceil(Rᵣ(x)/2) when present. For an east move at lag zero, keep that lag zero and raise all other lags by one up to D. Add ceil(g(new)/q) − g(x). For a positive lag add the difference upon lowering that lag by one. At lag D take the maximum of this difference and zero, covering both true lag D and larger lags. An internal vertical input from j to i adds the sum of differences for all replacements of xᵢ in [xⱼ,xᵢ). Unrepresented higher lags make zero difference. These sums use exact prefix tables.

Write W(x,t) for U(x) plus twice the corresponding sum into the last row from exterior lag t. For equal maxima scan every x containing zero and t from 0 through D for which y = (t,xᵣ₋₁,…,x₁) contains zero. The upper bound is W(x,t)+W(y,x₀). Inclusion-exclusion gives the checked count (D+1)^(r+1) − 2(D+1)D^r + D^(r+1).

For unequal maxima reflect so the final row is m ≥ 1 higher than the first window. Put yᵢ = min(D,xᵢ+m), Pₘ = (y₀,…,yᵣ₋₂,0), Yₘ = (0,yᵣ₋₁,…,y₁). Use

    Z₀ = W(x,0)
    Zₘ = q Zₘ₋₁ + 2 [g(Pₘ) − qᵐ g(x)]
    Hₘ = Zₘ + W(Yₘ,y₀).

This changes units to the higher maximum and includes exactly the extra outside arrivals above the old maximum. The recurrence rounds qZ upward and maintains a downward-rounded qᵐg(x) by successive floors. Signs are unrestricted. The destination profile for the next envelope is the clipped concatenation (y,0), or (x,t) in the equal case. The cutoffs decrease so no lost lag affects these keys.

In this paragraph L denotes the gap scan limit. The scanner handles m=1,…,L, using L=D on the first two levels and L=D+10 on the last. For p=(0,D,…,D), put H∞=U(p)+2g(p)/(1−q). After D all raised profiles are p or its reversal and the high exterior sum vanishes. Continuing the real recurrence from the rounded upper bound H_L gives

    H_{L+k} ≤ qᵏ H_L + (1−qᵏ) H∞ − 2k q^(L+k) g(x).

Since k qᵏ (1−q) ≤ q(1−qᵏ), use the larger of H_L and H∞ + 2 q^(L+1) max(0,−min g)/(1−q). All these cases have the same next key up to reversal. Specifically, for P=100, Q=59, h=max(0,−min g), use

    T = (P−Q)U(p) + 2P g(p).

For an intermediate envelope include ceil((T + ceil(2h Q^(L+1)/P^L))/(P−Q)) in the maximum at the saturated key. At width six h=0. The final signed test requires T P^L + 2h Q^(L+1) ≤ 0. The last scan uses Python integers to clear denominators and checks both finite maxima and the signed tail.

### Removing the box

Here and above the final c is 13735500/10⁷. Let I be the infimum of V over starts with H₀ ≥ 0 on this fixed cycle. It is positive by the split above and finite by the zero profile. At stopping, rotation and subtraction of n give a qualifying profile, so V(H(σ)) ≥ q^(−n) I. The generator bound and finite-state stopping give E exp(−cσ) ≤ qⁿ V(H(0))/I. This holds also for a start already reaching n. The box passage law is independent of the comparison start. Taking the infimum yields E exp(−c T_box) ≤ qⁿ. On common edge times the box passage times decrease to the plane time to the line, since every finite path stopped at first contact fits eventually. Bounded convergence and Markov's inequality give P(T(0,(n,0)) ≤ bn) ≤ (q exp(cb))ⁿ. Borel-Cantelli and the given limit imply μ ≥ θ/c. The program rounds down after summing the first 32 positive terms of 2 Σ z^(2k+1)/(2k+1), z=(1−q)/(1+q), by the power series for θ.

### Search and integer bounds

The compressed data in `SEED` supply only an initial guess for g₆ and f₆. The inherited grid has knots 0 through 6, 8 and 10 in each coordinate. Requantization uses units 1/40000 and 1/16000, respectively. Only profiles with a zero are needed. Store one representative per reversal pair and omit antisymmetric fixed points. The predictor on the two largest coordinates uses the two single decrements minus the double decrement, or a single neighbor if only one coordinate is positive. The decoder reads zigzag differences in four byte planes (base85 and LZMA), reconstructs by increasing index, and interpolates. The two streams together have 9⁶−8⁶ entries.

The six-row iteration increases D from 11 to 12 and 13. At c=1.3741 the first envelope guides 204 seven-row updates from zero, with momentum reduced from 0.72 to 0.10 for the last 22. At c=1.37355 the program recomputes both envelopes from the integer tables. It then makes 84 eight-row updates from zero with periodic extrapolation. Floating point is confined to finding candidate tables, diagnostics and timing. Each proposed array is checked finite and bounded, rounded at scale S=10¹⁰ and treated as arbitrary integer input. The audit checks symmetry, range, support and the final inequalities independently of convergence or the accuracy of this rounding.

| Rows | D | Normalized profiles | Equal cases | Unequal finite cases |
|---:|---:|---:|---:|---:|
| 6 | 13 | 2,702,727 | 33,011,369 | 35,135,451 |
| 7 | 8 | 2,685,817 | 22,075,201 | 21,486,536 |
| 8 | 4 | 325,089 | 1,559,909 | 4,551,246 |

The following bounds apply to the signed 64-bit audit.

* On normalized profiles g₆ is in (S/5,16S], the signed tables in [−S/2,S] and |f| ≤ 64S. Thus |RATE·g| < 3.2·10¹⁸. The factor 100 used in dividing by q is also safe. The forcing is checked within ±10¹⁴ before use. The value −10¹⁶ marks unused cells and is excluded on the entire normalized support.
* Prefix sums are bounded by 13·16S. Each change is at most 48S in magnitude including ceilings. There are at most 8 east changes, 7·13 internal vertical changes and 2·13 exterior changes counted with multiplicity. Thus |W| ≤ 96S + 5·10¹³ + 1 + 125·48S < 1.2·10¹⁴. The prefix differences and the subtracted length times g also fit this bound.
* Repeated flooring of the discounted g loses less than 1/(1−q) < 3 units. The recurrence preserves |Z| ≤ 1.3·10¹⁴ since 0.59·1.3·10¹⁴ + 1 + 2(32S+3) is smaller. Even 59Z+99 is below 8·10¹⁵ in magnitude. Pair sums are below 3·10¹⁴. Tail products, powers, positivity and the logarithm comparison use Python integers or exact fractions.
* Audit indices are base expansions with full table sizes at most max(14⁶,9⁷,5⁸). Changing a digit stays within the table. The search also fits signed 32-bit indexing, with under 2.71 million normalized profiles per level and fewer than 100 internal or east events per profile. The compressed differences are widened from unsigned 32 bits before sign decoding.

## Upper bound

### A policy on the plane

Start with four east rings in succession along one row from the origin. Keep all five sites. Write X for the rightmost column reached by the policy. A record (i,j) stands for one reached vertex at column X−i and row residue j modulo 12 in a common rotated or reflected frame. Distinct records represent distinct sites. Each selected arrow uses the actual neighbor of the representative, even across a residue seam. Different arrows into the same label can end at different physical sites. We keep the endpoint of the winning arrow. If the full infection reached it earlier, it remains available.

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

The lookup enumerates anchored words up to reflection and permitted rotations, retaining a witness for each image. Anchors are backed leaders. A marked M word is first oriented to start with digits 4,5,0. In the lookup frame canonical row i maps to ε(i−a) modulo 12 for stored sign ε and anchor a. Undo any preliminary M orientation as well. Both requested optional positions use this same map. Existing optional sites on an advance by row j have new coordinates (lag+1,row−j). They stay put on an internal arrival. A requested site is given if in Y, otherwise copied if it matches a previous optional position, otherwise absent. Both requested sites are checked disjoint from the restored ordinary set. Thus all new bits have actual representatives, even with symmetry ties.

The address maps are injective on the tested domains. G uses a unique code for the leader and its two neighbors, followed by nine base-four digits. O uses anchor 5 and eleven base-five digits or anchor 6 and one of eight ordered neighbor pairs followed by nine base-five digits. The latter pair has one digit in {3,4} and one in {0,1}. M uses anchor 4 and eleven base-five digits or the fixed marked prefix and nine base-six digits. The encoder and range tests enforce these domains. T separates adjacent and separated leaders and explicitly decodes each target address back to the original word. The enumeration checks inverse addresses on admissible inputs. Sparse lookup uses the number of set bits before a valid address as its rank. The stored witness is always an actual image of the canonical word.

Each bit has four origins (absent, given, copy first, copy second). Excluding two ways to duplicate a copied site leaves 14 patterns. A target has r ordinary sources and a subset of the two optional sources, with total between one and four. There are 4+4+4+3=15 such patterns. One slot packs 210 times the destination index plus the joint pattern. Separate arrivals leading to the same index still have separate slots. Decoding for any source condition gives the exact rate and next two bits, including rate zero when no required source is present.

### Expected time between advances

Use integer scale S=10⁹. A sweep transforms old prices V to W. Let d count ordinary arrows including advances, a and b count arrows from ordinary sites into the first and second optional sites, u and w count their respective exits to ordinary targets, and χ indicate adjacency of the two. For condition j define

    Pⱼ = S + Σₑ rate(e,j) C(e,j).

Here e ranges over packed slots. C is the price at the decoded destination and condition. It uses V for an advance and W for another ordinary arrival. The four equations are

    W₃ = ceil(P₃ / (d+u+w))
    W₁ = ceil((P₁ + (b+χ)W₃) / (d+u+b+χ))
    W₂ = ceil((P₂ + (a+χ)W₃) / (d+w+a+χ))
    W₀ = ceil((P₀ + aW₁ + bW₂) / (d+a+b)).

Each denominator counts active arrows. With k such arrows, the next event is uniform among them and the mean wait is 1/k. The extra terms account for fills within the same ordinary word. A nonexistent position has zero incident rates. The enumeration orders phases M,T,O,G and processes descending rank within each. For every active slot the program verifies an internal destination lies strictly before the current batch and an advancing destination in this or a later batch. It reads all four prices before overwriting a batch. Thus the in-place sweep evaluates exactly the indicated old and new values. There are at most two fills before an ordinary event, and a strictly decreasing batch index at each internal ordinary event.

By induction in this order and on the number of missing bits, if Y is time to the next advance and t the resulting state, then

    E[S Y + V(t) | s] ≤ W(s).

Every column starts in G or O, including after the four seed arrows. In fact, after an advance only the advancing row leads, and the presence of another old leader determines O versus G. The transition builder selects just these phases on advance. Define B to be the maximum of W−V on all four conditions of G and O. Telescoping conditional expectations bounds the mean time for n advances by (nB+max V−min V)/S.

Only the last sweep proves the inequality used here. To find V the program starts at zero and uses the sequence (0,1,3) three times followed by two zeros. With g the first new price, subtract g. On a nonzero step k also add ceil(k(W₀−g−V₀)/2) to all four entries in each O or G word and reset M,T to zero. Corrections are applied after the sweep. O and G never read M, checked on the stored slots, so after T the M space can hold the corrections. The final maximum is taken before shifting, with no correction or convergence assumption.

### Return to the axis

For fixed n run a block with the four seed arrows and n advances. The last arrival has horizontal displacement n+4. Its vertical displacement is bounded by a finite Hₙ since the event count is deterministically bounded by the batch and fill order. Restart at that arrival with fresh future clocks. Independently choose the vertical orientation by a fair coin at the start of each block. Translation invariance, reflection symmetry and the strong Markov property give independent centered vertical increments. After k blocks the expected absolute vertical displacement is at most Hₙ√k by the second moment bound. Return to row zero using successive vertical arrows, each taking mean time one. Consequently

    E T(0,(k(n+4),0)) ≤ k [4 + (nB+max V−min V)/S] + Hₙ√k.

Divide by k(n+4) and let k grow for fixed n. Fatou's lemma and the given almost sure limit bound μ by the limiting right side. Sending n to infinity gives μ ≤ B/S.

### Integer bounds and graph size

| Phase | Ordinary words | Raw address capacity |
|---|---:|---:|
| M | 3,291,146 | 5¹¹ + 6⁹ |
| T | 4,734,601 | 9·4¹⁰ + 2·26·58·4⁶ |
| O | 4,503,917 | 5¹¹ + 8·5⁹ |
| G | 2,905,521 | 35·4⁹ |

* Temporary shifts use at most six mask bits. Digits, individual weights, variation sums (at most 60), scores (at most 80), labels (−1 through 59), rate encodings (at most 28) and slot counts (at most 72) fit signed bytes. Rank totals use wider sums. T has 58 flank triples, 26 with a backed anchor. Address polynomials, even with temporary digits up to eight, are below 10⁸ in magnitude. All raw addresses, sparse ranks, and 25-bit indices with a frame from 0 through 23 above them fit signed 32 bits.
* There are 15,435,185 words, 61,740,740 conditional prices and 277,410,829 slots. The packed value is at most 3,241,388,849, fitting unsigned 32 bits. Flat price indices are below 61,740,740. Within a batch there are at most 24,000·72 slots, so offsets fit signed 32 bits. The four entry and exit counts are at most four each. Together with χ they occupy 13 unsigned bits. The ordinary rate is tested in [1,96], with observed maximum 37. Each conditional rate is at most 105.
* Stored prices are checked within ±2S before assignment to signed 32 bits. A price is widened to signed 64 bits before multiplying by a slot rate ≤ 4. Each reduced sum has magnitude ≤ 210S. W₃ has magnitude ≤ 3S by d ≥ 1. The two intermediate numerators have magnitude at most S + 2S(d+u) + 3S(b+χ) or the interchanged expression. Division by the corresponding rate still gives magnitude ≤ 3S after ceiling. The same estimate applies to W₀. Even bounding every term by 3S, all numerators including rounding are below 317S in magnitude. The code computes ceil(q/l) as (q+l−1)//l for positive l and either sign of q.
* New prices, differences and corrections use signed 64 bits. Before range checks, the residual has magnitude ≤ 6S and the corrected proposal ≤ 13S. Residuals and proposals are checked within ±2S before storage. An in-place shift is range checked using both extrema first. There are 4·3,291,146 cells available for 7,409,438 residuals.

## Reproduction

Use `python3 -I run.py` with assertions enabled and NumPy 2.2.6. The program rejects optimized Python. No other data or network access is needed. It releases the upper graph before the lower search. The printed hashes identify proposed integer arrays for diagnostics only. The final line is issued only after comparing both results with the claimed decimal strings using exact fractions.

The initial self-check independently enumerates the 210 slot patterns and evaluates their four conditions by set membership. It samples addresses across all four phases, checks address round trips, compares the component formula to direct cyclic run counts and counts neighboring arrows with scalar sets. For positive, zero and negative starting values it compares 24 high-gap recurrence steps to direct rational sums. These checks supplement the full graph closure, price inequalities and lower scans.

### Observed verification

The official `tools/oma.sh check eden-fpp-time-constant-z2` exited 0 in the single-CPU Docker sandbox (image `lts-biology-run:ba0c7bb96b07`). The wrapper reported 344 seconds. The program measured 343.470 seconds including 190.462 seconds through the upper calculation. Linux peak process RSS from `getrusage` was 1,517,428 KiB (about 1.447 GiB). The self-checks passed. The separate `biology_claim.py` comparison of the captured output with the claim and problem JSON exited 0 and reported `target established`. That comparison checks the problem target. The stricter comparison with #5182 is given at the top.

The last upper sweep gave B=436,283,336 over all 29,637,752 start prices. At the final lower rate the six-row envelope had maximum 98,755,655. The seven-row envelope had maximum 4,205,031 with 20,544 positive entries. After the eight-row correction the largest equal and unequal finite tests were −47,720 and −84,492 respectively. The cleared signed tail was −2127771850290664800657124194421178694. Four times the positivity coefficient was 1,114,346,626. All signs are checked before printing the interval.

## Provenance and license

Modified for mrcoven94 with OpenAI Codex. This adapts @astandrik's Apache-2.0 joint program and proof from desk #5182 (astandrik-4, supplied source SHA-256 `1f0b045866d5bcc46fd15d5babb69ae8f7043892cb9ee8fca3627c201fc3b3dd`), following desk #5068 and [PR 409](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/409). Original notices remain in the source. In particular the twenty-sweep description in the inherited notice refers to the earlier version. This version uses eleven sweeps. Changes include the component filter, extended optional positions, mixed-radix checks, reduced memory and schedule, seed compression, accelerated seven-row search, signed transfer to an eight-row potential, longer final gap scan and independent small checks.

The lower proposal and scanner build on @aaroncaoyiran258, [PR 398](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/398), revision 13d5a5c603026f62309b638170feb182bed77539. The stopping and transfer arguments draw on @TheBeems [PR 382](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/382) and earlier PRs 327, 331, 345, 366 and 383. The seed descends from [PR 366](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/366). Related work includes [PR 411](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/411). The signed seven-row correction and its tail allowance come from @astandrik.

The upper graph follows @lucasfreund2-cmd [PR 375](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/375) and earlier work by green87945, rajsqr, vick33, ururk and matthew-walters. The conditional record and sparse indexing follow @aaroncaoyiran258, desk #4748 and #4798. The joint two-site transport, flank restoration, 210-pattern representation and delayed price correction are due to @astandrik. The restart uses the argument of PRs 382 and 383.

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
