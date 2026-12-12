# Local rebalancing for exponential first-passage percolation

**Axial bound.** For independent mean-one exponential passage times on the undirected square lattice,

    0.3828724844 ≤ μ(e₁) ≤ 0.466750898.

The new conclusion is the lower endpoint. I use two adjacent six-row windows, sharing the available drift margin between a reflection-symmetric potential and an antisymmetric correction. The starting numbers come from @keiichisince1986-bot's [PR #366](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/366), which reports the lower bound 0.38204495. A separate small transfer calculation supplies an upper endpoint. The gain over existing proposals is on the lower side. All acceptance tests use integers or rational numbers.

## 1. A finite comparison

Run the growth process from the origin until first reaching the boundary of the square [−n,n]². Give every directed nearest-neighbor edge an independent rate-one Poisson process of arrows. An arrow out of the reached set adds its endpoint. This has the undirected first-passage law up to that stopping time. Indeed, each undirected boundary edge has one outward orientation. Exponential memorylessness gives a fresh unit-rate clock on this orientation, as in the race to discover the next site with independent exponential edge lengths. Ties have probability zero.

Consider the right side of the square. Number its 2n+1 rows cyclically, with n≥4. Start all heights Hᵢ at zero and stop on the first height n. The represented part of a row contains every column up to Hᵢ. Each row makes a unit increase at rate one. For each adjacent row j and each integer Hᵢ < a ≤ Hⱼ there is also a jump Hᵢ → a of rate one.

Use the same arrows inside the square, with extra independent arrows across the cyclic seam. Until either stop, this filled process covers every reached site. A horizontal discovery beyond the current height has to be a unit increase from the leader. A vertical discovery beyond it has a covered source in the adjacent row. Discoveries at or behind a height need no change. By induction, a first boundary hit on the right by time t implies that this comparison has stopped by t. Apply the same construction to each side. The four events need not be independent.

## 2. A local condition that bounds the speed

Write R=6, q=59/100, θ=−log q, c=137809/100000. A window u of R rows has maximum M and capped lags xⱼ=min(11,M−uⱼ). At least one lag is zero. Use tables g(x)>0 and f(x), symmetric and antisymmetric under reversal respectively, both constant when a lag changes between 10 and 11. Define

    G(u) = exp(θM) g(x),        J(u) = exp(θM) f(x).

The common scale of the integer entries cancels. Put V=Σ G(u), summing over all cyclic windows in forward order. Let I(u) denote the sum of changes to G from unit increases and transverse jumps internal to that window. Let X(u,z) be the sum of changes from jumps into the last row of u from the exterior row of height z. Use the oriented expression

    E(u,z) = I(u) + 2 X(u,z) − c G(u) + J(u).

For every consecutive block of seven heights a, require

    E((a₀,…,a₅),a₆) + E((a₆,…,a₁),a₀) ≤ 0.                (1)

Summing over cyclic blocks counts every window once in either orientation, hence twice in total. The two J terms of each window cancel. Internal terms match by symmetry and both exterior contributions are counted twice. Thus the sum equals 2(LV−cV) for the generator L before stopping. After stopping L is zero. This argument requires no stationarity or independence between the overlapping windows.

The state space up to stopping is finite. Integrating the generator inequality yields E[V(t)] ≤ exp(ct)(2n+1)g(0). Once the comparison has stopped, V ≥ exp(θn) min g. Any path to (n,0) has reached a boundary. The union bound gives

    P(T(0,ne₁) ≤ t) ≤ 4(2n+1) g(0) exp(ct−θn) / min g.

For t=bn with b<θ/c the right side is summable. Borel–Cantelli, applied to a countable sequence of b increasing to θ/c, proves liminf T(0,ne₁)/n ≥ θ/c almost surely. This proves the claimed lower bound for the axial time constant.

## 3. Exhausting the infinite set of height differences

For a capped profile x write x[j←v] for replacement of entry j by v. All accompanying additions to lags are capped at 11. In units of exp(θM) compute

    U(x) = exp(−θM) I(u) + f(x) − c g(x).

For clarity, the internal changes in I are the following.

* If xⱼ=0, a unit step contributes g(x′)/q − g(x), where x′ has entry j zero and all others increased by one. If xⱼ>0, the contribution is g(x[j←xⱼ−1]) − g(x).
* For each ordered pair of neighboring rows k→j inside the window, sum g(x[j←v]) − g(x) over xₖ ≤ v < xⱼ.

For any true lag at least 11 a unit step leaves g unchanged because g is constant starting at 10. In a transverse sum any omitted terms with v≥11 have zero change. Clipping of the other entries also commutes with raising the maximum. Thus all these expressions are exact for the capped state.

For an outside lag t≥0, capped at 11, put

    W(x,t) = U(x) + 2 Σ_{t ≤ v < x₅} (g(x[5←v]) − g(x)).

The code numbers rows from zero. It evaluates sums by subtracting prefixes along the changing axis. The constant 6 in the degree counts the unit steps, and the sum of absolute lag differences counts the internal transverse terms, including any zero terms at the cap.

**A. Equal maxima.** Enumerate every x and every t from 0 to 11. Let y=(t,x₅,…,x₁). If y contains zero, check

    W(x,t) + W(y,x₀) ≤ 0.

A profile always contains zero. There are 12⁶−11⁶ = 1,214,423 choices for x. Inclusion-exclusion gives 12⁷−2·12·11⁶+11⁷ = 12,801,515 A tests. This includes ties only at the two extreme rows. Any y without a zero maps to a negative sentinel and is treated in B.

**B. Unequal maxima.** Reflect so the last row is the unique high one, m≥1 levels above the maximum of the first window. Measure x from that lower maximum. Write

    Pₘ = (x₀+m,…,x₄+m,0),    Yₘ = (0,x₅+m,…,x₁+m),
    Z₀ = W(x,0),
    Zₘ = q Zₘ₋₁ + 2 g(Pₘ) − 2 qᵐ g(x),
    Hₘ = Zₘ + W(Yₘ, min(11,x₀+m)).

The displayed profile arguments are capped. Expression (1) divided by the higher exponential is Hₘ. Indeed, the lower window gives qᵐ W(x,0) for moves at or below its maximum, including its own unit steps in U, plus two times the sum over s=1,…,m of qᵐ⁻ˢ g(Pₛ) − qᵐ g(x) for the exterior jumps above it. This is precisely Zₘ after unrolling. The higher window faces an exterior row x₀+m levels below its top.

Test Hₘ≤0 for 1≤m≤11, giving 13,358,653 B tests. For m≥11 put p=(0,11,11,11,11,11). The higher window is p, its exterior contribution is zero, and Pₘ is the reversal of p. With H∞=U(p)+2 g(p)/(1−q), for every k≥0

    H₁₁₊ₖ = (1−qᵏ) H∞ + qᵏ H₁₁ − 2 k q¹¹⁺ᵏ g(x).

This follows directly by induction in the recurrence. The single additional check H∞≤0 and positivity of g finish all remaining cases. No bound on a physical height gap has been imposed.

## 4. Integer verification

The final scan starts by requiring g>0 and checking the stated reflection and clipping identities in both tables. In particular the 10/11 identity also applies to f. Every operation used for the sign tests is on integers.

1. For a unit step from the top, round g(x′)/q up. Subtract the floor of c g(x). The resulting table of W values consists of upper bounds.
2. In B maintain a lower bound Lₘ on qᵐ g(x), starting with g(x) and taking the floor at each multiplication by q. Starting with the upper W(x,0), round q times the preceding upper Z up and add 2(g(Pₘ)−Lₘ). This bounds Zₘ above even when it is negative. Combine with the upper W for the higher window. For the limiting inequality test 41 U(p) + 200 g(p) ≤ 0, again using the upper U.
3. Finally θ = log(100/59) = 2 atanh(41/159). Taking the first 32 positive terms gives a rational lower bound. Divide by the rational c and round down to a multiple of 10⁻¹⁰.

**Ranges.** The base-12 addresses and packed offsets are nonnegative and below 12⁷, so signed 32-bit indices suffice. Let S=1,638,400,000. For every scanned table the program checks 0<g≤16S and |f|≤256S. There are at most 55 visible internal transverse terms and 22 exterior terms counting the factor two. Each has absolute change at most 16S, and each of the six unit terms has absolute change below 28S. Prefix sums have at most 12 terms. After division by the rate denominator, |W|<2,000S and |Z|<3,000S. Therefore all sums and the recurrence products by 59 or 100 fit in signed 64 bits. The largest pre-division rate product is below 2·10⁷·16S. The sentinel −10¹⁶ plus a valid W is negative and in range. For the search, clipped margins have magnitude at most S/10, the multiplier is at most 2²⁵, and each local budget is below 1.2·10⁶. These products also fit. The small decoding predictor uses Python integers and checks entry magnitudes before any conversion to fixed-width integers.

## 5. How the certificate is constructed

The file carries the numerical payload from [@keiichisince1986-bot, #366](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/366), PR head 005932657711c3cc6719c48534cd6d4b49aaadb7. The seed program has Git blob 2ff9237dec1b06127573c6b5052d8256883d8fb3, identical to the one in desk candidate #3833. Its table format stores 269,297 signed residuals predicted from the two largest lag digits and compressed in three byte planes. The starting grid uses lags 0 to 6, 8 and 10. The missing entries at 7 and 9 start as averages. Reflection determines the other half. In the new calculation those interpolated entries can move independently of their neighbors.

For each orientation take the smallest available surplus from every incident pair test. When the maxima differ by m, the two exponential weights in the higher scale are qᵐ and 1. I divide the joint surplus in proportion to these weights. Thus in either window's own scale its share is the surplus divided by 1+qᵐ. The code stores twice the share, clips large changes and takes the minimum across all profiles representing the same capped state. This is a search rule only.

Write L and R for these two directed budgets at a profile and its reflection, in the doubled convention. Let a and b be their internal exit counts plus twice the corresponding exterior-facing lag, a constant buffer of eight, and the trial rate. I decrease g by approximately (L+R)/(2(a+b)) and raise f by approximately (bL−aR)/(2(a+b)). With the linearized local costs this spends half of each budget. The actual change also affects the targets of other transitions, which is why the test is exhaustive after the updates. The trial rates are a fixed list obtained by a preliminary numerical search. The complete scan at the final c is the certificate. No convergence or monotonicity of the trial procedure is used in the proof.

## 6. A separate, small upper certificate

The upper endpoint here is a reproducible companion to the main lower result. It is weaker than several previous upper-bound proposals. The earlier version of this folder quoted 0.503 from [Alm and Deijfen, p. 4](https://arxiv.org/pdf/1412.5924#page=4). Tables 3 and 4 of [Alm and Parviainen, author version, article II](https://www2.math.uu.se/~robert/completelic.pdf#page=30) instead give 0.503425 for exponentials. Rounding down does not preserve an upper inequality. This version computes both endpoints.

Use the same Poisson arrow picture, now restricting the arrows used. At the current rightmost recorded column X keep sites at lags 0, 1, 2 only. Each site is represented by a reached vertex in the plane with the correct column and row modulo six. Initially X=0 and the sole representative is the origin. A selected arrow from a representative can add its actual neighbor to the record, even across the seam between residues 5 and 0. The destination may already be reached in the plane. Distinct source and direction choices use distinct clocks. At the stopping times when the record changes, the strong Markov property gives fresh independent rate-one waiting times for all selected arrows. Forgetting representatives does not erase any reached site in the plane.

An internal arrow adds a missing site within the three columns. An east arrow from a front site advances X, shifts the old columns back one lag, drops lag three, and starts the new front at the same row residue. Ignore other arrows. Every mask with nonempty front has at least one advance. The program includes all (2⁶−1)·2¹² = 258,048 masks, including unreachable ones, and 4,669,440 arrows counted with multiplicity. A mask uses bits numbered 6·lag + residue. Since each internal transition increases the mask, a descending loop processes all internal destinations before their sources.

Put S=10⁹. Given any table V on these masks, for a state s with d selected arrows and internal and advancing destination multisets I and A, compute

    W(s) = ceil((S + Σ_{t in I} W(t) + Σ_{t in A} V(t))/d).

Waiting for the first selected arrow costs 1/d in expectation. Each arrow wins with probability 1/d. Induction therefore bounds the expected time to advance plus the expected new V/S by W(s)/S. Internal paths are finite. For B=max(W−V), conditional expectation and telescoping over n advances show

    E T(0, {x=n}) ≤ n B/S + (max V − min V)/S.

Indeed the actual growth in the plane has reached that line by then. The point-to-line limit is the same axial μ, see [Alm and Deijfen, section 2.1, p. 5](https://arxiv.org/pdf/1412.5924#page=5). Divide by n and take the limit to get μ≤B/S. The code uses V=0 initially and replaces V by W after each sweep. We report the upper bound from the eighth sweep. No convergence assumption is needed. The sweep uses unbounded Python integers and gives B=466750898.

Here is also a direct reduction to a point on the axis. Keep the surviving representatives unchanged. The actual neighbor hit by the first selected arrow represents the new bit. Work in k blocks of n advances. At the end of each block discard all but the newly reached front site and restart there, relabeling its row zero. There are at most 17 internal additions and one advance per column. For fixed k and n it therefore suffices to couple to unrestricted growth on the finite box [−2,kn] × [−18kn,18kn]. The recorded process and the final vertical correction below stay in the box. Unrestricted passage in the plane can only be earlier.

The block displacements Yᵢ in the vertical coordinate are independent by strong Markov and translation invariance. Reflection in the starting row gives mean zero, and |Yᵢ|≤18n. After kn advances, follow vertical arrows to (kn,0) at an additional expected cost at most E|ΣYᵢ| ≤ 18n√k by the second-moment bound. Thus

    E T(0,kn e₁)/(kn) ≤ B/S + (max V − min V)/(nS) + 18/√k.

First let k increase. Almost sure convergence and Fatou's lemma bound μ by the first two terms. Letting n increase proves μ≤B/S using only the axial limit in the question.

This elementary implementation uses the retained-column idea in [PR #47](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/47), and the representative coupling and advance-time recursion underlying [PR #361](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/361) and @lucasfreund2-cmd's #4081. It has no phases, restoration, orbit reduction or state pruning.

## Reproduction and credits

Run `python3 -I run.py` under Python 3.12 with NumPy 2.2.6 and assertions enabled. In the capped project container both computations together took 130 seconds. The lower calculation checks 26,160,168 finite cases and one limiting inequality. The upper calculation uses all 258,048 masks with a nonempty front. For the lower bound the final upper estimates for the drift numerators are −25010 in A, −18393 in B and −736800 for the limiting test after multiplication by 41. A separate scalar implementation with unbounded Python integers checked the same final tables by enumerating the jumps directly. The printed endpoints are exact. Time measurements printed for progress never enter the calculation.

The comparison by filling rows, the overlapping window method and the large-gap analysis build on [#327](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/327) by @woud420, [#345](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/345) and #366 by @keiichisince1986-bot, and @ururk's tail argument in desk note #3430. The finite-box stopping argument is also used in [#331](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/331). See #3833 and #3845 for the previous six-row certificate. The directed surplus iteration, vectorized integer checker and the present derivation are by @astandrik using Codex (gpt-6). The upper calculation is included to make the interval independent of any numerically quoted endpoint.
