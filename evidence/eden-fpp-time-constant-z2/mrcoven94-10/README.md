# Unequal lag cutoffs for axial exponential first-passage percolation

For independent mean-one exponential times on undirected nearest-neighbor edges of the square lattice, this calculation gives

    0.386000302100 ≤ μ(e₁) ≤ 0.47918767.

This is mrcoven94-10. The lower endpoint improves on 0.385800967729 from #698 (mrcoven94-9) by 0.000199334371. The independent upper comparison is unchanged from #679. For the sharper upper bound 0.43298670 see #676 (mrcoven94-6).

Run `python -I run.py` with Python 3.12 and NumPy 2.2.6. Only the program itself is needed. Optimized Python is rejected. The verifier checks both endpoints using integers and fractions before printing the final JSON line.

## What changed

The last potential distinguishes a lag of five from a lag of six or more at the two ends of each eight-row window. The six interior lags still saturate at five. The end rows receive the exterior jumps. Keeping an extra level there lets the last table use slack from the seven-row calculation that was lost when both lags were grouped together. The full table now has 7²·6⁶ cells. The proof also handles an interior row that is clipped more coarsely than its neighbor and a row whose cutoff differs between overlapping windows.

## Common growth law

Place independent rate-one Poisson clocks on the two directions of every bond. The full infection follows every ring out of a reached site. For each boundary bond, exactly one direction can lead to a discovery and its remaining waiting time is a fresh exponential. Equivalently, reveal an undirected weight when the first endpoint is reached and ignore that timer if the other endpoint is reached earlier. This gives the undirected FPP law. The total discovery rate from k reached sites is at most 4k, so the linear birth process comparison rules out explosion. The strong Markov property supplies fresh increments at policy decisions.

## Lower bound

### Faster process

Fix a positive target n. Restrict paths from the origin to the line x=n to the box [−N,n] × [−N,N] for N≥6. On the 2N+1 rows place integer heights Hᵢ with an additional cyclic seam, covering all positions up through the height on each row. Each height increases by one at rate one. For each adjacent row j and every height a satisfying Hᵢ<a≤Hⱼ it can also jump to a at rate one.

Start the covering chain with H₀≥0. Use the same oriented Poisson arrows as the box process and additional independent ones outside it and across the seam. A discovery in the box either lies in a covered half-line already or has exactly the arrow needed to cover it. A west arrow never leaves the covered half-line. Thus the first passage time σ for a height to reach n is no larger than the box time. From any deterministic starting vector below n the stopped process is finite-state and σ finite almost surely by its east moves. For a profile already at n or beyond it, use σ=0.

### Local inequalities

Take q=7/11, θ=−log q and c=11709450/10000000 for the final test. For a window u of length r, put M=max u, w(u)=q^(−M) and xᵢ=min(dᵢ,M−uᵢ). Use a common cutoff D=12 at r=6 and D=8 at r=7. At r=8 use d=(6,5,5,5,5,5,5,6) in left-to-right order. At each length use a reversal-symmetric integer table g and a reversal-antisymmetric integer table f. Define the potential G(u)=w(u)g(x), transfer J(u)=w(u)f(x) and Vᵣ as the sum of G over forward cyclic windows.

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

The increments are nonincreasing, so the averages Sᵣ/r of the first r increments are nonincreasing for r≥1. In particular Sᵣ≤(r/6)S₆ for r≥6.

For the positivity check only, add the following expression to each six-row term in its original units. Here yᵢ=q^(−uᵢ) for actual heights, prior to clipping.

    1500000 (y₀ + y₅) − 750000 (y₁ + y₂ + y₃ + y₄).

Each row appears twice at an endpoint and four times in the interior. These additions sum to zero. After division by w(u), the term yᵢ/w(u) is q raised to the true lag. The routine `gauge` rounds each signed contribution down individually. For clipped lag 12, it uses zero for positive contributions and −750000 q^12 rounded down for negative ones. These are lower bounds for every possible true lag at least 12. The resulting minimum over normalized six-row words is 3162156 in the original units, so m₆=6324312 in common units.

With mᵣ=min(0,min gᵣ) for r=7,8, multiplication by mᵣ reverses the comparison of Sᵣ with (r/6)S₆. Consequently

    V = Σ Vᵣ ≥ Σ mᵣ Sᵣ ≥ (S₆/6) Σ r mᵣ.

The verifier checks that the last coefficient is positive. Here 6·6324312 − 7·2231370 − 8·570000 = 17766282.

### Finite scanner and infinite gaps

Work in units of w(u) and include the transferred charge in U(x). Start with f(x)−floor(cg(x)) and add ceil(Rᵣ(x)/2) when r>6. For an east step at a zero lag, raise every other lag by one up to its own cutoff and add ceil(g(new)/q)−g(x). At a positive lag use the change in g on decreasing that lag by one. At lag dᵢ take the maximum of that change and zero, covering both true lag dᵢ and all larger lags.

For a vertical input from j to i, sum changes over new lags from the true lag of j up to but excluding xᵢ. An empty sum is zero. Higher lags than those in the sum cannot contribute because a jump staying at or beyond the target cutoff leaves the table address unchanged. Integer prefix sums evaluate these ranges. Using the stored lag of j works when it is exact or its cutoff is at least dᵢ. The remaining case is a source clipped at 5 feeding an endpoint with cutoff 6. The source can be at 5 or farther behind, so take the larger of the two sums with starting lags 5 and 6. This may overestimate different moves separately, which is safe.

Write W(x,t) for U(x) plus twice the exterior sum into the last row, from a neighbor at lag t. First consider equal window maxima. For a block of r+1 rows store the lags relative to the common maximum, using the larger of the cutoffs that apply to each row. At widths six and seven this gives uniform cutoff D. At width eight it gives (6,6,5,5,5,5,5,6,6). Write the resulting block as (a₀,…,aᵣ₋₁,t). Clip the first r entries to the table cutoffs to obtain x. Reverse the last r entries and clip them to the same table cutoffs to obtain y. Enumerate exactly the blocks for which both x and y have a zero. The bound is W(x,t)+W(y,a₀).

For unequal maxima reflect if necessary so the final row is m≥1 above the first window. Enumerate the same first r entries a relative to the first maximum, requiring a zero. Form x as before. Append zero to (a₀+m,…,aᵣ₋₂+m) and clip to the table cutoffs to obtain Pₘ. Clip (0,aᵣ₋₁+m,…,a₁+m) to obtain Yₘ. The larger cutoff on shared coordinates ensures that every address is correct, since adding m can only increase a lag. Put y₀=min(d₀,a₀+m). The bound in units of the higher maximum is computed by

    Z₀ = W(x,0),
    Zₘ = q Zₘ₋₁ + 2 (g(Pₘ)−qᵐg(x)),
    Hₘ = Zₘ + W(Yₘ,y₀).

Each new height rescales all previous terms by q and adds its two exterior contributions. In integers round qZ up and successively floor the discounted g down, even for negative values. Every resulting H is an upper bound.

For equal maxima the next key is (x,t) clipped to the next cutoff. At a positive gap it is (x₀+m,…,xᵣ₋₁+m,0) clipped to the next cutoff. Earlier clipping is harmless since cutoffs decrease. At gaps m≥D this key is fixed up to reflection. At width eight take D=6 for saturation of the whole word. For p=(0,d₁,…,dᵣ₋₁), define H∞=U(p)+2g(p)/(1−q). From gap D onward Pₘ is the reversal of p, Yₘ is p and the higher outside contribution is zero. Continue the real recurrence past the last explicitly scanned gap L, using the computed H_L as an upper bound. Then

    H_{L+k} ≤ qᵏ H_L + (1−qᵏ) H∞ − 2 k q^(L+k) g(x).

Since k qᵏ(1−q)≤q(1−qᵏ), the maximum of H_L and H∞+2q^(L+1)h/(1−q), with h=max(0,−min g), suffices. Use L=12,18,16 at widths six, seven and eight respectively. With Q=7,P=11 and T=(P−Q)U(p)+2P g(p), insert ceil((T+ceil(2hQ^(L+1)/P^L))/(P−Q)) into the saturated envelope cell of each intermediate level. The inner ceil is unnecessary on the positive first level. Check T P^16+2hQ^17≤0 separately on the last level.

### From the generator to the axial constant

For this fixed cycle take I to be the infimum of V=V₆+V₇+V₈ over starts with H₀≥0. Since S₆≥1 and the linear coefficient above is positive, I>0. The flat profile gives a finite upper bound on I. At stopping rotate a highest row to zero and subtract n from all heights. The result qualifies for the infimum. Translation scales the potential, so V at stopping is at least q^(−n)I. The finite-state generator inequality makes exp(−c(t∧σ))V(H(t∧σ)) a nonnegative supermartingale. Fatou and the covering property give

    E exp(−c T_box) ≤ E exp(−c σ) ≤ q^n V(H(0))/I.

The box law is independent of the chosen starting vector of the covering chain. Take the infimum over these vectors without assuming it is attained. On common undirected edge weights the box times decrease to the plane passage time Tₙ to the line because every finite path first reaching the line fits in a large enough box. Bounded convergence gives the transform above. If the process reaches (n,0) by bn then Tₙ≤bn. By Markov's inequality this has probability at most exp((cb−θ)n), summable for b<θ/c. Borel–Cantelli and the given almost sure limit imply μ(e₁)≥θ/c. The first 32 positive terms of θ=2 Σ_{j≥0}(2/9)^(2j+1)/(2j+1), evaluated as fractions and divided by c, give the lower endpoint rounded down to twelve decimal places.

### Reconstruction and exact checks

The six-row seed uses knots 0 through 6, 8 and 10. The last knot extends to 12. The seven-row seed uses lags 0 through 5 and 7. The last knot extends to 8. The offline search used trial iterations for both tables. The first seed uses denominators 20000 and 6000 for the potential and transfer. The second uses 2000 and 500. The offline search also used floating-point approximations to select seeds. Only integer seed data are embedded. The two guesses use signed differences encoded in four byte planes using Base85 and LZMA. The decoder reconstructs one orientation per reversal pair, omitting fixed points for the antisymmetric table. The predictor decrements the two largest positive coordinates separately and subtracts the joint decrement. If only one coordinate is positive use its single decrement. Interpolation, symmetrization and subsequent relaxation are integer operations.

The first two seed strings are unchanged from mrcoven94-9. That calculation used a 44/100 share of a trial at q=13/20 in the six-row seed before sampling and quantization. The eight-row proposal starts at zero with a uniform cutoff of five. For these 86 updates only, collapse both endpoint bins 5 and 6 into a single bin by taking maxima of the charges. Copy lag 5 to lag 6 at both ends of both tables and apply 68 more updates with the full mixed-grid charges. Only the final mixed-grid tables enter the proof. The #679 calculation trained the seven-row seed using the reconstructed six-row table at cutoff eleven. The verifier uses cutoff twelve for the six-row updates and audit. For a uniform grid, the proposal pairs a given overlap with its reflection. Exchanging the two external rows and reversing the overlap leaves the pair score unchanged. A triangular scan of positive endpoint lags updates the maximum in both orientations. The separate audit enumerates all ordered pairs. The proposal reuses the addresses for the higher window across all sweeps. The proposals at widths seven and eight include the first eleven continuations from saturation and the limiting value. The width-six scanner generates two envelopes. The first uses rate 11723200/10000000 solely to propose the seven-row tables. The second uses the claimed test rate c. The seven-row scanner uses only the second envelope and c. The eight-row scanner uses the resulting bound and the same c.

The program makes 33, 37 and 154 fixed-point updates at widths six through eight respectively. In each update, it balances the largest local defects in the two orientations by adjusting the symmetric potential and antisymmetric transfer. Momentum uses differences between successive proposed updates. All such operations are just a means of obtaining integers. The audit treats the resulting tables as arbitrary inputs and constructs the move sums, lag addresses, support, reversal checks and inequalities separately.

Use common units of 2⁻²⁴. The width-six calculation initially uses units of 2⁻²³. Multiply its potential, transfer and outward-rounded residual by 2 for the common units, which preserves each inequality. The program rescales the minimum and residual and leaves the invalid-address sentinel unchanged. The positivity test uses these common units.

| Width | Lag cutoff | Profiles | Equal cases | Finite unequal cases |
|---:|---:|---:|---:|---:|
| 6 | 12 | 1,840,825 | 20,944,741 | 22,089,900 |
| 7 | 8 | 2,685,817 | 22,075,201 | 48,344,706 |
| 8 | 6 at ends, 5 inside | 1,723,644 | 13,270,176 | 31,874,688 |

The last table has 7²·6⁶−6²·5⁶ normalized profiles. For the pair scan there are 7³·6⁵−6³·5⁵ choices for the first eight stored entries including the extra precision on the second row. Multiply by 16 for unequal cases. For equal cases inclusion-exclusion gives 7⁴·6⁵−2·7·6³·5⁵+6⁴·5⁵. The uniform scans use (D+1)^(r+1)−2(D+1)D^r+D^(r+1) for equal cases.

The three scans cover 158,599,412 finite cases. The seven-row scan passes a maximum of 31668 into the final table. The last scan bounds equal cases by -3489 and finite unequal cases by -1130. The signed tail test gives -12841961657638542945250.

The lower audit uses signed 64-bit arrays for values, signed 32-bit addresses and Python integers. Each full grid has fewer than 5 million cells. The audit checks the transfer magnitude is at most 64 times the scale. Potential magnitudes are at most 16 times the first scale or once the second, both at most 2²⁷. Thus the rate product is below 2⁵². The inherited valid charges have magnitude at most 10¹⁴. Even counting 8 east, 72 internal vertical and 24 weighted external terms each of size at most 3·2²⁷, the magnitude of W stays below 6·10¹³. The contraction by 7/11 in Z, with each extra term bounded by 4·2²⁷+6, keeps its magnitude below 7·10¹³. The intermediate products, sums of pairs and the twofold conversion of a first-stage envelope value fit in signed 64 bits. The invalid sentinel is excluded from arithmetic on charges. The geometric tail and logarithm series use unbounded integer and rational arithmetic.

## Upper bound from a moving window

The policy remembers three columns. A bit at (x,y) records a reached site x columns behind the current front and y rows above the last advancing site. In order of increasing lag x the row intervals are [−4,3], [−3,3] and [−2,2]. A single east arrow from the origin gives the initial marks (0,0) and (1,0). All marked sites remain reached in the plane. An unmarked site may have been reached already, which does not interfere with following a fresh arrow.

While waiting for the next advance, use every nearest-neighbor arrow from a mark to an unmarked site inside the window, adding the target to the marks. Also use every east arrow out of a front mark. The latter ends the wait. For an advance at row y, put a mark at (0,0) and transfer all old marks (u,t) to (u+1,t−y) that fit inside the window. This preserves the two initial marks. Between advances every connected run of front marks touches a mark one column behind it. The run starts from such a mark or grows by vertical steps. The checker enforces this property by starting at the front bits with a marked neighbor behind, propagating along marked front bits seven times, and checking that all front bits are reached. Shifting the mask right by seven and masking with 254 aligns lag-one bits 8 through 14 with front positions 1 through 7. The program checks closure under every enumerated arrow. Each arrow contributes separately even if multiple arrows produce the same successor.

Write S=10⁸. For a terminal price v, let h be the rounded cost of waiting for one advance including v in the next state. Evaluate states in decreasing number of marks. For each state with p eligible arrows use

    h = ceil((S + sum of h at internal targets + sum of v at advancing targets)/p).

An internal transition adds one mark. The first arrow is uniform among the p arrows and has mean waiting time 1/p. Induction shows that h bounds the expected scaled cost from above. Starting at v=0 use h as the new v four times. In the fifth evaluation take B=max(h−v)=47918767, so h≤v+B. All addresses fit in 20 bits and there are at most 80 arrows per state. Before each sweep the checker bounds v by 20S. Since at least one arrow advances, induction gives h≤21S. Even the numerator with the rounding increment fits in signed 64 bits.

Telescoping the price inequality gives expected time at most 1+(nB+max v−min v)/S for the seed arrow and n advances. This block moves n+1 columns east. Repeat it k times from the last advancing site, independently reflecting each whole block vertically with probability one half. The vertical displacements are independent by fresh clock increments and translation invariance. Each has mean zero and absolute value at most 4n. Thus the expected absolute total vertical displacement is at most 4n√k. Fresh vertical arrows return to the axis at this expected cost or less. This constructs a route in the full plane, so

    E T(0,(k(n+1),0)) ≤ k [1 + (nB+max v−min v)/S] + 4n√k.

Divide by k(n+1) and use Fatou's lemma with the almost sure axial limit as k tends to infinity. Letting n tend to infinity gives μ(e₁)≤B/S.

## Reproduction

With only `run.py` mounted read-only at `/work/run.py`, the offline Docker image `lts-biology-run:ba0c7bb96b07` ran `timeout -k 5 600 python -I run.py` from `/work` on one CPU with a 2 GiB memory limit and no swap allowance. Wall time was 199.004 seconds. The checker reported 198089 ms, including 418 ms for the upper bound, with 702616 KiB peak RSS. Docker reported zero peak swap. Standard output was 3873 bytes. Both optimized modes (-O and -OO) exited with status 1. Timing depends on the host and contention.

## Sources and attribution

Prepared by @mrcoven94 with OpenAI Codex. The lower proof and code are adapted from mrcoven94-9 and #687 (mrcoven94-8), based on #679 (mrcoven94-7), which extended #660 (mrcoven94-4), following #568 (mrcoven94-2) and #419 (mrcoven94-1). These build on contributions by @astandrik, @aaroncaoyiran258 and @TheBeems, including the local potential, transfer, conditioning, seed compression and signed-tail methods credited in the program. Related lower comparisons include #653 (AlfredMelson) and #561 (bjquinn-2). The upper price argument follows the approach in #610 (mrcoven94-3) and #660, using the policy and state enumeration from #679. See also the later upper calculations #670 (mrcoven94-5) and #676 (mrcoven94-6).

Background includes Eden (1961), A two-dimensional growth process, Hammersley–Welsh (1965), First-passage percolation, subadditive processes, stochastic networks, and generalized renewal theory, Alm–Parviainen (2002), [Lower bounds for the time constant in a first-passage percolation model](https://doi.org/10.1017/S0963548302005266), and Auffinger–Damron–Hanson (2017), 50 Years of First-Passage Percolation.

Additional references and license retained from #660 follow.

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
