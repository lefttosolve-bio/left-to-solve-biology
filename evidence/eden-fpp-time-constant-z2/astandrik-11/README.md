# A tighter lower certificate for the axial time constant of exponential FPP

For independent Exp(1) passage times on the undirected nearest-neighbor bonds of the square lattice, the program certifies

    0.3843339737 ≤ μ(e₁) ≤ 0.466750898.

The lower endpoint improves [PR #451](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/451) by **0.0000001120**. This standalone program reproduces the lower endpoint of Theorem 1 in [Improved Certified Bounds for the Axial Time Constant in Exponential First-Passage Percolation](https://www.alphaxiv.org/abs/2612.eden-fpp-lean). The [evidence map](https://github.com/astandrik/eden-fpp-lean/blob/fd00196a80c774dca98157cc0abf645d2a794d41/SOURCES.md) lists the original programs and the additional integer scan. The separate 13-row upper certificate gives 0.434953314. Here the program recomputes the smaller six-row comparison from [PR #383](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/383) to stay within the single-run budget.

## What changes

The search uses exactly the schedule of [the original five-window program](https://github.com/astandrik/left-to-solve-biology/blob/85cd2e1fdcd139f0143ebdbb798f2be20d2d63f8/evidence/eden-fpp-time-constant-z2/astandrik-8/run.py). It finishes the ten-row refinement at 1.37285. Then the program freezes all ten integer arrays, discards the proposal envelope and rebuilds all four intermediate envelopes at **1.3728496**. It checks the fifth window at that same rate, including the infinite tail. This rate change requires a new check because the tables contain signed terms.

At the certification rate, the eight-row scan leaves 415,148 positive residual classes out of 1,690,981. The ninth row reduces this to 1,122 out of 989,527. The tenth row with lag cutoff three makes every final constraint nonpositive. The lower bound follows from a drift inequality and an exact rational lower approximation to a logarithm.

The transfer below works for any finite sequence of nonincreasing cutoffs. The coefficients of the sufficient positivity test grow linearly with the window length. I also verify the older sufficient test by repeated halving.

Run the included run.py with Python 3.12 and NumPy 2.2.6, assertions enabled. It uses no files or network as input. Floating point proposes the arrays. The final scanner reconstructs all constraints independently, in integers with outward rounding. None of the search rates, intermediate margins, iteration counts or floating-point diagnostics are acceptance tests.

For a finite box the oriented Poisson construction below has the undirected exponential first-passage law. Give both directions of each edge independent unit rate clocks. A ring out of a reached vertex can reach its neighbor. At a boundary edge only one direction is usable and its residual waiting time is a fresh exponential. At most four times the number of reached sites bounds the total discovery rate, excluding explosion in the plane.

# Lower comparison by five overlapping window lengths

## Faster process

Fix a positive target n. Restrict paths from the origin to the line x=n to the box [−N,n] × [−N,N] for N≥6. On the 2N+1 rows place integer heights Hᵢ with an additional cyclic seam, covering all positions up through the height on each row. Each height increases by one at rate one. For each adjacent row j and every height a satisfying Hᵢ<a≤Hⱼ it can also jump to a at rate one.

Start the covering chain with H₀≥0. Use the same oriented Poisson arrows as the box process and additional independent ones outside it and across the seam. A discovery in the box either lies in a covered half-line already or has exactly the arrow needed to cover it. A west arrow never leaves the covered half-line. Thus the first passage time σ for a height to reach n is no larger than the box time. From any deterministic starting vector below n the stopped process is finite-state and σ finite almost surely by its east moves. For a profile already at n or beyond it, use σ=0.

## Local inequalities

Take q=59/100, θ=−log q and c=13728496/10000000 for the final test. For a window u of length r, put M=max u, w(u)=q^(−M) and xᵢ=min(D,M−uᵢ). At r=6,…,10 use D=13,8,5,4,3 respectively. At each length use a reversal-symmetric integer table g and a reversal-antisymmetric integer table f. Define the potential G(u)=w(u)g(x), transfer J(u)=w(u)f(x) and Vᵣ as the sum of G over forward cyclic windows.

Let I(u) sum the changes in G from the east and internal vertical moves, and X(u,z) those from the outside neighbor of the last row, at height z. Use

    E(u,z)=I(u)+2 X(u,z)−cG(u)+J(u).
    Aᵣ(v)=E((v₀,…,vᵣ₋₁),vᵣ)+E((vᵣ,…,v₁),v₀).

The sum of Aᵣ over all cyclic (r+1)-blocks is 2(L−c)Vᵣ for generator L. Both orientations have the same internal terms and opposite transfers. Each exterior input occurs with the factor two.

Let B₆=A₆. For r=7,…,10, with u and t the first and last r rows of v, use

    Bᵣ(v)=Aᵣ(v)+[w(u)Rᵣ(x(u))+w(t)Rᵣ(x(t))]/2.

At each width r=6,…,9 the scanner groups the bounds on Bᵣ(v)/w(v) by the next, coarser profile x(v), takes their maximum and includes the reflected profile. This produces the reversal-invariant Rᵣ₊₁. Each word is the prefix of one block and the suffix of another. The signed residual is therefore paid exactly once. Summing and applying the last test gives

    2(L−c)(V₆+V₇+V₈+V₉+V₁₀) ≤ Σ B₁₀ ≤ 0.

## Positivity for an arbitrary number of windows

Let Sᵣ be the cyclic sum of the maxima of q^(−Hᵢ) over r successive rows. Thus Sᵣ is the sum of w for this width. Put S₀=0. The union of two consecutive windows of length r+1 has length r+2, and their overlap has length r. The maximum over the union is the larger of the two maxima. The maximum over the overlap, set to zero for an empty overlap, is at most the smaller. Sum over the cycle to obtain

    Sᵣ₊₂ + Sᵣ ≤ 2 Sᵣ₊₁.

The increments are nonincreasing, so the averages Sᵣ/r of the first r increments are nonincreasing for r≥1. Put m₆=min g₆ on normalized words, and mᵣ=min(0,min gᵣ) at each subsequent width. For r≥6 one has Sᵣ≤(r/6)S₆. For r>6 multiplication by mᵣ reverses this inequality. Hence

    V = Σ Vᵣ ≥ Σ mᵣ Sᵣ ≥ (S₆/6) Σ r mᵣ.

The last sum is 10,813,541,997 in the integer units. The same proof works with any positive base width. Independently, Sᵣ₊₁≤2Sᵣ by covering with two subwindows. The older test Σ 2^(r−6)mᵣ gives 387,227,830 here. Either estimate is sufficient.

## Finite scanner and infinite gaps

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

## From the generator to the axial constant

For this fixed cycle take I to be the infimum of V=V₆+V₇+V₈+V₉+V₁₀ over starts with H₀≥0. Since S₆≥1 and the linear coefficient above is positive, I>0. The flat profile gives a finite upper bound on I. At stopping rotate a highest row to zero and subtract n from all heights. The result qualifies for the infimum. Translation scales the potential, so V at stopping is at least q^(−n)I. The finite-state generator inequality makes exp(−c(t∧σ))V(H(t∧σ)) a nonnegative supermartingale. Fatou and the covering property give

    E exp(−c T_box) ≤ E exp(−c σ) ≤ q^n V(H(0))/I.

The box law is independent of the chosen starting vector of the covering chain. Take the infimum over these vectors without assuming it is attained. On common undirected edge weights the box times decrease to Tₙ because every finite path first reaching the line fits in a large enough box. Bounded convergence gives the transform above. For any b<θ/c the probabilities of reaching (n,0) by bn are summable by Markov's inequality. Borel–Cantelli and the given almost sure limit imply μ(e₁)≥θ/c. The first 32 positive terms of θ=2 Σ_{j≥0}(41/159)^(2j+1)/(2j+1), evaluated as fractions and divided by c, give the lower endpoint rounded down to ten decimal places.

## Proposal, integer ranges and counts

The six-row seed in PR 419 expands on grids with lag cutoffs 11, 12 and 13. Through width eight all six arrays agree with #5461. A proposal at each larger width uses a fresh envelope from all earlier widths at the indicated rate.

| Width | Proposal rate | Steps | Negative clip | Floor | Gain | Momentum | Final steps with momentum 0.10 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 7 | 1.3741 | 204 | 0.0044 | −0.10 | 0.76 | 0.72 | 22 |
| 8 | 1.373 | 180 | 0.0012 | −0.01 | 0.76 | 0.72 | 22 |
| 9 | 1.37288 | 215 | 0.00025 | −0.0048 | 0.72 | 0.72 | 22 |
| 10 | 1.372855 | 34 | 0.000006 | −0.00015 | 0.73 | 0.60 | 8 |
| 10 | 1.37285 | 56 | 0.0000009 | −0.00018 | 0.69 | 0.40 | 4 |

At widths nine and ten, W(x,t) is proposed by descending t. Reducing the exterior lag from t+1 to t introduces just one new term if the final lag exceeds t. The exact scanner still uses prefix sums. At width ten the first 34 steps supply the initial pair for a further 56 updates. Those final updates use the four envelopes at 1.37285. The independent integer test starts at width six with c=1.3728496 and reconstructs every envelope before testing width ten. The program uses actual rounded minima, including the small differences from nominal search floors.

Let S=10¹⁰. On the first grid g₆>S/5 for normalized words and 0≤g₆≤16S everywhere. The other grids satisfy −S/2≤gᵣ≤S. All transfers have |f|≤64S. Each incoming envelope has absolute value at most 10¹⁴ on valid words. Its sentinel −10¹⁶ is excluded there. The product of g and the rate numerator is below 3.2·10¹⁸ in absolute value. There are at most 10 east, 9·13 internal and 2·13 weighted exterior changes with absolute value at most 48S. Thus |W|≤96S+5·10¹³+1+153·48S<1.3·10¹⁴. By the geometric recurrence |Z|<1.3·10¹⁴, including the accumulated downward rounding of discounted g by less than 1/(1−q). Even 59Z+99 is below 8·10¹⁵ in absolute value. All array addresses fit signed 32 bits. The largest full profile grid has 14⁶ entries. Tail products and the logarithm calculation use unbounded integers.

| Rows | D | Profiles | Equal cases | Unequal finite cases | Worst equal | Worst unequal |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 6 | 13 | 2,702,727 | 33,011,369 | 35,135,451 | 115,242,090 | 76,667,343 |
| 7 | 8 | 2,685,817 | 22,075,201 | 21,486,536 | 19,316,268 | 9,506,860 |
| 8 | 5 | 1,288,991 | 7,343,321 | 19,334,865 | 2,059,780 | 1,222,148 |
| 9 | 4 | 1,690,981 | 8,192,761 | 23,673,734 | 277,888 | 20,980 |
| 10 | 3 | 989,527 | 3,899,059 | 12,863,851 | −529 | −2,241 |

The minima in order are 3,174,609,244, −1,000,000,015, −99,999,998, −48,000,002 and −211,336. At width seven T=−1600019319 yet the signed correction gives a positive ceiling of 3,233,656 in the saturated envelope cell. The cleared tail numerator at width ten is −511600729062624591451894339882608. An auxiliary C++ audit recomputed the 187,016,148 finite cases on the same ten tables. It reproduced every maximum and both positivity margins. At 1.3728495 the same auditor found a positive final equal-maximum residual of 1,032. This is a negative control for these particular tables. It does not imply optimality. The included Python program performs the full check at 1.3728496 without reading any external data. SHA-256 digests of the little-endian int64 arrays, in order g₆, f₆, …, g₁₀, f₁₀, follow.

    0ed986c3db6110229bda120c446c3983c4615b619ce4eed20a32d919c437c33c
    d1215da72a4e9cdb0219954f5d3fd8b36554a42b440cdd0c5c0a69ff0b7b5d79
    e5493d0d008f453c20eb8d0fdfd6146996aff195fc8167a65d022770893319ef
    ada54c04146620a7a04e1c4669e3ccdaee77f880ce92824f90eec685b0ebce1d
    d670897dd12029193ad5b025c17cb8e3ffd428bc480f33fbd7f9e44fea75ee1a
    26e86628a532870d09bf42c26e6d000977d6bbc3d07a7d426ab3eaf68c61500a
    36204a47a4cafc401a2d50834e1a7d19e1c65df0c6d1db401e004925b5347395
    574138095ba8145c28775306b4188b983cd058aa638d3e068c67c7eace991af3
    c3ff212ac22682d5c1bccffca8d869ca4eaa4e1cbe9decadedee6b4682deb16d
    546cd044f18291b3fd48d4df4dbc1d6bf56675522c0dcabd907bbf89d39632b4

## Recomputed upper endpoint

For completeness the upper calculation is the six-row, three-column comparison from my earlier certificate. A set bit represents a real reached vertex at lag 0, 1 or 2 from the current column X, with a specified row residue modulo six. Start with one vertex at the origin. Any selected directed clock out of a representative reaches a physical neighbor. Even across the residue seam one follows the actual arrow. The only possible change to X is an east arrow from lag zero. On such an advance increment all lags, drop those past 2 and add the new leading site.

For each of 258,048 masks with a nonempty front, use unit-rate arrows to absent sites in this window and each possible advance. Given old integer prices V, the new price W is the ceiling of (10⁹ plus the sum of destination prices) divided by the number of arrows. Use V after an advance and W internally. Internal arrivals set a zero bit, so decreasing integer order gives every internal price in time. Keep one actual reached representative per bit and use fresh increments of the Poisson clocks at every stopping time. Induction at the next event shows that expected time to advance plus the terminal V/10⁹ is at most W/10⁹. Eight sweeps count 4,669,440 arrows each and give max(W−V)=466750898 on the last one.

Sum over n advances. The potential terms telescope with a bounded endpoint correction. A block from a single site ends at an actual reached site n columns east, with deterministically bounded vertical displacement since there are finitely many internal moves per advance. Restart with an independent random vertical reflection after every block. For fixed k,n all selected arrows lie in a deterministic finite box because each ordinary arrival increases the occupied set before the next advance. Translation invariance and independent future increments give independent block displacements of mean zero. After k blocks the expected cost of following vertical arrows back to the axis is Oₙ(√k). Dividing by kn, taking k to infinity using Fatou's lemma and the known axial limit, and then taking n to infinity proves the stated upper endpoint.

## Credits and source

Adapted by @astandrik using OpenAI Codex (gpt-6). This revision separates refinement from certification in the five-window construction of desk #5609 and PR #451. Earlier work starts with my [standalone lower calculation in #5461](https://github.com/astandrik/left-to-solve-biology/tree/7f6c051dd747c132f306b7fe072776e4da36f884/evidence/eden-fpp-time-constant-z2/astandrik-6), separated from the upper graph in #5293 following @paramshah10's timeout report in #5393. In #5546 @mattbromage reported overlapping timeouts on the original and a different 8-row rate trial. My new steps here are the transfer through widths nine and ten, the linear positivity criterion, a boundary recurrence for proposals at these widths, and the complete integer replay of five tables of potentials and five transfers. [PR 419](https://github.com/mrcoven94/left-to-solve-biology/tree/ac506489c3fb2b228730f4ced86f046dbccd1884/evidence/eden-fpp-time-constant-z2/mrcoven94-1) by @mrcoven94 introduced the requantized seed, the shorter proposal schedule, the momentum update and the transfer to width eight with the longer gap scan. In #5461 I adapted the final level to lag 5, changed its update method, checked the signed residuals at rate 1.373, and bounded the decoding of the numeric seed. The two-scale signed correction and upper comparison are from my earlier work in [PR 417](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/417), [PR 427](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/427) and [PR 383](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/383).

The six-row potentials build on @aaroncaoyiran258 in [PR 398](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/398), the stopping argument on @TheBeems in [PR 382](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/382), the seed on [PR 366](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/366) and earlier PRs 327, 331 and 345. See also my [PR 383](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/383), [PR 417](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/417) and @TheBeems's [PR 411](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/411). The signed seven-row correction, its tail allowance and the suffix grouping come from my earlier work.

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
