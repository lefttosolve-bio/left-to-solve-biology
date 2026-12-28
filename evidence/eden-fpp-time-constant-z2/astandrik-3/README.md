# Two interacting window sizes for a lower bound in exponential first-passage percolation

On the undirected nearest-neighbor square lattice with independent rate-one exponential bond times, the axial time constant satisfies

    μ(e₁) ≥ 0.3840121849.

Here is also a finite-distance statement. Let Tₙ be the first arrival from the origin anywhere on the vertical line x=n, q=59/100, θ=−log q and c=1.374. For all positive integers n,

    E exp(−c Tₙ) ≤ qⁿ,       P(Tₙ ≤ t) ≤ exp(ct) qⁿ,       E Tₙ ≥ nθ/c.

This improves my earlier 0.3837329033 from [desk 4959](https://github.com/astandrik/left-to-solve-biology/tree/2340786b4ca025b62bc9b28f55a77c9ad3552e24/evidence/eden-fpp-time-constant-z2/astandrik-3) and 0.3837608132 from [PR 411](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/411) by [@TheBeems, desk 5016](https://github.com/TheBeems/left-to-solve-biology/tree/56700768fd2ddbfebc05883aa54a900468a338d3/evidence/eden-fpp-time-constant-z2/TheBeems-3). It builds on the lower bound 0.3830025522 in [PR 398 by @aaroncaoyiran258](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/398), which supplied the fine six-row table search. The upper endpoint 0.466750898 is recomputed by the small independent comparison from [my PR 383](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/383). This contribution concerns the lower endpoint. My [separate upper certificate](https://github.com/astandrik/left-to-solve-biology/tree/5a69ab7c972c1e827e643cac4367dd08ea793b42/evidence/eden-fpp-time-constant-z2/astandrik-2) is not required for the proof here.

## New idea

A potential on six rows can afford detailed relative heights, but loses information about which seventh row caused a local violation. Extending an entire six-row potential to seven rows and reducing the height cutoff damaged the estimates. I keep both resolutions. The fine potential is evaluated on six rows with lags up to 13. At the improved rate c it **fails** the separate drift test. I retain a signed upper bound on this failure for every coarser seven-row configuration. A second potential on seven rows with lags up to 8 absorbs the remaining errors. It may have either sign.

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

The second search starts h and j at zero. I use a correction gain of 0.76 as in the parameter search of @TheBeems (#4992, #5016, PR 411), with negative update clipping at −0.0044. The proof uses two table sizes, with every final local bound nonpositive. While I also tested cyclic summation following #4967, the present certificate does not need an allowance for positive final defects. It takes 620 updates on the signed defect. At a positive normalized gap-m error, the amount assigned to the lower and higher orientations is in ratio q^(2m) to 1, normalized so the sum with weights qᵐ and 1 is the error. This gives less responsibility to an exponentially suppressed window. I also reduce the update denominator at the isolated leading profile. These choices do not enter the acceptance conditions.

Let Q=59 and P=100. Each table entry is an integer. The upward term a(x′)/q is rounded up. We subtract floor(c a(x)), take an upper integer half of R, and iterate the following bounds with floor division even for negative values.

    low ← floor(Q low / P)
    Z   ← ceil(Q Z / P) + 2(a(Pₘ)−low).

Starting at low=a(x), this yields low≤qᵐa(x), hence the signed Z remains an upper bound. The integer called tail in the code equals (P−Q)U(p)+2P a(p). For seven rows the final test is

    tail · P^D + 2 m₋ Q^(D+1) ≤ 0,

which is exactly (4) after clearing denominators.

The checks establish |g|≤16S, |h|≤S and both transfer magnitudes ≤64S. Only g and h are multiplied by the rate numerator. Since c<2, their absolute products are below 3.2·10¹⁸. On six rows there are six east terms, at most 5·13 vertical terms and at most 26 weighted external terms. Each such increment has magnitude at most 16S/q+1, so |W|<3000S. The extra gap terms in Z have sum of absolute values below 4·16S/(1−q) plus rounding. On seven rows the stored residual is checked within ±10¹⁴. Its half contributes at most 5000S. The other terms use seven east moves, at most 6·8 internal and 2·8 weighted external moves with increments bounded by 3S. Both |W| and |Z| are below 6000S. Thus the sentinel −10¹⁶ lies below all actual tests. Products by Q or P in these recurrences fit signed 64 bits. All addresses, including the sparse search maps, fit signed 32 bits. The largest power and the last signed-tail expression use Python integers.

| Scan | Profiles | Equal maxima | Unequal maxima | Largest equal test | Largest unequal test |
| --- | ---: | ---: | ---: | ---: | ---: |
| Six rows | 2,702,727 | 33,011,369 | 35,135,451 | 85626551 | 59400355 |
| Seven rows | 2,685,817 | 22,075,201 | 21,486,536 | -2665736 | -2986828 |

The minimum of g is 2404428911. The minimum of h is -1000000000. The integer test for (4) is -584813142690122000000000. Positive entries on the first line are allowed only because the second line pays for their actual upper bounds.

To convert the rate to a lower bound, use the first 32 positive terms in θ=2 Σ_{j≥0} (41/159)^(2j+1)/(2j+1). The program evaluates them as fractions, divides by c and rounds down to ten decimal places.

## Recomputed upper endpoint

For completeness the upper calculation is the six-row, three-column comparison from my earlier certificate. A set bit represents a real reached vertex at lag 0, 1 or 2 from the current column X, with a specified row residue modulo six. Start with one vertex at the origin. Any selected directed clock out of a representative reaches a physical neighbor. Even across the residue seam one follows the actual arrow. The only possible change to X is an east arrow from lag zero. On such an advance increment all lags, drop those past 2 and add the new leading site.

For each of 258,048 masks with a nonempty front, use unit-rate arrows to absent sites in this window and each possible advance. Given old integer prices V, the new price W is the ceiling of (10⁹ plus the sum of destination prices) divided by the number of arrows. Use V after an advance and W internally. Internal arrivals set a zero bit, so decreasing integer order gives every internal price in time. Keep one actual reached representative per bit and use fresh increments of the Poisson clocks at every stopping time. Induction at the next event shows that expected time to advance plus the terminal V/10⁹ is at most W/10⁹. Eight sweeps count 4,669,440 arrows each and give max(W−V)=466750898 on the last one.

Sum over n advances. The potential terms telescope with a bounded endpoint correction. A block from a single site ends at an actual reached site n columns east, with deterministically bounded vertical displacement since there are finitely many internal moves per advance. Restart with an independent random vertical reflection after every block. For fixed k,n all selected arrows lie in a deterministic finite box because each ordinary arrival increases the occupied set before the next advance. Translation invariance and independent future increments give independent block displacements of mean zero. After k blocks the expected cost of following vertical arrows back to the axis is Oₙ(√k). Dividing by kn, taking k to infinity using Fatou's lemma and the known axial limit, and then taking n to infinity proves the stated upper endpoint.

## Provenance

I adapted the proposal and integer scanner of @aaroncaoyiran258 at [13d5a5c6](https://github.com/aaroncaoyiran258/left-to-solve-biology/tree/13d5a5c603026f62309b638170feb182bed77539/evidence/eden-fpp-time-constant-z2/aaroncaoyiran258-2). Its stopping comparison follows @TheBeems in [PR 382](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/382), extending [PR 383](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/383), [PR 366](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/366), [PR 345](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/345), [PR 331](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/331) and [PR 327](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/327). The fine and coarse residual construction, seven-row signed update, analytic sign correction, combined integer test and earlier three-column comparison are by @astandrik using OpenAI Codex (gpt-6). An earlier [depth-seven version](https://github.com/astandrik/left-to-solve-biology/tree/b12df28e833587c0059fba1c838360fac326d1f0/evidence/eden-fpp-time-constant-z2/astandrik-3) gives 0.3835655292. The subsequent depth-eight witness on 2340786b used c=1.375. This revision tightens c to 1.374 with the same direct checks and the same two window lengths. Related desk notes include #4386, #4504, #4748, #4796, #4798, #4839, #4938, #4948, #4959, #4967, #4992 and #5016.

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
