# A six-width bound for axial growth in exponential first-passage percolation

For independent mean-one exponential passage times on undirected edges of the square lattice, the claimed interval is **0.38433408574 ≤ μ(e₁) ≤ 0.466750898**. The improvement concerns the lower endpoint. The upper endpoint comes from a compact calculation included so that this program checks both endpoints. Standrik reports a smaller upper endpoint of 0.434953314 in a separate computation. The exact time constant remains unknown.

Run `python -I run.py` with Python 3.12, NumPy 2.2.6 and assertions enabled. All proposal data are embedded. Acceptance depends on the regenerated integer tables, exact arithmetic and upward rounding. The final line is JSON with exact endpoints.

## Where the improvement comes from

The [five-width method of PR 451](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/451), refined in [PR 540](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/540), uses windows of six through ten rows. PR 540 reported 0.3843340577 at rate 1.3728493. Our candidate 7342 obtained 0.38433405869 from the strict margin in the same tables.

We retain those tables, reduce the test rate to 1.3728492 and recompute all envelopes at the new rate. The ten-row tests alone now have positive worst residuals of 687 and 321. We retain the entire eleven-row profile at depth three. This gives a signed charge for every valid eleven-row word. A new potential and transfer on those words absorb the positive residuals. The maximum remaining integer residual is −28 after combining twelve-row constraints.

### Search and check

The original proposal through width ten follows PR 451 with the additional 65 steps of PR 540. The final search at width eleven selects the 22,655 profiles whose charge exceeds −100,000. It initializes two zero arrays, performs 95 updates with a negative clip of 300, and leaves the other entries zero. The selection, an artificial addition of 65 to the selected charges, and the floating-point updates only guide the search. The two resulting arrays are rounded to integers. In particular the checker never drops a constraint on account of the search threshold or adds the artificial 65.

The test begins again with the exact six-row data at the new rate. At the last stage, audit checks **all 4,017,157 valid eleven-row profiles** with their original charges, including all profiles outside the selected set. The incoming envelope must be symmetric and defined on exactly the valid profiles. The scanner also checks symmetry of the potential, antisymmetry of the transfer, coefficient ranges, positivity and both finite and infinite gap bounds.

| Width | Depth | Last gap | Equal cases | Unequal finite cases | Upper cap | Minimum |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 6 | 13 | 13 | 33,011,369 | 35,135,451 | 74,954,557,419 | 3,174,609,244 |
| 7 | 8 | 8 | 22,075,201 | 21,486,536 | 521,104,075 | −1,000,000,015 |
| 8 | 5 | 15 | 7,343,321 | 19,334,865 | 56,553,371 | −99,999,998 |
| 9 | 4 | 14 | 8,192,761 | 23,673,734 | 11,369,479 | −48,000,002 |
| 10 | 3 | 13 | 3,899,059 | 12,863,851 | 450 | −221,413 |
| 11 | 3 | 13 | 15,891,481 | 52,223,041 | 26 | −1,595 |

The final stages cover 255,130,670 finite cases, including all six widths. The positivity sum is 10,813,423,682. At the last width the worst equal residual, worst unequal residual and rounded infinite-gap bound are −42, −28 and −1683. Thus s = 28 and M = 75,543,584,820. The global rate becomes

    c′ = 13728492/10⁷ − 28/(2M) = 12963743746408643/9442948102500000.

The rational logarithm lower approximation divided by c′ exceeds 0.38433408574925. The stated endpoint rounds down to eleven decimal places. For comparison, summing (1−q)^j/j from j=1 through 110 and adding the remainder bound (1−q)^111/(111q) gives −log(q)/1.3728493 < 0.384334057703.

## From negative residuals to an improved rate

Let q = 59/100, c = 13728492/10⁷ and L be the generator of the cyclic height process described below. Write w(u) = q^(−max u) and S_r for the sum of w across the cyclic windows of length r. The arrays are in integer units. Let b be the largest width, V the sum of the window potentials, and M the sum over widths of the positive parts of the largest coefficients in the g arrays.

The scanner gives three upper bounds for the final normalized residual. They cover equal maxima, all explicitly checked positive gaps, and the limiting term with its tail allowance. The largest of these upper bounds, with the tail rounded toward positive infinity, is −s. A strictly positive integer s is required. The tail interpolation is a convex combination of terms at most −s, so this same bound applies to every gap.

The transfer calculation then gives

    2 (L − c) V ≤ −s S_(b+1).

For every prefix u of an extended window v we have w(u) ≤ w(v). Hence S_r ≤ S_(b+1) for all r ≤ b. Even with signed arrays,

    0 < V ≤ Σ_r max(0,max g_r) S_r ≤ M S_(b+1).

Together these inequalities imply

    L V ≤ c' V,   c' = c − s/(2M).

This step uses no monotonicity of signed tables or scanner entries in c. The arrays and the tested c stay fixed. The rate changes only in the global generator inequality. In particular a strictly negative residual has quantitative value for the entire process, including states not sampled in the search.

## Model and comparison

The edges of the undirected square lattice have independent mean-one exponential weights. Let T(0,x) be passage time and μ the almost-sure limit of T(0,ne₁)/n supplied by the problem. We work on the horizontal axis. A lower bound on μ limits the model speed from above.

In a finite box [−N,n] × [−N,N] with N ≥ 6, use independent rate-one Poisson clocks for oriented nearest-neighbor arrows. An arrow out of a reached vertex marks its destination reached. The law is the undirected exponential process. When the first endpoint of an edge is reached only one direction can matter, and its waiting time is a fresh rate-one exponential. After both endpoints are reached, neither direction matters. The infected set in the plane cannot explode since the total rate is at most four times its size.

Cover the rows by heights H_i, joining the top and bottom rows cyclically. Every site at horizontal coordinate at most H_i is covered. Each height advances by one at rate one. For each adjacent row j it jumps to each integer a in (H_i,H_j] at rate one. These rates arise from the same east and vertical arrows, with extra arrows outside the box and at the seam. A west arrow cannot escape a covered half-line. Thus from any deterministic profile covering the origin the first time σ that a height reaches n is at most the first time the box process reaches x=n. Heights are nondecreasing. Before stopping the states lie in a finite set depending on the initial profile, and the east clocks ensure almost sure stopping.

## What each integer test proves

At width r a window u has a profile x_i = min(D,max(u)−u_i). Its potential is G(u)=w(u)g(x), and its transfer is J(u)=w(u)f(x). The scanner checks that g is symmetric and f antisymmetric under reversal. Let V_r sum G over the cyclic windows and V sum V_r over the chosen widths.

For a right exterior height z put E(u,z)=I(u)+2X(u,z)−cG(u)+J(u), where I sums the changes in G from internal and east jumps and X sums changes from that single exterior neighbor. On a window v of length r+1, add E from its first r entries looking right and from its last r entries in reverse looking left. Call this A_r(v). Its cyclic sum is 2(L−c)V_r. The transfer terms cancel, and each direction of exterior input appears twice.

Begin with B_6=A_6. At each intermediate width collect an upper envelope R_(r+1) for B_r(v)/w(v), keyed by the clipped profile at the next cutoff, taking the maximum with its reflection. At the next width add half the incoming charge w(u)R_r(x(u)) for each of the prefix and suffix windows u to A_r, giving B_r. The two halves count each charge once on the cycle. Summing the final B_b therefore bounds 2(L−c)V from above.

In units of w(u), the scanner starts with f−floor(cg) plus the upward-rounded incoming half-charge. A tip advancing east increases the maximum by one, so it uses ceil(g(new)/q)−g. A positive lag falls by one. At a saturated lag the maximum of that change and zero covers longer true lags. Within a row pair all possible vertical arrivals are summed using integer prefix sums. Both ends of any jump entirely below the clipping threshold have the same clipped lag. Write U for the normalized internal cost including drift and charge, and W(x,t) for this cost plus twice the exterior change from an outside lag t.

If the two windows have equal maxima, both contain a zero lag. The scanner enumerates all such words, including all possible clipped outside lags. The count is (D+1)^(r+1)−2(D+1)D^r+D^(r+1) by inclusion and exclusion.

Otherwise reverse the word, if necessary, so the right endpoint is m ≥ 1 above the first maximum. Put y_i=min(D,x_i+m), P_m=(y_0,...,y_(r−2),0), Y_m=(0,y_(r−1),...,y_1). After dividing by the higher weight, the two costs add to

    Z_0 = W(x,0)
    Z_m = q Z_(m−1) + 2 (g(P_m) − q^m g(x))
    H_m = Z_m + W(Y_m,y_0).

Each new exterior height discounts all previous contributions by q and adds one possible arrival at that height. The scanner rounds q Z up and each successive discounted g down. The inequalities hold for both signs. The envelope key is (x, t) in the equal case and (y,0) otherwise, clipped again at the next cutoff. Nonincreasing cutoffs make this exact.

For p=(0,D,...,D) and m ≥ D, Y_m=p, P_m is its reversal and the higher window receives no exterior contribution. Put H_∞=U(p)+2g(p)/(1−q), h=max(0,−min g), and let J be the last gap explicitly checked. J=D at widths six and seven, and J=D+10 thereafter. Iterating the real recurrence gives

    H_(J+k) ≤ q^k H_J + (1−q^k) H_∞ − 2k q^(J+k) g(x).

Since k q^k (1−q) ≤ q(1−q^k), a bound on both H_J and H_∞ + 2h q^(J+1)/(1−q) covers the whole tail. At the final width the latter fraction has numerator ((100−59)U(p)+200g(p))100^J + 2h·59^(J+1) and denominator 41·100^J. The denominator is essential when extracting a nonzero margin.

## Positivity and stopping

For two consecutive windows the maximum on their union is the larger maximum, while the overlap maximum is at most the smaller. Summing shows S_(r+2)+S_r ≤ 2S_(r+1), with S_0=0. Hence S_r/r is nonincreasing. With m_6 the minimum on valid words and m_r=min(0,min g_r) at larger widths, V ≥ (S_6/6) Σ r m_r. The checked coefficient is positive.

Let I be the infimum of V over profiles covering the origin on the chosen cycle. It is positive since S_6 ≥ 1 there, and finite by the flat profile. Rotating a highest row at stopping to row zero and translating by −n shows V at stopping is at least q^(−n) I. The same holds if the target is already reached. Applying the generator inequality to the stopped process, then Fatou's lemma, gives

    E exp(−c' T_box) ≤ E exp(−c' σ) ≤ q^n V(initial)/I.

The box law is independent of the initial cover, so taking the infimum gives q^n. Increasing boxes exhaust all finite paths to the line. Bounded convergence transfers the estimate to the plane. Reaching ne₁ requires reaching the line. For every a < −log(q)/c', the probability of reaching ne₁ by time an is at most (q exp(c'a))^n. Summability and the almost-sure limit give μ ≥ −log(q)/c'. The program uses only the first 32 positive terms of 2 atanh(41/159) to lower-bound this logarithm, with rational arithmetic.

## Integer safety

The scale is 10¹⁰. The six-row g lies between zero and 16 scales and is above one fifth of a scale on valid profiles. Subsequent g arrays lie between −0.5 and 1 scale. Transfers have absolute value at most 64 scales. Incoming charges have magnitude at most 10¹⁴ on valid profiles. The missing-entry sentinel is excluded there. The largest product of a rate numerator and g is below 3.2 × 10¹⁸. Even counting eleven east terms, 130 internal jumps and 26 exterior terms at 48 scales each, |W| is below 1.4 × 10¹⁴. The discount recurrence with q=0.59 bounds |Z| by 1.4 × 10¹⁴ as well, since each additive update costs under 65 scales plus rounding. These bounds fit signed 64-bit arithmetic even when multiplying Z by 59. Grid addresses fit signed 32 bits. All tail powers, sums of caps, rate adjustments and logarithm calculations use Python integers or fractions. Floating point is used only to propose arrays.

## Upper endpoint

The independent upper calculation follows Standrik's PR 383 via PR 451. Keep a reached representative of each occupied row residue modulo six at column lags 0, 1 and 2. Start with the origin. Selected arrows from representatives are physical lattice arrows, including at the residue seam. Ignore arrows whose destinations are already represented. An east step from lag zero shifts the window one column, drops lags beyond two and records the new leader.

For each mask with a nonempty leading column, sum a scale of 10⁹ and the destination prices for all allowed arrows, then divide by the number of arrows, rounding up. Use the previous sweep's prices after an advance and the new prices for internal arrivals. Internal arrivals strictly increase the mask, so a decreasing pass is sufficient. Conditioning on the first ring gives an upper bound on the expected waiting time plus the expected terminal price. Each sweep checks 258,048 masks and 4,669,440 arrows. The last maximum increase over the previous price bounds time per column after telescoping, up to a bounded initial correction.

For a block of n advances, the vertical displacement is bounded for fixed n by the finite number of internal additions and advances. Restart successive blocks from their endpoints with independent random vertical reflections, using fresh clock increments. After k blocks the expected absolute vertical displacement is O_n(√k), by independence, zero mean and finite variance. Vertical arrows can return to the axis at this expected cost. Fatou's lemma and the axial limit, first as k grows and then as n grows, give the stated upper bound.

## Attribution

Prepared for bjquinn with OpenAI Codex (GPT-6). The additional width-eleven controller, the lower test rate and the full integer checks at this rate extend [our earlier candidate 7342](https://github.com/bjquinn/left-to-solve-biology/tree/1b80e29e58a4b891a9f4921260d61ace333c6794/evidence/eden-fpp-time-constant-z2/bjquinn-1). That candidate introduced the rate conversion and the tail normalization used for it. The program retains the attribution comments for its antecedents. The Unix-specific memory reporting was removed for portability.

* The base program is Anton Standrik's [PR 451](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/451), [pinned source](https://github.com/astandrik/eden-fpp-lean/blob/fd00196a80c774dca98157cc0abf645d2a794d41/evidence/eden-fpp-time-constant-z2/astandrik-8/run.py), SHA-256 a72e1b4541c78cc3bde53c35f1aa073b62c8837ab5a7ebc995b28b321b9c499d. His [supplement](https://github.com/astandrik/eden-fpp-lean/blob/fd00196a80c774dca98157cc0abf645d2a794d41/SOURCES.md) addresses the findings in desk candidates 6304 and 6163 and the checks in 6885 and 6884. The 13-row upper program is separate.
* The ten-row proposal adds the 65 updates described by j-a-martins in [PR 540](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/540). Before instrumentation or changes the reconstructed program has SHA-256 a2222ba085f3ba2df27b62279e50dc0ecb886e73c8fa68c29bee422d102dd62f.
* Earlier work includes mrcoven94's [PR 419](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/419), aaroncaoyiran258's [PR 398](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/398), TheBeems's [PR 382](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/382), the [seed in PR 366](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/366) and the earlier work in PRs 327, 331, 345, 383, 411, 417 and 427. See the original references in PR 451 for provenance of the search, transfers and comparison arguments.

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
