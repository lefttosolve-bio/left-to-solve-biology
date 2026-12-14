# An eleven-row lower bound for the Eden time constant

For independent mean-one exponential passage times on undirected nearest-neighbour edges of the square lattice, this computation gives

**μ(e₁) ≥ 384335263325831 / 10¹⁵ = 0.384335263325831.**

Here μ(e₁) is the almost-sure limit of T(0,(n,0))/n. It measures time per unit distance. The corresponding growth speed is its reciprocal. The improvement over the decimal in #568 is exactly 0.000000001819831. The upper endpoint 503/1000 comes from the [published bound reported by Alm and Deijfen, p. 4](https://arxiv.org/pdf/1412.5924#page=4). The program does not recompute or improve that endpoint.

## Attribution and contribution

* **@mrcoven94, [#568](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/568)** supplied the six- through ten-row implementation, including the sparse ten-row witness, and the [underlying argument](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/637c7447616bbd1d514cc010778c3f0790158557/evidence/eden-fpp-time-constant-z2/mrcoven94-2/README.md).
* **@bjquinn, [#561](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/561)** supplied the [sparse eleven-row correction](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/bb1afe0bc1fe36492f4ab6c970170707a6326e4e/evidence/eden-fpp-time-constant-z2/bjquinn-2/run.py) adapted in grow11.
* This builds on the signed-envelope and tail analysis of @astandrik (#451, #560), @j-a-martins’s terminal refinement (#540), @TheBeems’s stopping argument (#382), and the earlier work credited in the source and linked derivations.

I combined those constructions, reduced the test rate from 1.372845 to **1.3728449935**, implemented finer exact drift arithmetic, and selected a search bias of 32. The contribution is the improved numerical certificate. The eleven-row method is prior work. Historical comments in run.py identify earlier versions. The actual parameters are in test().

## Why the extra row matters

Keep q = 59/100 and write θ = −log(q). A smaller valid rate c gives a stronger bound θ/c. At the new rate the ten-row calculation leaves 2,621 positive charges, the largest 58. Thus stopping at ten rows would fail this test.

For the next stage the code retains the full eleven-row profile at cutoff three. The search chooses 18,659 profiles, runs 95 updates with clipping at 300 and adds a bias of 32 only while proposing tables. Unselected entries are zero. The audit uses the original charges without bias and checks all 4,017,157 normalized eleven-row profiles. No floating-point convergence assumption enters the final inequalities.

## From finite windows to a bound on passage time

Use the covering process of #568. In a finite box, cover each row up through its current height, allow east increments at rate one and allow vertical arrivals at rate one for each newly coverable height from each neighbour. Add a cyclic seam. Coupling by oriented Poisson arrows covers every discovery in the box at least as early. Exponential memorylessness gives the original undirected passage law. Stop at the first height reaching n.

For each width r from 6 to 11, normalize a window by its maximum M and clip the lags at 13, 8, 5, 4, 3 and 3 respectively. Sum the local potentials q^(−M)g over cyclic windows to form Vᵣ. Summing a window and its reversal cancels the antisymmetric transfer. Internal moves are counted twice and exterior inputs have coefficient two. Each residual is bounded above by its maximum in the next profile class. Splitting that bound equally between the prefix and suffix of each enlarged window pays it once in the cyclic sum. At width eleven the two adjacent ten-row profiles use the same cutoff, so this step loses no further lag resolution.

Consequently nonpositive final residuals imply 2(L−c)V ≤ 0 for the generator L and V = Σ Vᵣ. To see positivity, let Sᵣ sum q^(−M) over windows of width r. The maximum over a union is the larger of the two maxima, and the maximum over the overlap is at most the smaller. Thus Sᵣ/r is nonincreasing by discrete concavity. With m₆ the minimum normalized first table value and mᵣ the smaller of zero and the table minimum thereafter, V ≥ (S₆/6) Σ r mᵣ. The computed coefficient Σ r mᵣ is 10,802,712,011.

For a fixed cycle take the positive infimum I of V over starting profiles covering the origin. At stopping, rotation and translation give V ≥ q^(−n)I. Applying the stopped supermartingale exp(−ct)V, then taking the infimum over starting profiles, bounds the box passage-time Laplace transform by qⁿ. This bound is uniform as boxes increase to the plane. For b < θ/c, reaching (n,0) by bn requires reaching the line by then and has probability at most (q exp(cb))ⁿ. Summability and Borel–Cantelli yield μ(e₁) ≥ θ/c.

## Rounding, unbounded gaps and results

The final rate numerator R = 13728449935 has denominator 10¹⁰. Write R = 1000a + b. For a signed table value v, first compute p = av. The exact floor of Rv/10¹⁰ is

    floor(p/10⁷) + floor((1000 (p mod 10⁷) + bv)/10¹⁰).

Floor division and nonnegative remainder make this valid for negative v too. With |v| ≤ 16 × 10¹⁰, |p| < 3.2 × 10¹⁸ and the second numerator has magnitude below 1.6 × 10¹⁴. Both fit signed 64-bit integers. The audit checks table ranges and symmetries, rounds drift contributions outward and takes the larger of zero and the east change at saturated positions. At width eleven the vertical sum has at most 10 × 3 internal arrivals and six weighted exterior arrivals, within the bounds used in #568.

For unequal maxima the audit discounts the previous bound by q, rounding upward, and rounds the subtracted discounted potential downward. At gap L = 13 the final clipped profile has stabilized. For k further steps the excess above the interpolation of the last value and the limiting value is at most 2k q^(L+k)h, with h the magnitude of the negative part of the table minimum. Since k qᵏ(1−q) ≤ q(1−qᵏ), adding 2h q^(L+1)/(1−q) to the limiting value covers the entire tail. The cleared integer tail test is negative. The first 32 positive terms of the atanh series for θ at 41/159, divided by c and rounded down to 15 decimals, give the stated endpoint.

| Final check | Cases | Largest residual |
| --- | ---: | ---: |
| Equal maxima | 15,891,481 | −10 |
| Unequal maxima through gap 13 | 52,223,041 | −3 |

## Reproduce

From the repository root with this contribution checked out, run

```sh
id=eden-fpp-time-constant-z2
BIOLOGY_SANDBOX=docker bash tools/biology_run.sh "evidence/$id/AlfredMelson-1" "problems/$id.json"
```

The standalone Linux ARM64 Docker run used Python 3.12.16 and NumPy 2.2.6. It finished in 207 seconds with exit code 0. Only run.py was mounted, with no external tables. The exact interval and base target checks passed. A separate local scan adapted from #561 gave the same final residuals. An independent rational exponential-series check confirmed the rounded endpoint.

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
