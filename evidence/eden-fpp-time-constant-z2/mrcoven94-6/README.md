# Five lags for the axial Eden time constant

For undirected square-lattice first-passage percolation with independent mean-one exponential edge times, this calculation gives

    3/10 ≤ μ(e₁) ≤ 4329867/10000000 = 0.43298670.

The upper endpoint improves on the 0.43382440 of mrcoven94-5 by 0.00083770. This replay keeps the short lower certificate. The separate [#660 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/660) gives the sharper lower bound 0.384744293750.

Run `python -I run.py` in the official Python 3.12 and NumPy environment. The script reads no input and rejects optimized Python. The last line contains the interval as JSON. All decisions in the proof use integer or rational arithmetic. Timing and memory diagnostics are informational.

The one-CPU offline Docker replay used image `lts-biology-run:ba0c7bb96b07` with only `run.py` mounted. Wall time was 210.12 seconds including Docker startup. Peak RSS was 830684 KiB. The memory and memory-swap limits were both 2 GiB, with no container swap allowance. Both `-O` and `-OO` exited with status 1. An earlier run of the same file took 225.57 seconds and peaked at 830,628 KiB. The integer maxima agreed at each sweep. Allow for timing variation under load.

## What changed

At the front column, a row with a reached site can move the front east. Call such a row a leader. A site j columns behind has lag j. A distant site can still matter when it is the only route into a long stretch of empty rows.

The policy keeps the 13 cyclic row labels of mrcoven94-5 and adds a fifth column behind the leaders. Each extra eligible row doubles the number of subsets at a layer. Two changes help pay for the deeper search. When more than three rows lead, or more than seven remain uncovered, the policy reduces the layer budget. For long gaps it lets sites far from every covered row survive below the previous cutoff.

The verifier skips the subset calculation for empty eligibility masks at lags four and five. A single table of auxiliary positions serves both ends of each transition. The verifier multiplies ordinary prices by rates in 32 bits and sums in 64 bits.

| Stage | Count |
|---|---:|
| Canonical first two layers | 287,774 |
| Through lag two | 2,824,162 |
| Through lag three | 7,469,193 |
| Through lag four | 9,602,382 |
| Through lag five | 9,992,239 |
| Ordinary records after resolving ties | 8,948,673 |
| Records with one leader | 2,827,586 |
| Ordinary records times eight auxiliary masks | 71,589,384 |
| Physical price rows | 7,381,897 |
| Grouped ordinary transitions | 156,874,572 |

## Growth and the physical interpretation

Put independent rate-one Poisson processes on the two directions of every lattice edge. Start at the origin. The full growth follows every arrow out of a reached vertex. At a boundary edge the outward clock has a fresh exponential waiting time. This agrees with revealing the undirected edge weight when its first endpoint is reached, ignoring its timer if both endpoints become reached. A set of size m has total birth rate at most 4m, excluding explosion.

The policy follows only selected arrows. If its front is X, label (j,i) requires one reached vertex at horizontal coordinate X−j in row class i modulo 13, in a common translated or vertically reflected coordinate system. Distinct labels have distinct witnesses. At a vertical arrow take the actual lattice neighbor of the witness, including across the residue seam. The new endpoint belongs to the intended class. It may already have been reached. There is no need for two witnesses in the same row class to have the same vertical coordinate. No step transports a path between such witnesses.

Start by waiting for two successive east arrows on row zero, of total mean two. This supplies the seed with masks (1,1,1,0,0,0) and empty auxiliary mask. The program checks that this record exists among the starts. Each selected arrow uses a distinct source and direction, chosen from the record at a stopping time. Independent fresh increments give the indicated exponential race even when some unobserved vertices have already been reached.

Each leader's east arrow advances X by one, shifts old lags up by one, discards lags beyond five and installs the advancing endpoint at lag zero. Other selected arrows add a label without advancing. The policy can forget sites after any move.

## The ordinary layers

Write U and V for the masks at lags zero and one and H₁ for their union. Let c(H) be the positive part of the number of cyclic runs minus one, with zero for a full cycle. The code counts starts of runs by a one-bit cyclic shift. Put q=c(U)+c(H₁), capped by requiring q≤5. Lag one omits sites on leaders with both neighbors leaders. An isolated leader must have lag one, and an isolated run of two leaders must have lag one on at least one of them. The search minimizes U under rotation and reflection, then V under the remaining symmetries.

Initially H=H₁ and

    w = 2(|U|−1) + |V ∖ U| + 4q + max(0,|U|−3).

For lags j=2,3,4,5 use b=21,14,6,−1 respectively. At each layer put p=b−w−max(0,(13−|H|)−7). Begin with all rows outside H. Apply the following cumulative restrictions.

| Condition | Further requirement |
|---|---|
| p < 0 | At least one neighboring row is outside H. |
| p < −3 | Neither neighbor belongs to U at j=2, or to H₁ at j=3,4,5. |
| p < −6 | Neither neighbor belongs to H. |
| p < −9 | No row of H is at cyclic distance two. |
| p < −12 | No row of H is at cyclic distance three. |
| p < −16 | No row is eligible. |

Take any subset A of the eligible rows. Replace H by H ∪ A and add |A| + 4c(H) to w. In addition to these minima, lag two requires the isolated rows of H₁. The support check below includes these extra sites.

The table for each prefix holds a base address and an eligibility mask. The child number is the base plus the bits of the arrival layer restricted to that mask and packed together in row order. Two small tables handle the lower seven and upper six bits. The checker tests the indexing on every generated subset. For a reflection preserving U and V it can alias a record to its earlier reflected record. The code composes row maps. A frame 2a+e maps destination row i to (−1)ᵉ(i−a) modulo 13 in the incoming coordinates.

## Which arrows can fire

Ordinary targets are missing lag-zero sites, eligible missing lag-one sites and missing eligible minima at deeper lags. At q=5 restrict lag-zero targets to neighbors of U and lag-one targets to H₁ or its neighbors. Ordinary sources are the sites required by the six ordinary masks.

Three auxiliary bits track additional sites. Choose missing sites at lags 2 through 5 outside ordinary targets with at least one adjacent ordinary target. For lag j with a adjacent ordinary sources and b adjacent ordinary targets, rank by

    16(6−j) + 3a + 2b + 6·1{row outside H₁} − 5·1{leader row}.

Take the largest three scores, breaking ties by increasing lag then row. Missing slots are inert. A set bit on a real slot requires a witness. An absent slot can be filled from each adjacent ordinary or present auxiliary source. This sets just that bit. A present auxiliary site may also supply ordinary arrivals.

Group ordinary arrows by arrival label, keeping each advance separate. Let Y be the ordinary sites plus the arrival in the new lag coordinates before discards. The lookup suggests a destination and a row map. For each lag the program checks that the actual stored destination mask is supplied by Y under the map. There is one conditional case. If lag two lacks a required site, the code checks that the move is an arrival at lag one, that the sole deficit is directly behind the arrival, and that the entire rate consists of the single auxiliary source there. The move then has positive rate only with that source present. This allows a previously optional witness to become mandatory.

For each destination auxiliary slot use the same row map. Set it if supplied by Y, otherwise copy the matching old auxiliary bit after any lag shift, or clear it if none matches. A copied bit cannot be used twice. The source and destination slots of each record come from the same immutable table. Its three entries are distinct except for inert slots. These checks prove preservation of witnesses by induction. The proof needs closure from the seed and the tested inclusions, so it does not require that every enumerated record be reachable.

## The integer inequality

Let S=10⁸. Assign an input price V(s) to every single-leader state s, including its mask. For a fixed ordinary record let d count ordinary arrows from ordinary sources, including advances. Let aᵢ count ordinary sources entering slot i, uᵢ count ordinary targets accessible from it, and χᵢⱼ be the adjacency indicator between slots. For mask m write

    bᵢ(m) = aᵢ + Σ_{j in m} χᵢⱼ
    D(m) = d + Σ_{i in m} uᵢ + Σ_{i outside m} bᵢ(m).

The degree is positive because there is always an advance. For each ordinary group e let rₑ(m) count its active arrows. Read Cₑ(m) at the destination and transferred mask, using V for advances and the current sweep W for internal arrivals. Compute

    W(m) = ceil((S + Σₑ rₑ(m) Cₑ(m) + Σ_{i outside m} bᵢ(m) W(m ∪ {i})) / D(m)).

The search orders records by the rank of the lexicographic tuple giving leader count, number of additional rows at lag one and numbers of additional rows at lags two through five. Add 16 times the leader count and the number of leaders with lag one to the rank and sort in decreasing order. The proof checks the resulting order directly. Every internal ordinary transition goes to an earlier index. A batch ends before the first record that would read an internal destination in that batch. Every advance enters a single-leader record at the same or later index, so the input price is still intact. The checker evaluates the masks from seven down to zero before overwriting a batch. Each auxiliary fill increases the mask.

There are finitely many moves between advances. The next ring has mean waiting time 1/D(m) and each available arrow has probability 1/D(m) of being first. Induction gives, for time Y to the next advance and its resulting state t,

    E[S Y + V(t) | s] ≤ W(s).

The final sweep takes the maximum B of W(s)−V(s) before overwrite over all 22,620,688 start masks. The calculation gives B=43,298,670. Summing conditional expectations, the expected time for n advances from the seed is at most (nB + max V − min V)/S. The maximum on the last sweep alone proves the result.

## Getting to the axis

Start a block from one reached vertex, perform the two seed steps and then n advances. Follow the last advancing vertex. Its horizontal displacement is n+2. Its vertical displacement is bounded in absolute value by some finite Hₙ since the number of arrows is bounded and every witness descends from the block start. Restart independently at that vertex, using a fair independent vertical reflection for each block. Spatial invariance and fresh increments at stopping times make the displacements independent and centered, so the expected absolute total vertical displacement after k blocks is at most Hₙ√k.

Follow fresh vertical arrows to row zero at that column, at mean cost one per step. This gives the plane estimate

    E T(0,(k(n+2),0)) ≤ k [2 + (nB + max V − min V)/S] + Hₙ√k.

Divide by k(n+2) and let k tend to infinity with n fixed. Fatou's lemma and the almost sure limit in the problem statement give the bound on μ. Letting n tend to infinity yields μ≤B/S.

## Replay details

Start with zero prices. The first four sweeps use a scalar predictor adapted from #559 and #610. On scalar data, Q takes the weighted mean over ordinary groups with weights rₑ(0)+rₑ(7), ignoring fills, using the same internal and advance order. The sum of weights is 2d plus the sum of all three exit counts, since the full mask adds every auxiliary source once. Round each mean to nearest with ties upward. Subtract the first computed mean from the result. Let g be the first mask-zero value in the full sweep. Form R=W(0)−V(0)−g on starts. Set α=1024 if max |R|<50000 and α=1 otherwise. With U=Q(αR), Z=Q(U), the proposed next start prices are

    W(m) − g + floor((14U + 59Z + 10α)/(20α)).

The fifth sweep uses only common centering by g. The predictor only chooses input prices. Neither convergence nor stationarity is assumed. The successive maxima before centering are 55,409,951, 44,313,078, 43,375,373, 43,310,285 and 43,298,670.

### Storage checks

The checker maps logical index i to physical row i−r+e if i<r and i−r otherwise. Here r=1,566,776 counts records with at least four leaders, and e=3,429,868 counts those with at least three. The first e rows undergo a permutation. The first r records with two leaders then reuse the storage of records with at least four. The checker tests that no source from e onward reads a logical index below r, and that single-leader records read only logical indices at least e. Starts have their own unshared range. The same mapping is used for every target. Batch boundaries split the ranges at r, e and the first start. Scalar predictions use multi-leader storage only after a complete sweep, with the start residual saved separately.

Each auxiliary output is absent, supplied or copied from one of three inputs. Excluding repeated copies gives 86 transfer maps. There are 27 nonempty combinations of ordinary rate and auxiliary source subset with at most four arrows. The program tabulates all 2,322 combinations on all eight masks. Each batch stores low address bits directly and compresses the high byte and a byte indexing its frequent transition types with zlib. An escape stores the full type separately. The program unpacks each batch and verifies exact equality of both the addresses and the types before discarding the original arrays.

### Integer ranges

* Row sets use 13 bits. Auxiliary positions lie between 26 and 77 or are −1 for inert slots. Shifted positions are at most 90. Frame indices are below 26. Prefix offsets, cumulative subset counts, order keys and the packed row numbers with five frame bits fit signed 32 bits. The largest level has 9,992,239 entries and the final record index fits 24 bits. The frame lookups are followed by the direct inclusion checks, so the proof does not depend on the search finding an optimal representative.
* Each ordinary group has source code at most 4+8+16+32, and each record has at most 91 groups. Entry and exit counts are at most four each. They occupy the low 18 bits of a 32-bit unsigned record, followed by three adjacency bits and the ordinary degree. The code checks 1≤d≤96. Each additional position contributes at most four arrows for any mask, so D≤108.
* Stored prices are checked within ±2S. A stored price times an ordinary rate has magnitude at most 8S. Even the scalar predictor uses weight at most eight per group, giving a product bounded by 16S. Both fit signed 32 bits. The reductions and all fill costs use signed 64 bits. By induction over the fills, the absolute numerator before rounding is at most 3S D, since at least one arrow advances with price bounded by 2S and fills have absolute value at most 3S. Adding D−1 and taking floor division computes the ceiling for either sign. The new prices pass the stronger ±2S check before storage.
* Scalar inputs scaled by 1024 have absolute value below 51,200,000. Total scalar weight is at most 216, so weighted sums have magnitude at most 432S. Correction numerators are bounded by 146S+10240. The code checks ranges before storing proposals. The lower proof uses unbounded Python integers and fractions.

## Short lower certificate

Every simple path avoids immediate reversals and any consecutive four steps containing all four directions, since those steps return to the same vertex. Record its last three directions. For an allowed new step with horizontal increment dx, the integer transition operator A assigns weight 80·(16/5)ᵈˣ, i.e. 256, 80, 25, 80 in east, north, west, south order. The checker constructs the positive vector v=A¹⁶1 and checks 10Av<3901v entrywise.

Thus the sum of (16/5) raised to horizontal displacement over length-m simple paths from the origin is at most C(3901/800)ᵐ for a fixed C. This follows by bounding the all-ones vector by a multiple of v and absorbing the first three steps in C. For any such path P its passage time has Laplace transform (1+s)⁻ᵐ at s>0 by edge independence.

Take s slightly larger than 3901/800−1 with (3/10)s<log(16/5). Such an s exists because the checker verifies the strict inequality at 3901/800−1 using the first eight positive terms of twice the inverse hyperbolic tangent series at 11/21. Indeed (1+11/21)/(1−11/21)=16/5. For paths ending at (n,0), the union bound and the exponential Markov inequality now give

    P(T(0,(n,0)) < 3n/10)
      ≤ C exp(n[(3/10)s − log(16/5)]) Σₘ ((3901/800)/(1+s))ᵐ.

Loops can be erased since passage times are nonnegative. Both the geometric series and the sum over n converge. Borel–Cantelli gives μ≥3/10.

## Credits

This is mrcoven94-6, prepared by @mrcoven94 with OpenAI Codex. It extends the nested subset policy, support checks and verifier of mrcoven94-5. The program adapts the Apache-2.0 comparison and checker of [#610 (mrcoven94-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/610), including the auxiliary-site method, price predictor and lossless packing. Earlier work includes @s-d-h in [#584](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/584), @astandrik in [#559](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/559), [#450](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/450) and [#383](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/383), and the component budget of [#419 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/419). The program retains earlier modification notices and credits.

The sharper lower-bound work includes [#660 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/660), [#568 (mrcoven94-2)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/568), [#653 (AlfredMelson)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/653) and [#561 (bjquinn-2)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/561).

Background includes Eden (1961), A two-dimensional growth process, Hammersley–Welsh (1965), First-passage percolation, subadditive processes, stochastic networks, and generalized renewal theory, Alm–Parviainen (2002), [Lower bounds for the time constant in a first-passage percolation model](https://doi.org/10.1017/S0963548302005266), and Auffinger–Damron–Hanson (2017), 50 Years of First-Passage Percolation.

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
