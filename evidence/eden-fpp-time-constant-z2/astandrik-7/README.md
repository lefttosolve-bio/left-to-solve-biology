# Independent three-site upper certificate for axial exponential first-passage percolation

On the undirected square lattice with iid mean-one exponential edge times, the axial time constant satisfies

    0.30 ≤ μ(e₁) ≤ 0.435934447.

I sharpen the upper endpoint 0.436283336 of [PR 419](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/419) by 0.000348889. The inherited lower endpoint 0.30 is justified by [Alm and Parviainen, 2002](https://doi.org/10.1017/S0963548302005266), [article II, Table 4](https://www2.math.uu.se/~robert/completelic.pdf#page=30), which reports 0.300282. This contribution concerns the upper endpoint. The exact constant is open.

## A shorter replay

The reviewer in #5393 exhausted the 600-second limit on the combined program [desk #5293](https://github.com/astandrik/left-to-solve-biology/tree/5612d37d459941b8b780998e0778e9ceb67b7722/evidence/eden-fpp-time-constant-z2/astandrik-5). This separate upper program uses the same physical graph but changes the proposal to seven prediction cycles followed by two ordinary sweeps. It retains all 15,435,185 ordinary words, 279,760,141 transition slots and 123,481,480 conditional prices on every full sweep. It needs no runtime input, random data or external services. Run python3 -I run.py with assertions enabled and NumPy 2.2.6. The final printed interval uses fraction or decimal strings.

The underlying policy augments a 12-row comparison with three optional sites per word, including transfers and fills between them. The 36-bit encoding keeps all eight prices within the memory cap. The only probabilities and costs used in the proof come from the full sweeps. The scalar predictor below chooses a table and supplies no assumed bound.

# Upper comparison on the plane

I start with the geometry of [my earlier two-site comparison](https://github.com/astandrik/left-to-solve-biology/tree/bbf18db5db96290c6e4e02b4f02abbc4b3f921d4/evidence/eden-fpp-time-constant-z2/astandrik-4). The fragmentation budget and deeper auxiliary positions follow [PR 419](https://github.com/mrcoven94/left-to-solve-biology/tree/ac506489c3fb2b228730f4ced86f046dbccd1884/evidence/eden-fpp-time-constant-z2/mrcoven94-1).

## Realizing the labels in the plane

Use independent rate-one Poisson clocks on both directions of every bond. A ring out of a reached vertex can reach its neighbor. At each boundary bond exactly one direction matters, so the active outward waiting times are independent exponentials. The reached set has the undirected exponential first-passage law. After k vertices have been reached its birth rate is at most 4k, ruling out explosion.

Our process selects just some of these arrows. Let X be its rightmost column. A pair (lag i, row j) records an actual reached representative at column X−i and row residue j modulo 12, up to a common rotation and reflection. Distinct labels are distinct vertices. A selected vertical arrow always moves to the physical neighbor of its source, including across the seam of the residue labels. Its endpoint need not be near other rows' representatives. We retain it even if the full process reached it earlier. All our arrows have distinct source-direction pairs. By the strong Markov property they have fresh independent residual waiting times. This justifies using a cyclic representation while walking on the plane.

Begin at the origin and use four east arrows along its row, retaining all five sites. Every leader (a row represented at lag 0) has an east arrow advancing X by one. On an advance all existing lags increase by one and the advancing row is rotated to row zero. Any other retained arrival is internal. It preserves X. No decision uses future arrows.

## Ordinary states

Minimum lags and emptiness here refer to ordinary records only. Each nonempty row keeps its minimum lag. Empty rows have infinite minimum. The table specifies the ordinary records. Additional optional sites are kept only when available. A backed leader has lag 1 as well as lag 0.

| Phase | Minima | Largest lag | Additional records |
| --- | --- | ---: | --- |
| G | One leader and no row starting at 1 | 4 | Leader lags 1 and 2, also lag 3 if one neighbor starts at 2 and the other beyond 3, or lags 3 and 4 if one starts at 3 and the other is empty. A neighbor starting at 2 may keep lag 3 if its outer neighbor starts beyond 3. |
| O | One leader and some row starting at 1 | 3 | Leader lag 1, also lag 2 if one neighbor starts at 1 and the other beyond 2. A row starting at 1 can keep lag 2 when either neighbor starts beyond 2. |
| T | Two leaders | 3 | Each leader keeps lag 1 when present. It may keep lag 2 if it lacks lag 1 or if adjacent to the other leader with its outside neighbor beyond 2. Follows the flank rule below. |
| M | At least three leaders | 2 | Each leader keeps lag 1 when present. Follows the flank rule below. |

For a nonempty row with minimum i let j be the least of the two neighboring minima and the phase limit. If i < j, restore every lag from i through j. Denote the entire ordinary set after restoration, including the flank rule, by R.

**Flank rule.** In T consider four consecutive rows A, B, F, E in either order, with A and B leaders, F starting at 1 and E starting at 3 or empty. In M require B a leader, F starting at 1 and E empty, without a test on A. Keep lag 2 of F. If B is backed, store a bit for whether the site is present, and admit arrows to fill it if absent. If B is unbacked its presence can be inferred.

If the configuration first arises because B becomes an unbacked leader, B previously had minimum at least 2. F already started at 1 and E was still beyond 2. Thus the old run in F included lag 2. If F first acquires lag 1 and neither neighbor has lag 1, its ordinary source must be lag 2 in F. Otherwise the site persists. The exact test below is decisive even for arrows from the three extra sites or a change of phase.

**Inductive check.** The seed decodes to precisely the five stated sites. The function `allowed_sites` lists absent sites at smaller lags than the current minimum within the phase limit and refillable backing positions. These are disjoint from R. For each ordinary target with a positive rate in any condition, including an advance, let Y be R with the new arrival, in the coordinates after any shift and rotation. The program encodes Y as a destination word t, restores its ordinary set, and checks R(t) ⊆ Y before any reanchoring. It neither relies on an extra representative to reconstruct a mandatory bit nor assumes any unrecorded site has been reached. Thus even a candidate word that cannot arise from the seed is harmless. Only closure of the realized paths is needed.


## Removing impossible pairs

The implementation filters unsupported combinations, using restrictions on adjacent pairs and backing sites as described in the two-site construction. These tests are used to choose a subset of words. No completeness or reachability assumption is needed. It tests that the seed is in the enumeration, that every effective destination round-trips through its address and has a stored symmetry witness, and that every lift is physically supported, including on extra-only arrows. This finite closure check is sufficient even if the filtering rules are incomplete.

## Fragmentation and the three retained positions

For each lag j from zero to the phase limit, mark rows whose minimum lag is at most j. The fragmentation charge is the sum, over these thresholds, of the number of cyclic components beyond the first. For row minima mᵢ with empty represented by one plus the phase limit this equals

    Σᵢ max(0, mᵢ₊₁ − mᵢ) − maxᵢ mᵢ.

Indeed a leader exists. At thresholds below the largest minimum the cyclic set is nonempty and proper, so each component contributes one rising boundary. All other thresholds have zero charge. The program keeps charge at most six.

Let R be the restored ordinary set. First form potential arrival sites from `allowed_sites` as above. Among sites at lags zero through four that are neither in R nor potential arrival sites, consider those adjacent to a potential arrival site. An empty row is eligible only if it has a nonempty neighbor. A site with lag i, with a neighbors in R and u neighbors in the potential arrival set, scores

    12(5−i) + 3a + 2u − 6 · 1{the row is a leader}.

Choose the top three positive scores, preferring smaller lag and then smaller row. Every missing lag-zero site was a potential arrival site, so these extra sites never advance the front directly. Selection takes place before the following suppression rule.

At charge six, suppress a potential arrival at lag j when its row and both neighbors are all unmarked at threshold j. This suppression removes both ordinary and auxiliary sources for such a target. Every advance is retained. The test only discards arrows, which is permitted for an upper bound. The crucial assertion is closure under every remaining move. For each target with a positive rate in any condition, the code checks the full address round trip, membership in the table, and physical support of the restored destination.

A mask m in 0,…,7 records which chosen positions have corresponding reached representatives. A missing position can be filled from each adjacent ordinary source and from each adjacent present position. A present position also contributes an arrow to each adjacent retained ordinary target. A nonexistent position is inert and its incoming bit stays clear on realized paths.

### A single lift for all three positions

The lookup stores a symmetry of the ordinary word, including its anchor. It maps row i of the canonical destination to ε(i−a) modulo 12. For a reanchored M state this is composed with the recorded row map of that reanchoring. We map every chosen destination position back by the very same map. On an advance all old positions are first shifted by one lag and the advancing row is rotated to zero. A destination position is supplied when its site is in the ordinary arrival set Y. Otherwise, it copies the corresponding bit of a matching old site if one exists, or starts absent. Distinct positions cannot copy a single old site. For each mapped site the code checks disjointness from the restored ordinary set. A state may be forgotten after a transition, but no unsupported representative is assumed. In particular a site at lag 4 can survive as an optional site in a phase whose ordinary cutoff is 3.

### Packing

Each of the three outputs is absent, supplied, or copies one of the three old bits. By the number of copied positions, the 86 legal maps split as 8+36+36+6. There are 27 options for a nonzero combination of an ordinary multiplicity and a subset of optional sources, since there can be at most four sources in total. The counts by number of optional sources are 4,12,9,2. Thus there are 86·27=2322 types. They give arrays of eight multiplicities and eight destination masks. Encode the destination in the high 24 bits of a 32-bit word and the low byte of the type in its other eight bits. The type's high part is in 0…9. Pair these parts into bytes, padding one final high nibble when necessary.

A separate record contains three pairs of entry and exit counts in six bits each. Bits 18,19,20 represent adjacency of pairs (0,1), (0,2), (1,2). For different indices i,j the pair index is i+j−1.

## Integer certificate for the upper estimate

Let d be the ordinary rate, aᵢ and uᵢ the entry and exit rates for site i from and to ordinary data, and χᵢⱼ the adjacency bits. For a missing position i put

    bᵢ(m) = aᵢ + Σⱼ∈m χᵢⱼ.
    Dₘ = d + Σᵢ∈m uᵢ + Σᵢ∉m bᵢ(m).

A sweep with scale S=10⁹ takes an old array V to a new array W. For each packed slot e let rₑ(m) count its sources and let Cₑ(m) use the transferred destination mask. Read V on advances, W on internal arrivals. In decreasing mask order compute

    Wₘ = ceil(( S + Σₑ rₑ(m) Cₑ(m) + Σᵢ∉m bᵢ(m) W_{m∪{i}} ) / Dₘ).

The denominator is positive because an advance is always present. A missing position is filled by adding a bit, so the required W is already available. Ordinary records are processed by phases M,T,O,G, in descending total rank within a phase. The code checks per transition that internal destinations belong to earlier batches and advances read the current or a later batch. All eight prices in a batch are computed before overwriting old prices.

The waiting time to the next arrow has mean 1/Dₘ and each arrow is equally likely. The displayed recurrence and induction over that order of batches and masks prove E[S Y + V(t) | s] ≤ W(s), where Y is time to the next advance and t the resulting record including its mask. Every advance enters O or G and the seed lies in G. Therefore setting B=max(W−V) on all O and G masks suffices. Successive expectations telescope to an upper bound (nB+max V−min V)/S for the mean time to make n advances.

### Preparing V by scalar predictions

Let Q be a scalar pass on the same ordered graph, with one value per word. For a slot put dₑ=rₑ(0)+rₑ(7), twice the ordinary count plus the number of auxiliary sources. The pass replaces the input at each word by the weighted mean of destination values with weights dₑ. Use the pass input on advances and the already updated table for internal arrivals. The weights ignore fills. Round each average by floor((numerator+floor(denominator/2))/denominator) and subtract the first new entry on completion. This defines Q including the rounding.

Start the full V at zero. For the first seven full sweeps, let g be the first entry of W. On O and G form r = W₀−V₀−g. If its maximum absolute value is below 500000 let a=1024, otherwise a=1. Compute u=Q(ar) and v=Q(u). Only O and G inputs matter, since all advances end in these phases. For all eight masks of each O and G word, use the next proposal

    Wₘ − g + floor((14u+59v+10a)/(20a)).

Reset M and T to zero. On the last two full sweeps use only the common shift by g, with no scalar pass. Compute B on the ninth before applying the shift. In particular no accuracy assumption on the approximation Q is part of the proof.

After phase T the previous M storage can be reused. No later batch reads M, as checked for every target. The workspace holds 15,435,185 scalar entries and 7,409,438 backed-up O/G entries, altogether 22,844,623 signed integers, less than the 26,329,168 available. All scalar inputs needed on advances are filled before the predictor runs. The uninitialized part of a scalar pass is never read because internal moves lead to earlier batches. The final ordinary sweeps use no overlapping scratch.

Rates of the predictor use signed 64-bit arithmetic. A single weight is in 1…8, and each sum of weights is in 1…216. The scaled residual before a predictor has magnitude at most 511,998,976 for a=1024 and at most 2S for a=1. The scalar numerator is bounded by 432S. The entire scalar table and every centering step are checked to fit within ±2S. Thus the absolute weighted correction numerator before rounding is at most 146S, safely within signed 64 bits. Every updated proposal is checked before being stored. Neither the integer proof nor the output relies on a floating-point tolerance.

## From the restricted process to the axial constant

Run a block of four initial east arrows and n further advances from a single reached site. The block ends at a reached site at horizontal displacement n+4. The number of selected arrows in a block is deterministically bounded, since internal ordinary destinations strictly decrease in batch order and at most three fills precede each ordinary arrival. In particular its vertical displacement is bounded in absolute value by some Hₙ.

Restart at the last site and independently reflect the whole policy vertically with probability one half in each block. Translation invariance and fresh clocks imply independent, mean-zero vertical displacements. The expected absolute displacement after k blocks is at most Hₙ√k. Follow fresh vertical arrows back to row zero. Consequently,

    E T(0,(k(n+4),0)) ≤ k [4+(nB+max V−min V)/S] + Hₙ√k.

Divide by k(n+4). With n fixed, send k to infinity and apply Fatou's lemma to the nonnegative passage times with their known almost sure axial limit. Then let n grow to get μ(e₁) ≤ B/S. This argument uses the plane throughout.

## Upper computation sizes and arithmetic

| Phase | Words | Address capacity |
| --- | ---: | ---: |
| M | 3,291,146 | 5¹¹ + 6⁹ |
| T | 4,734,601 | 9·4¹⁰ + 2·26·58·4⁶ |
| O | 4,503,917 | 5¹¹ + 8·5⁹ |
| G | 2,905,521 | 35·4⁹ |
| Total | 15,435,185 | |

There are 279,760,141 packed slots and 123,481,480 conditional prices per sweep. The last maximum is over 59,275,504 start prices. The same geometric input and transfer maps are used on each full sweep. The first seven full sweeps guide preparation. The last two are unmodified upward-rounded conditional cost sweeps. In the ninth, the minimum and maximum new prices are 435934443 and 1317534028. The minimum over starts is 788535553. The final price bound is 435934447/10⁹.

All addresses are in signed 32-bit range. Frames, at most 23, sit above 25 index bits. A stored optional index is in −1,…,59. A temporary index on an advance can reach 71 and uses at least 32 bits. The maximum multiplicity encoding is at most 60 in a signed byte. Entry and exit counts are at most four, with all three pairs and three adjacency bits fitting in 21 unsigned bits. The destination index is at most 15,435,184 and fits in 24 bits. The low array is unsigned 32-bit. The unpacked key is below 2322 and the flat index is below 123,481,480. The index ranges used by the clipped lookups are checked, and no clipping of a price index is needed. A batch has at most 24,000·72 slots. Old M storage provides 26,329,168 cells for the two scalar sections specified above.

Every ordinary event count is at most 96. Each additional position contributes at most four incident arrows in any particular condition, so Dₘ≤108. Price entries are checked within ±2S before storing them as signed 32-bit values. The code widens the operands before the slot multiplication. Price-weighted sums, numerators and correction proposals use signed 64-bit arithmetic. By induction on masks the rounded conditional results are within ±3S even before their stronger check, since at least one arrow advances and uses a price bounded by 2S. Equivalently, if all fill destinations have absolute value ≤3S, the absolute numerator is at most 3S Dₘ. Including rounding, a bound of 325S+108 suffices. The scalar-corrected proposal is checked before assignment. Subtraction in place is used only after checking both extremes.

## Credits

Developed by @astandrik using OpenAI Codex (gpt-6). This is a separate upper replay after desk #5393. The scalar predictor is new to this version. The three optional positions, simultaneous physical transport, paired control digits and eight conditional prices come from my [desk #5293](https://github.com/astandrik/left-to-solve-biology/tree/5612d37d459941b8b780998e0778e9ceb67b7722/evidence/eden-fpp-time-constant-z2/astandrik-5). The fragmentation budget and extended range of auxiliary positions are due to @mrcoven94 in [PR 419](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/419), based on my [desk #5182 and PR 427](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/427). The previous two-bit graph is described in [PR 409](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/409).

The graph descends from @lucasfreund2-cmd's [PR 375](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/375), following #361, #342, #334, #279 and the work of green87945, rajsqr, vick33, ururk and matthew-walters. The single conditional site and sparse ranks follow @aaroncaoyiran258 on desk #4748 and #4798. The restart argument follows #382 and #383. References to old representation sizes in the program header record ancestry.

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
