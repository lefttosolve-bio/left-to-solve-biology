# A fragmentation-dependent 13-row certificate for axial exponential FPP

For independent Exp(1) edge times on the undirected square lattice the certified interval is

    3/10 ≤ μ(e₁) ≤ 17387911/40000000 = 0.434697775.

The upper endpoint improves on 0.434953314 from [PR #559](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/559) and on 0.434809561 from [PR #584](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/584), first posted as [desk #7882](https://github.com/s-d-h/left-to-solve-biology/commit/83c092b45a5357e05ff725262d91159ae5f43acb). The lower endpoint follows from [Alm and Parviainen (2002), Combinatorics, Probability and Computing 11, 433–445](https://doi.org/10.1017/S0963548302005266). [Tables 1 and 4 of their paper](https://www2.math.uu.se/~robert/completelic.pdf#page=30) report 0.300282. The computation here is entirely for the upper bound.

Run `python3 -I run.py` with Python 3.12 and NumPy 2.2.6. The checker needs no input files or network. It regenerates the states and transitions, checks the physical support of every move and computes an integer price inequality. Assertions are required. The last line gives the interval in JSON.

## Where the gain comes from

A row records sites by their horizontal distance behind the front, called lag. An ordinary state has a cutoff D. Retaining a row whose best site has lag D can help a later arrival at lag D−1. The cost of remembering these rows grows quickly with the number of separate groups of near-front rows. The new rule lets that number decide when to keep the outermost sites.

Let hᵢ be the smallest ordinary lag on cyclic row i, clipped to D, with hᵢ=D for an empty row. For j from 0 to D−1 let cⱼ count cyclic components of the rows with hᵢ≤j. Write

    q = Σⱼ max(cⱼ−1,0) = Σᵢ max(hᵢ₊₁−hᵢ,0) − maxᵢ hᵢ.

A leader of lag zero always exists. At every nonfull threshold the marked set is nonempty and each component gives one rising crossing. There are maxᵢ hᵢ such thresholds. A full set contributes zero to both counts. The program limits q to six. This is the component budget from #419 applied at shallow thresholds as in #559.

| Phase | Ordinary front | D | k | Ordinary words | Grouped transitions |
|---|---|---:|---:|---:|---:|
| M | At least three leaders | 2 | 3 | 5,499,559 | 101,391,047 |
| T | Two leaders | 3 | 1 | 3,829,248 | 68,875,891 |
| O | One leader and a different row at lag one | 3 | 2 | 4,203,214 | 76,152,618 |
| G | One leader and no other row at lag one | 4 | 0 | 1,332,096 | 25,147,121 |
| Total | | | | 14,864,117 | 271,566,677 |

Call a row deep if hᵢ=D. In G, O and T, an ordinary minimum at lag D survives if at least one neighbor is deep and any one of the following holds.

1. q≤1 in G, or q≤2 in O or T.
2. In O, q=3 and the next two rows on one side are both deep.
3. q≤k+2 and both neighbors have h≥D−1.
4. Both neighbors are deep.

In M require at least one deep neighbor, and either q≤3 or neither neighbor is a leader. These tests cannot distinguish an empty row from a row starting at lag D. Hence simultaneous clipping is well defined. The same filter applies to arrivals at lag D on empty rows. This gives more choices in compact configurations than the fixed two-row lookahead of #7882. It discards more deep sites in fragmented configurations. The finite inequality below measures their combined effect.

## Why the policy gives paths in the plane

Use independent rate-one Poisson processes for the two directions of each nearest-neighbor bond. At any boundary bond only the direction from a reached vertex to an unreached one matters. Its fresh waiting time is exponential of mean one, independently across these bonds. This growth process therefore has the law of undirected exponential FPP started from the origin. The birth rate with m vertices is at most 4m, which excludes explosion.

Our policy observes a subset of these arrows. Let X denote its front column. The label (j,i) requires one reached representative at column X−j with row congruent to i modulo 13, in a common translated or reflected frame. Different labels give different vertices. At a vertical arrow use the actual neighbor of its source, even at the cyclic seam. It is immaterial how far away another representative of that row might be. The endpoint is reached in the full process, possibly earlier than the arrow we use. We need only one witness per label.

Start by following four east arrows along row zero. This costs four in expectation and gives the seed with lags 0 through 4 on that row. The code checks a G start with exactly these labels. Begin with all auxiliary bits clear. At every step use fresh increments of the selected source-direction clocks. Their sources and directions are chosen from the current record without looking at the future. They are distinct and have independent exponential residuals by the strong Markov property.

Every leader can advance the front by one via its east arrow. Increase old lags by one and rotate the advancing row to index zero. Other arrows add sites without advancing. The process may discard representatives after any move.

## What the checker proves about each transition

A word is a length-13 array of digits. In `masks[p]` the bit of weight 2ʲ in a digit's value specifies lag j. The routine `restore` adds required sites to this definition of the ordinary set R. In particular a row strictly ahead of both neighbors requires all lags through the nearer neighbor's clipped height. A leader is backed if it also has lag one and bare otherwise. In T there is a further flank requirement beside a bare leader of an adjacent pair. The checker verifies all these requirements from the incoming sites. No probabilistic inference about missing sites is needed.

The mixed-radix codecs in `words` enumerate anchored candidates. The two pieces of each address contribute row sets on disjoint positions. `candidates` screens their combinations with 13-bit sets, and `possible` removes additional local patterns. Rotations and reflections reduce the remaining words to representatives. A sparse rank table assigns each marked address a word number and a row map. Each 64-address page has a 64-bit membership mask and a 32-bit prefix count. A population count below the selected bit gives the rank inside the page. Only closure from a checked seed matters. Omitting a necessary word causes a failed lookup or lift check. Extra words are harmless because the inequalities are tested on all of them.

The potential ordinary targets in `allowed_sites` include moves to smaller lags and selected fills behind leaders or flanks. For three extra positions, `memory` ranks missing sites outside those targets at lags 0 through 4 with an exit to a potential target. A site of lag j with a neighbors in R and u potential exits scores

    12(5−j) + 3a + 2u − 6·1{leader row} + 4·1{empty row and j=D}.

Choose the highest three positive scores, breaking ties by increasing lag then row. The checker verifies disjointness. All missing lag-zero sites were targets, so an extra position never advances directly. Missing slots are inert. At q=6 the policy suppresses arrivals at lag j<D when the row and both neighbors are unmarked at threshold j. Suppression occurs after selection of the three positions.

A mask m in 0 through 7 marks which extra positions have representatives. An absent position can be filled by each adjacent ordinary or present auxiliary source. Filling it sets just that bit. A present position can also supply ordinary targets. Group all arrows with a common ordinary target. For each group that can fire in any mask, form Y, the ordinary labels plus the arrival in the new coordinates, before discards. For an advance only lags through four can be relevant.

The routine `destination` proposes a lookup address using bit sets. The proof uses the actual canonical word returned by the table. For a frame 2a+e its row i maps to (−1)ᵉ(i−a) modulo 13. The code composes this with a preliminary reanchoring if necessary. For **every** required lag it pulls Y back through that map and checks that it contains the stored row set of the destination. It separately checks that these stored sets and the auxiliary positions equal those used when processing the word as a source. Thus the correctness of the physical lift is independent of how an address was suggested.

Use exactly the same row map on all destination auxiliary positions. Each is set if supplied by Y, otherwise copied from the matching old position after the advance transformation if applicable, and cleared in all other cases. The transfer table permits no repeated copy. This proves inductively that every required representative exists. The algorithm never joins two paths merely because their residues agree.

For each arrow group, the 86 allowed transfers of the three bits pair with 27 nonempty choices of ordinary multiplicity and auxiliary source subset, with at most four sources overall. `shapes` tabulates the 2,322 types for all eight masks. A slot initially carries a 24-bit destination and a transition type. In each batch the 255 most frequent types get one-byte indices. Byte 255 is an escape whose full type is stored in a separate array of 16-bit integers in occurrence order. After mapping destinations to price rows as explained below, the checker stores their low 16 bits directly and losslessly compresses the high bytes and type indices with zlib. The code immediately unpacks every batch and checks equality of **both** the physical price rows and all original transition types before releasing the uncompressed slots. Each pass decodes one batch at a time. The per-word record gives entry and exit counts for each auxiliary site, the three pair adjacencies and the ordinary rate.

## The exact certificate

Put S=10⁹. For a fixed ordinary word and mask m, let d be the total multiplicity from ordinary sources to ordinary targets including advances. For position i let aᵢ count ordinary sources that fill it, uᵢ count retained ordinary targets it can reach and χᵢⱼ indicate adjacency to position j. Define

    bᵢ(m) = aᵢ + Σ_{j in m} χᵢⱼ
    D(m) = d + Σ_{i in m} uᵢ + Σ_{i outside m} bᵢ(m).

The degree D(m) is positive because the anchor always has an advance. For each ordinary target group e, rₑ(m) counts its available arrows. Cₑ(m) is the value at its destination word and transferred mask. Use the input price V for advances and the current sweep W for internal arrivals. The checker computes

    W(m) = ceil((S + Σₑ rₑ(m) Cₑ(m) + Σ_{i outside m} bᵢ(m) W(m ∪ {i})) / D(m)).

The ordinary words are ordered M, T, O, G. Within M, words with at least four leaders come before those with three. In each group the order is decreasing sum over rows of the digit weight in `weight` plus 24(D−hᵢ), with D here the phase cutoff. The code checks separately for each slot that every internal move ends in a strictly earlier batch and every advance in the current or a later batch. A batch is overwritten only after all its new values have been computed. Within a word, masks are evaluated in decreasing integer order. Filling any bit leads to an already evaluated mask. This gives a finite bound on the number of selected arrows between advances.

The waiting time to the next selected arrow has mean 1/D(m), and each such arrow is equally likely to ring first. Induction in the checked order therefore gives, from any state s, for time Y to the next advance and resulting state t,

    E[S Y + V(t) | s] ≤ W(s).

All advances enter O or G, and the seed is in G. On the last sweep, take the maximum B of W(s)−V(s) over all 44,282,480 O and G masks before overwriting V. The resulting B is 434,697,775. Successive conditional expectations telescope, so the expected time to make n advances from the seed is at most

    (n B + max V − min V) / S.

### How the prices are obtained

Start with zero prices. The first seven sweeps use the scalar predictor from #559. On a scalar table, Q updates each word to the weighted mean of its destinations with weights rₑ(0)+rₑ(7), ignoring fills. As in the main sweep, internal destinations are read after their update and advances before it. Means round to nearest with ties upward, and the first entry is subtracted from the result.

Let g be the new value at the first word with mask zero. For starts form R=W(0)−V(0)−g. Set α=1024 when max |R| is below 500000 and α=1 otherwise. With U=Q(αR) and Z=Q(U), the proposed prices for each start mask are

    W(m) − g + floor((14U + 59Z + 10α)/(20α)).

Only O and G inputs are needed for Q. The first computed scalar is saved before its row is reused. The last two sweeps use only the common centering by g. The final maximum compares the new cost to the same input price used on advances. Its validity requires no convergence estimate, stationarity assumption or optimality of the policy.

### Sharing price rows without changing the inequality

The graph checks order and physical support using the original logical word numbers. Let E be the number of M words and R the first M batch boundary at or above 3,300,000. Words with logical index i below R use price row i+E−R. All others use row i−R. The code checks the boundary and R is at most the number of T words. Each batch thus occupies consecutive rows, and the same mapping is applied to its destinations.

This rotates M into the first E rows, a permutation during M. Its last R physical rows will also hold the first R words of T. Before mapping the slot indices the checker verifies that **no** target of T, O or G has logical index below R. Hence a price overwritten by T has already had its last use. The rotation never aliases O or G. These are the only phases used as input prices at advances. The argument applies separately to every scalar pass and every eight-mask sweep.

The first E−R rows still belong exclusively to M. Once T finishes, the checker verifies that O and G do not read M and uses that private prefix as scratch for the scalar predictor. It checks the scratch capacity before use. All tables for constructing the graph are released before allocating the price array. The reduced batches and the storage mapping leave the graph, scale and nine maxima unchanged.

### Integer ranges

* Each row set has 13 bits. Row positions occupy 0 through 64 or use the inert sentinel −1. A shifted auxiliary position can reach 77. Frame maps and shifted positions use at least 32 bits. Each marked address has a 25-bit index field and a frame below 26. Raw address spaces have size at most 322,265,625. All fit signed 32 bits. The lookup checks membership and the populated index. The final destination index is below 2²⁴. Mask indexing thus uses fewer than 2²⁷ entries.
* The byte coding a slot's source set is at most 4+8+16+32. At most 78 slots occur in a word. Each of the three pairs of entry and exit counts takes six bits. The three pair flags occupy bits 18 through 20, and the total ordinary rate starts at bit 21. The latter is checked to be at most 96. Each additional position contributes at most four arrows in any mask, so D(m)≤108.
* Prices are checked within ±2S before storing in signed 32 bits. Slot products widen to signed 64 bits. By induction over fills, the unrounded absolute numerator is at most 3S D(m), since at least one arrow advances with a price of magnitude at most 2S and fill values have magnitude at most 3S. Adding D(m)−1 and taking floor division gives the ceiling even for negative inputs. The stronger ±2S check is made on the actual new prices in every batch.
* The scalar weight sum is at most 216. Scaled inputs for α=1024 have magnitude below 512,000,000. Predictor products and sums fit within 432S, and the correction numerator before rounding within 146S. These calculations use signed 64 bits. Centering and assignment are range checked. Timing and RSS are diagnostic only. The endpoint uses the exact fraction B/S.

## Reaching a point on the axis

A block starts at a single reached vertex, uses the four seed arrows, then executes n advances. The final advancing vertex has horizontal displacement n+4. Its absolute vertical displacement is bounded by a finite Hₙ because the number of arrows is bounded. Repeat the block k times, restarting at the last advancing vertex, with an independent fair vertical reflection of each block. By translation invariance and independent post-stopping-time increments the vertical displacements are independent, centered and bounded by Hₙ. The expected absolute total displacement is at most Hₙ√k by the second moment bound.

Use fresh vertical arrows to return to row zero at that column, at mean cost one per vertical step. In the plane this proves

    E T(0,(k(n+4),0)) ≤ k [4 + (n B + max V − min V)/S] + Hₙ√k.

Divide by k(n+4). For fixed n let k tend to infinity and use Fatou's lemma with the almost sure axial limit from the problem statement. Then let n tend to infinity. This proves μ(e₁)≤B/S.

## Replay checkpoints

The rows below show the integer maxima before centering. The final row is the numerator at scale 10⁹ before reducing the fraction.

| Sweep | Maximum over starts |
|---:|---:|
| 1 | 553,061,957 |
| 2 | 441,046,527 |
| 3 | 435,621,145 |
| 4 | 434,816,148 |
| 5 | 434,713,030 |
| 6 | 434,699,724 |
| 7 | 434,698,011 |
| 8 | 434,697,788 |
| 9 | 434,697,775 |

## Credits

This is the upper-bound submission mrcoven94-3, prepared with OpenAI Codex. It adapts the Apache-2.0 programs in [#559 (astandrik-9)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/559) and [PR #584](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/584), [desk #7882 (s-d-h-1)](https://github.com/s-d-h/left-to-solve-biology/commit/83c092b45a5357e05ff725262d91159ae5f43acb). The former supplied the 13-row comparison and integer sweep, and the latter extended the two-row lag-three test in O. Earlier work includes [#450](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/450) on three auxiliary positions, [#419 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/419) on fragmentation, [#427](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/427) on the preceding comparison, and [#383](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/383) on restarting in the plane. [#568 (mrcoven94-2)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/568) is the separate lower-bound calculation. We use the published lower bound of Alm and Parviainen (2002) here. The program header retains the earlier contributor history.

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
