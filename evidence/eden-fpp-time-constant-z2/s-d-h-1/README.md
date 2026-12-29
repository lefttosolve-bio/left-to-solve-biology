# Looking two rows ahead in exponential first-passage percolation

For independent mean-one exponential times on the undirected edges of the square lattice, the calculation gives

$$
0.30 \le \mu(e_1) \le 434809561/10^9 = 0.434809561.
$$

This contribution concerns the upper bound. The lower endpoint follows from [Alm and Parviainen (2002)](https://doi.org/10.1017/S0963548302005266). The upper endpoint improves the 13-row bound in [PR 559](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/559) by 0.000143753. It also improves the conditional refinement $983429442953/2261000000000$ in [PR 540](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/540). The exact value remains open.

## What changed

The program adapts [Anton Standrik's comparison](https://github.com/astandrik/left-to-solve-biology/tree/c2543bc19aeba5104256a92929b5cdf5a74b3951/evidence/eden-fpp-time-constant-z2/astandrik-9) at revision `c2543bc19aeba5104256a92929b5cdf5a74b3951`. Its SHA-256 for the original `run.py` is `72c3e2e5ccb5eebd857c408bc4c994dbed306b047447659ca45ae2775a6bd088`. We change which lag-three records survive in phase O. The program regenerates the resulting graph and all prices from scratch.

Let $h_i$ be the smallest recorded lag on row $i$, or infinity if empty. Row indices are cyclic. Phase O has one leading row of lag zero and at least one row of lag one. Previously a minimum of three on row $i$ survived only when both neighbors had minima at least two and at least one had minimum at least three. Keep this rule and also retain that minimum if, reading in **either** direction,

$$
h_{i-1}=1,\qquad h_i=3,\qquad h_{i+1}\ge3,\qquad h_{i+2}\ge3.
$$

Thus a lag-one neighbor no longer forces loss of a known site when the other side extends into two deep rows. The distinction between three and infinity is immaterial to these neighbor tests. The same rule controls new arrivals at lag three on empty rows. The other phases and the limit of three auxiliary sites stay as in PR 559. This change adds 1,554,678 ordinary words. It can change which auxiliary sites survive. No monotonicity assumption about the effect on the final bound is needed.

## Physical comparison

Attach independent rate-one Poisson clocks to the two directions of every edge. An arrow out of a reached site can reach its neighbor. On each edge crossing the boundary just the outward clock matters. By memorylessness this gives the usual undirected exponential first-passage growth law. The birth rate after reaching $k$ vertices is at most $4k$, so there is no explosion.

Use a restricted policy that listens only to selected arrows. Its frontier column is $X$. A label $(d,i)$ means one actually reached vertex of column $X-d$ and row residue $i$ modulo 13, up to a common translation and reflection in the row coordinate. Every distinct occupied label therefore gives a distinct physical source. A vertical arrow goes to the actual adjacent vertex of its source, regardless of the representatives chosen at other rows. Crossing the residue seam does not identify vertices of the plane. A new representative may already be reached in the unrestricted process. This does not invalidate the inclusion. Use fresh clock increments at every change, including when a previously ignored direction becomes selected.

From the origin follow four east arrows and keep all five sites. This is the checked seed. Every leader has an east arrow advancing $X$ by one. A non-advance adds a target site or fills one auxiliary bit. At an advance the advancing row becomes the anchor, all previous lags increase by one and the new site has lag zero.

## Finite records and verification

The phases G, O, T and M have respectively one leader with no lag-one row, one with some lag-one row, two leaders, and at least three leaders. Their ordinary lag cutoffs are 4, 3, 3 and 2. The source arrays `masks`, `words` and `restore` describe finite sets of ordinary occupied sites, including backing sites. The bit of weight $2^d$ represents lag $d$. The enumerator filters fragmented configurations and uses row rotations and reflections to remove redundancy. Only a closed family containing the seed is needed. The method can discard any other moves.

The function `memory` chooses up to three extra sites disjoint from the ordinary records and ordinary targets. A mask records which have physical representatives. The function `adjacent` counts one source per neighboring site, including cyclic row neighbors. The code groups arrows by target. An occupied auxiliary site can supply an ordinary arrival or fill another bit. A missing auxiliary site receives all arrows from adjacent occupied sites. A fill changes only that bit. An absent auxiliary slot has no arrows.

For every effective ordinary arrival, `block` constructs the set $Y$ of ordinary representatives plus the arrival after any shift. It checks that the destination after restoration is a subset of $Y$ before using auxiliary data. It then checks a round trip through the word address and a populated entry in the symmetry table. The same row map transports all destination auxiliary labels back to the frame of $Y$. A bit is set if its site is in $Y$, copied from the matching old site if present, or cleared. Thus the induction starts at five actual sites and never creates an unsupported one. The code checks these conditions even for an arrival possible only from an auxiliary site.

Each destination bit is absent, supplied or copied from one of three old bits. A copy cannot be used twice. This gives 86 transfer functions, paired with 27 ways to combine ordinary and auxiliary sources into a positive rate in at least one mask. All 2,322 types are enumerated. Internal ordinary moves go to strictly earlier batches, and fills strictly increase mask population. This gives a finite bound on the number of events between consecutive advances.

## Integer inequality

Take $S=10^9$. For one sweep let $V$ be the old prices on states reached immediately after an advance, including the seed. Let $W$ be the new prices on all states. Each active arrow $e$ from $s$ has continuation cost $C_e$ equal to $V$ at the destination on an advance, or $W$ at the destination otherwise. With $D$ active arrows, compute

$$
W(s)=\left\lceil\frac{S+\sum_e C_e}{D}\right\rceil.
$$

There is always an advance. The time until the next selected arrow has mean $1/D$ and the arrow is uniform. The code groups equal continuations by multiplicity. A sweep reads the new prices on earlier internal batches and already filled masks. It reads old prices on advances, which are in the same or later batches. A batch is written only after every new price in it is available.

Inducting over this order gives $\mathbb E[S Y+V(t)\mid s]\le W(s)$, where $Y$ is the duration to the next advance and $t$ its new start state. Write $B=\max_s(W(s)-V(s))$ over starts. Summing at successive starts yields

$$
S\mathbb E[T_n]\le n B + \max V-\min V
$$

for the time of $n$ advances after initialization. The first seven sweeps use a scalar predictor for choosing prices. Two ordinary sweeps follow. The last inequality alone certifies the bound, independently of predictor accuracy or convergence.

## Returning to the specified axis

Start a fresh block at the last reached site. Each block advances $n+4$ columns including initialization. Independently reflect each whole policy vertically with probability one half. Translation invariance and independent future clock increments give independent centered height increments. For fixed $n$ each has absolute value bounded by some finite $H_n$, since the number of selected events is deterministically bounded. After $k$ blocks the expected absolute height is at most $H_n\sqrt{k}$ by the second moment bound. Follow fresh vertical arrows back to row zero at mean cost one per step. This constructs a pathwise upper comparison on the plane.

By subadditivity the axial constant is at most the mean passage time to any fixed positive axial displacement divided by that displacement. Therefore

$$
\mu(e_1)k(n+4)\le k\left(4+\frac{n B+\max V-\min V}{S}\right)+H_n\sqrt{k}.
$$

First let $k$ grow at fixed $n$, then let $n$ grow. This gives the stated upper bound.

## Reproduction and ranges

Run `python -I run.py` with Python 3.12 and NumPy 2.2.6, with assertions enabled. The program takes no data files. The counts obtained are

| Phase | Ordinary words |
|---|---:|
| M | 7,209,846 |
| T | 3,112,212 |
| O | 3,931,178 |
| G | 749,793 |
| Total | 15,003,029 |

There are 277,126,064 grouped target slots and 120,024,232 conditional states. The final maximum is over 37,447,768 starts. The last two maxima are 434,809,606 and 434,809,561. The last price range is 434,809,552 through 1,366,699,233.

All address capacities are at most 322,265,625. The packed destination index fits 24 bits. The frame is at most 25 above a 25-bit index, so the oriented entry fits signed 32 bits. The high part of a type fits four bits. All three auxiliary sites have at most four incident arrows each. The graph builder caps the ordinary rate at 96. Thus $D\le108$. Each input price is checked within $2S$ in absolute value. Before the stronger output check, the ceiling recurrence bounds all intermediate prices by $3S$ by descending induction on the mask, since at least one advance has price at most $2S$. Even $325S+108$ is safely within signed 64 bits. Slot products are widened before summation. Checked 32-bit price assignments, bounded predictor weights with total at most 216, and 64-bit corrections keep the proposal arithmetic in range. There is no floating-point rounding in the certificate.

## Attribution

The program preserves the original Apache-2.0 attribution and contributor history. Standrik's work builds on [PR 450](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/450), the fragmentation rule of [PR 419](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/419), and the earlier comparisons credited in the file header. The new two-row rule, regenerated certificate and checks were prepared with OpenAI Codex.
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
