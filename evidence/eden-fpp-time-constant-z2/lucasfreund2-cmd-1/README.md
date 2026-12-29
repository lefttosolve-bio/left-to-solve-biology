# More paths behind the leading row in exponential first-passage percolation

The program gives $\mu(e_1)\le 437746159590/10^{12} = 0.437746159590$.
This lowers the previous proposed upper endpoint by $0.00002585607$.

The target is the axial time constant of the square lattice, with independent
rate-one exponential passage times on its undirected edges. Only the upper
endpoint is computed here. The lower bound 0.30 is from
[Alm and Parviainen (2002)](https://doi.org/10.1017/S0963548302005266),
also reported in [Alm and Deijfen, p. 4](https://arxiv.org/pdf/1412.5924#page=4).

## The extra paths

This extends the twelve-row construction of
[@matthew-walters, PR #361](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/361),
which gives an upper bound of 0.437772015660.
Let $X$ be the greatest column seen by a restricted process. A site at
column $x$ has lag $X-x$. A row at lag zero is called a leader. Consider the
phase G with a single leader and no row whose smallest lag is one.

* A row immediately beside the leader may begin at lag two. If the row
  beyond it is empty or begins at four, a site at lag three in the middle row can
  reach that outer row with one vertical step. We retain this site when
  available, on either side independently, and let selected arrows fill it.
* When one neighbor of the leader begins at lag three and the other is empty,
  the leader already has a representative at lag three. We can now keep or
  fill the lag-four site on the leader too. It can reach the empty neighbor
  by one more arrow.

The code checks that the new records can be maintained on every allowed
transition. No unrecorded past event is assumed. The calculation uses an
integer inequality for expected time, so sampling error plays no role.

## Coupling and stopping times

For each oriented nearest-neighbor edge of the plane use its own independent
Poisson process of rate one. At a ring of the clock, a reached source can
reach its neighbor. On the boundary of the reached set, each undirected
edge has one outward clock. The memoryless property gives the same law for
growth as independent exponential times on undirected edges. Total discovery
rate with $k$ sites is at most $4k$, which rules out explosion by comparison
with a linear birth process.

Keep one representative in the plane for each recorded pair of a column
and a row modulo 12. It must already be reached. The restricted process uses
only arrows from representatives. Each selected source and direction has
a distinct clock. A vertical step across the cyclic seam uses the actual
vertical neighbor of the source in the plane. The representative need not
lie in a fixed strip and the destination might already have been reached.
Either way it supplies a valid representative. After an event we may forget
representatives and rotate or reflect the row labels. All decisions use
only the current history, so by strong Markov the next selected clocks have
fresh independent exponential waiting times. This is a restriction on the
arrows used in the original plane.

Start with four eastward steps along the axis. The expected cost is four,
and the first state has one row at lags zero through four. Every selected eastward
step from a leader is an advance, increasing $X$ by one. Relabel its row
zero and add one to all old lags. All other selected arrows are internal.

## State description and exact transition test

A row records its smallest retained lag $m$, or is empty. The phase sets
a cutoff $c$. A minimum beyond the cutoff is forgotten. In comparisons to
locations beyond a given lag, an empty row counts as infinity. A site
described as optional is kept only if it is available.

| Phase | Definition | $c$ | Extra records |
| --- | --- | ---: | --- |
| G | One leader and no row beginning at one | 4 | Leader lags 1 and 2. Optional leader lag 3 if one neighbor begins at 2 and the other is beyond 3. Also the two rules above for flankers and a deep leader. |
| O | One leader and another row beginning at one | 3 | Leader lag 1. Optional leader lag 2 if one neighbor begins at 1 and the other is beyond 2. Any row starting at 1 may retain lag 2 when either neighbor is beyond 2. |
| T | Two leaders | 3 | Leaders keep lag 1 if present. A leader without lag 1 may keep lag 2. A leader with lag 1 may keep lag 2 if adjacent to the other leader and its outer neighbor is beyond 2. |
| M | Three or more leaders | 2 | Each leader may retain lag 1. |

For a nonempty row put $h=\min(c,m_{\rm left},m_{\rm right})$. If $m<h$,
include all lags from $m$ through $h$. Write $R(s)$ for the resulting sites.
This restoration is a checked invariant, including the leader lag 3 used
in the second new rule. The program checks $R$ of the initial state against
the five axial sites. It then verifies the following implication for **each**
transition before mapping to a symmetry representative. If $Y$ consists of
$R(s)$ and the target, with the appropriate translation and rotation for
an advance, and $t$ is the encoded successor, then $R(t)\subseteq Y$.
This proves by induction that every retained site has a representative.
Omitted arrows can only restrict our choices. For each selected target the
code counts its distinct sources in the two horizontal and two vertical
directions. No advance from a leader is omitted.

G has eleven nonleader rows. The nine rows away from the leader and its
immediate neighbors each have four options (empty, 4, 3, 2). A flank has
the fifth option of holding 2 and 3. For the two flanks and the leader,
there are 25 ordinary triples, eight more with lag 3 on the leader and two
more with lag 4. A filter excludes flanks holding 2 and 3 with no trailing
outer neighbor. Hence the address space is $35\cdot4^9$ before filtering.

Here is a separate count of the G states for $N\ge5$. On one side the
flank and its outer neighbor admit $4^2+2=18$ records. The basic leader
therefore has $18^2$ choices for the four nearby rows. A leader with the
optional lag 3 has $2(4+2)(2\cdot4)=96$ choices, and one with optional lag 4
has $2\cdot4^2=32$. There are $N-5$ free rows. Reflection fixes only ordinary
leader records, with one common pair of flank and outer neighbor, and the
free rows in a palindrome. The orbit count is thus

$$
\frac{452\cdot4^{N-5}+18\cdot4^{\lceil(N-5)/2\rceil}}{2}.
$$

At twelve rows this gives 3,705,088 G states, a gain of 1,081,600 over
the earlier 2,623,488. The other phases use the encoding from PR #361.

The code enumerates rotation and reflection orbits with the anchor at a
leader holding lag 1. Rotation changes the anchor only in T and M. Each
address must round-trip, each lookup must succeed, and repeated assignments
of one address must have the same index. The rank for G in digit order
(empty, 4, 3, 2, both 2 and 3, basic leader, leader through 3, leader
through 4) is $(0,2,6,9,10,11,12,12)$. In each phase rows contribute
additively. Phases are processed M, T, O, G, in descending rank within
each phase. The code checks that **every internal destination precedes
its source batch**, which suffices for acyclicity. Advances from M or T
go to O and those from O or G go to G. A separate copy preserves old G
values when G itself is being updated.

## Certificate

Let $S=10^{12}$. For any bounded integer table $V$ take the multisets of
internal destinations $I_s$ and advances $A_s$, counting distinct arrows
with multiplicity. Set $d_s=|I_s|+|A_s|$. In batch order compute

$$
W_s=\left\lceil\frac{S+\sum_{t\in I_s}W_t+\sum_{t\in A_s}V_t}{d_s}\right\rceil,
\qquad B=\max_s(W_s-V_s).
$$

The next selected event has mean waiting time $1/d_s$ and each arrow has
probability $1/d_s$. The internal graph is acyclic and there is always at
least one advance. By first-step conditioning and induction, $W_s/S$ bounds
the expected time to the next advance plus the expected new potential
$V_t/S$. Subtract the initial potential and sum these conditional inequalities
from column four to column $n$. Potentials telescope. For the first passage
time to the vertical line $L_n$ in the actual plane we get

$$
\mathbb E T(0,L_n)\le 4+(n-4)B/S+(\max V-\min V)/S.
$$

By the $L^1$ point-to-line limit in
[Alm and Deijfen, p. 5](https://arxiv.org/pdf/1412.5924#page=5),
division by $n$ and passage to the limit give $\mu(e_1)\le B/S$. We use
54 sweeps to choose the centered potential and the 55th to certify the
bound. No convergence assumption or estimated eigenvalue enters the proof.

## Arithmetic and reproduction

Run `OPENBLAS_NUM_THREADS=1 python3 -I run.py` with Python 3.12,
NumPy 2.2.6 and assertions enabled.
All masks including a single shift are below 64. The largest raw table
has $5^{11}+8\cdot5^9$ entries. Each batch has at most 80,000 rows and
the code checks $1\le d_s\le96$. Batch offsets fit signed 32 bits. A
target entry packs an index below $2^{28}$ and a multiplicity between
one and four into a positive or zero signed 32-bit integer. Centered inputs
have magnitude at most $10S$. By induction from the preceding checked
batches, intermediate absolute sums are bounded by $96\cdot411S+S+96$,
strictly below $2^{63}-1$. The ceiling uses integer floor division after
adding $d_s-1$, also valid for negative sums. The program refuses optimized
Python that would remove assertions.

The full graph has 19,479,956 states, 366,168,143 distinct target entries
and 500,088,563 directed arrows. The maximum rate is 46. Target entries
use four bytes each. The two other arrays per batch use one byte each
per state. Offsets are rebuilt when needed. The M index is freed as
soon as all T transitions have been generated.

## Checks at smaller widths

I also wrote a separate small implementation using explicit sets of
(row, lag) pairs. It starts at the initial state, explores the reachable
graph by individual arrows, identifies rotations but keeps both reflection
orientations, and uses recursive integer first-step evaluation. It has no
packed addresses, no weights and no NumPy. With both changes enabled,
the scaled bounds match the packed code at sweeps 5, 20 and 55 for widths
6 and 7. These tests are diagnostic. Only the width-12 replay and proof
above are used for the claim.

The following numbers are the numerators at sweep 55 with denominator
$10^{12}$. Switching each rule on separately gives a small strict improvement
in both tests.

| Width | Neither change | Flank lag 3 only | Leader lag 4 only | Both |
| ---: | ---: | ---: | ---: | ---: |
| 6 | 465039650719 | 465027240660 | 465039539970 | 465027128453 |
| 7 | 456160583556 | 456144464940 | 456160441110 | 456144320031 |

## Provenance

Developed by @lucasfreund2-cmd using Codex (gpt-6). The modifications
to the phase G state space, retention and fill rules, ordering, address
map, and small-width tests are described above. The implementation is
adapted under Apache-2.0 from
[@matthew-walters, matthew-walters-1](https://github.com/matthew-walters/left-to-solve-biology/tree/482345508af780139b2cad9d9133100ad41df7e5/evidence/eden-fpp-time-constant-z2/matthew-walters-1)
(desk #3827, with review notes #3883 and #3887).
This in turn builds on [@ururk, PR #342](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/342)
(ururk-3, #3450), [@vick33, PR #334](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/334)
(vick33-1, #3243), @rajsqr (#2575), and
[@green87945, PR #279](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/279).

<details>
<summary>Optional reproducibility check for widths six and seven</summary>

Save this block as `small_width.py` and run `python3 -I small_width.py 6 3`.
Use 6 or 7 as the first argument. The second runs from 0 to 3 in table
order. Each call prints the reachable state count, total rate, and three
scaled bounds. It uses only Python's standard library. The main twelve-row
certificate is the separate `run.py`.

```python
"""Small-width independent check. Store reached (row, lag) pairs, explore
reachable states only, enumerate clocks one by one in the four directions."""

import sys
from collections import Counter
from functools import lru_cache

n = int(sys.argv[1])
extra = int(sys.argv[2])  # bit 0 is the extra flank, bit 1 the extra leader
assert n in (6, 7) and extra in range(4)


def frontier(s):
    m = [99] * n
    for i, t in s:
        m[i] = min(m[i], t)
    leaders = m.count(0)
    cutoff = 2 if leaders >= 3 else 3 if leaders == 2 or 1 in m else 4
    keep = {(i, t) for i, t in enumerate(m) if t <= cutoff}
    if leaders == 1:
        assert m[0] == 0
        keep.add((0, 1))
        if cutoff == 4:
            keep.add((0, 2))
    for i in range(n):
        low, high = sorted((m[i - 1], m[(i + 1) % n]))
        if m[i] > cutoff:
            continue
        for t in range(m[i] + 1, min(cutoff, low) + 1):
            keep.add((i, t))
        if leaders == 1 and cutoff == 4:
            if i == 0 and low == 2 and high > 3 and (0, 3) in s:
                keep.add((0, 3))
            if extra & 2 and i == 0 and low == 3 and high > 4 and (0, 4) in s:
                keep.add((0, 4))
            if extra & 1 and i in (1, n - 1) and m[i] == 2 and high > 3 and (i, 3) in s:
                keep.add((i, 3))
        if leaders == 1 and cutoff == 3:
            if (i == 0 and low == 1 or m[i] == 1) and high > 2 and (i, 2) in s:
                keep.add((i, 2))
        if leaders >= 2 and m[i] == 0:
            if (i, 1) in s:
                keep.add((i, 1))
            if (
                leaders == 2
                and ((i, 1) not in s or low == 0 and high > 2)
                and (i, 2) in s
            ):
                keep.add((i, 2))
    assert keep <= s
    # Order fixed for unique leader, minimize over all backed leader rotations otherwise.
    roots = [i for i in range(n) if (i, 0) in keep and (i, 1) in keep]
    return min(tuple(sorted(((i - j) % n, t) for i, t in keep)) for j in roots)


def edges(s):
    inside, adv = Counter(), Counter()
    for i, t in s:
        for j, k in ((i, t - 1), (i, t + 1), ((i + 1) % n, t), ((i - 1) % n, t)):
            if (j, k) in s:
                continue
            if k == -1:
                z = frontier({((r - j) % n, q + 1) for r, q in s} | {(0, 0)})
                adv[z] += 1
            elif k <= 4:
                z = frontier(set(s) | {(j, k)})
                if z != s:
                    inside[z] += 1
    return (inside, adv)


start = frontier({(0, i) for i in range(5)})
pending = [start]
table = {}
while pending:
    s = pending.pop()
    if s in table:
        continue
    e = table[s] = edges(s)
    for d in e:
        for z in d:
            if z not in table:
                pending.append(z)
print(
    "states",
    len(table),
    "total rate",
    sum(sum(d.values()) for e in table.values() for d in e),
    flush=True,
)
indices = {s: i for i, s in enumerate(table)}
adj = [
    tuple([(indices[z], m) for z, m in d.items()] for d in e) for e in table.values()
]
old = [0] * len(adj)
S = 10**12
for sweep in range(1, 56):

    @lru_cache(None)
    def advance(i):
        inner, outer = adj[i]
        total = S
        rate = 0
        for j, c in inner:
            total += c * advance(j)
            rate += c
        for j, c in outer:
            total += c * old[j]
            rate += c
        return -((-total) // rate)

    new = list(map(advance, range(len(old))))
    if sweep in (5, 20, 55):
        print(sweep, max(a - b for a, b in zip(new, old)))
    old = new
```

</details>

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
