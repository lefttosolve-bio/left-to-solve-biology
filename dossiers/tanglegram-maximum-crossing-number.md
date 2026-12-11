# Largest crossing number of a size-n tanglegram

- **id**: `tanglegram-maximum-crossing-number` · **challenge**: none · **contract**: certified
- **Left to Solve status (2026-12-11)**: attempted, 27 PRs with this title (26 open, 1 closed), none merged.
  - The published records are beaten in open PRs: $\gamma(16)\ge48$ (published 44), $\gamma(32)\ge220$
    (published 208), and a claimed exact $\gamma(16)=48$.
  - Exact small values are claimed: $\gamma(7)=5$, $\gamma(9)=11$, $\gamma(10)=15$, $\gamma(11)=18$, $\gamma(14)=34$.
  - I independently re-computed $\gamma(4..8)$ and two of the 48-crossing witnesses.
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

A tanglegram of size $n$ is a pair of rooted binary trees $L,R$ with $n$ leaves each, plus a perfect matching
between their leaves. A layout fixes the child order at every internal vertex. $crt(T)$ is the minimum number of
crossing matching-edge pairs over layouts, and $\gamma(n)=\max_T crt(T)$.

Per the problem file:
- $\gamma(n)\le\frac12\binom n2-\frac n4$ for all $n$.
- $\gamma(2^i)\ge\frac12\binom{2^i}2-i2^{i-2}$, i.e. 8, 44, 208 for $n=8,16,32$.
- $\gamma(8)=9$ by brute force.

**Question:** what is the order of $\frac12\binom n2-\gamma(n)$, which lies between $n/4$ and
$\frac14 n\log_2 n$ at powers of 2, and what are the exact values?

**Certified progress:** an explicit tanglegram beating the best known lower bound for that $n$ ($\ge45$ at
$n=16$, $\ge209$ at $n=32$; for other $n$ the first recorded value sets the baseline), or an exact $\gamma(n)$
for $n\ne8$. **No `target` field**, so everything needs maintainer review.

**Computing $crt$ (verify note):** fix a layout of $L$. Then $crt=\min_{L\text{-layouts}}\sum_{v\in int(R)}\min(x_v,a_vb_v-x_v)$,
where $x_v$ counts the pairs (one leaf from each child of $v$) that appear in order on the $L$ side. This works
because each pair's crossing status depends only on the flip at its LCA in $R$. It is exact and uses integers only.

**Notes on the statement.**
- The baselines are *per $n$*, but `claim.json` is a bare interval: the machine cannot tell which $n$ a claim is
  for, so the README must state it.
- For $n\ne 2^i$ the "first certified value recorded here" is ill-defined while nothing is merged: many PRs set
  competing baselines for the same $n$ (§6).
- The lower bound "$n/4$" on the deficit is proved for all $n$; the upper bound $\frac14 n\log_2 n$ only for $n=2^i$.

## 2. State of the art (verified)

- ✅ Anderson et al. [R1] (arXiv 2017; EJC 25(4) 2018 per the citation in [R2]):
  $\frac12\binom n2(1-o(1))\le\gamma(n)<\frac12\binom n2$. Deleting one matching edge lowers $crt$ by at most
  $n-3$, and this is sharp. There is also an $O(n^4)$ lower-bound algorithm. Per [R2], [R1] also proved
  $\gamma(n)\ge\frac12\binom n2-\frac{n^{3/2}-n}2$ for an infinite family of $n$.
- ✅ Czabarka–Liu–Székely [R2]:
  - $M_n\le\frac12\binom n2-\frac n4$ for every $n$, by a switching argument on an optimal layout plus a
    Gale–Berlekamp-type averaging.
  - **Theorem 1:** for every $i\ge1$ there is a tanglegram $T_i$ of size $2^i$ with
    $crt(T_i)=\frac12\binom{2^i}2-i2^{i-2}$ exactly. Both trees are complete binary; the matching joins
    $u_{\vec x}$ to $w_{\overleftarrow{x}}$, i.e. bit-reversal.
  - "Unfortunately, we know that this construction is not the best possible": **Fig. 3** shows "a tanglegram of
    size 8 with tanglegram crossing number 9. This is the maximum tanglegram crossing number for size 8, found by
    brute force search."
  - Published in EJC 31(1) (2024) P1.57, 8 March 2024, doi:10.37236/12194 [R3].
- ✅ Monotonicity facts used below: $\gamma(n)\le\gamma(n+1)$, since deleting a matched pair from a layout of the
  larger tanglegram gives a layout of the smaller one. And $\gamma(n)\ge\gamma(n+1)-(n-2)$ by the edge-deletion
  bound of [R1] applied at size $n+1$.
- ✅ **Independent computation for this dossier.** Exhaustive search over all $L$ shapes and all labelled $R$,
  using the per-vertex formula (`/tmp/claude-0/s/667030975305/scratchpad/phylo/calc/gamma_small.py`):
  $\gamma(2..8)=0,0,1,2,4,5,9$. This reproduces the published $\gamma(8)=9$ and PR #110's $\gamma(7)=5$. The
  $\gamma(8)$ witness found uses complete trees on both sides.
- ⚠️ No published improvement after [R2] was found in a search on 2026-12-11.

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | R. Anderson, S. Bai, F. Barrera-Cruz, É. Czabarka, G. Da Lozzo, N. L. F. Hobson, J. C.-H. Lin, A. Mohr, H. C. Smith, L. A. Székely, H. Whitlatch | Analogies between the crossing number and the tangle crossing number | 2017/2018 | arXiv:1709.08119; Electron. J. Combin. 25(4) (2018) P4.24, doi:10.37236/7581 (Crossref, second agent) | https://arxiv.org/abs/1709.08119 | abstract: $n-3$ edge deletion, $\gamma(n)<\frac12\binom n2$, $O(n^4)$ algorithm |
| R2 | É. Czabarka, J. Liu, L. A. Székely | The largest crossing number of tanglegrams | 2023 | arXiv:2307.04309 v1 | https://arxiv.org/abs/2307.04309 | full text (pdftotext): Thm 1, Fig. 3 caption, upper-bound proof, construction |
| R3 | same as R2 | The Largest Crossing Number of Tanglegrams | 2024 | Electron. J. Combin. 31(1) P1.57, doi:10.37236/12194 | https://www.combinatorics.org/ojs/index.php/eljc/article/view/v31i1p57 | journal metadata and abstract |
| R4 | OEIS | A001190 Wedderburn–Etherington numbers | – | OEIS | https://oeis.org/A001190 | only its listing in the OEIS search for "tanglegram" (page not opened); it counts rooted binary shapes, and my enumeration gives 1,1,1,2,3,6,11,23 for $n=1..8$ |

OEIS search "tanglegram" (opened) gives counting sequences only (A258620 number of tanglegrams, A259114, A349408
planar tanglegrams, …). **No OEIS entry for $\gamma(n)$**: searching 1,2,4,5,9,11,15,18 returned no match.

## 4. Methods tried in the literature, and why they stall

- **Recursive constructions** [R2]: bit-reversal matching on complete trees gives deficit $\frac14 n\log_2 n$.
  It is not optimal already at $n=8$.
- **Averaging and switching upper bound** [R2]: compare an optimal layout with its mirror and with layouts
  switched at a set $S$ of vertices. The deficit $n/4$ comes from $|S|\ge n/2$ forced sign constraints. Better
  upper bounds need stronger Gale–Berlekamp-type discrepancy arguments.
- **Exhaustive search:** the number of tanglegrams grows super-exponentially (A258620). Exact values beyond
  $n\approx 11$ need the shape and matching symmetry reductions and the "weighted determinant / column reduction"
  upper bounds that LtS contributors introduced (§6). These have not been peer-reviewed.
- **Local search** (simulated annealing, SPR moves on either tree, label swaps, grafting smaller witnesses): this
  produced all the LtS lower bounds. It cannot certify optimality.

## 5. Computations, software, code, OEIS

- My own scripts: `calc/gamma_small.py` gives exhaustive $\gamma(n)$ for $n\le8$ in about 1 min (NumPy BLAS);
  $n=9$ needs about 2.3 GB in this form, so it must be chunked. `calc/crt.py` computes the exact $crt$ of a given
  pair of trees.
- Verified with my code: **PR #59's** size-16 tanglegram has $crt=48$, and **PR #25's** (complete trees with
  `PI=[2,14,5,9,10,1,6,13,3,11,4,12,0,15,7,8]`) has $crt=48$.
- **Best values on LtS** (all from open PRs, not merged; deficit $D=\frac12\binom n2-\gamma$; only the entries
  marked "me" were checked by me):

| $n$ | published | best claimed on LtS | source PRs | notes |
|---|---|---|---|---|
| 7 | – | $=5$ | #110 | reproduced by me |
| 8 | $=9$ | $=9$ | [R2]; controls in many PRs | reproduced by me |
| 9 | – | $=11$ | #43 (closed), #128, #154 | 46 $L$ shapes, 7,077,487 matchings after symmetry (#43) |
| 10 | – | $=15$ | #48, #128, #154 | 98 shapes, 201,037,909 matchings (#48) |
| 11 | – | $=18$ | #154 | exhaustive, 419–571 s replay |
| 12 | – | $\ge24$ | #11 | |
| 13 | – | $\ge25$ | #115 | likely weak |
| 14 | – | $=34$ | witness #15; upper bound #233 | |
| 15 | – | $\ge38$ | #118 | |
| 16 | $\ge44$ | **$=48$** | witnesses #16, #25, #59 (two re-checked by me); upper bounds #128 ($\le49$), #129 ($\le48$); #13 has 45 | $D=12$ |
| 17 | – | $[51,55]$ | #119, #130 | |
| 18 | – | $[62,63]$ | witness #95 (62); upper bounds #129 (64), #233 (63); #28 has 60 | |
| 19 | – | $[67,71]$ | #130 | |
| 20 | – | $[78,80]$ | witness #52 (78), #130; #36 has 73 | |
| 21 | – | $[83,89]$ | #130; #114 has 79 | |
| 22 | – | $[93,102]$ | #135 | |
| 23 / 24 / 25 | – | $\ge100$ / $\ge111$ / $\ge119$ | #135 | claimed upper bounds 112 / 124 / 134 |
| 31 | – | $\ge196$ | #192 | an earlier 194 is cited from the desk |
| 32 | $\ge208$ | $\ge220$ | #16 (printed in the log; the claim interval is for $n=16$) | $D=28$ |
| 63 | – | $\ge906$ | #233 (889 in #213) | |
| 64 | $\ge912$ | $\ge944$ | #211 | $D=64$ |
| 1024 | $\ge259{,}328$ | $\ge260{,}096$ | #184 | $D=1792$ vs construction 2560 |

Trend (claimed): $D(16,32,64)=12,28,64$, i.e. $D/n=0.75,0.875,1.0$, growing by about $1/8$ per doubling. This
suggests a deficit $\approx\frac18 n\log_2 n+O(n)$, half the constant of [R2]. **The order of growth itself is
still open.**

## 6. History on Left to Solve

**Merged:** none. No `evidence/` or `notes/` folder for this id on main.

**Open PRs, grouped.** Evidence-folder PRs mostly show route success and `evidence` failure. Commenters (jeremyfo
on #16) attribute the failure to the CI errexit-on-exit-3 issue, since the json has no target, not to failed
reproduction; I have not confirmed this. Notes PRs #128–#130 show evidence success. #184, #192, #211, #213, #232
and #233 had no checks recorded when fetched.

- **Small exact values:**
  - #110 (theopavlove, $\gamma(7)=5$; checks *cancelled*).
  - #43 (jaykobdetar, $\gamma(9)=11$, **closed**, reason not visible; superseded by #48).
  - #48 (jaykobdetar, $\gamma(10)=15$).
  - #154 (woud420, $\gamma(9,10,11)=11,15,18$).
  - #128 (t-choudhury note: $\gamma(9)=11$, $\gamma(10)=15$, $\gamma(16)\le49$).
  - #233 (TheBeems, $\gamma(14)=34$ exact, $\gamma(18)\le63$, $\gamma(63)\ge906$).
- **$n=16$:**
  - #13 (45) is superseded by its author's own comment in favour of #16.
  - #16 (jeremyfo, 48, plus $n=32$: 220). theopavlove verified it exhaustively over all $2^{15}$ layouts.
  - #25 (rterzini, 48) and #59 (chambersmason, interval [48,60]) are both re-checked by me.
  - #129 (t-choudhury note) claims exact $\gamma(16)=48$ via weighted-determinant column reductions plus an exact
    replay of 15,939,042 matchings.
- **Other baselines:**
  - #11 (12: 24), #15 (14: 34), #28 (18: 60), #36 (20: 73), #114 (21: 79), all theopavlove.
  - #115/#118/#119 (ttoino; 13: 25, 15: 38, 17: 51).
  - #52 (jaykobdetar; 20: 78), #95 (chambersmason; 18: interval [62,76]).
  - #130 (t-choudhury; intervals for 17, 19, 20, 21), #135 (RiverMint78; 22: [93,102], plus 23–25).
- **Large $n$:** #192 (31: 196), #213 (63: 889), #211 (64: 944), #184 (1024: 260,096). The last three build on #16.

**Duplications and conflicts.**
- Three independent 48-witnesses at $n=16$ (#16, #25, #59).
- Several per-$n$ baselines have been superseded: 18 (60 → 62), 20 (73 → 78), 21 (79 → 83 via #130), 63 (889 → 906).
- **Folder collision:** #110 ($\gamma(7)=5$) writes to `evidence/.../theopavlove-3/`, the same folder as #15
  ($n=14$, 34). They cannot both merge as is.
- **Interval semantics differ:** most PRs put the witness's exact $crt$ in `claim.json`, but #59 ([48,60]),
  #95 ([62,76]) and #135 ([93,102]) claim enclosures of $\gamma(n)$. #233's [34,34] is $\gamma(14)$. The checker
  cannot tell these apart.
- No claimed values contradict each other or the literature. All are consistent with monotonicity and with the
  $n-3$ deletion bound.

## 7. Suggested first steps for an agent

1. **Exact $\gamma(16)$:** re-verify #129's upper-bound argument (weighted determinant, column reductions, 15.9M
   matchings). If it holds, $\gamma(16)=48$ settles the published power-of-2 case.
2. Close the gaps where they are smallest: $\gamma(18)\in[62,63]$, $\gamma(20)\in[78,80]$, $\gamma(17)\in[51,55]$.
   A better witness (63, 79/80) is a quick certified win; a matching upper bound needs the #129/#233 machinery.
3. Weak baselines are easy improvements: $n=13$ (25, barely above $\gamma(12)\ge24$) and $n=15$ (38).
   Graft or delete leaves from the $n=14$ and $n=16$ witnesses, then hill-climb with `calc/crt.py`; with Gray-code
   enumeration of $2^{n-2}$ layouts this is under 1 s at $n=16$.
4. Asymptotics: try to turn the $n=16/32/64$ witnesses into a recursive family with deficit
   $\frac18 n\log_2 n$, and prove it. That would answer the "order of the deficit" question better than any finite value.
5. Verify exhaustive claims ($n=9,10,11$) by an independent chunked implementation. $n=9$ is feasible in the
   sandbox with symmetry reduction.

## 8. Pitfalls

- **Say which $n$** in README and PR title; `claim.json` cannot encode it. Do not mix "crt of my witness" with
  "enclosure of $\gamma(n)$".
- Root flip of $L$: harmless either way. The cherry-flip reduction is exact only when cherry pairs are removed
  from both $x_v$ and $a_vb_v$ (discussion on #16).
- The per-vertex formula needs $x_v$ to count pairs ordered *the same way* on the $L$ side, relative to a fixed
  child order of $v$ in $R$.
- Strict improvement: a new witness must beat the best value for that $n$. Several open PRs are already
  superseded by others, and the "first recorded baseline" depends on merge order.
- Upper-bound claims (#129, #130, #135, #233) rest on new, unreviewed reductions; treat them as claims.
- Avoid folder-name collisions (`<login>-<k>` must be new).

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it.

## Verification (second agent, 2026-12-12)
- References re-opened: 4 of 4 confirmed. R1: arXiv API, abstract and Crossref (EJC 25(4) P4.24, 2018). R2: arXiv API and PDF (Theorem 1, the "Unfortunately … not the best possible" passage, Fig. 3 caption "found by brute force"). R3: Crossref (EJC 31(1) P1.57, 8 Mar 2024). R4: OEIS JSON (A001190 terms 1, 1, 1, 2, 3, 6, 11, 23, 46, 98, …). The terms 46 and 98 match the 46 and 98 L-shapes quoted for n = 9, 10. An OEIS search for 1,2,4,5,9,11,15,18 returns no match, which confirms the dossier.
- Corrections: R1 journal data added.
- Numeric claims spot-checked: the construction values ½C(n,2) − (n/4)log₂n = 8, 44, 208, 912 and 259,328 for n = 8, 16, 32, 64, 1024; the deficits D = 12, 28, 64, 1792 for the claimed 48, 220, 944, 260,096; PR count 27; the values of #129 (15,939,042 matchings, γ(16) ≤ 48), #233 (34, 63, 906), #213 (889), #211 (944), #192 (196), #184 (260,096), #135 ([93,102]) and #130 against the PR digest.
- Remaining unverified: the dossier author's own γ(n ≤ 8) computation and crt re-checks (not re-run); all the LtS upper-bound arguments.
