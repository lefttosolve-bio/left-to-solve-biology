# Chvátal–Sankoff constant for the DNA alphabet ($\gamma_4$)

- **id**: `chvatal-sankoff-dna-alphabet` · **challenge**: none · **contract**: certified
- **Left to Solve status (2026-12-11)**: attempted (2 PRs, none merged; one open, PR #234)
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

Let $X_n, Y_n$ be independent uniform strings of length $n$ over $\{A,C,G,T\}$ and $L_n$ the length of a longest
common subsequence. $\gamma_4=\lim_n \mathbb E[L_n]/n=\sup_n \mathbb E[L_n]/n$ (Chvátal–Sankoff 1975, superadditivity).

Per the problem file, progress is a certified **exact rational** bound that strictly improves one end:

- lower bound $L > 0.625620068$ (`target.beat.lower`), or
- upper bound $U < 0.678861544257$ (`target.beat.upper`).

`target.known = ["0.614333", "0.708236"]` (the refereed / not-asterisked bounds) and `target.estimate = ["0.64", "0.67"]`.
The checker (`tools/biology_claim.py`) requires the claimed interval to meet `known`, meet `estimate`, and establish
`beat.lower` or `beat.upper`. A milestone in the statement is an enclosure of width $< 0.04$.

**Ambiguity / staleness (important).** The statement says "as of 8 Dec 2026 the best claimed rigorous lower bound is
0.625620068 (Frazier)". On the same date (8 Dec 2026) A. V. Parmar posted $\gamma_4 \ge 0.629155079$* to the
Tao et al. optimization-constants repository [R1] (row [Par2026c], same balanced corner automaton as Frazier at width
$W=16$). So `beat.lower = 0.625620068` is **stale**: a submission with $0.625620068 < L \le 0.629155079$ would pass the
LtS machine check but would not improve the (asterisked) state of the art. A serious lower-bound attempt should aim
above $0.629155079$. The upper end (Kirschenman, $0.678861544257$) is still the best listed on [R1].

The statement calls the repository "Davis–Ivanisvili–Tao"; the repository [R1] is `teorth/optimizationproblems`
("Optimization Constants in Mathematics", introduced by T. Tao's blog post of 22 Jan 2026). The attribution is
loose but the page number (31b) is right.

## 2. State of the art (verified)

Lower bounds:
- ✅ Dančík (1994 thesis): $0.545454$ (analysis of Deken's matching algorithm) — as listed on [R1].
- ✅ Kiwi–Soto (CPC 2009): $0.599248$, Lueker's method — as listed on [R1]; also listed as "previous best" in [R2].
- ✅ Heineman, Miller, Reichman, Salls, Sárközy, Soiffer (arXiv 2407.10925, July 2024): $0.614333$ with string length
  parameter $\ell=8$ [R2] (I opened the HTML table: $\sigma=4,d=2$ new bound 0.614333, previous 0.599248).
- ✅ Rosenfeld (arXiv 2407.18113, 2024): $0.61422$, $h=8$ — as listed on [R1] (paper itself not opened).
- ✅ Jack 2026 [J2026b]: $0.617356$*, $h=9$ — listed on [R1].
- ✅ Parmar, 2 Dec 2026 [Par2026]: $14702/23735 = 0.619422793\ldots$*, $h=10$ Lueker certificate over
  22,906,841,771 canonical $S_4\times\mathbb Z_2$ orbits, with Lean 4 formalization of the general Lueker lower-bound
  theorem (the $h=10$ table itself verified externally, not in Lean) — listed on [R1].
- ✅ Frazier, 28 Nov 2026 [Fra2026]: $0.625620068$*, "balanced corner automaton", width $W=14$, 260,436,573 states,
  1.70 GiB certificate, checked by a 416-line C++17 verifier; "Not replayed by a second party" — [R1].
- ✅ **Parmar, 8 Dec 2026 [Par2026c]: $0.629155079$***, Frazier's corner automaton at $W=16$, 6,259,730,197 states,
  43.8 GB certificate (not archived; regenerated from source, ~208 GiB peak memory to solve), checked by Frazier's
  checker (4,293 s) and an independent verifier (1,592 s); "Not replayed by a second party" — [R1]. **Current best
  claimed lower bound.**

Upper bounds:
- ✅ Chvátal–Sankoff 1975: $0.77291$ (as tabulated by Dančík) — [R1].
- ✅ Dančík 1994: $0.708236$ — [R1].
- ✅ Jack 2026 [J2026a]: $0.683622$* ($h=5$, 290,442 states), $0.679701$* ($h=6$, 8,502,177 states, $z=0.1570$) — [R1].
- ✅ **Kirschenman 2026 [Kir2026]: $\le 0.678861544257 < 0.678862$***, automaton $S^{**}_{7,6}$ quotiented by $S_4$
  (282,744,268 canonical states, 1,751,235,917 transitions, $z=79/500$, $\lambda\le 258756234/10^9$), verified by
  two independent checkers — [R1]. **Current best claimed upper bound.**

Estimate:
- ✅ Liu–Houdré (arXiv 1705.06826, 2017): Monte Carlo with $n=10^6$, 529 pairs: $\gamma_4^*\approx 0.654$ [R3]
  (I read the sentence in the PDF text).

Meaning of the asterisk on [R1]: "Bounds for which the level of available verification is currently at minimal
levels will be marked with an asterisk" (README of [R1]). All 2026 entries carry it. [R1] also warns that bounds are
"not certified by this site for correctness".

Current claimed enclosure: $0.629155079 \le \gamma_4 \le 0.678861544257$ (width $\approx 0.0497$); refereed-only:
$0.614333 \le \gamma_4 \le 0.708236$. The milestone (width $<0.04$) needs, e.g., $L>0.6389$ with the current $U$.

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | T. Tao et al. (crowdsourced) | Optimization constants, page 31b "Chvátal–Sankoff constant for a four-letter alphabet" | 2026 | GitHub `teorth/optimizationproblems` | https://github.com/teorth/optimizationproblems/blob/main/constants/31b.md | full raw page: all bound rows, certificate sizes, refs; asterisk meaning and dated changelog lines (Kirschenman 27 Nov, Frazier 28 Nov, Parmar 2 Dec and 8 Dec 2026) are in the repository README, not on page 31b |
| R2 | G. T. Heineman, C. Miller, D. Reichman, A. Salls, G. Sárközy, D. Soiffer | Improved Lower Bounds on the Expected Length of Longest Common Subsequences | 2024 | arXiv:2407.10925 | https://arxiv.org/abs/2407.10925 | abstract (binary 0.792665992); HTML table σ=4: 0.614333, ℓ=8, previous 0.599248 |
| R3 | Q. Liu, C. Houdré | Simulations, Computations, and Statistics for Longest Common Subsequences | 2017 | arXiv:1705.06826 | https://arxiv.org/abs/1705.06826 | PDF text: γ4* ≈ 0.654 from 529 pairs, n = 10^6 |
| R4 | G. S. Lueker | Improved bounds on the average length of longest common subsequences | 2009 | J. ACM 56(3):1–38 | https://dl.acm.org/doi/10.1145/1516512.1516519 | metadata confirmed via Crossref (second agent); content not opened; cited via R1 |
| R5 | V. Dančík | Expected length of longest common subsequences (PhD thesis) | 1994 | Univ. Warwick | https://wrap.warwick.ac.uk/id/eprint/107547/ | ⚠️ not opened; values via R1 |
| R6 | M. Kiwi, J. Soto | On a speculated relation between Chvátal–Sankoff constants of several sequences | 2009 | CPC 18(4):517–532 | doi:10.1017/S0963548309009900 | metadata confirmed via Crossref (second agent); content not opened; value via R1/R2 |
| R7 | Z. Frazier | Certified lower bounds above 0.8 for the Chvátal–Sankoff constant via a symmetric DP automaton | 2026 | GitHub `zfrzr/chvatal-sankoff` (tag corner-automata-2026), Zenodo 10.5281/zenodo.24492459 | via R1 | ⚠️ repository not opened; description via R1. The Zenodo record exists (titled "Verified Lower-Bound Certificates for the Chvatal-Sankoff Constants (k = 2, 3, 4)", 2026-11-24, contains `k4w7.kcert`; its description points to `github.com/zfrzr/lean`) |
| R8 | A. V. Parmar | corner-automaton certificates at larger widths; h=10 Lueker certificate + Lean | 2026 | GitHub `avp1598/c31-corner-gpu-certs`, `avp1598/c31b-chvatal-sankoff-dna` | via R1 | ⚠️ repositories not opened; description via R1 |
| R9 | W. Kirschenman | A rigorous upper bound for the four-letter Chvátal–Sankoff constant | 2026 | GitHub `willk30/optimization-certificates` (c31b-upper) | via R1 | ⚠️ repository not opened; description via R1 |

## 4. Methods tried in the literature, and why they stall

- **Lower bounds, Lueker's method** [R4]: for a history length $h$, compute exact expected LCS values for all
  pairs of suffixes of length $h$ (vector indexed by $\sigma^{2h}$ string pairs), iterate the DP Bellman map and
  certify a uniform gain $R$ per step; the bound is $R/S$. Cost grows as $16^h$ for $\sigma=4$ (h=10 already
  $1.1\cdot 10^{12}$ pairs, $2.3\cdot10^{10}$ orbits after $S_4\times\mathbb Z_2$). Gains per extra $h$ shrink
  (0.614 → 0.617 → 0.619 for h = 8, 9, 10).
- **Lower bounds, corner automaton** (Frazier [R7]): a symmetric DP automaton on the "corner" of the DP table with
  width $W$; gives much better bounds per state than Lueker ($W=14$: 0.6256 with $2.6\cdot10^8$ states; $W=16$:
  0.62916 with $6.3\cdot10^9$ states). Growth is again exponential; $W=18$ for $\sigma=4$ would need far more
  memory than the 208 GiB used at $W=16$.
- **Upper bounds, Dančík–Paterson / Lueker counting automaton**: count "collation" pairs with an automaton $M_h$,
  pick a weight $z$, and certify a spectral-radius bound by a positive vector $v$ with $A_z v\le\lambda v$
  entrywise (Collatz–Wielandt); the upper bound follows from a counting / first-moment argument. Improvements
  0.6836 (h=5) → 0.6797 (h=6) → 0.67886 (Kirschenman, 2.8e8 states) show diminishing returns.
- Gap: the Monte Carlo value $\approx0.654$ sits roughly 0.025 above the best lower and 0.025 below the best upper
  bound, so both ends still have room; neither method is expected to converge fast.

## 5. Computations, software, code, OEIS

- Certificates and code (all described on [R1], not opened by me): Jack `leandrejack-afk/chvatal-sankoff-bound`
  (lower/ and kary/), Kirschenman `willk30/optimization-certificates` (c31b-upper), Frazier `zfrzr/chvatal-sankoff`
  (paper + Lean + C++ verifiers), Parmar `avp1598/c31b-chvatal-sankoff-dna` and `avp1598/c31-corner-gpu-certs`.
- Certificate sizes: Frazier W=14 1.70 GiB; Parmar W=16 43.8 GB; Kirschenman 1.75e9 transitions. None of these
  re-verify inside the LtS sandbox limits (1 core, 2 GB, 10 min); the problem's `verify_note` explicitly expects
  "symmetry-reduced or compressed certificates (or a Lean proof with a kernel-checked computation)".
- No OEIS entry checked.

## 6. History on Left to Solve

- Merged: none (`results.json` has no entry for this id).
- **PR #234 (open, mkahugu, 2026-12-11)**: claims $\gamma_4 \le 28656/42217 \approx 0.678778691$, i.e. below
  Kirschenman's 0.678861544257 by $8.3\cdot10^{-5}$. Files: `evidence/chvatal-sankoff-dna-alphabet/mkahugu-1/`
  (README, `claim.json` = `["0", "28656/42217"]`, a 1,901-line `run.py` that rebuilds an "adaptive automaton" of
  5.5 M states in-sandbox in ~327 s and checks $A v < Dv$ in 128-bit integers). **No CI checks recorded** on the PR
  at the time of the digest. Not independently verified. Points a reviewer must scrutinise: the soundness of the
  "adaptive covering" automaton (the claim that "any finite active_set ... defines a 100% sound super-automaton"),
  and the use of **two** parameters $(z,\alpha)$ plus a separate "generating-function decay" test $f(U,z,\alpha)<1$,
  which is not the single-weight Lueker criterion; the derivation of the criterion for $\sigma=4$ must be included
  (the verify_note requires it). The lower endpoint 0 is harmless for the checker.
- PR #143 (closed, ewre324): withdrawn by its author as a placeholder ("not a genuine verified solution").
- No duplicated efforts beyond these.

## 7. Suggested first steps for an agent

1. Read [R1] (raw markdown) for the exact current rows; decide which end to attack. Note that to beat the
   literature the lower bound must exceed **0.629155079**, not the LtS `beat.lower`.
2. Reproduce small cases in the sandbox to calibrate: Lueker lower bound with $h=3,4$ for $\sigma=4$
   (using $S_4\times\mathbb Z_2$ symmetry) and Lueker's $M_h$ upper bound with small $h$ ($h\le4$), checking you
   recover the known small-$h$ numbers before scaling.
3. Upper-bound route is the more sandbox-friendly: a certificate is a vector $v$; the checker only needs to rebuild
   transitions and check $A_z v\le\lambda v$ in integers. A state space of a few million with numpy is possible in
   10 min (PR #234 claims 5.5 M states in 327 s). Any new automaton must come with a written covering/soundness
   proof (ideally reduced to a Lean-checked lemma, as Parmar did for the lower-bound reduction).
4. Lower-bound route in the sandbox is hard: the corner automaton at W=14 already needs 2.6e8 states. Look for a
   compressed certificate (e.g. a potential function given by a short formula plus a checked residual) rather than
   a full table.
5. Before publishing, check whether [R1] has moved again (the page changed three times in Nov–Dec 2026).

## 8. Pitfalls

- `target.beat.lower` (0.625620068) is below the current claimed literature bound 0.629155079 (see §1). The
  checker will accept a bound that is not a real improvement; reviewers should not.
- All 2026 bounds are asterisked (minimal verification) on [R1]; quoting them as "proved" is inaccurate.
- The claim must be an exact rational; floats or decimals that only round to the bound are rejected. Upper bound must
  be $<0.678861544257$ strictly (not $<0.678862$).
- Floating-point power iteration is fine for *finding* $v$, never for checking it: integer/rational verification of
  every inequality is required, with directed rounding if any division is involved.
- The upper-bound criterion depends on the alphabet size; a derivation written for $\sigma=2$ does not transfer
  verbatim. The verify_note demands the $\sigma=4$ derivation be included.
- Ten-minute limit: certificates that need to be regenerated by a 200 GiB solver cannot be re-run in CI.

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it.

## Verification (second agent, 2026-12-12)
- References re-opened: 9 of 9 resolve (R1 raw page + README changelog; R2, R3 arXiv; R4, R6 Crossref metadata; R5 thesis link listed on R1; R7 Zenodo record; R8, R9 only via R1). Corrections: the dated changelog lines are in the repository README (fixed in the table); Lueker and Kiwi–Soto page ranges added; Zenodo record title for R7 noted.
- Numeric claims spot-checked: all eleven bound rows of §2 match page 31b exactly (0.545454, 0.599248, 0.614333, 0.61422, 0.617356, 14702/23735, 0.625620068, 0.629155079; 0.77291, 0.708236, 0.683622, 0.679701, 0.678861544257 with z = 79/500); state counts (260,436,573; 6,259,730,197; 282,744,268), 43,818,306,067-byte certificate, checker times 4,293 s / 1,592 s ✅. README shows 31b at "0.614333 (0.629155079*) | 0.708236 (0.678862*)" ✅. Heineman et al. HTML table: 0.614333 and previous 0.599248 ✅; Liu–Houdré: 529 pairs, n = 10^6, γ4* ≈ 0.654 ✅. Rosenfeld's arXiv:2407.18113 is titled "Upper bounds on the average edit distance between two random strings"; R1 cites exactly that paper for 0.61422 ✅.
- PR history: digest shows #234 (open, no checks) and #143 (closed ewre324 placeholder) ✅; no results.json entry ✅. The figures "5.5 M states, ~327 s" are not in the PR body digest (presumably from the PR files) and were not re-checked.
- Remaining unverified: R8/R9 repositories; PR #234's soundness.
