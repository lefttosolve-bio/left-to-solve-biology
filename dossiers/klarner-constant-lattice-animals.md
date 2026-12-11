# Growth constant of lattice animals (Klarner's constant)

- **id**: `klarner-constant-lattice-animals` · **challenge**: none · **contract**: certified
- **Left to Solve status (2026-12-11)**: attempted, nothing merged. There are 4 open PRs, all on the **upper** bound: #70 (4.523502), #165 (4.5235), #206 (4.48584149) and #238 (4.485838743). No PR touches the lower bound. Because the problem has a machine-readable `target`, a passing claim can be merged automatically.
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

- A(n) is the number of **fixed** polyominoes with n cells: edge-connected n-cell subsets of Z², counted up to translation only. Rotations and reflections count as different.
- λ = lim A(n)^{1/n} = lim A(n+1)/A(n).
  - Klarner (1967) proved that the first limit exists.
  - Madras (1999) proved that the ratio limit exists (both per the BRS paper [R1]).
- **Record** (per the problem file): 4.00253 ≤ λ ≤ 4.5238.
- **Progress** means a rational L > 4.00253 or a rational U < 4.5238, with a certificate that re-checks in about 10 minutes.
- **Machine target** (`target` field):
  - `known` = ["4.00253", "4.5238"];
  - `estimate` = ["4.06", "4.07"];
  - `beat` = {lower: "4.00253", upper: "4.5238"}.
- The claimed interval must contain the estimate range [4.06, 4.07]. Lower endpoints should therefore stay ≤ 4.06 and upper endpoints ≥ 4.07.
- Milestones: λ > 4.01 and λ < 4.5.

**Statement check.**
- The numbers and attributions are consistent with the sources I opened.
- 4.00253 is the rounded-down form of the certified 4.00253176 in [R1]. Both [R1] and [R5] quote it as "λ > 4.00253".
- Barequet–Shalah's 4.5252 appeared at LATIN 2020 (LNCS, pp. 532–545) and in full in Algorithmica 84 (2022) 3559–3586 [R4]. The problem's "(2022)" is the journal version.

## 2. State of the art (verified)

**Lower bound**
- ✅ λ > 4.00253 (certified value 4.00253176) by Barequet, Rote and Shalah [R1].
  - Method: dominant eigenvalue λ_27 of the transfer operator for polyominoes on a twisted cylinder of perimeter W = 27.
  - The program reported 4.002537727 ≤ λ_27 ≤ 4.002542973 after 290 iterations.
  - The witness was a ~450 GB floating-point approximate eigenvector, checked by two independent sequential programs (about 20 h each).
  - The authors estimate that W = 28 would give about 4.0065, but say it needs custom storage (2 TiB of RAM, 27 bits per entry).
- ✅ Bui (v2, May 2026) [R2] still describes the twisted-cylinder bound λ ≥ 4.0025 as the lower-bound state of the art. He poses "certificates for lower bounds" as an open question (Question 2).
- ✅ Barequet & Ben-Shachar, Oct 2026 [R5]:
  - They still cite 4.00253 as the best lower bound.
  - They note that **if** A(n+1)/A(n) were proved monotone, A(70)/A(69) > 4.00512 would follow. This monotonicity is unproven and **not** usable.

**Upper bound**
- ✅ Klarner–Rivest 1973 [R3]: 4.649551. The value is as quoted by Bui [R2]; BRS [R1] round it to 4.6496.
- ✅ Barequet–Shalah [R4]: 4.5252, using about 23.5 trillion twigs (per Bui [R2]).
- ✅ Bui, arXiv:2511.00461 [R2]: λ ≤ 4.5238.
  - The certificate is 17 rational values for 17 neighbourhood types (C, D, E, F, G, H, P, Q, R, S, T, U, V, W, X, Y, Z), at ζ = 1/4.5238.
  - These values satisfy a convolution-type system of inequalities (Section 4).
  - Version history: v1 on 1 Nov 2025, v2 on 6 May 2026.
  - Bui also asks whether such bounds can converge to λ at all (Question 1).
- ✅ Bui, Arch. Math. 124 (2025) 517–523 (arXiv:2412.20143) [R6]: a simpler recurrence proof that λ is finite. It is not a numerical improvement.

**Estimate**
- ✅ Jensen 2003: λ = 4.0625696 ± 0.0000005 (quoted in [R1] and [R5]).
- ✅ Jensen, using the 14 new terms (private communication quoted in [R5]): 4.06256912(2) and 4.06256903(5).

**Enumeration**
- ✅ A(n) is known for n ≤ 70.
  - Terms n ≤ 56 are Jensen's; terms 57..70 are from Barequet & Ben-Shachar, "Counting Polyominoes, Revisited" (ALENEX 2024; Algorithmica 88:51, 2026).
  - Corrigendum [R5]: the published A(67) was too large by 2. The correct value is 288,146,737,936,083,547,752,609,866,746,184,117,544.
- ✅ OEIS A001168 has a b-file for n = 0..70 (Barequet & Ben-Shachar) [R7].

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | G. Barequet, G. Rote, M. Shalah | λ > 4: an improved lower bound on the growth constant of polyominoes | 2016 | Comm. ACM 59(7) 88–95 (ESA 2015 version) | doi:10.1145/2851485; PDF https://geometry.stanford.edu/lgl_2024/papers/brs-lg4-15/brs-lg4-15.pdf | Read the PDF text: W=27, bracket 4.002537727–4.002542973, certified 4.00253176, 450 GB witness, W=28 forecast 4.0065, Jensen estimate |
| R2 | V. Bui | A convolutional approach to bounding the number of polyominoes | 2025/2026 | arXiv:2511.00461 v2 | https://arxiv.org/abs/2511.00461 | Abstract plus the v2 HTML: 4.5238 at ζ=1/4.5238, 17 types, Questions 1–2, KR 4.649551, BS 4.5252 |
| R3 | D. A. Klarner, R. L. Rivest | A procedure for improving the upper bound for the number of n-ominoes | 1973 | Canad. J. Math. 25, 585–602 | doi:10.4153/CJM-1973-060-4 | Bibliographic data via Crossref; value only as quoted in R1/R2 |
| R4 | G. Barequet, M. Shalah | Improved upper bounds on the growth constants of polyominoes and polycubes | 2020/2022 | LATIN 2020, LNCS pp. 532–545; Algorithmica 84, 3559–3586 | doi:10.1007/s00453-022-00948-6 | Bibliographic data via Crossref; 4.5252 as quoted by R2 and R5 (paper not opened) |
| R5 | G. Barequet, G. Ben-Shachar | Counting Polyominoes, Revisited: Corrigendum and Addendum | 2026 | arXiv:2610.10632 (to Algorithmica 88:51) | https://arxiv.org/abs/2610.10632 | Read the PDF: A(67) fix, n ≤ 70, monotonicity remark 4.00512, Jensen estimates, best bounds cited |
| R6 | V. Bui | Bounding Klarner's constant from above using a simple recurrence | 2025 | Arch. Math. 124, 517–523 | arXiv:2412.20143 | Abstract only |
| R7 | OEIS | A001168, number of fixed polyominoes with n cells | — | OEIS | https://oeis.org/A001168 | Opened: first terms 1,1,2,6,19,63,216,760,…; b-file n=0..70 |

## 4. Methods tried in the literature, and why they stall

**Lower bounds: twisted cylinders [R1]**
- Polyominoes on a twisted cylinder of perimeter W are sub-counted relative to the plane, so λ_W ≤ λ, and λ_W increases toward λ.
- λ_W is the top eigenvalue of a transfer operator whose states are Motzkin-path-like boundary configurations. The number of states is the (W+1)-st Motzkin number, so growth is roughly 3^W.
- W = 27 already needed a supercomputer, about 2 TiB of RAM and a 450 GB witness. W = 28 is forecast to give only 4.0065.
- Convergence in W is slow: 3.9801 at W = 22 (Barequet–Moffie–Ribó–Rote 2006, per [R1]), then 4.00253 at W = 27.
- **No sandbox-sized route to beat 4.00253 is known.**
- Super-multiplicativity A(m)A(n) ≤ A(m+n) gives λ ≥ A(n)^{1/n}. That is far below 4 for n ≤ 70.
- A(n+1)/A(n) > 4.005 numerically, but monotonicity of the ratio is unproven [R5].

**Upper bounds: twigs and convolution systems**
- Klarner–Rivest twigs [R3], refined by Barequet–Shalah with trillions of twigs [R4], gave 4.5252.
- Bui's convolution system [R2] gives a short certificate.
- Limits of Bui's system:
  - The 17-type system on its own saturates near 4.5235. Both PR #70 and PR #165 report that the monotone fixed-point iteration diverges just below that (claimed in PRs, not independently verified).
  - Going further needs more neighbourhood types, or exact prefix coefficients plus a tail argument (the route of PR #206 and #238).
  - Bui notes that exact rationals blow up denominators, and that it is unknown whether the method converges to λ.

## 5. Computations, software, code, OEIS

- **OEIS A001168** (fixed polyominoes), b-file for n ≤ 70 [R7].
- Barequet–Ben-Shachar's corrected A(67) is in [R5]. Make sure any local copy of the b-file has the corrected value. *(Verifier, 2026-12-12: the OEIS b-file b001168.txt now holds the corrected A(67) = …117,544.)*
- No public code for the W = 27 cylinder computation is linked in [R1].
- Bui's certificate values are printed in the paper [R2].
- The PR evidence scripts (#70, #165, #206, #238) are standard-library Python verifiers. Per the brief, I read them but did not run them.

## 6. History on Left to Solve

**Merged**: none. `results.json` has no entry, and there is no `evidence/` or `notes/` directory for this id.

**Open PRs** (all upper-bound claims, lower endpoint quoted as 4.00253)

| PR | author | claim.json interval | method (per PR text) | CI |
|---|---|---|---|---|
| #70 | rhadbangto | [4.00253, 4.523502] | Exact rational supersolution of Bui's 17-variable system at ζ = 500000/2261751 | route ✓, evidence ✓ (reproducible), check/tests skipped |
| #165 | Zjjj10 | [4.00253, 4.5235] | Same 17-variable system at ζ = 2000/9047; says this is the system's limit; builds on #70 | route ✓, evidence ✓ |
| #206 | TheBeems | [4.00253, 448584149/10^8 = 4.48584149] | Exact counts of the 17 motif series and A(n) through area 22 (A(22) = 345,532,572,678) by a rectangle/row transfer; coefficient upper bounds to degree 52 via explicit "missing-image" deductions; rational tail inequalities; ~240 s run | no checks recorded in digest |
| #238 | mnewlin | [4.00253, 4.485838743] | Extends #206 with extra gluing and hook-family deductions (disjoint families by hook height and orientation) | no checks recorded |

- #165 improves #70 by about 2·10⁻⁶ using the same system. These two are effectively duplicates.
- #238 is a marginal (about 3·10⁻⁶) improvement on #206, built on it.
- All four claims are **not independently verified** here.
- #206 and #238 would be large improvements (4.5238 → 4.4858). They rest on new combinatorial injections, the "missing-image families", whose disjointness arguments need human checking. An exact-arithmetic re-run only checks the final inequalities given those deductions.
- No claim conflicts with the literature: all intervals contain the estimate 4.0626.

**Closed unmerged**
- #173 (ewre324) was withdrawn by its author as a placeholder.
- The other ewre324 PRs that list files for this problem come from one cumulative branch and belong to other problems. They are ignored here.

## 7. Suggested first steps for an agent

1. **Do not attack the lower bound in the sandbox.** Beating 4.00253 needs λ_W for W ≥ 28, which is far beyond 2 GB and 10 minutes. The only realistic lower-bound ideas are new theory:
   - a rigorous proof of ratio monotonicity, which would give 4.00512 at once from A(70)/A(69) [R5];
   - a much more efficient certificate format.
2. On the upper side, first **review #206/#238**, since they are where the action is:
   - re-derive Bui's 17 inequalities from [R2] §4 and Appendix B;
   - independently enumerate the 17 motif counts to area ~16 with your own code;
   - check each "missing-image" deduction on small sizes by brute force (compare deducted counts with exact recurrence slacks).
   A clean independent audit is valuable.
3. To improve further:
   - push the exact prefix beyond area 22 (memory-bound transfer counting);
   - or add new neighbourhood types to Bui's system;
   - then find a rational supersolution at a smaller ζ⁻¹ (monotone iteration, then a Newton/Perron step, then round **up**) and check it in exact `Fraction` arithmetic. #165 describes this pipeline.
4. Report the result as an interval string with the lower endpoint "4.00253" unchanged.

## 8. Pitfalls

**Checker**
- `biology_claim.py` requires the claimed interval to meet `known`, to contain the `estimate` [4.06, 4.07], and to strictly beat 4.00253 (lower) or 4.5238 (upper).
- Endpoints are exact strings or fractions.
- Do not claim an upper bound below 4.07: it would contradict the estimate and be refused.

**Mathematics**
- Fixed and free polyominoes differ by about a factor of 8. The constant is the same, but the counts in certificates are of **fixed** polyominoes (A001168), not free ones (A000105).
- Floating-point eigenvectors are fine only if the error is rigorously bounded, as [R1] did.
- Rounding must go **up** for supersolutions.
- In Bui-type systems, the certificate must satisfy every inequality with a positive slack, and the series must have nonnegative coefficients. Check this in exact rationals.
- Tail arguments ("coefficients beyond N are dominated") must be proved, not assumed.
- The A(67) typo in the original Algorithmica paper means older data files are wrong at n = 67.

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it.

## Verification (second agent, 2026-12-12)
- References re-opened: 7 of 7 confirmed. R1 Crossref (CACM 59(7):88–95, 2016) + PDF: 290 iterations, 4.002537727 ≤ λ_27 ≤ 4.002542973, ~450 GB witness, certified 4.00253176, 2 TiB / 27 bits per entry, W = 28 forecast ≈ 4.0065, 3.9801 (W = 22), 4.6496, Jensen 4.0625696 ± 0.0000005. R2 arXiv v1 1 Nov 2025 / v2 6 May 2026; PDF: 4.649551, 4.5252, 23,521,568,438,976 twigs, 4.5238, Questions 1–2. R3, R4 Crossref (Canad. J. Math. 25(3):585–602; Algorithmica 84(12):3559–3586; LATIN 2020 LNCS pp. 532–545, doi:10.1007/978-3-030-61792-9_42). R5 arXiv (journal ref Algorithmica 88:51) + PDF: A(67) published …546 → corrected …544, 4.00512 conditional on monotonicity, 4.06256912(2) and 4.06256903(5). R6 arXiv journal ref Arch. Math. 124, 517–523 (2025). R7 OEIS name and b-file.
- Corrections: none substantive; noted that the OEIS b-file already has the corrected A(67).
- Numeric claims spot-checked: all bounds above; OEIS b-file A(22) = 345,532,572,678 (matches PR #206's value), A(67) and A(70) present.
- Remaining unverified: PR #70/#165/#206/#238 certificates not re-run; §6 PR list (#70, #165, #206, #238 open; #173 closed) matches the PR dump.
