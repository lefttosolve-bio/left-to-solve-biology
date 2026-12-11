# Maximum number of coexisting ESSs (stable multi-allele polymorphisms) for n strategies

- **id**: `max-number-of-ess` · **challenge**: none · **contract**: certified
- **Left to Solve status (2026-12-11)**: attempted, nothing merged. There are two open PRs:
  - **#53** claims γ ≥ 80640^{1/28} ≈ 1.49704 > 15120^{1/24} ≈ 1.49330.
  - **#183** claims the per-n record U_23 ≥ 9252 > 9060.
  I **independently confirmed both counts** with my own exact-arithmetic code (§6). This looks like a genuine improvement of the literature record, pending maintainer review, since the problem has no `target`.
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

**Definitions**
- For symmetric A ∈ Q^{n×n}, U(A) is the number of ESSs of the partnership game. Equivalently, it is the number of strict local maximisers of xᵀAx on the simplex Δ_n.
- U_n = max_A U(A), and γ = lim U_n^{1/n}.
- The limit exists and equals sup_n U_n^{1/n}, by super-multiplicativity U_{n+m} ≥ U_n U_m and Fekete's lemma (Broom–Cannings–Vickers [R2], Thm 2, as restated in [R1] Thm 14).

**Bounds**
- ESS supports form an antichain, so U_n ≤ C(n, ⌊n/2⌋) by Sperner, and γ ≤ 2 [R1].
- Records, per the problem file, all match [R1] Tables 1–2 (verified):
  - U_5 ≥ 6;
  - U_6 … U_24 ≥ 9, 14, 20, 30, 50, 70, 105, 157, 233, 360, 536, 784, 1164, 1694, 2560, 4410, 6300, 9060, 15120.

**What counts as progress**
- The main goal is any (n, A) with U(A)^{1/n} > 15120^{1/24} ≈ 1.493303.
- A secondary goal is beating any single per-n record.

**Certificate (verify_note).** For each listed support I:
1. A_II x_I = v·1 and Σx = 1, with a unique solution and x > 0.
2. Strict complementarity: (Ax)_j < v for every j ∉ I.
3. A_II is negative definite on {u : Σu = 0}.

Together these are sufficient for an ESS. The checker reports N, a lower bound on U(A).

**Statement checks**
- The per-n list mixes BSU Table 1 (cyclic matrices) and Table 2 (non-cyclic "G(A, 1^ℓ 2^m)" constructions). U_5 ≥ 6 is from their Example 9(a) [R1].
- Nothing in the statement is wrong. The 1.4592 = 30^{1/9} record is BCV 1993 [R2], via a 9×9 principal submatrix of an 11×11 cyclic matrix [R1].
- There is **no `target` field**, so claims get `needs_review`, never auto-merge.

## 2. State of the art (verified)

**Published lower bounds**
- ✅ γ ≥ 3^{1/3} ≈ 1.4422 from Moon–Moser (maximal cliques of Turán graphs; [R1] cites Hofbauer–Sigmund for the connection).
  - Vickers–Cannings 1988 [R3] found a 7×7 cyclic matrix with 14 ESSs > 12, refuting the conjecture γ = 3^{1/3} [R1].
- ✅ γ ≥ 30^{1/9} ≈ 1.4592, Broom–Cannings–Vickers 1993 [R2] (as stated in [R1]).
- ✅ γ ≥ 15120^{1/24} ≈ 1.4933, Bomze–Schachinger–Ullrich [R1]:
  - the matrix is a 24×24 cyclically symmetric C(a) with first-row parameters (15,15,7,15,15,7,15,7,7,15,15,7), giving 15120 ESSs, all of support size 10;
  - Corollary 22 also gives U_n ≥ (6300^{1/22})^n ≈ 1.4883^n for n ≥ 420;
  - the authors say they "did not find the matrices with the largest number of ESSs possible".
- ✅ Bomze–Peng–Qiu–Yıldırım (arXiv:2310.04340, Oct 2023) [R4] still quote the 15120^{n/24} ≈ 1.4933^n bound as "currently ... the largest one known".
- ✅ An extended web search (Dec 2026) found no later published improvement.
- ⚠️ Gaunersdorfer–Hofbauer–Sigmund and Bomze's earlier pattern papers are mentioned in the hints but were not opened. They are not needed for the record.

**Upper bound**
- ✅ Sperner gives ≈ 2^n/√n [R1]. No better general upper bound was found in the sources opened.

**Independent dossier computation** (exact rationals; not a submission)

*The 4×7 "rook" matrix of PR #53.* Index the 28 strategies by the cells of a 4×7 grid, with
- A_ii = 0;
- A_ij = 490 if cells i, j share a row or column;
- A_ij = 1000 otherwise.
The ESS family:
- **Supports.** Each support picks, column by column, one or two rows. The two-row columns are the 3 edges of a spanning tree on the 4 rows, and the four one-row columns are each row once. This gives 16 trees × 7! = **80,640** supports, each of size 10.
- **Exact check.** A is invariant under row and column permutations. I checked one representative of each of the 16 column-mask classes exactly, using conditions (1)–(3), plus 300 random full supports: all passed.
- **Uniqueness of the family.** An exhaustive scan of all column-mask multisets with ≤ 2 rows per column found exactly these 16 passing classes.

*Same construction on 3×8.* The scan reproduces exactly 15,120 (3 trees × 8!/(2!2!2!) with each row as a singleton twice). The BSU n = 24 record is this "rook" pattern [claimed in PR #53, consistent with my scan].

*Deleting cells (principal submatrices keep these ESSs).* The best counts I found:
- n = 27: 51,840 (delete (0,0)), rate 1.49492;
- n = 26: 33,840, rate 1.49351;
- n = 25: 22,272;
- n = 24: 14,760, below 15120;
- n = 23: 9,252 (PR #183's deletion set), confirmed.
These are lower bounds only, for this family. **n = 26 and n = 27 would also beat 1.4933.**

*Parameter sensitivity.* With 450 instead of 490, the 4×7 family yields only 20,160; with 400, only 7,560. The off-diagonal value matters.

*Other grid shapes.* With 490: 4×6 gives 5,040 and 4×8 gives 2,520. Among those tried, 4×7 is the sweet spot. A 5×9 grid was not tried (too many classes for a quick scan).

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | I. M. Bomze, W. Schachinger, R. Ullrich | The complexity of simple models – a study of worst and typical hard cases for the Standard Quadratic Optimization Problem | 2018 | Math. Oper. Res. 43, 651–674 (preprint optimization-online 2016) | doi:10.1287/moor.2017.0877; https://optimization-online.org/wp-content/uploads/2016/05/5452.pdf | Read the preprint: Tables 1–2 (all per-n records), Thm 14, Cor. 22, 1.4592 history, Sperner bound, quote "did not find the matrices with the largest number" |
| R2 | M. Broom, C. Cannings, G. T. Vickers | On the number of local maxima of a constrained quadratic form | 1993 | Proc. R. Soc. Lond. A 443, 573–584 | doi:10.1098/rspa.1993.0163 | Bibliographic data via Crossref; content as cited in R1 (not opened) |
| R3 | G. T. Vickers, C. Cannings | On the number of stable equilibria in a one-locus, multi-allelic system | 1988 | J. Theor. Biol. 131, 273–277 | doi:10.1016/S0022-5193(88)80225-X | Bibliographic data via Crossref; 14 ESS at n=7 as cited in R1 |
| R4 | I. Bomze, B. Peng, Y. Qiu, E. A. Yıldırım | On tractable convex relaxations of standard quadratic optimization problems under sparsity constraints | 2023 | arXiv:2310.04340 (Edinburgh tech. report) | https://arxiv.org/abs/2310.04340 | Abstract; PDF text around eq. (3): "largest one known" |

## 4. Methods tried in the literature, and why they stall

**Graph matrices (maximal cliques)**
- These are capped by Moon–Moser at 3^{n/3}.

**Cyclically symmetric matrices**
- Search over first-row parameters [R1 §2.8, Table 1]. The search space is small but restrictive, and records are uneven in n (e.g. U_23 only 2507 for cyclic matrices).

**Block / "G(A, 1^ℓ 2^m)" constructions**
- These combine a base matrix with small record holders (Theorem 5 and Corollary 8 of [R1]).
- They give the products U_{n+m} ≥ U_n U_m and the Table 2 records. They cannot beat the best base rate.

**Why progress stalls**
- No structural understanding of which antichains of supports are realisable as ESS patterns.
- Random matrices have few ESSs with small supports [R1 §4], so naive search is hopeless.

**The 4×7 rook construction (PR #53)**
- It is a structured generalisation of the BSU 24×24 record.
- The ESS supports correspond to "spanning tree + one singleton per row" column assignments.
- For an R × (2R−1) grid with this pattern the count is R^{R−2}·(2R−1)!. That gives a rate (R^{R−2}(2R−1)!)^{1/(R(2R−1))} that peaks at R = 4 (R = 3: 360 at n = 15; R = 5: about 1.48 if valid). This is my arithmetic, not a theorem: validity for R = 5 with some off-diagonal value is untested.

## 5. Computations, software, code, OEIS

- No OEIS entry for U_n was found or opened; do not cite one.
- [R1] gives explicit first rows for all its record matrices (Tables 1–2), so they are easy to reproduce.
- **Exact verification is cheap.** For each support, solve the KKT system with `fractions` and check positive pivots of H_ij = A_ib + A_jb − A_ij − A_bb (b the last support index).
- Use symmetry (row and column permutations of the grid) to check one representative per orbit. The checker itself checks every listed support; 80,640 supports of size 10 is fine.
- **Useful lemma** (used by #183, easy): if x is an ESS of A whose support avoids a set D, then x restricted is an ESS of the principal submatrix A_{[n]∖D}. Conditions (1) and (3) are unchanged, and (2) loses constraints.

## 6. History on Left to Solve

**Merged**: none.

**Open**

| PR | author | claim | claim.json | CI | dossier check |
|---|---|---|---|---|---|
| #53 | jaykobdetar | 28×28 rook matrix (0 / 490 / 1000) with ≥ 80,640 ESSs; γ ≥ 80640^{1/28} > 1.49704187012; block replication with constant 1001 off-diagonal blocks | ["1.49704187012", "1.49704187013"] (an enclosure of the construction's rate, not of γ) | route ✓, evidence ✗ (exit code 3 = needs_review; see §8) | **80,640 count confirmed** independently (exact, by orbit representatives plus random full checks) |
| #183 | mprocto8 | U_23 ≥ 9,252: principal submatrix of #53's matrix deleting {(0,0),(0,4),(1,1),(2,2),(3,3)}; builds on #53 | ["9252", "1352078"] (upper end = C(23,11)) | route ✓, evidence ✗ (exit code 3) | **9,252 confirmed** (supports of the #53 family avoiding D) |

**Assessment**
- #53 improves γ's lower bound: 80640^{1/28} ≈ 1.497042 vs 1.493303.
- The block-replication argument in #53's README re-proves U_{n+m} ≥ U_n U_m, which is already a theorem [R2]. Only the 28×28 certificate is needed.
- #53's interval format encloses a rate, not γ itself. A maintainer must decide how to record "γ ≥ 1.49704".
- #183 is a per-n record (9,252 > 9,060).
- Per my scan, more per-n records follow from the same family: U_25 ≥ 22,272, U_26 ≥ 33,840, U_27 ≥ 51,840, U_28 ≥ 80,640. There are no published records for n > 24 to compare with, apart from products of smaller records.

**Closed unmerged**
- #148 (ewre324) was withdrawn by its author as a "placeholder".
- The other ewre324 PRs whose file lists include this directory come from one cumulative branch and belong to other problems. They are ignored here.

## 7. Suggested first steps for an agent

1. **Review #53 and #183 rather than duplicate them.** Re-run your own exact checker on the 16 orbit representatives and confirm the row/column symmetry argument.
2. Explore **variants of the rook construction**, cheap in the sandbox with exact checks per orbit:
   - other grid shapes R × C (5×9, 5×8, 3×7 …);
   - two or three distinct off-diagonal values (same row vs same column vs neither);
   - additional "extra" strategies;
   - support families with 3-cell columns.
   For each (R, C, entries), enumerate column-mask multisets, check one representative per class, and sum C!/∏(multiplicities)!.
3. Beat 1.497042 with any n. For example, a 5×9 variant with a tuned entry (if valid, rate ≈ 1.48) will not beat it, so look for richer support patterns, not just bigger grids.
4. Try local search over integer entries on the quotient space of grid-symmetric matrices (only 3 free values for a rook matrix; more for "generalised Hamming schemes").
5. Per-n records for n ≤ 24 from submatrices of the 28×28 matrix: my n = 24 attempt gave 14,760 < 15,120, but n = 26 and 27 beat the rate. Use the 3×8 and 4×7 matrices as starting points and do a greedy deletion search.

## 8. Pitfalls

**Checker and CI**
- No `target`: `biology_claim.py` returns 3, and the CI step (`bash -e`) then fails. That is a red X even for correct claims.
- The claim.json interval semantics are unclear for this problem: #53 used a rate, #183 used a count. Agree on a format with a maintainer.

**The ESS certificate**
- Conditions (1)–(3) are **sufficient**, not necessary. Non-strict complementarity (v = (Ax)_j for some off-support j) needs a finer test, so avoid ties.
- Negative definiteness must be on the tangent space Σu = 0, not of A_II itself.
- Distinct supports give distinct ESSs, but the same support cannot host two ESSs. Listing duplicate supports inflates N; the checker should reject this.

**Interpreting results**
- A principal submatrix can have **more** ESSs than those inherited. Inherited counts are lower bounds only.
- The value of the off-diagonal entries matters: e.g. 450 instead of 490 loses most of the family in the 4×7 grid. Report exact integers.
- Do not over-claim γ: any explicit construction gives only a lower bound. The Sperner bound (< 2) remains the only upper bound.

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it.

## Verification (second agent, 2026-12-12)
- References re-opened: 4 of 4 confirmed. R1 Crossref (Math. Oper. Res. 43(2):651–674, 2018) + optimization-online preprint: 24×24 first row 15,15,7,15,15,7,15,7,7,15,15,7 → 15120, "did not find the matrices with the largest number of ESSs possible", Corollary 22 (c) 6300^{1/22} ≈ 1.4883 for n ≥ 420, 30^{1/9} ≈ 1.4592 history; per-n values 157…9060 and cyclic U_23 = 2507 all occur in the text. R2 Crossref (Proc. R. Soc. Lond. A 443(1919):573–584, 1993). R3 Crossref (J. Theor. Biol. 131(3):273–277, 1988). R4 arXiv:2310.04340 PDF: "(15120)^{n/24} ≈ (1.4933)^n … currently seems to be the largest one known".
- Corrections: none.
- Numeric claims spot-checked: own exact-rational re-implementation of conditions (1)–(3) on the 4×7 rook matrix (0/490/1000): 16 spanning trees on 4 rows (so 16·7! = 80,640 supports); 40 of 40 random tree-pattern supports pass; a negative control (3-cycle pattern instead of a tree) fails. 80640^{1/28} ≈ 1.49704 > 15120^{1/24} ≈ 1.49330 confirmed. Not re-checked: the exhaustive "only these 16 classes" scan, U_23 ≥ 9252, and the n = 25–27 counts.
- Remaining unverified: R2/R3 content beyond metadata; §6 PR list (#53, #183 open; #148 closed) matches the PR dump.
