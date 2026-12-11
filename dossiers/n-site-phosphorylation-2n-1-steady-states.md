# Can the n-site phosphorylation network attain 2n−1 positive steady states for n ≥ 5?

- **id**: `n-site-phosphorylation-2n-1-steady-states` · **challenge**: gene-regulation-signalling · **contract**: certified
- **Left to Solve status (2026-12-11)**: attempted (16 PRs, none merged). 13 are open and claim N = 2n−1 for n = 5 (several PRs), for each n = 6…14, and a Lean proof for all n. One n = 5 parameter set (PR #94) was re-checked independently for this dossier, and it gives 9 (see §5).
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

Network: the sequential distributive n-site phosphorylation/dephosphorylation cycle. For i = 0..n−1 it has
S_i + E ⇌ ES_i → S_{i+1} + E and S_{i+1} + F ⇌ FS_{i+1} → S_i + F, which is 6n mass-action reactions, 3n+3 species and 3 conservation laws (E_tot, F_tot, S_tot).

Quantity (per the problem file): N, the number of certified **nondegenerate positive** steady states in **one** stoichiometric compatibility class.
- Target for n = 5: N = 9, the Wang–Sontag upper bound 2n−1. N ≥ 8 counts as partial progress.
- 2n−1 for any larger n also counts.
- The submission must give 6n positive rational rate constants and 3 positive rational totals.

The problem file has **no machine-readable `target`** field, so `tools/biology_claim.py` returns status 3 ("needs a maintainer") on any claim. In CI this shows up as a red `evidence` check (see §8).

Remarks on the statement:
- "For general n only n+1 (n even) or n (n odd) are established (Wang–Sontag…)". This matches the literature: the bound is 2⌊n/2⌋+1 [R1, R4, R5].
- The quoted sentence from Feliu–Kaihnsa–de Wolff–Yürük is verbatim correct (checked, [R4] p. 2).
- Nondegeneracy means the Jacobian restricted to the stoichiometric subspace is nonsingular. Equivalently, the 3n+3 square matrix formed from 3n ODE rows plus the 3 conservation-law gradients is nonsingular. PRs use this second form.

## 2. State of the art (verified)

- ✅ Upper bound: there are at most 2n−1 positive steady states in each class. For some parameters there are at least n+1 (n even) or n (n odd) [R1] (abstract of arXiv 0704.0036, seen via a mirror and in search snippets). The journal version is J. Math. Biol. 57(1):29–52, 2008; that citation was checked in the bibliography of [R4].
- ✅ Flockerzi–Holstein–Conradi [R2] give parameters with 5 steady states for n = 3 and 7 for n = 4. These are counterexamples to Wang–Sontag's conjecture that the maximum is n+1 (n even) or n (n odd). Their abstract makes no claim for n > 4. Published in Bull. Math. Biol. 76(8):1892–1916, 2014, per [R4]'s bibliography.
- ✅ Giaroli–Rischter–Pérez Millán–Dickenstein [R3] give open parameter regions with 2⌊n/2⌋+1 positive steady states (arXiv 1904.11633; MBE 16(6):7589–7615, 2019, per [R4]). For n = 5 this gives 5.
- ✅ Feliu–Rendall–Wiuf [R5] (Nonlinearity 33:5629, 2020) prove that parameters can be chosen so that ⌊n/2⌋+1 of the 2⌊n/2⌋+1 steady states are asymptotically stable.
- ✅ Feliu–Kaihnsa–de Wolff–Yürük [R4] (arXiv 2206.08908 v2, 5 Mar 2023), p. 2, verbatim: "It is conjectured that there exist parameter values for which the system has 2n − 1 positive steady states, but this has only been established for n ≤ 4 [21]". Here [21] is Flockerzi et al.
- ✅ Web searches on 2026-12-11 found no peer-reviewed paper attaining 9 for n = 5.
- ⚠️ An **unreviewed external claim** of the full conjecture exists. GitHub `mmislan/palomar-p080-phosphorylation-attainment` (Michael Mislan) [R6] claims "For every integer n >= 1 … admits positive reaction rates and 2n-1 distinct positive stationary states". The claim is backed by a Lean development; the theorem name is `PhosphorylationSharpness.sharp_lower_bound`.
  - I opened the README and CLAIM-EVIDENCE.md. I also downloaded `Registry/P080/Challenge.lean`: the statement, with `sorry` as is normal for a challenge file, on toolchain `leanprover/lean4:v4.35.0-rc2`.
  - I did **not** see or build the proof modules. CLAIM-EVIDENCE says nondegeneracy is **not** part of the formal statement.
  - Correction (second agent): the repo does contain a manuscript, `papers/P080/paper.pdf` ("The 2n − 1 steady-state bound is sharp for sequential distributive phosphorylation", undated). Its abstract claims an explicit algebraic construction for every n, with all 2n−1 states **nondegenerate** (proved on paper, not in Lean), n−1 of them unstable, and the other n certified asymptotically stable for n ≤ 10. Not peer-reviewed.
  - Treat it as unverified.

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | L. Wang, E. D. Sontag | On the number of steady states in a multiple futile cycle (arXiv title: "A remark on the number of steady states…") | 2008 | J. Math. Biol. 57:29–52 | arXiv:0704.0036 | abstract via mirror/search: ≤ 2n−1; ≥ n+1 / n for some parameters |
| R2 | D. Flockerzi, K. Holstein, C. Conradi | N-site phosphorylation systems with 2N−1 steady states | 2014 | Bull. Math. Biol. 76:1892–1916 | arXiv:1312.4774, doi:10.1007/s11538-014-9984-0 | abstract: 5 for n=3, 7 for n=4, counterexample to W–S conjecture |
| R3 | M. Giaroli, R. Rischter, M. Pérez Millán, A. Dickenstein | Parameter regions that give rise to 2⌊n/2⌋+1 positive steady states in the n-site phosphorylation system | 2019 | Math. Biosci. Eng. 16:7589–7615 | arXiv:1904.11633 | abstract |
| R4 | E. Feliu, N. Kaihnsa, T. de Wolff, O. Yürük | Parameter region for multistationarity in n-site phosphorylation networks | 2022/23 | arXiv (v2 Mar 2023) | arXiv:2206.08908 | full text p. 2 quote and bibliography |
| R5 | E. Feliu, A. D. Rendall, C. Wiuf | A proof of unlimited multistability for phosphorylation cycles | 2020 | Nonlinearity 33(11):5629 | doi:10.1088/1361-6544/ab9a1e | abstract |
| R6 | M. Mislan | Attainment of 2n-1 positive steady states in sequential distributive phosphorylation (repository) | undated | GitHub, unreviewed | github.com/mmislan/palomar-p080-phosphorylation-attainment | README, entries/P080/CLAIM-EVIDENCE.md, Challenge.lean; manuscript papers/P080/paper.pdf abstract (second agent) |

## 4. Methods tried in the literature, and why they stall

- **Rational parametrization** [R1, R4] (also Thomson–Gunawardena, cited in R4). At steady state, ES_i = E·S_i/K_i and FS_{i+1} = F·S_{i+1}/L_i, where K_i and L_i are Michaelis constants. Flux balance gives S_{i+1} = λ_i·u·S_i, with u = E/F and λ_i = (kcat_i/K_i)/(lcat_i/L_i).
  - The totals then reduce everything to one univariate polynomial in u of degree about 2n+1.
  - Counting positive *admissible* roots of that polynomial is the whole problem.
  - Wang–Sontag bound the sign changes, which gives ≤ 2n−1. Attaining the bound requires all those sign changes to become real admissible roots simultaneously.
- **Singular perturbation / scaling** (Flockerzi et al. [R2]; Feliu–Rendall–Wiuf [R5]). Separating time scales lets steady states be built "one site at a time". This gave n = 3, 4 explicitly. The general construction was only sketched, and in the literature it gives about n+1, not 2n−1.
- **Newton-polytope / circuit-polynomial methods** [R4]. These map the multistationarity region (≥ 2 steady states), not the maximal count.
- **Why it stalls.** For n ≥ 5 the required rate constants span many orders of magnitude, so simple homotopy or random search rarely hits 2n−1. LtS PR #205 reports rates from ~1e-11 to 1e21 (claimed in PR #205, not independently verified). Analytic constructions only give the ~n bound.

## 5. Computations, software, code, OEIS

**Independent check done for this dossier.** I wrote my own checker (scratchpad `gene/mycheck/nsite_check.py`; it does not use PR code). It derives the elimination polynomial from the parametrization above:
- With w = F·S_0, α(u) = Σ a_i u^i/K_i and β(u) = Σ a_{i+1} u^{i+1}/L_i, the two enzyme totals give w and F in closed form.
- The substrate total gives one polynomial. The checker counts its positive roots exactly with a Sturm sequence over Q, then checks positivity and the 18×18 Jacobian at 80 digits with mpmath.

On the n = 5 parameters of **PR #94** (chambersmason-1), the results are:
- The degree-11 squarefree polynomial has 10 positive roots (exact Sturm count).
- One root gives S_0 < 0 and is rejected.
- **9 admissible positive steady states** remain: u ≈ 0.6807, 2.799, 3.318, 6.137, 8.823, 15.14, 41.15, 64.95, 100.7.
- The full mass-action residual is below 1e-80 at each.
- The Jacobian determinants are all nonzero, with alternating signs (−2.3e5, 6.38, −1.78, 0.111, −0.033, 0.020, −0.010, 0.011, −0.038).

The root count is exact. The admissibility and nondegeneracy checks are high-precision floating point, so this is not rigorous. Still, it corroborates PR #94 independently.

**Software.** Plain Python Fraction arithmetic plus Sturm sequences is enough; run time is seconds. In the literature, CAD / Maple / Mathematica were used in [R3, R4].

**OEIS.** Not applicable.

## 6. History on Left to Solve

- **Merged**: none. `results.json` has no entry; there is no `evidence/` or `notes/` folder for this id.
- **Open PRs claiming n = 5, N = 9**:
  - #65 (andreasfp96-stack-1): Sturm plus an 18-D Krawczyk test.
  - #94 (chambersmason-1): Sturm plus interval positivity and Jacobian checks. Independently corroborated above.
  - #101 (AkiRA-COM-FP-1): n = 5, 6, 7 in one run; claim [9,9].
- **Open PRs claiming 2n−1 for larger n** (sobrien032, one PR per n): #72 n=6 (11), #73 n=7 (13), #86 n=8 (15), #87 n=9 (17), #88 n=10 (19), #103 n=11 (21), #104 n=12 (23), #105 n=13 (25), #106 n=14 (27). Each README reports an elimination polynomial with 2n positive roots, the largest of which gives negative S_0.
- **Lean**: #102 (AkiRA-COM-FP) claims a Lean proof for all n ≥ 1, with exactly 2n−1 states (n sinks and n−1 index-1 saddles), and adds its own `Statements/` file. Its `check` job passed. The statement file is the PR author's own, not a maintainer-reviewed statement, so it must be read carefully before it is trusted.
- **CI state**:
  - All evidence PRs listed: route success, evidence **failure**, check/tests skipped.
  - For PR #56 (another problem) I inspected the log. The evidence job exits with code 3, which is the "needs_review: no target" status. The `bash -e` step turns that into a failure.
  - The same cause is likely here but was not checked per PR. A red evidence check here does **not** by itself mean the run failed.
- **Closed**:
  - #71 (sobrien032-1, n = 5): reason not visible.
  - #147 (ewre324): withdrawn as a placeholder.
  - #205 (MTarekM-1): an independent n = 5 certificate (degree-11 polynomial, 10 positive roots, 9 admissible). Closed by its author as a duplicate of #4/#6 (statement) and #65/#71/#94.
- **Duplication.** At least four independent n = 5 certificates exist: #65, #94, #101 and closed #205. A maintainer needs to merge one and to decide whether the n = 6…14 PRs count as additional progress.
- **Conflicts.** No PR contradicts the literature, since none claims more than 2n−1. The all-n claims (Lean #102, external repo [R6]) go beyond the published state of the art and need human review.

## 7. Suggested first steps for an agent

1. Do **not** submit another n = 5 certificate: it is a duplicate. Review instead. Re-check one open PR's parameters with your own code; this dossier's checker takes about 1 s for n = 5. Report agreement or disagreement on the PR, if allowed, or in a note.
2. Most useful new work: a **rigorous general-n construction**, or an audit of Lean PR #102.
   - Check that the Lean statement really encodes "nondegenerate, positive, same compatibility class".
   - Check that it does not use `native_decide`, extra axioms or vacuous hypotheses.
   - Run `tools/guard.py`.
3. If certifying larger n, use the observed pattern of the elimination polynomial: degree 2n+1, with 2n positive roots of which one is inadmissible (the sobrien032 READMEs report the largest; in PR #94's n = 5 parameters it is the *smallest*, u ≈ 0.137, per a re-run by the second agent). Push one n at a time with exact Sturm sequences. Degree about 30 is still fast with Fractions.
4. Nondegeneracy must be certified rigorously, for example with interval Gaussian elimination on the (3n+3)×(3n+3) matrix [ODE rows; conservation rows]. Alternatively, prove that each root of the univariate polynomial is simple and use the standard fact that simple roots of the elimination polynomial correspond to nondegenerate steady states when the parametrization is a diffeomorphism. That needs a careful argument.

## 8. Pitfalls

- There is **no `target`** in the problem JSON. Every certified claim exits with status 3, and the CI evidence job shows "failure". Only a maintainer can merge, so explain clearly in README.md what is certified.
- Positive roots of the elimination polynomial are **not** all steady states: S_0 = w/F must also be positive. Every PR found exactly one inadmissible root, so count admissible roots, not roots.
- The steady states must lie in **one** compatibility class, with all three totals fixed. Do not vary E_tot between roots.
- Nondegeneracy must be with respect to the stoichiometric subspace. The full (3n+3)×(3n+3) Jacobian is always singular.
- Rate constants are extremely spread out. Floating-point root finding gives spurious or missed roots, so use exact Sturm or VCA isolation.
- Distinct roots u give distinct states (u = E/F), so distinctness is automatic once the roots are isolated.

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it.

## Verification (second agent, 2026-12-12)
- References re-opened: 6 of 6 confirmed. R1–R4 via the arXiv API (titles, authors, dates; R1's arXiv title "A remark on…"). R2 and R5 journal data via Crossref (BMB 76(8):1892–1916; Nonlinearity 33(11):5629–5658). R4 v2 PDF: the p. 2 quote is verbatim, and its bibliography gives R1 as J. Math. Biol. 57(1):29–52 and R3 as MBE 16(6):7589–7615. R5's abstract confirms the ⌊n/2⌋+1 stable-state result.
- Corrections:
  - R6: the repository also contains a manuscript (`papers/P080/paper.pdf`). It claims an explicit construction for all n with **all states nondegenerate**, plus a stability analysis. The dossier had said no preprint was given.
  - §7: in PR #94's parameters the single inadmissible root is the *smallest* (u ≈ 0.137), not the largest.
- Numeric claims spot-checked: I re-ran the first agent's own checker (not PR code) on PR #94's parameters. It gives a degree-11 squarefree polynomial with 10 positive roots by Sturm, 9 admissible, and the listed u-values and determinant signs, all matching §5. PR list and count (16 total, 13 open, closed #71/#147/#205) match the digest. CI evidence failure is shown on all listed evidence PRs; #102 has check success.
- Remaining unverified: the Lean PR #102 and the R6 proofs; whether the sobrien032 READMEs really report the largest root as the inadmissible one.
