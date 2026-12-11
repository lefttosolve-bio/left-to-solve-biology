# Are all ℓ-graphs suppressors of selection for the Birth–death Moran process?

- **id**: `ell-graph-suppressors-moran-bd` · **challenge**: cancer-evolution · **contract**: certified (a Lean proof of the general statement is also accepted, per `verify_note`)
- **Left to Solve status (2026-12-11)**: record improved on LtS (PR #7, N_max = 24, merged). Open PRs claim much more: certified orders up to 42 (#207), and two all-orders proofs, one in Lean with a green `check` (#97), one as a Python certificate plus a written argument (#162). None of these is merged or reviewed yet.
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

Graph: for n ≥ 2, ℓ_{2n+2} has vertex set A ∪ B ∪ {a, b} with |A| = |B| = n. A ∪ B induces K_{2n}, a is adjacent to all of A and to b, and b is adjacent to all of B and to a. Vertices of A ∪ B have degree 2n; a and b have degree n+1.

Process: Birth–death (Bd) Moran with mutant fitness r and resident fitness 1. A parent is chosen with probability proportional to fitness, and its offspring replaces a uniform random neighbour. The initial mutant is placed uniformly at random. Φ_G(r) is the fixation probability, and Φ_0(r) = (1 − r^{-1})/(1 − r^{-N}) = r^{N-1}/(1 + r + … + r^{N-1}) is the well-mixed value.

Question: (a) Lean: Φ_{ℓ_{2n+2}}(r) < Φ_0(r) for every n ≥ 2 and every r > 1; or (b) certified: an exact counterexample (n, r).

Partial progress (certified): N_max, the largest even order such that every ℓ-graph of order 6..N_max is certified a suppressor for all r > 1. Each order needs the exact rational function Φ_ℓ(r) and a positivity certificate for Φ_0 − Φ_ℓ on (1, ∞).

The record figures given in the problem file are out of date:
- The statement and `quantity` still say "record N_max = 10". LtS PR #7 (merged) certified N_max = 24.
- The problem file has **no `target` field**. `tools/biology_claim.py` therefore returns exit status 3 (`needs_review`) for every certified claim on this problem, and no improvement can be checked by machine.

The statement is otherwise faithful to the source. The graph definition, the Bd rule, the uniform initialisation and the definition of a suppressor (Φ_G < Φ_0 for all r > 1) match Alcalde Cuesta et al. [R1].

## 2. State of the art (verified)

- ✅ [R1] Alcalde Cuesta, González Sequeiros and Lozano Rojo, "Suppressors of selection", PLoS ONE 12(7) e0180549 (2017):
  - They define the ℓ-graphs and use computer algebra (SageMath, symmetry-reduced linear system) to prove that ℓ6, ℓ8 and ℓ10 are suppressors for all r > 1.
  - They give Monte Carlo evidence for orders up to 24 (10^10 trials per fitness value for ℓ12 and ℓ24, r from 0 to 4 in steps of 0.25; S1 Fig covers orders 6–24).
  - They say the family is one "which we believe are suppressors of selection".
  - They note that under uniform initialisation "the suppression effect tends to disappear for large populations".
- ✅ [R2] The same paper appeared as arXiv:1607.04469 (v2, Dec 2016; opened by the second agent). Note: the arXiv v2 text says 10^8 Monte Carlo trials per fitness value, while the PLoS ONE version says 10^10.
- ✅ [R3] Giakkoupis, "Amplifiers and suppressors of selection for the Moran process on undirected graphs", arXiv:1611.01585 (2016). He constructs a strong suppressor with fixation probability Õ(n^{-1/4}). This is a different family and says nothing about ℓ-graphs.
- ✅ A search for a 2018 paper by the same three authors found only "Evolutionary regime transitions in structured populations" (PLoS ONE 2018), which cites [R1]. I did not open it. Its relevance to the ℓ-family is ⚠️ unverified.
- ✅ In the literature I could find, no proof for all n and no exact certificate beyond order 10 exists outside LtS (searches of 2026-12-11).
- On LtS (claims, see §6):
  - N_max = 24 is merged (PR #7).
  - N_max = 28 (#21), 40 (#162) and 42 (#207) are open.
  - All-orders proofs: #97 (Lean) and #162 (Python certificate with a written proof). Neither has been reviewed by a maintainer.

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | F. Alcalde Cuesta, P. González Sequeiros, Á. Lozano Rojo | Suppressors of selection | 2017 | PLoS ONE 12(7) e0180549 | https://pmc.ncbi.nlm.nih.gov/articles/PMC5503266 , doi:10.1371/journal.pone.0180549 | ℓ-graph definition; exact proofs for ℓ6, ℓ8, ℓ10; Monte Carlo for orders 12–24; "we believe" sentence; remark that the effect fades with N |
| R2 | same | Suppressors of selection (preprint) | 2016 | arXiv:1607.04469 | https://arxiv.org/abs/1607.04469 | opened by second agent: v2 PDF (10^8 trials stated there) |
| R3 | G. Giakkoupis | Amplifiers and suppressors of selection for the Moran process on undirected graphs | 2016 | arXiv:1611.01585 | https://arxiv.org/abs/1611.01585 | strong suppressor with Õ(n^{-1/4}) fixation |
| R4 | B. Allen et al. | Transient amplifiers of selection and reducers of fixation for death-Birth updating on graphs | 2020 | PLoS Comput. Biol. 16(1) e1007529 | https://ar5iv.arxiv.org/html/1906.01036 | background on terminology (suppressor vs reducer) |

## 4. Methods tried in the literature, and why they stall

- **Exact computer algebra on the symmetry-reduced chain** [R1]. The automorphism group contains (S_n × S_n) ⋊ Z_2. The chain lumps exactly to states (i, j, α, β): i and j mutants in A and B, α and β the tip bits. That gives 4(n+1)² states, or about (n+1)(2n+3) − 2 transient states after also using the A↔B swap. Φ_ℓ(r) is a rational function whose degree grows like n². In 2017 symbolic solving stalled at order 10. Modern modular / CRT reconstruction gets much further (see §6), but it only ever proves finitely many orders.
- **Monte Carlo** [R1]. It cannot certify anything, and the gap Φ_0 − Φ_ℓ shrinks roughly like 1/N. Per the problem file's curator float check, the gap at order 42 is about 1.3·10^{-4} at r = 1.5 and 3.6·10^{-8} at r = 100. So simulation loses resolution quickly.
- **General suppressor theory** (Giakkoupis [R3]; also Goldberg et al., not opened here). These works build their own asymptotic families with different structure, and nothing in them settles the ℓ-family.
- The natural route to all n is a supermartingale or submartingale comparison function, which no published work provides. A potential H(S) on the lumped state space must have the right drift sign for every n at once. On LtS (claim, #162/#97) this is done with H = r^{−k} B(i, j, a, b), where B is a cubic polynomial in the counts. Its coefficients are polynomials in X = n/4 − 1 and Y = r − 1, found by an LP feasibility search. Small n (2, 3) are handled exactly.

## 5. Computations, software, code, OEIS

- [R1] used SageMath. Their code is not reproduced here.
- Merged LtS evidence: `evidence/ell-graph-suppressors-moran-bd/brightburrow-1/` (`run.py`, about 34 kB, stdlib + NumPy, no floats). Its README describes:
  1. A block-tridiagonal integer system M(r) x = b(r) on the symmetry quotient, with Φ = (x_{(0,0,0,1)} + n·x_{(0,1,0,0)})/(n+1).
  2. Modular evaluation (primes < 1.5·10^9, int64), Cauchy interpolation, CRT and rational reconstruction of P_N/Q_N.
  3. A deterministic exactness proof. A Hadamard bound on det M(z) on |z| = 1, plus Parseval, bounds the coefficients of the discrepancy polynomial. Checking it at D+1 residues modulo enough primes forces it to vanish.
  4. A positivity certificate: after r = 1 + t, Q_N(1+t) and Δ_N(1+t)/t have nonnegative coefficients, with positive constant and leading terms.
  5. An independent check against the full 2^N-state chain for N = 6..14 at r ∈ {3/2, 5/3, 7/2}.
- No OEIS entry is relevant.

## 6. History on Left to Solve

**Merged**
- PR #7 (brightburrow, `brightburrow-1`, opened 2026-12-10; results.json records the merge date as 2026-12-11). Certified N_max = 24 (claim `["24","24"]`). Method as in §5. results.json entry: "Certified enclosure [24, 24]". It was merged although the problem has no `target`.

**Open PRs, finite orders (certified contract)** (CI = route / evidence / check):
- #21 (sobrien032): claims N_max = 28. route success, evidence failure.
- #23 (rterzini): claims N_max = 14. route success, evidence failure. Superseded by #7.
- #27 (thijsmissiaen): claims N_max = 22. route success, evidence failure. Superseded by #7.
- #189 (bigdegenenergy): claims N_max = 24. route success, evidence failure. Duplicates #7. Its author comments that the Docker run gave exit status 3 (`needs_review`, no `target`), and that `check.yml` then aborts under `bash -e` before it records the verdict. That is a claim about the workflow and I did not check it. The comment cites PR #188 hitting the same exit code.
- #162 (mt211211): claims `["40","40"]` from explicit reconstruction of every even order 6–40. Its README also gives a **proof for all n ≥ 2**:
  - It uses the cubic comparison function B(i, j, a, b) described in §4.
  - The coefficient table (14 monomial rows × 16 coefficients in X, Y) was found with SoPlex and scaled to integers.
  - Drift nonnegativity is checked as polynomial positivity in X ≥ 0 and Y > 0.
  - CI: route success, evidence failure. The author says the failure is the missing `target`.
  - The README says this argument "has not been formalized in Lean".
- #207 (Deldor14): claims N_max = 42 by the same reconstruction, built on #162. No CI checks were recorded.

**Open PR, Lean (all orders)**
- #97 (brightburrow). It adds `Statements/ell-graph-suppressors-moran-bd.lean` (148 lines) and `proofs/ell-graph-suppressors-moran-bd.lean` (3,300 lines). CI: route success, **check success**.
- I read the statement file. It defines:
  - `ellGraph n` on an inductive vertex type with the correct adjacency;
  - `moranStep`, a one-step Bd operator on `Finset V → ℝ` that weights parent u by fitness/total fitness and averages over neighbours 1/deg(u);
  - `IsFixationProb` (x ∅ = 0, x univ = 1, x harmonic everywhere);
  - `uniformFixProb x = (1/|V|) Σ_v x {v}`;
  - `wellMixedFixProb N r = (1 − r⁻¹)/(1 − r⁻¹^N)`.
- The theorem states, for all n ≥ 2 and r > 1, that there is a unique x satisfying `IsFixationProb`, and that every such x has `uniformFixProb x < wellMixedFixProb (2n+2) r`.
- My reading is that this faithfully formalises the problem. Harmonicity at ∅ and univ holds automatically, so including those states is harmless.
- The proof's header describes four steps: a discrete maximum principle; reduction to counts; exact cases n = 2, 3; and the cubic submartingale barrier for n ≥ 4, credited to mt211211-1. I did not build or audit the proof. The guard result is a claim backed by a green `check` job. A maintainer must review the statement before the proof can count.
- The #97 body notes a ledger issue. The problem's `verify` is `certified`, and `tools/biology_results.py` records Lean proofs only for `verify == "lean"`. A merge would need a manual results entry.

**Closed, unmerged**
- #166 (ewre324): a placeholder, withdrawn by its author ("not a genuine verified solution"). The other ewre324 PRs (#136–#181) that list files for this problem come from one cumulative branch titled for other problems, and are not attempts on this problem.

**Duplication and conflicts**
- Finite-order certificates #21, #23, #27, #189 and #207 all use the same quotient-chain reconstruction.
- The two all-orders routes, #162 (Python + prose) and #97 (Lean), rest on the same barrier function.
- No claim conflicts with the literature or with another claim. All are consistent with suppression.

## 7. Suggested first steps for an agent

1. **Before doing anything new, read PR #97 and PR #162.** If #97's statement is accepted and its proof merged, the problem is solved. The most useful contribution may then be an independent audit:
   - Rebuild the barrier drift polynomials from #162's `BARRIER_COEFFICIENTS` in your own code, using exact rationals.
   - Check nonnegativity of every drift coefficient for X ≥ 0, Y > 0.
   - Check the boundary conditions B_0 > 0, B_N ≤ B_0 and n·B_c + B_t > (n+1)·B_0.
2. To check the lumping yourself, write the (i, j, α, β) quotient chain. In it, each of the 2n(n+1) ordered parent–target weights is (2n(n+1))/deg(parent). Compare against a brute-force 2^N chain for N ≤ 12 at a few rationals r, in `fractions.Fraction`.
3. For finite orders (only worth doing if the all-orders proof fails review):
   - Reconstruct P_N/Q_N modulo primes with NumPy int64 and CRT.
   - Prove exactness with a degree bound plus enough evaluation points, or a Hadamard bound as in #7.
   - Certify positivity by substituting r = 1 + t and showing all coefficients are ≥ 0, falling back to Sturm sequences.
   - Orders up to about 42 have been reported to fit in 10 minutes.
4. A Lean route without the big proof: it would be natural to formalise only the barrier lemma ("a positive potential with nonnegative drift implies Φ < Φ_0") and discharge the polynomial inequalities with `positivity` / `nlinarith` on the X, Y expansion. #97 claims to do exactly this.

## 8. Pitfalls

- **No `target` in the problem file.** Every certified PR gets `needs_review` (exit 3). Machine-green CI is impossible until a maintainer adds a target (e.g. `beat.lower = "24"`). Several open PRs fail `evidence` for this reason alone.
- The problem text still says "record N_max = 10". The true LtS record is 24 (merged), so do not claim an improvement over 10.
- N_max counts only **consecutive** even orders from 6. A certificate for order 44 alone does not raise N_max.
- Uniform initialisation: Φ = (2·x_tip + 2n·x_core)/(2n+2). Do not average over the 4(n+1)² lumped states.
- The positivity certificate must cover the whole open interval (1, ∞). The gap vanishes at r = 1 to first order (Δ(1+t) = t·S(t)), so you must factor out t before checking signs.
- Floating-point "eigenvector" or LP oracles are fine only if every final inequality is rechecked in exact arithmetic.
- The checker's `verify_note` asks for an identity check against the full 2^N chain when N ≤ 14. Include one.
- For r < 1, ℓ-graphs are *not* below Φ_0 (per the bd-reducers problem file, curator float check). Do not extend claims to deleterious mutants.

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it.

## Verification (second agent, 2026-12-12)
- References re-opened: 4 of 4 confirmed (R1 PLoS XML + Crossref; R2 arXiv PDF; R3 arXiv PDF; R4 arXiv + Crossref). Corrections: R2 now actually opened (it states 10^8 trials, the journal version 10^10); PR #7 date fixed (results.json says 2026-12-11).
- Numeric/textual claims spot-checked in the PLoS version of R1: "ℓ-graphs, which we believe are suppressors of selection" ✅; exact proof for ℓ6, ℓ8, ℓ10 (21, 36, 55 reduced states) ✅; Monte Carlo "10^10 trials for each fitness value", r from 0 to 4 step 0.25, orders 12 and 24, S1 Fig for 2 ≤ n ≤ 11 (orders 6–24) ✅; "the suppression effect tends to disappear for large populations" ✅. Giakkoupis: fixation probability Õ(n^{-1/4}) ✅.
- LtS history: results.json PR #7 [24, 24] `certified` ✅. Digest: #21, #23, #27, #189, #162 evidence ✘; #207 no checks; #97 check ✔ (Lean files `Statements/...lean`, `proofs/...lean`) ✅; #162 body claims [40,40] and credits desk verification ✅.
- Remaining unverified: PR #97's Lean statement and proof (not opened by me), PR #162's barrier coefficients, orders > 24.
