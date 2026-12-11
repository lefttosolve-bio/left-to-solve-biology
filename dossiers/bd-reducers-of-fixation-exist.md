# Do reducers of fixation exist for Birth–death updating?

- **id**: `bd-reducers-of-fixation-exist` · **challenge**: cancer-evolution · **contract**: certified
- **Left to Solve status (2026-12-11)**: attempted, nothing merged. Six open PRs, all claiming "yes" with explicit rational-weighted graphs. **The main existence question looks answered by open PR #17.** This dossier independently confirmed PR #17's 4-vertex weighted witness in exact arithmetic (§6). It awaits a maintainer, because the problem has no `target`.
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

**Model.** Birth–death (Bd) Moran process on a connected graph G with N vertices and positive symmetric edge weights w_ij.
- A parent is chosen with probability proportional to fitness (r for a mutant, 1 for a resident).
- Its offspring replaces neighbour j with probability w_ij / Σ_k w_ik.
- The first mutant is placed uniformly at random.
- Φ_G(r) is the fixation probability, and Φ_0(r) = (1 − r^{-1})/(1 − r^{-N}).

**Definition.** G is a **Bd reducer of fixation** if Φ_G(r) < Φ_0(r) for every r > 0 with r ≠ 1.

**Question.**
- Certified: exhibit G (unweighted *or with rational weights*), the exact Φ_G, and a certificate that Φ_0 − Φ_G > 0 on (0, 1) ∪ (1, ∞).
- Lean: prove that no Bd reducer exists.

**Partial progress** (certified, counted from N_0 ≥ 10): an exhaustive certificate that no connected *unweighted* graph on ≤ N_0 vertices is a reducer. A Lean non-existence proof for a fixed vertex count or an infinite family also counts.

**Notes on the statement.**
- The question explicitly allows rational weights. A rational-weighted witness therefore **answers the question as posed** ("yes").
- The interesting residual question is then **unweighted** Bd reducers. The problem's partial-progress clause only covers *non*-existence for unweighted graphs. It does not ask whether an unweighted reducer exists, and that remains open.
- The statement says "A curator float scan found no reducer candidate among all 994 connected graphs on 3 to 7 vertices". 994 = 2 + 6 + 21 + 112 + 853 is the correct count of connected unlabelled graphs on 3..7 vertices. That scan was over unweighted graphs, so it is consistent with weighted reducers existing at N = 4.
- No `target` field. Every certified claim gets `needs_review`, never a machine verdict.

## 2. State of the art (verified)

- ✅ [R1] Allen, Sample, Jencks, Withers, Steinhagen, Brizuela, Kolodny, Parke, Lippner and Dementieva, "Transient amplifiers of selection and reducers of fixation for death-Birth updating on graphs", PLoS Comput. Biol. 16(1) e1007529 (2020); arXiv:1906.01036.
  - It defines a reducer of fixation as a graph with fixation probability below the well-mixed value for every r ≠ 1.
  - It works with weighted undirected graphs.
  - It gives dB reducers: the cycle (after Hindersin–Traulsen), Separated Hubs and Star of Islands, the last two in ε → 0 weight limits.
  - It states verbatim: "Another open question is whether reducers of fixation exist for Bd updating."
- ✅ [R2] Svoboda, Joshi, Tkadlec and Chatterjee, "Amplifiers of selection for the Moran process with both Birth-death and death-Birth updating", arXiv:2401.14914 (Jan 2024). It concerns simultaneous Bd/dB amplifiers. The abstract page does not mention reducers.
- ✅ Literature search (2026-12-11, extended): no published Bd reducer, and no published impossibility proof, was found.
- ✅ **This dossier's own check** (independent code, not the PR's): the PR #17 graph is a Bd reducer. Details in §6.

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | B. Allen et al. (10 authors) | Transient amplifiers of selection and reducers of fixation for death-Birth updating on graphs | 2020 | PLoS Comput. Biol. 16(1) e1007529 | https://ar5iv.arxiv.org/html/1906.01036 ; doi:10.1371/journal.pcbi.1007529 | definition; dB reducers; the verbatim open-question sentence; weighted graphs allowed |
| R2 | J. Svoboda, S. Joshi, J. Tkadlec, K. Chatterjee | Amplifiers of selection for the Moran process with both Birth-death and death-Birth updating | 2024 | arXiv:2401.14914; PLoS Comput. Biol. 20(3) e1012008 (2024), doi:10.1371/journal.pcbi.1012008 (confirmed via Crossref by the second agent) | https://arxiv.org/abs/2401.14914 | title, authors, abstract; no mention of reducers |
| R3 | F. Alcalde Cuesta et al. | Suppressors of selection | 2017 | PLoS ONE 12(7) e0180549 | https://pmc.ncbi.nlm.nih.gov/articles/PMC5503266 | Bd suppressors ℓ6–ℓ10 (suppress only for r > 1) |

PMC6968840 (the PMC copy of R1) returned a CAPTCHA. I verified R1's content through ar5iv and its venue through a search listing (econpapers / PMC).

## 4. Methods tried in the literature, and why they stall

- **Isothermal theorem.** Isothermal (weighted-regular) graphs have Φ_G ≡ Φ_0, so a reducer must be non-isothermal. Because Φ_G(1) = Φ_0(1) = 1/N, a reducer must also be tangent to Φ_0 at r = 1 (Φ_G'(1) = Φ_0'(1)). That is a codimension-one condition, so in unweighted families it is hit only by accident. This is presumably why unweighted scans find nothing. Weights add a continuous parameter to tune the tangency.
- **dB constructions** [R1] rely on dB-specific reproductive-value arguments and ε-weight limits. They do not transfer to Bd.
- **Known Bd suppressors** (ℓ-graphs [R3], Giakkoupis's families) suppress only advantageous mutants. Per the problem file's curator check, ℓ6–ℓ10 have Φ_G > Φ_0 for r < 1.
- **Three-vertex obstruction** (claimed in PR #164, not independently verified). On every connected 3-vertex weighted graph, (2r+1)Φ(1/r) + (r+2)Φ(r) = r+1. The well-mixed value satisfies the same identity, so the gaps at r and 1/r have opposite signs and no 3-vertex reducer exists. Two vertices are trivially well-mixed. If correct, N = 4 is the minimum order for a weighted Bd reducer.

## 5. Computations, software, code, OEIS

- Every proposed witness needs only small exact linear algebra. With N ≤ 6 there are at most 64 labelled states.
- **Independent verification done for this dossier** (Python `fractions`, my own solver of the full 2^N − 2 transient equations; script kept in the session scratchpad, not in the repo):
  - Graph from PR #17: K_4 on A0, A1, B0, B1 with w(A0A1) = 3, w(B0B1) = 25 and w(A_iB_j) = 15.
  - At 58 rational points r = k/7 (k = 1..59, k ≠ 7), Φ_0(r) − Φ_G(r) equals **exactly** the PR's closed form 6r³(r−1)²(1+7r²) / [(1+r²)·B(r)], where B(r) = 2695 + 11705r + 24779r² + 33717r³ + 33717r⁴ + 24779r⁵ + 11705r⁶ + 2695r⁷.
  - Degree count: by Cramer's rule on the 14 transient equations, after clearing the affine total-fitness denominators, Φ_G = P/Q with deg P, deg Q ≤ 14. The candidate has numerator and denominator of degree ≤ 12. The cross-multiplied difference therefore has degree ≤ 26, so 58 agreeing points prove the identity.
  - B has positive coefficients, so the gap is > 0 for all r > 0, r ≠ 1. **The PR #17 graph is a rational-weighted Bd reducer.**
  - Floating-point spot checks of the six-vertex witnesses of PR #188 (two non-adjacent vertices joined with weight 1 to a K_4 whose internal weights are w = 2 or w = 14/27) also gave positive gaps at r ∈ {1/3, 9/10, 11/10, 3}. Those spot checks are not a certificate.
- Enumerating connected unweighted graphs: there are 11,117 on 8 vertices, 261,080 on 9 and 11,716,571 on 10 (✅ confirmed against OEIS A001349 by the second agent). The problem file gives "about 1.2·10^7" for N = 10. An exhaustive N_0 = 10 certificate needs a fast canonical generator and a proved reduction. Plain Python cannot regenerate 1.2·10^7 graphs and solve 2^10-state chains for each in 10 minutes.
- No OEIS entry is directly relevant, and I opened none.

## 6. History on Left to Solve

**Merged:** none.

**Open PRs (all certified, claim interval `[1,1]` = "yes, exists")** (CI = route / evidence):
- **#17** (sobrien032). Weighted K_4 with weights 3, 25 and 15, as above. Exact Φ_G via the 7-state count quotient plus a full 14-state cross-check at 23 rationals. Bernstein certificate on t = r/(1+r). CI: route success, evidence failure. The failure is consistent with the missing `target` (exit 3), but the logs were not visible. **Independently confirmed in this dossier.**
- **#164** (mt211211, builds on #17). Claims:
  1. no 3-vertex weighted reducer exists, by the reciprocal identity above, checked on a 19×19×8 grid;
  2. an integer-weighted "diamond" (four A–B edges of weight 1, B0B1 of weight 6, no A0A1 edge) with gap 459r³(r−1)²(7r²+1)/[2(r+1)(r²+1)H(r)];
  3. a full classification of the two-pair family: reducers occur exactly when 4p² − pq + 4q² = 1, p ≠ q and 188t² − 124t + 17 > 0.

  So the minimum order is 4. CI: route success, evidence failure. Not independently verified, except that it is consistent with #17.
- **#188** (retiredrats). Six-vertex graph: two non-adjacent vertices, each joined with weight 1 to all of a 4-clique whose internal weight is w. It is a reducer iff w ∈ {2, 14/27}. CI: route success, evidence failure. The author comments that the Docker run reproduces `[1,1]` and blames a workflow bug (#190) for the failure. That is a claim and I did not check it.
- **#224** (woud420): a weighted join of 5 independent vertices and a 25-clique, certified at all r ≠ 1. **#225** (woud420): weighted joins on 12, 19 and 20 vertices, plus a necessary condition on clique size. No CI runs were recorded for either.

**Closed, unmerged:** ewre324's placeholder PRs (withdrawn by the author; they belong to a cumulative branch titled for other problems).

**Duplication and conflicts**
- All six open PRs answer "yes" with weighted graphs and build on each other (#17 → #164 → #188 → #225 → #224).
- No PR claims an **unweighted** Bd reducer, and none attempts the N_0 ≥ 10 non-existence certificate for unweighted graphs.
- Nothing conflicts with the literature: R1 only poses the question.

## 7. Suggested first steps for an agent

1. Do **not** resubmit a weighted witness. It is done (PR #17), and it awaits the maintainer and the missing `target`.
2. Promising new directions:
   - **Unweighted Bd reducers.** Scan families with a free integer parameter where the tangency condition Φ_G'(1) = Φ_0'(1) can be met exactly. Joins K_m ∨ (independent set), complete multipartite graphs and clique–star hybrids are candidates: in #188/#224/#225 the weights effectively tune clique density, which suggests unweighted analogues with multiplicities.
     - Φ_G'(1) should be computable in polynomial time from neutral quantities: R1 shows this for dB via coalescence times, and the Bd analogue is my expectation, not checked.
     - First filter all graphs on ≤ 10 vertices by the tangency condition. Only tangent graphs can be reducers.
   - **Non-existence for unweighted N ≤ 10.** Use the tangency necessary condition as the "proved reduction". Any graph with Φ_G'(1) ≠ Φ_0'(1) is immediately a non-reducer, witnessed by r slightly above or below 1. A rational witness r with Φ_G(r) ≥ Φ_0(r) can be found on the correct side. Only the few tangent graphs need full treatment. The reduction must be stated and justified, ideally in Lean.
3. Tools: write the Bd chain on 2^N labelled states in `fractions.Fraction` for N ≤ 10 (1,022 transient states is fine for a handful of graphs). For bulk scans use `numpy` floats as an oracle only.

## 8. Pitfalls

- **No `target`.** The verdict is always `needs_review`. A maintainer decides.
- Both sides are needed: positivity on (0, 1) **and** on (1, ∞). The gap has a double zero at r = 1, so factor out (r−1)² before a Bernstein or Pólya certificate. Use t = r/(1+r) on (0, ∞), or t > 0 with r = 1+t and r = t/(1+t) separately.
- Weighted Bd: the replacement probability is w_ij/Σ_k w_ik (normalised by the *parent's* weighted degree). Do not normalise by the target's degree, and do not confuse this with dB.
- The isothermal theorem gives Φ_G ≡ Φ_0 for weighted-regular graphs. Equality is not a reducer (strict inequality is required).
- Uniform initialisation (not temperature-initialised).
- When checking a closed form by evaluation, justify the degree bound. A finite number of agreeing points proves an identity only if it exceeds the degree of the cross-multiplied difference.

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it.

## Verification (second agent, 2026-12-12)
- References re-opened: 3 of 3 confirmed. R1: arXiv PDF + Crossref (PLoS Comput. Biol. 16(1) e1007529, 10 authors as listed) ✅, the sentence "Another open question is whether reducers of fixation exist for Bd updating" found verbatim ✅. R2: arXiv + Crossref; published in PLoS Comput. Biol. 20(3) e1012008 (added). R3: Crossref (PLoS ONE 12(7) e0180549) ✅.
- **PR #17 witness re-verified with independent code** (my own full 2^4-state Bd chain in `fractions`, parent-degree normalisation w_ij/Σ_k w_ik): at r = k/7 for k ∈ {1,2,3,5,6,8,10,13,20,35,59}, Φ_0 − Φ_G equals the closed form 6r³(r−1)²(1+7r²)/[(1+r²)B(r)] exactly, with positive gaps. Agrees with the first agent (whose 58-point degree argument completes the proof).
- OEIS A001349 counts (11,117 / 261,080 / 11,716,571) confirmed; 994 = 2+6+21+112+853 ✅.
- PR history checked against the digest: #17, #164, #188 (route ✔ / evidence ✘), #224, #225 (no checks) ✅; no results.json entry ✅.
- Remaining unverified: PR #164's 3-vertex obstruction and classification; #188/#224/#225 witnesses (only float spot checks by the first agent).
