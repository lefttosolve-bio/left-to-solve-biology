# How many limit cycles can a 3-species competitive Lotka–Volterra system have?

- **id**: `competitive-lv3-limit-cycles` · **challenge**: none · **contract**: certified
- **Left to Solve status (2026-12-11)**: attempted (3 PRs, none merged: 2 open real attempts, #227 and #230; 1 withdrawn placeholder, #141). Nothing is in `results.json`, `evidence/` or `notes/` for this id.
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

System $\dot z_i = z_i(r_i - \sum_j a_{ij} z_j)$, with $r_i, a_{ij} > 0$. In normalised form the equilibrium is at $\mathbf 1$:
$\dot x_i = x_i\sum_j a_{ij}(1-x_j)$, $A\in\mathbb{R}^{3\times3}_{>0}$, $r = A\mathbf 1$.
$H_{LV3}$ is the supremum over $A$ of the number of limit cycles in $\mathbb{R}^3_{>0}$.

What counts as progress (per the problem file):
- **Main target**: one explicit **rational** $A>0$ with at least **10** distinct, certified, hyperbolic limit cycles. The record to beat is 9, from two unrefereed Nov 2026 preprints, both in class 27. The refereed record is 4.
- **Secondary targets**:
  - a rational $A$ in Zeeman class 30 or 31 with at least 5 certified cycles (record 3, or 4 per Hu–Lu–Luo 2023);
  - a rational $A$ in class 26, 28 or 29 beating the per-class values 5, 5 and 6.
- **Certificate**: each cycle needs one of two things. Either a validated Poincaré map (a Krawczyk test on a rational section, enclosed Floquet multipliers excluding 1, disjoint tubes or periods, positive orthant), or an exact focal-value computation at a weak focus with a full-rank Jacobian (the Bautin route). Run time must be under 10 min.

Ambiguities and points to note:
- **"Rational $A$" versus the Bautin route.** The question asks for an explicit rational $A$. The verify_note's alternative route lets a submission give "exact Lyapunov quantities in exact rational or algebraic-number arithmetic at a weak focus of order m" and certify "m-1 or m local cycles". The weak focus itself is then generally an algebraic, not rational, matrix, and the rational matrices with m cycles exist only nearby. Both open PRs rely on this reading (see §6). A maintainer must decide whether "a rational $A$ exists near a certified algebraic $A^*$" meets the contract.
- **m versus m−1 cycles.** At a weak focus of order m, the full family (Hopf parameter free) unfolds m cycles. On the Hopf hypersurface it unfolds m−1. [R1] states the cyclicity is exactly m in the full family and m−1 on H.
- **No `target` field.** `problems/competitive-lv3-limit-cycles.json` has no machine-readable `target`. `tools/biology_claim.py` therefore returns "needs review" (exit 3) for any claim, so every success needs a human.

## 2. State of the art (verified)

- ✅ **9 cycles in class 27, Wang–Shao–Dai, arXiv:2611.29524** [R1] (v1 22 Nov 2026, v2 2 Dec 2026, unrefereed). The cycles sit at one exact finite-decimal rational matrix $A_{IX}$ (Appendix A): 7 small-amplitude cycles plus 2 finite-amplitude ones, 5 attracting and 4 saddle. The minimal periods are disjoint, $\min(T_{k+1}-T_k) > 2.88\times10^{-6}$. The periods are 9.6939 (×7, separated at the $10^{-6}$ level), 16.58 and 226.09.
  - The slow multipliers satisfy $|\mu_{slow}-1| \approx 10^{-49}$–$10^{-45}$ for the small cycles. The paper notes that rounding $A_{IX}$ to 30 digits flips the sign of the Hopf quantity, so the entries carry about 130 significant digits.
  - Method: Arb ball arithmetic, a Poincaré–Lyapunov first-integral recursion with forward automatic differentiation, Krawczyk contraction, and Taylor–Lagrange orbit enclosures. A log-ratio winding-number argument establishes minimal periods. Ancillary certificate files are in `anc/data/order9/` on arXiv.
  - It also certifies class-27 weak foci of exact orders 5, 6, 7 and 8, with explicit rational $A_5$ to $A_8$ carrying at least 5 to 8 cycles.
  - It also proves at least 5, 5 and 6 cycles in classes 26, 28 and 29, from weak foci of orders 5, 5 and 6.
  - In classes 30 and 31 its searches found weak foci of orders only 3 and 2. It states: "Whether either class admits five or more limit cycles remains an open question."
  - The paper thanks GPT-6 Astra for help. Its v1 title claimed eight cycles.
- ✅ **9 cycles in class 27, independent, Li–Tian–Yu, arXiv:2611.41209** [R2] (30 Nov 2026, unrefereed). Eight cycles bifurcate from an eighth-order fine focus. The authors used the Tian–Yu recurrence, a logarithmic identity that reduces the system to a degree-7 polynomial, and exact rational plus outward-rounded interval checks of the focal values and of a nonsingular Jacobian. A ninth cycle lies between the outermost small cycle and the boundary heteroclinic cycle.
- ✅ **4 cycles in class 28, Hu–Lu–Luo, arXiv:2603.24612** [R3] (24 Mar 2026, no journal ref). Together with earlier results, at least 4 cycles are known in each of classes 26–29.
- ✅ **4 cycles in classes 28, 30 and 31, Hu–Lu–Luo, arXiv:2301.06809** [R4] (v4 Mar 2023, "via automatic search", no journal ref). [R1] does not count this preprint in its per-class table: it cites Lian–Lu–Luo's 3 cycles for classes 30 and 31.
- ✅ **Refereed 4: Yu–Han–Xiao, J. Math. Anal. Appl. 436 (2016) 521–555, doi:10.1016/j.jmaa.2015.12.002** [R5]. Four small-amplitude cycles from Hopf bifurcation, for two examples in each of classes 27 and 26. Computer algebra (Maple) is used for centre manifolds and focal values up to order 4. It also proves two Gyllenberg–Yan conjectures about heteroclinic-cycle cases.
- ⚠️ (secondary, via the reference list and introduction of [R1]) The rest of the history:
  - Zeeman, Dyn. Stab. Syst. 8 (1993): 33 classes, with Hopf bifurcation possible only in classes 26–31.
  - van den Driessche–Zeeman, SIAM J. Appl. Math. 58 (1998): no periodic orbits in classes 32–33.
  - Hofbauer–So, Appl. Math. Lett. 7 (1994): 2 cycles, and the question whether 2 is the maximum.
  - Gyllenberg–Yan–Wang, Appl. Math. Lett. 19 (2006): 3 cycles, class 29.
  - Lian–Lu–Luo, JMAA 348 (2008): 3 cycles, classes 30 and 31.
  - Gyllenberg–Yan, Comput. Math. Appl. 58 (2009) 649–669: 4 cycles in class 27, 3 Hopf + 1 near the heteroclinic cycle. [R5] found a sign error in its primary example.
  - Wang–Huang–Wu, Acta Appl. Math. 114 (2011): 4 cycles, class 29.
  - Jiang–Liang–Wu–Huang, JDE 284 (2021) and Li–Jiang, JDDE 36 (2024): related multiplicity results.
  - Gyllenberg–Yan's conjecture ("at least five") is recorded as Conjecture 1.2(i) in [R5].
- **Upper bound**: none found anywhere. Finiteness of $H_{LV3}$ is not known.

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | H. A. Wang, Y. Shao, W. P. Dai | Nine hyperbolic limit cycles in a three-dimensional competitive Lotka–Volterra system | 2026 | arXiv preprint (v2) | https://arxiv.org/abs/2611.29524 | Full PDF text: abstract, Theorems 1–2, Table 1, §3 (open question for classes 30/31), reference list, Appendix A (ancillary files, the $A_{IX}$ format), AI acknowledgement |
| R2 | F. Li, Y. Tian, P. Yu | Nine Limit Cycles in a Three-Dimensional Competitive Lotka–Volterra System | 2026 | arXiv preprint | https://arxiv.org/abs/2611.41209 | Abstract page: 8 small cycles from an order-8 focus plus 1 cycle near the heteroclinic cycle, class 27, exact and interval checks |
| R3 | M. Hu, Z. Lu, Y. Luo | Four Limit Cycles in 3D Competitive LV Systems of Class 28 in Zeeman's Classification | 2026 | arXiv:2603.24612 | https://arxiv.org/abs/2603.24612 | Abstract page |
| R4 | M. Hu, Z. Lu, Y. Luo | Four limit cycles in 3D LV competitive systems with classes 28, 30 and 31 … via automatic search | 2023 | arXiv:2301.06809 (v4) | https://arxiv.org/abs/2301.06809 | Abstract page, versions, no journal ref |
| R5 | P. Yu, M. Han, D. Xiao | Four small limit cycles around a Hopf singular point in 3-dimensional competitive Lotka–Volterra systems | 2016 | J. Math. Anal. Appl. 436(1), 521–555 (Crossref-confirmed) | https://doi.org/10.1016/j.jmaa.2015.12.002 | MaRDI/zbMATH record (https://portal.mardi4nfdi.de/wiki/Publication:905980): content of the main result |

All other papers named in §2 are cited only through [R1]'s reference list and are marked ⚠️.

## 4. Methods tried in the literature, and why they stall

1. **Symbolic focal values on low-dimensional slices** (Hofbauer–So; Gyllenberg–Yan; Yu–Han–Xiao [R5]).
   - Focal values are computed symbolically after a centre-manifold reduction, on 2–3 parameter slices.
   - They stall at order about 4: strict competition ($a_{ij}>0$) forbids sparsifying the vector field, so expressions swell. [R1] §2 also says 2–3 parameter slices cannot support a full-rank unfolding of order $\ge 5$.
2. **Hopf cycles plus one Poincaré–Bendixson cycle near the boundary heteroclinic cycle** (class 27 only).
   - The extra cycle exists when the stability of the heteroclinic cycle (sign of $P_{het}$) is opposite to that of the outermost small cycle.
   - [R1] Prop. 3 shows that order-8 vanishing does not fix the sign of $P_{het}$, so the sign has to be chosen and certified.
   - The trapping argument gives nothing when $L_m P_{het} < 0$.
3. **Ball-arithmetic focal jet on the full 8-dimensional Hopf hypersurface, then Krawczyk** ([R1]).
   - The Hopf hypersurface is the chart $c = A_{13}$ solved from $S\,\mathrm{tr}A = \det A$; it is affine in $c$.
   - This reached order 8 in class 27, which gives 8 local cycles. Getting more small cycles needs order $\ge 9$.
   - The normalised family has 9 entries; one is fixed by scaling ($a_{11}=1$), and the Hopf condition removes one more. That leaves 7 free parameters on H. With $L_0$ plus 7 more, order 8 (focal values $L_1..L_7$ zero) is the generic maximum for an isolated weak focus, so **order 9 or more requires a non-isolated or degenerate point**. This dimension count is my own reasoning, not a published bound. An agent should verify it before relying on it.
   - Consequently, 10 cycles most plausibly come from:
     - 8 small + 2 large cycles (class 27, using the heteroclinic cycle plus one more global cycle), or
     - 7 small + 3 large, as in [R1]'s 7+2 configuration with one more large cycle.
4. **Validated integration of the full 3D flow** ([R1] Theorem 1).
   - The cost is extreme precision: the small cycles have multipliers within $10^{-49}$ of 1, and $A_{IX}$ needs about 130 digits.
   - It is doable in under 10 min only with fast ball arithmetic and careful Taylor-model integration. Pure-Python interval code will struggle.
5. **Classes 30 and 31.**
   - Here a heteroclinic cycle is unavailable on the boundary, so the cycle count is purely local plus whatever global cycles exist.
   - The best certified weak-focus orders are 3 and 2 [R1]. [R4] claims 4 cycles by "automatic search".

## 5. Computations, software, code, OEIS

- [R1] ancillary data on arXiv (`anc/data/order5..order9`, `anc/data/classes/`): exact matrices, focus certificates, orbit enclosures (JSON). The certificates include `class_30_order_3.json` and `class_31_order_2.json`. I did not download or run them.
- Software named in [R1]: Arb (F. Johansson, IEEE Trans. Comput. 66 (2017)) for ball arithmetic, Lohner/C¹-Lohner-type enclosures and Krawczyk. [R2] uses the Tian–Yu recurrence (IJBC 23 (2013) 1350104, ⚠️ via [R1]'s references).
- Useful closed forms ([R1] §2):
  - Hopf hypersurface $H$: $S\,\mathrm{tr}A - \det A = 0$, $S>0$, where $S = ae+ai+ei-bd-cg-fh$.
  - $\partial_c(D - S\,\mathrm{tr}A) = dh + (a+i)g > 0$, so $c$ is a rational function of the other 8 entries.
  - Transversality: $\partial_c\alpha = (dh+(a+i)g)/(2(S+(\mathrm{tr}A)^2)) > 0$.
  - Floquet multipliers of any positive periodic orbit are real and positive, with product $e^{-T\,\mathrm{tr}A}$.
- No OEIS entry is relevant.
- Sandbox note: mpmath was not installed in my environment (only NumPy). The problem's stated sandbox includes mpmath; check before relying on `mpmath.iv`.

## 6. History on Left to Solve

- **Merged results**: none.
- **Open PRs** (both target the secondary class-26/28 goal by the Bautin route; neither is a rational explicit $A$ with integrated cycles):
  - **#227 (Sy-Zhang), claimed, not independently verified.**
    - Claim: weak foci of order 6 for an algebraic $A_{26}$ (class 26, $L_6\approx-1.13\times10^{-6}$) and an algebraic $A_{28}$ (class 28, $L_6\approx+3.98\times10^{-2}$). Each is isolated by Krawczyk in a box of radius $10^{-30}$, with a full-rank Jacobian of $(\alpha, L_1..L_5)$.
    - Claimed N = 6 for each of classes 26 and 28, against the per-class value 5.
    - The PR explicitly states that no rational matrix is written down. It reports finding no order-7 focus in classes 26, 28 or 29, and no order $\ge 4$ in classes 30 or 31.
    - No CI checks were recorded.
  - **#230 (rterzini), claimed, not independently verified.**
    - Claim: an order-6 weak focus in class 26 (box radius $10^{-70}$, `mpmath.iv` at 110 digits, two focal-value engines). Claim.json gives 6. No CI checks were recorded.
    - **This duplicates #227's class-26 claim.** If both are correct they give the same N = 6 for class 26.
- **Closed unmerged**: #141 (ewre324), withdrawn by its author as "a placeholder submission, not a genuine verified solution". The other ewre324 PRs (#142–#181) also contain files for this id from a cumulative branch. Per the coordinator, they belong to other problems and are ignored here.
- **Conflicts with the literature**: none. 6 cycles in class 26 or 28 would exceed [R1]'s 5 and 5. Class 29 already has 6 in [R1], so it is not exceeded by these PRs.

## 7. Suggested first steps for an agent

1. Read [R1] §2 and Appendix A, and download its `anc/` files. Re-verify one class-27 order-8 certificate with your own focal-value code (interval arithmetic) to calibrate the pipeline. Agree on the normalisation of $L_k$ (first eigenvector component = 1).
2. Decide the target realistically:
   - **(a) Class 30/31 with 5 cycles.** This needs a weak focus of order $\ge 4$ there. Both [R1] and PR #227 report searches that found at most order 3 or 2. That suggests either a structural obstruction or a hard search; a structural obstruction would be worth proving.
   - **(b) Class 26/28/29 per-class improvement with an explicit rational A.** This is the cleanest certified target. Take the algebraic order-6 point from #227/#230 or your own, unfold it, pick a rational $A$, and certify 6 (or 7 in class 29) cycles by validated return maps. The precision needed grows like the scale separation of the nested cycles (cf. [R1]'s 130 digits).
   - **(c) 10 in class 27.** Start from [R1]'s $A_{IX}$ or [R2]'s system and look for an additional large cycle. For example, try a saddle-node of large cycles between orbit 8 and the boundary, or 8 small + heteroclinic-trapped + one more.
3. For orbit certification, fit within the budget: Taylor-model or high-order Lohner integration in Python with `mpmath` intervals is slow. Prefer an exact focal-value (Bautin) route for small cycles, and use validated integration only for the 1–3 large cycles.
4. Before submitting, certify the class membership by exact sign checks of the nullcline configuration and boundary equilibria. The verify_note requires this.

## 8. Pitfalls

- No `target` field: every claim goes to human review; the evidence check cannot auto-certify.
- Algebraic $A^*$ versus rational $A$ (see §1). If you only certify a focus, state clearly that the rational matrices exist only by openness. Better, write one down and certify its cycles.
- On the Hopf hypersurface an order-m focus gives m−1 cycles, not m. The m-th cycle needs the transversal Hopf parameter. Count carefully.
- Cycles separated by $10^{-6}$ in period and $10^{-49}$ in multiplier need extreme precision. Never use floats to choose a sign; [R1] reports a sign flip at 30-digit rounding.
- Minimal period: a fixed point of the return map could be a multiple cover. [R1] uses a winding-number argument; reproduce something equivalent.
- Class membership is part of the claim for the secondary targets. Zeeman's 33 classes are defined by nullcline/boundary-equilibrium sign patterns, so use the same convention as [R1]/[R5].
- Both "9" results are unrefereed and AI-assisted in part ([R1] says so). Treat them as the bar to beat, not as established theorems.

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it.

## Verification (second agent, 2026-12-12)
- References re-opened: 5 of 5 confirmed (arXiv API metadata for R1–R4: titles, authors, dates 2026-11-22/v2 2026-12-02, 2026-11-30, 2026-03-24, 2023-01-17/v4 2023-03-15, no journal refs; R5 via Crossref). No corrections needed beyond adding the issue number of R5.
- Numeric claims spot-checked in the R1 v2 PDF: Table 1 periods 9.693858540–9.693904646 (orbits 1–7), 16.575702060, 226.094115684 ✅; δF = μ_slow − 1 from −6.953×10⁻⁴⁹ to −2.089×10⁻⁴⁵ ✅; five attracting / four saddle ✅; min(T_{k+1} − T_k) > 2.8815×10⁻⁶ ✅; "even 30-digit rounding of A_IX flips the sign of H_RH" and 130 significant digits ✅; classes 26/28/29 at 5/5/6 and the sentence "Whether either class admits five or more limit cycles remains an open question" (classes 30/31, weak foci of orders 3 and 2) ✅; GPT-6 Astra acknowledgement ✅; v1 title "Eight limit cycles in a three-dimensional competitive Lotka-Volterra system" ✅; `anc/data/order9/` listed in Appendix A ✅. R1 also states "family (1) has eight effective parameters" after normalising and time rescaling, consistent with the first agent's count of 7 on the Hopf hypersurface. R2 abstract: 8 small cycles from an eighth-order fine focus, Tian–Yu recurrence, degree-7 reduction, exact + interval checks, ninth cycle between outermost small cycle and heteroclinic cycle ✅.
- PR history: digest shows #227, #230 (open, no checks) and #141 (closed placeholder) ✅; no results.json entry ✅.
- Remaining unverified: the ⚠️ secondary history (cited via R1); PRs #227/#230.
