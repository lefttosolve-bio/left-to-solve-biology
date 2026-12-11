# Global dynamics conjecture for the Abernathy-Abernathy-Stevens oncolytic virotherapy model

- **id**: `oncolytic-virotherapy-abernathy-conjecture` · **challenge**: cancer-evolution · **contract**: lean
- **Left to Solve status (2026-12-11)**: open. Attempted in 3 PRs, none merged, and `Statements/` has no reviewed statement yet. The open PRs claim partial results: part (a) at N = 7 (#212, Lean), and part (a) for N ∈ [7.415, δ_V) together with the existence of the Hopf threshold (#219, a note containing Lean).
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

**System** (nondimensional, on R⁴_{≥0}):

  U' = U(1 − I − U) − UV − UE
  I' = UV − γIE − δ_I I
  E' = cI − δ_E E
  V' = N + αδ_I I − δ_V V

**Parameters:** γ = 1, δ_I = 3.22581, c = 13579.6, δ_E = 1.12903, α = 30.1451, δ_V = 7.41935. N ∈ (0, δ_V) is free.

**Known** (AAS 2020): the cure state P₀ = (0, 0, 0, N/δ_V) is globally asymptotically stable for N > δ_V, and for N < δ_V there is a unique positive equilibrium P*. N₀ ≈ 8.19·10⁻⁴ is the smallest positive root of the Routh–Hurwitz boundary a₃a₂a₁ = a₁² + a₃²a₀ for the characteristic polynomial at P*.

**Conjecture** (AAS 2020):
- (a) If N₀ < N < δ_V, every solution with U(0) > 0 converges to P*.
- (b) If 0 < N < N₀, a periodic orbit attracts every solution with U(0) > 0 that is not on the stable manifold of P*.

**Partial target:** (a) or (b) at one explicit rational N. The `verify_note` also sketches certified variants: a SOS-certified Lyapunov function at a fixed N, or an interval-arithmetic Poincaré-map proof for (b). The contract is `lean`, however, so a certified run alone cannot be merged by automation.

**Notes on the statement.**
- The paper states (a) as "the cancer persistence state … is globally asymptotically stable". The problem's version, convergence from all data with U(0) > 0, is the natural reading. GAS would also need local stability, which follows from Routh–Hurwitz for N > N₀.
- For (b) the paper says "there exists a globally stable limit cycle". The problem adds "not on the stable manifold of P*", which is necessary: P* is unstable below N₀ by Routh–Hurwitz (a complex pair crosses at the Hopf point), so its stable manifold is not attracted to the cycle. I did not check the exact dimension of that manifold.
- The parameter values are 6-significant-figure decimals. Any Lean statement must fix them as exact rationals, as PR #10 does with 322581/100000 and so on, so N₀ is the threshold *for those rationals*.

## 2. State of the art (verified)

- ✅ [R1] Z. Abernathy, K. Abernathy and J. Stevens, "A mathematical model for tumor growth and treatment using virotherapy", AIMS Mathematics 5(5):4136–4150 (2020), doi:10.3934/math.2020265. I read the full text (PDF).
  - The model is system (2.1), and Table 2 lists the nondimensional values exactly as above.
  - Theorem 1 gives the unique cure state and a unique P* when N < δ_V.
  - Theorem 2: P₀ is GAS if N > δ_V.
  - Routh–Hurwitz predicts a locally stable P* for 0.000819195 < Ñ < 7.41935.
  - Sustained oscillations are seen for Ñ < 0.000819195. A Hopf bifurcation is established numerically, and the first Lyapunov coefficient l₁(P*) < 0, so it is supercritical with a stable limit cycle.
  - The conjecture is stated verbatim in the conclusion: "Let N0 denote the smallest positive root of a3 a2 a1 = a1² + a3² a0. If N0 < N < δV, then the cancer persistence state (U*, I*, E*, V*) is globally asymptotically stable. If N < N0, there exists a globally stable limit cycle."
  - The parameters derive from Kim et al. (2015) [17 in R1].
- ✅ [R2] Arredondo and Rivera, "Recent advances in ODEs modeling of tumor-immune responses: a focus on delay effects", Math. Biosci. Eng. 22(12):3060–3087 (2025), doi:10.3934/mbe.2025113. The abstract page shows only that it cites R1 (ref. [57]). There is no indication that it proves the conjecture.
- ✅ No proof of (a) or (b), at any N, was found in the literature (searches on 2026-12-11).
- Per the problem file only, the curator's floating-point checks found:
  - P* unique on a log grid of N;
  - a single stability change between N = 8.167·10⁻⁴ and 8.199·10⁻⁴;
  - convergence to P* from random data for N ∈ [10⁻³, 5].

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | Z. Abernathy, K. Abernathy, J. Stevens | A mathematical model for tumor growth and treatment using virotherapy | 2020 | AIMS Math. 5(5):4136–4150 | https://www.aimspress.com/article/doi/10.3934/math.2020265 | full text: system (2.1), Table 2 values, Theorems 1–2, Hopf threshold 0.000819195, l₁ < 0, verbatim conjecture |
| R2 | J. A. Arredondo, A. Rivera | Recent advances in ODEs modeling of tumor-immune responses: a focus on delay effects | 2025 | Math. Biosci. Eng. 22(12):3060–3087 | https://doi.org/10.3934/mbe.2025113 | bibliographic data; cites R1 only as a reference |
| R3 | P. S. Kim, J. J. Crivelli, I. Choi, et al. | Quantitative impact of immunomodulation versus oncolysis with cytokine-expressing virus therapeutics | 2015 | Math. Biosci. Eng. 12(4):841–858 | https://doi.org/10.3934/mbe.2015.12.841 | metadata via Crossref (second agent); body not read; source of the parameters, citation only |

## 4. Methods tried in the literature, and why they stall

- **Local analysis** [R1]: Routh–Hurwitz at P*, plus a numerical Hopf computation with the first Lyapunov coefficient. Only local information.
- **Global stability of P₀** [R1, Theorem 2]: a comparison and Lyapunov argument that works because N > δ_V forces V large enough to kill U.
- **Why (a) is hard globally.**
  - The system is 4-dimensional, with stiff parameters (c ≈ 1.36·10⁴, while the other rates are O(1)).
  - Standard Volterra-type Lyapunov functions Σ w_k(x_k − x_k* ln x_k) fail because the UV and IE cross terms do not cancel.
  - Compound-matrix (Li–Muldowney) methods need a uniform persistence and absorbing set and then a norm of the second additive compound. That is hard with these magnitudes.
  - Near N = δ_V, P* is close to P₀ (U* small) and the dynamics is nearly linear around it. Both LtS partial results work in this regime.
- **(b)** needs a rigorous enclosure of a periodic orbit, by interval arithmetic or a Poincaré-map contraction. Global attraction of the cycle in 4D is much harder. The problem rates (b) at one N as only partial (existence plus local attraction).

## 5. Computations, software, code, OEIS

- I reproduced the threshold value from R1 only as text: Ñ = 0.000819195, corresponding to N = 8.84546·10⁷ virions. Correspondingly, Ñ = 7.41935 is N = 8.01123·10¹¹.
- Possible tools: Python `mpmath` for high-precision equilibria (P* solves a quadratic in I*, per R1 Theorem 1's proof, "f(I*) quadratic with negative leading coefficient"). For a SOS search, `numpy` least squares can serve as an oracle with exact rational repair. Lean/Mathlib `nlinarith` / `polyrith`-style certificates are needed for the final inequalities.
- No OEIS entry is relevant.

## 6. History on Left to Solve

**Merged:** none, and no reviewed `Statements/oncolytic-virotherapy-abernathy-conjecture.lean` is on `main`.

**Open PRs**
- **#10** (brightburrow): statement only (130 lines). CI: route success, check success (compiles, one `sorry`).
  - It uses exact rational parameters.
  - `IsSolution` includes nonnegativity along the trajectory as a hypothesis.
  - `IsHopfThreshold N₀` says the Routh–Hurwitz expression vanishes at a positive equilibrium for N₀, and at no N' ∈ (0, N₀).
  - `statement`: ∃ N₀ with `IsHopfThreshold N₀`, and for all N ∈ (N₀, δ_V) there is a positive equilibrium P with every solution having U(0) > 0 tending to P.

  So it formalises **(a) in full**, not (b). Awaiting maintainer review.
- **#219** (Sy-Zhang): a note only (`notes/…/Sy-Zhang-1.md`) containing a 1,401-line Lean file. No CI recorded. It claims, against #10's definitions, that:
  - `exists_hopfThreshold` holds, with N₀ < 83/100000;
  - part (a) holds for every N ∈ [7.415, δ_V) (`part_a_near_threshold`);
  - P* is unique there.

  The author states clearly that this is partial, and that (N₀, 7.415) "is the conjecture". Not independently verified. A note alone cannot be merged automatically (maintainer).
- **#212** (dhillonv10): its own statement and a proof of **(a) at N = 7**. No CI recorded.
  - Its statement (64 lines, read by me) uses decimal literals for the parameters, a solution notion of one-sided derivatives on [0, ∞), and hypotheses U(0) > 0 and I(0), E(0), V(0) ≥ 0. The conclusion is that each coordinate tends to the equilibrium coordinates.
  - This statement looks faithful to the problem's partial target. That is my reading, not a review.
  - Claimed proof outline: positivity; an absorbing region from several cuts and a ten-step iteration; a Lyapunov function W = Vol(U) + sᵀQs whose −W' − τ|y|² is an exact SOS checked by `ring`; a remainder handled via a 10⁻²¹ bracket on I*; and a Lipschitz-and-convergence finish.
  - The PR says guard accepted both files locally. Not verified by me.

**Duplication and conflicts**
- #212 and #219 attack the same regime with two different statements: #212 brings its own, while #219 builds on #10's. N = 7 is *outside* #219's range [7.415, δ_V), so the claims are complementary, not conflicting.
- A maintainer must pick one statement file. The #10 statement is the full conjecture (a), so partial results cannot "prove" it. They can only count as partial progress, per the problem text.

## 7. Suggested first steps for an agent

1. Read #10's statement and #219's note. They are the most complete map of what has been formalised and where the method stops (the note says where).
2. Reproduce numerically, in mpmath:
   - P*(N);
   - the Routh–Hurwitz quantity;
   - N₀ ≈ 8.19195·10⁻⁴ for the exact rational parameters;
   - eigenvalues along N ∈ (N₀, δ_V).

   Identify where U* becomes O(1) and the linear-near-P₀ arguments fail. That is probably between 7.415 and much smaller N.
3. Realistic next partial targets:
   - (a) at a rational N far from δ_V, e.g. N = 1. Look for a quadratic-plus-Volterra Lyapunov function by SDP-like least squares in NumPy, then make the derivative certificate exact in rationals.
   - Or (b) at N = 5·10⁻⁴: an interval Poincaré-map enclosure of the cycle. Hard in 4D with c ≈ 1.4·10⁴; expect stiff integration.
4. For Lean, reuse #219's or #212's infrastructure: positivity, an absorbing set, and the `ring`-checked SOS identity pattern.

## 8. Pitfalls

- The contract is **lean**. A certified Python run cannot be auto-merged. Statement review comes first, and a proof for a different statement than the reviewed one is worthless.
- Parameter rounding: decimals such as 3.22581 must be exact rationals in Lean. Do not use floats; `(3.22581 : ℝ)` in Lean is already the exact rational 322581/100000.
- The problem's N₀ is defined by the Routh–Hurwitz equation. Do not substitute the curator's numerical bracket. #10's `IsHopfThreshold` uses the *smallest* positive root, so you must also show there is no root below it.
- Invariance: some formalisations assume solutions stay in the orthant (#10 puts it in `IsSolution`), others prove it (#212). This affects what a proof must show.
- Stiffness (c ≈ 13579.6): floating-point Lyapunov searches can look feasible with tiny margins that vanish under exact arithmetic. Keep explicit margins.
- (b) as global attraction is out of reach for standard tools. Do not overclaim local results.

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it. (The parameters come from Kim et al.'s fits [R3], but the conjecture concerns the fixed-parameter ODE.)

## Verification (second agent, 2026-12-12)
- References re-opened: 3 of 3 confirmed.
  - R1 via Crossref (AIMS Math. 5(5):4136–4150) and its PDF: Table 2 values, the threshold 0.000819195 and the verbatim conjecture.
  - R2 via Crossref (MBE 22(12):3060–3087).
  - R3, previously "not opened", is identified as Kim et al., MBE 12(4):841–858 (2015), doi:10.3934/mbe.2015.12.841. Metadata only.
- Corrections: the R3 metadata.
- Numeric claims spot-checked: I computed P*(N) and the Routh–Hurwitz quantity a₃a₂a₁ − a₁² − a₃²a₀ at 40 digits for the decimal parameters. The root is N₀ = 8.191946·10⁻⁴, matching 0.000819195. PRs #10, #212 and #219, with their files, match the digest.
- Remaining unverified: R1's Theorems 1–2 proofs and its l₁ < 0 value (not recomputed); all PR proofs.
