# Global stability of the endemic equilibrium of the SAIRS model with asymptomatic spreaders (Ottaviano–Sensi–Sottile Conjecture 15)

- **id**: `sairs-global-stability-conjecture` · **challenge**: `epidemics` · **contract**: certified (general conjecture: Lean)
- **Left to Solve status (2026-12-11)**: attempted (4 substantive open PRs: #33, #200, #201, #218; 1 withdrawn placeholder #153; none merged). All certified PRs end in `needs_review`, because the problem file has no machine-readable `target`.
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

The state space is the simplex S + A + I + R = 1. Eliminating R gives a 3-dimensional system in (S, A, I) on Γ = {S, A, I ≥ 0, S + A + I ≤ 1}:

    S' = μ − (β_A A + β_I I) S − (μ+ν) S + γ R
    A' = (β_A A + β_I I) S − (α+δ_A+μ) A
    I' = α A − (δ_I+μ) I
    R' = δ_A A + δ_I I + ν S − (γ+μ) R

    R_0 = (β_A + α β_I/(δ_I+μ)) (γ+μ) / ((α+δ_A+μ)(ν+γ+μ)).

There are 8 positive parameters (μ, ν, γ, α, δ_A, δ_I, β_A, β_I).
- **Published**: global asymptotic stability (GAS) of the endemic equilibrium x* when R_0 > 1 **and** β_A < δ_I (Theorem 14 of [R1]).
- **Conjecture 15** [R1]: x* is GAS in the interior of Γ whenever R_0 > 1.
- **What counts on LtS** (per the problem file):
  - Lean proof of the conjecture; or
  - a certified periodic orbit with R_0 > 1 (interval Newton / Poincaré map) at one rational parameter point; or
  - "certified progress": a union of rational parameter boxes of positive volume inside {β_A ≥ δ_I, R_0 > 1}, each with an exact certificate of GAS valid uniformly on the box. The record is "the certified region". Single points do not count.
- **Ambiguity / weaknesses of the stated quantity**:
  1. The problem never says how two certified regions are compared. The PRs all report the 8-dimensional Euclidean volume.
  2. **That volume is not invariant under rescaling time.** Multiplying all 8 rates by k > 0 is a change of time unit. It leaves S*, R_0 and stability unchanged but multiplies the volume by k^8. Any certified box therefore certifies its whole cone {k p}. PR #218 states this explicitly. PR #201 gets most of its volume (750 of about 756) from one macro-region C with β_A ∈ [12, 36] and β_I ∈ [2, 16]. Raw volume can be inflated by choosing large rates. A scale-free measure would be fairer, for example volume after normalising δ_I = 1, or a measure on the 7-dimensional projective parameter space. A maintainer should fix the metric before ranking PRs.
  3. On β_A < δ_I, PR #200 writes: "The part of that strict-condition region with β_A ≥ δ_I is empty". Read literally, this is an odd phrasing, but it says nothing wrong.

## 2. State of the art (verified)

- ✅ [R1] (arXiv v1 text) proves the following.
  - The DFE is GAS when R_0 < 1 (also when R_0 = 1 if ν = 0, Thm 16).
  - Thm 11: endemic GAS for the SAIR variant without waning (system (18)).
  - Thm 12: endemic GAS when β_A = β_I and δ_A = δ_I, with R_0 > 1. The proof reduces to an SIRS-type planar system in M = A + I.
  - Thm 14: endemic GAS when R_0 > 1 and β_A < δ_I. The proof uses the Li–Muldowney-type criterion of Thm 13 (conditions H1–H4) on the 4-dimensional system. It uses the third additive compound, P = diag(R, cI, A, S), and time-averaged row sums h̄_1 to h̄_4. The step "h̄_4 = −δ_I + β_A < 0" is exactly where β_A < δ_I enters.
  - Conjecture 15 is stated right after, supported by simulations with β_A > δ_I.
- ✅ [R2] (multi-group SAIRS, arXiv 2202.02993, MMA 2023): the abstract proves endemic GAS only "for two variations of the original model". A search snippet (not read in full) says the case β_A ≠ β_I and δ_A ≠ δ_I with vaccination remains open.
- ✅ [R3] Earn & McCluskey, PNAS 122(49) e2510156122 (2025), arXiv 2512.11003: GAS for every compartmental model in which susceptibles are indistinguishable "and can be infected only once". SAIRS has return to S (γ > 0), so it is outside this theorem.
- ✅ [R4] Avram–Adenane–Halanay, arXiv 2205.03700 (2022). The abstract says they present new results on "a generalization of the SAIRS epidemic model" and draw attention to open problems on endemic points. ⚠️ I did not check the precise statements inside.
- ⚠️ Essak & Boukanjime, "Global stability of an SAIRS epidemic model with vaccinations, transient immunity and treatment", Nonlinear Anal. RWA 73 (2023) 103887, doi:10.1016/j.nonrwa.2023.103887.
  - Verified: title, authors, venue, volume, zbMATH keywords (Lyapunov functions, geometric approach).
  - Not verified: the abstract and hypotheses (paywalled).
  - The model includes treatment, so it is a different system. **An agent should read it** to see whether its conditions specialise to a region beyond β_A < δ_I for the OSS model.
- ⚠️ Not opened: J.-Q. Li, Y.-M. Chen, F.-Q. Zhang, "An improved algebraic approach to proving global stability of autonomous polynomial differential systems with applications to epidemic models", JMAA 539(2) (2024) 128564, doi:10.1016/j.jmaa.2024.128564 (bibliographic data confirmed via Crossref by the second agent). Semantic Scholar lists it as citing [R1]; the abstract is unavailable. It could contain a SAIRS application, so it is worth checking.
- No paper found (searches on 2026-12-11) that proves Conjecture 15 or gives a counterexample. The 2022–2026 papers citing [R1] (Semantic Scholar citation list scanned by title) show no title claiming to settle it.

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | S. Ottaviano, M. Sensi, S. Sottile | Global stability of SAIRS epidemic models | 2022 | Nonlinear Anal. RWA 65, 103501 | arXiv:2109.05122, doi:10.1016/j.nonrwa.2021.103501 | Downloaded the PDF. Read Thm 11, 12, 13, 14 (proof with h̄_i) and Conjecture 15 verbatim. |
| R2 | S. Ottaviano, M. Sensi, S. Sottile | Global stability of multi-group SAIRS epidemic models | 2022/23 | Math. Meth. Appl. Sci. | arXiv:2202.02993, doi:10.1002/mma.9303 | Abstract (arXiv API) |
| R3 | D. J. D. Earn, C. C. McCluskey | Global stability of epidemic models with uniform susceptibility | 2025 | PNAS 122(49) e2510156122 | arXiv:2512.11003 | Abstract: "can be infected only once" |
| R4 | F. Avram, R. Adenane, A. Halanay | New results and open questions for SIR-PH epidemic models ... | 2022 | Symmetry 14(5) 995 | arXiv:2205.03700 | Title and abstract only |
| R5 | A. A. Essak, B. Boukanjime | Global stability of an SAIRS epidemic model with vaccinations, transient immunity and treatment | 2023 | NARWA 73, 103887 | doi:10.1016/j.nonrwa.2023.103887 | Crossref metadata and zbMATH keywords only (⚠️ content unverified) |
| R6 | M. Y. Li, J. S. Muldowney | A geometric approach to global-stability problems | 1996 | SIAM J. Math. Anal. 27(4), 1070–1083 | doi:10.1137/S0036141094266449 | bibliographic data confirmed via Crossref (second agent); ⚠️ content not opened. Standard Bendixson criterion; cited by R1 and by the PRs. |

## 4. Methods tried in the literature, and why they stall

- **Volterra-type Lyapunov functions** (Thm 11 of [R1]). These work without waning (γ = 0), because the return flow γR into S destroys the usual cancellation. This is the same obstruction as for SIRS/SEIRS, and the reason [R3] excludes reinfection.
- **Reduction when the infected classes are indistinguishable** (Thm 12: β_A = β_I, δ_A = δ_I). Then M = A + I closes the system to an SIRS-type planar system. This is not available in general.
- **Li–Muldowney compound matrices** (Thm 14). The diagonal weight P = diag(R, cI, A, S) leaves a row sum β_A − δ_I + (log-derivatives) whose sign needs β_A < δ_I. A different P(x) is needed to go beyond.
- **Caveat raised in PR #218 (claim, not independently verified)**. The criterion used for Thm 13/14 (condition H4: time averages of each row sum of a dominating matrix are negative) is applied row by row with different logarithmic derivatives in each row. For a linear system z' = B(t)z, negative averages of each row sum separately do not imply decay. PR #218 gives a 2×2 periodic example with positive Floquet exponent. The author says they "could not read the original proof of the criterion". Anyone relying on Thm 14 should check the cited source of Thm 13 ([R1] refs [30], [40], [19, Thm 6.1]).
- **SEIRS analogy**. As β_A → 0 the model approaches an SEIRS model with vaccination (A acts as an exposed class). GAS of SEIRS for all parameters is a long-standing hard case, so a full proof must cope with that limit. PR #218 reports that its Lyapunov family provably fails there, because P(0) is singular.

## 5. Computations, software, code, OEIS

- **Lyapunov family of PR #218** (Sy-Zhang). Let s = S−S*, y = A−A*, z = I−I*, κ = β_I S*/(δ_I+μ), W = A + κI. Define

      V = ½[q(s+y)² + τs² + 2r(s+y)z + wz²] + c(W − W* − W* ln(W/W*)).

  Then V' = −uᵀP(ρ)u − τλs². Here λ = β_A A + β_I I and ρ = λ/W ∈ [β_A, (δ_I+μ)/S*] (or the reversed interval). P is affine in ρ, so the conditions P(β_A) ≻ 0 and P(b/S*) ≻ 0 (b = δ_I + μ) give GAS.
  - **I re-checked this identity in exact rational arithmetic at 6 random points (all residuals exactly 0)** with a 30-line Fraction script (scratchpad, not in the repo). The step "W' = λ(S−S*)" is also exact.
  - Its author reports (floating point, not certified) that an SDP finds feasible (q, τ, r, w, c) for 728 of 755 random parameter vectors with β_A ≥ δ_I and R_0 > 1.02 (rates log-uniform in [0.01, 10]). Failures come where β_A and b/S* are far apart, or β_A is near 0.
- **PR #33**: constant P = diag(1, 1, 4/5) and the second compound on the whole simplex. It uses convexity of the row sums in the state to reduce to the 4 vertices of Γ. Region: μ ≈ 1, δ_A ≈ 1, δ_I ≈ 2, β_A ≈ 2.5. Large death rates make everything contractive.
- **PR #200**: Volterra-plus-quadratic V with ε cross terms and an absorbing floor S ≥ 1/10, on one box with β_I and γ ∈ [1e-8, 2e-8].
- Scale invariance: all rates × k leaves S*, κ and the certificate unchanged.
- No public software or repository beyond the PR files. No OEIS relevance.

## 6. History on Left to Solve

- **Merged**: none (results.json has no entry; no evidence/ or notes/ folders on main).
- **Open PRs**:
  - **#33** (andreasfp96-stack). One 8D box, volume 1/16 000 000 000. Li–Muldowney with constant diagonal P, vertex row sums ≤ −17/200. CI: route success, evidence "failure". The job log shows exit code 3, which the workflow documents as "the run agrees with the claim but the problem has no machine-readable target (needs_review)". So the run reproduced.
  - **#200** (bigdegenenergy). One box, volume 1/3.125e29. Different Lyapunov function (entropy terms plus ε quadratic coupling, AM–GM). No checks listed in the digest.
  - **#218** (Sy-Zhang). 623 boxes, volume 521721011907/12800000000000 ≈ 0.0408. Lyapunov family above, Sylvester's criterion in integers, vertex enumeration justified by convexity of the PD cone plus coordinatewise monotonicity of the derived quantities, bisection. Run time about 40 s. Also contains the caveat on Thm 14 (Section 4). No checks listed in the digest.
  - **#201** (LostBee, "Builds-on: #33"). 584 boxes in 9 macro-regions, volume 242064869293896579/320000000000000 ≈ 756.45. **Reuses the #218 Lyapunov function** (it cites Sy-Zhang desk notes #1130–#1132). The Volterra weight c(p) varies with the parameters (legitimate: c need only be state-independent). Claims to contain #33 and both #218 regions. Most of its volume comes from the large-rate region C (see §1). No checks listed in the digest.
- **Closed**: #153 (ewre324), withdrawn by its author as "a placeholder submission, not a genuine verified solution".
- **Duplication and conflicts**:
  - #201 and #218 are the same method. #201 is a superset by volume, built on #218's notes, and was opened minutes after #218 per #218's text.
  - #200 and #218 are independent.
  - All "records" are scale-dependent volumes (see §1), so the comparisons in the PR bodies ("1.2e13× larger") are not meaningful without normalisation.
  - No claim conflicts with the literature. None claims the full conjecture.

## 7. Suggested first steps for an agent

1. Read [R1] Section 4.1 (Thm 13, Thm 14 proof) and the #218 README. Decide whether to pursue a proof of the full conjecture or region certificates.
2. **For a full proof**, try to make the #218 family parameter-adaptive in closed form.
   - Seek symbolic (q, τ, r, w, c) as functions of the parameters with P(β_A), P(b/S*) ≻ 0 on the whole region R_0 > 1. Start with the sub-case ν = 0, or δ_A = δ_I.
   - Use the reported failures (β_A ≪ b/S*, β_A → 0) to guide adding Volterra terms in A and I separately. PR #218 mentions an LP over sampled states that is feasible with log A and log I terms, but has no proof.
3. **For a counterexample**: first scan the Jacobian at x* for instability (PR #218 reports 86,733 random draws without instability). If x* is always locally stable, one needs a large-amplitude cycle coexisting with a stable x*. Try parameter regimes where the #218 SDP is infeasible, and integrate for long times.
4. **For certified regions**: agree a scale-free metric with the maintainers first (normalise one rate, e.g. δ_I = 1, or use dimensionless ratios). Then extend coverage in the dimensionless ratios, especially small β_A/δ_I near 1 and slow demography μ ≪ other rates.
5. In the sandbox: Python Fractions is enough. Keep each box check at integer Sylvester minors as #218 does. The 10-minute budget on one core is tight for thousands of boxes.

## 8. Pitfalls

- **Checker**: certified claims here end in `needs_review` (exit 3) because there is no `target` field. A maintainer must judge.
- Vertex checks are only valid when the quantity checked is convex or monotone in the relaxed variables. Matrix positive-definiteness is convex in an affine family of matrices, but S*, κ and the other derived quantities are nonlinear in the parameters. #218 justifies vertex enumeration by monotonicity per coordinate; check any new claim for this.
- Li–Muldowney needs four things: a compact absorbing set in the interior, uniqueness of the interior equilibrium, simple connectivity, and the sup over the absorbing set (not just at x*). PR #33's whole-simplex bound avoids the absorbing-set issue.
- The disease-free face {A = I = 0} is invariant. GAS is meant relative to Γ minus that face.
- Floating-point SDP solutions are not certificates. Round to rationals and recheck exactly.
- Do not compare raw volumes across different time scalings (see §1).

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it.

## Verification (second agent, 2026-12-12)
- References re-opened: 6 of 6 confirmed bibliographically. R1–R4 via the arXiv API (titles, authors, journal refs: NARWA 65 103501; MMA 2023 doi:10.1002/mma.9303; PNAS 122(49) e2510156122). R5, R6 and Li–Chen–Zhang via Crossref.
  - Content checks: R1 PDF (R_0 formula (5), Theorems 11, 12, 13, 14, h̄_4 = −δ_I + β_A, Conjecture 15, Theorem 16); the R2 and R4 abstracts ("two variations of the original model"; "a generalization of the SAIRS epidemic model").
  - No corrections needed.
- Numeric claims spot-checked: the R_0 formula; the step "h̄_4 = −δ_I + β_A < 0"; the PR volumes against the PR digest (#33: 1/16,000,000,000; #200: 1/3.125·10^29; #218: 521721011907/12800000000000 ≈ 0.04076; #201: 242064869293896579/320000000000000 ≈ 756.45); the #33 CI state (evidence failure, route success).
- Remaining unverified: the R5 content (paywalled); the Li–Chen–Zhang content; the dossier author's exact-rational check of the #218 identity (not re-run); the PR #218 caveat on Theorem 13 (H4); all PR certificates.
