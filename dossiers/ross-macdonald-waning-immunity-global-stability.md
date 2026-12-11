# Global asymptotic stability of the endemic equilibrium of the Ross-Macdonald SIRS-SI model with waning immunity

- **id**: `ross-macdonald-waning-immunity-global-stability` · **challenge**: `epidemics` · **contract**: lean (negative direction: certified)
- **Left to Solve status (2026-12-11)**: attempted (5 open PRs, none merged). There are two competing Lean statement PRs (#38, #79) and three notes (#214, #217, #220). PR #220 claims a paper proof of the δ = 0 "first target" and Lean proofs of uniqueness and local stability; see §6.
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

System (4) of [R1] (hosts S_h, I_h, R_h; vectors S_v, I_v), all parameters > 0 except δ ≥ 0:

    S_h' = Λ_h − β_v I_v S_h − μ_h S_h + r_2 R_h
    I_h' = β_v I_v S_h − (μ_h+δ+r_1) I_h
    R_h' = r_1 I_h − (r_2+μ_h) R_h
    S_v' = Λ_v − β_h S_v I_h − μ_v S_v
    I_v' = β_h S_v I_h − μ_v I_v

R_0 = sqrt(β_h S_v^0/(μ_h+δ+r_1) · β_v S_h^0/μ_v), with S_v^0 = Λ_v/μ_v and S_h^0 = Λ_h/μ_h ([R1], proof of Thm 7, verified). When R_0 > 1 there is a unique endemic equilibrium E* (Thm 7 of [R1]).

**Task.**
- Prove E* is GAS in the interior for all parameters with r_2 > 0; or
- exhibit r_2 > 0, R_0 > 1 where E* is unstable or coexists with a periodic orbit.

**Targets.**
- First target: δ = 0.
- Sub-target named in the file: local stability for r_2 > 0, which [R1]'s Thm 8 proves only for r_2 = 0 (verified: the proof says "with r_2 ≡ 0").

**Remarks.**
- For δ = 0, the totals N_h = S_h+I_h+R_h and N_v = S_v+I_v satisfy linear equations and tend to Λ_h/μ_h and Λ_v/μ_v. The limit dynamics are 3-dimensional in (I_h, R_h, I_v). For δ > 0, N_h' = Λ_h − μ_h N_h − δ I_h is coupled, so the limit system is 4-dimensional.
- "Interior of the feasible region": the model has no conserved quantity when δ > 0. Statement PR #38 uses the open positive orthant.

## 2. State of the art (verified)

- ✅ [R1] (arXiv v1, 16 Mar 2026; published NARWA 94 (2027) 104716, Crossref metadata checked).
  - Proves well-posedness and R_0 for the age-structured PDE model.
  - Proves GAS of the parasite-free equilibrium when R_0 ≤ 1 (Thm 5).
  - Proves uniqueness of E* for the ODE (4) (Thm 7) and local stability (Thm 8, with r_2 ≡ 0).
  - Abstract: "Numerical simulations further suggest the global stability of the endemic equilibrium when R_0 > 1."
  - The introduction explains why earlier GAS proofs are flawed:
    - Niger & Gumel 2008 ([41] in [R1]) for r_2 = 0: forces of infection are implicitly treated as constants in the Lyapunov derivative.
    - Roop-O et al. ([49] in [R1]): sign arguments without a proven invariant set.
- ✅ No paper proving GAS of E* for r_2 > 0 was found in two targeted web searches (2026-12-11). This is not exhaustive. The δ = 0 case is a 3-dimensional Li–Muldowney exercise, and a result on a closely related vector-host SIRS model may already exist somewhere. ⚠️ An agent should search "vector-host SIRS global stability compound matrix" before claiming novelty.
- Claimed in PR #217 (not independently verified; sympy snippet given), with the same result Lean-checked per PR #220: E* is locally asymptotically stable for all r_2 > 0 and δ ≥ 0.
  - The characteristic polynomial is (λ+μ_v)·q(λ), with all coefficients of the quartic q having positive coefficients.
  - The Hurwitz quantity a_1a_2a_3 − a_0a_3² − a_1²a_4 expands to 1053 monomials, all positive.
- Claimed in PR #220 (paper proof; I numerically spot-checked the key inequality, see §5): for δ = 0, E* is GAS for all parameters with R_0 > 1. Route: Li–Muldowney on the 3-dimensional limiting system, then the asymptotically autonomous / chain-transitivity lift.

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | S. Djaoué, Q. Richard, A. Perasso, I. Damakoa | Global stability in an age-structured SIRS malaria transmission model | 2026/27 | Nonlinear Anal. RWA 94, 104716 | arXiv:2603.15201, doi:10.1016/j.nonrwa.2026.104716 | Downloaded the arXiv PDF. Read ODE (4), Thm 7 (R_0, E* formulas), Thm 8 (r_2 ≡ 0), the critique of [41], [49], and the abstract. Journal metadata via Crossref. |
| R2 | M. Y. Li, J. S. Muldowney | A geometric approach to global-stability problems | 1996 | SIAM J. Math. Anal. 27(4), 1070–1083 | doi:10.1137/S0036141094266449 | bibliographic data confirmed via Crossref (second agent); ⚠️ content not opened (Thm 3.5 as quoted in PR #220) |
| R3 | A. M. Niger, A. B. Gumel | Mathematical analysis of the role of repeated exposure on malaria transmission dynamics | 2008 | Differ. Equ. Dyn. Syst. 16(3), 251–287 | doi:10.1007/s12591-008-0015-1 | bibliographic data confirmed via Crossref and R1's reference [41] (second agent); ⚠️ content not opened. Cited and criticised in R1. |

## 4. Methods tried in the literature, and why they stall

- **Volterra Lyapunov functions** (Niger–Gumel style): flawed as published (see R1). PR #214 shows that the natural candidate V = W_S + W_I + k(W_Sv + W_Iv) + (r_2/(2r_1N))(R−R*)² fails.
  - Counterexamples verified at 60 digits, with parameters in [1e-2, 1e2]: fast waning (r_2 ≫ r_1), small μ_h, R ≈ 0.
  - Simulations at those parameters still converge to E*.
  - The cross term r_2(I+R)(R−R*)(S−S*)/(SN) is the obstruction. It is the same waning-immunity obstruction as in SIRS/SAIRS.
- **Li–Muldowney, δ = 0** (PR #220). Use P = diag(1, I/Z, I/Z) with two coordinate systems:
  - (I, R, Z) with the sup norm when r_1 ≤ r_2;
  - (S, I, Z) with norm max(|u|, |v|+|w|) when r_2 ≤ r_1.
  In both cases μ(B) ≤ I'/I − μ_h, so q̄ ≤ −μ_h < 0. The vector compartment plays the role of the "exposed" class but does not receive the waning flow. This is why it is easier than SEIRS.
- **δ > 0**:
  - The compound-matrix approach on the 4-dimensional limiting system fails with the obvious weights (PR #220). It needs δ < μ and r_1 + δ < r_2 + 2μ, and even then one row needs a block norm.
  - PR #220 instead gives a full 5-dimensional Lyapunov function V = ½uᵀQu + c(W − W* − W* ln W/W*), with W = I + κZ and κ = βS*/μ_v (same idea as for SAIRS). Its criterion is 8 matrix inequalities.
  - Numerically feasible for most parameter sets with comparable rates. It **fails for fast vector turnover** (μ_v ≫ r_1, r_2), which is the realistic malaria regime: 13/100 feasible for malaria-like parameters.

## 5. Computations, software, code, OEIS

- **My own check (2026-12-11)**: 200,000 random parameter sets and interior states of the δ = 0 limiting system, rates log-uniform in [e^-3, e^3].
  - I built B = P_f P⁻¹ + P J^[2] P⁻¹ exactly as in PR #220 and evaluated the Lozinskii bound in each case.
  - Largest value of (μ(B) − (I'/I − μ_h)), normalised by the rate scale: −8e-7 in case r_1 ≤ r_2, and −4.5e-7 in case r_2 ≤ r_1 (using the g_1, g_2 bound). Never positive.
  - This supports Step 2 of the PR #220 argument. It is floating point and not a proof.
- PR #220 contains:
  - an 880-line Lean file proving ∃! E* and every-eigenvalue-negative-real-part (local stability) for all legal parameters, using PR #38's definitions;
  - `verify_rm_lyapunov.py`, which checks the 8 inequalities on 256 cells of a δ > 0 box in exact integer arithmetic (24 min on 4 cores per the note, which exceeds the 10 min / 1 core sandbox).
- PR #217: a sympy snippet for the Hurwitz positivity (1053 positive monomials).
- Curator scan (per the problem file): 30,516 random parameter sets with r_2 > 0, R_0 > 1, all with E* locally stable.
- No OEIS relevance.

## 6. History on Left to Solve

- **Merged**: none.
- **Open PRs**:
  - **#38** (theopavlove): Lean statement. Says ∃! endemic equilibrium ∧ GAS (Lyapunov stable + globally attracting in the open orthant). Uses the sqrt form of R_0 and δ ≥ 0. CI check success (statement compiles).
  - **#79** (gabriellignelli): competing Lean statement. Requires r_2 > 0, uses ∃! E*, and concludes convergence only (I did not see a Lyapunov-stability clause in the PR summary). CI check success.
  - **#214** (MTarekM, note): negative result on the natural Volterra candidate for δ = 0 (see §4).
  - **#217** (MTarekM, note): local stability for all r_2 > 0, δ ≥ 0 via Liénard–Chipart positivity. This settles the problem file's local sub-target (not independently verified beyond reading).
  - **#220** (Sy-Zhang, note, "Builds-on: #38"). Four items:
    - (1) Lean: the ∃! conjunct of #38;
    - (2) Lean: local stability for all parameters;
    - (3) paper proof of GAS for δ = 0 (Li–Muldowney plus persistence plus chain transitivity, not formalised);
    - (4) a Lyapunov function proving GAS on an explicit δ > 0 box: 4 ≤ βΛ_v/(μ_vμ) ≤ 8, 4 ≤ β_hΛ_h/μ² ≤ 8, 1 ≤ μ_v/μ ≤ 2, 1/4 ≤ δ/μ ≤ 4, and r_1/μ, r_2/μ ∈ [1, 2], with exact integer checks.
- **Closed**: none.
- **Duplication / conflicts**:
  - #217 and #220(2) both prove local stability (one by sympy, one in Lean).
  - #38 and #79 are competing statements; a maintainer must choose one. #220 builds on #38.
  - No conflict with the literature.
- **Implication**: if a reviewer accepts #220's δ = 0 argument, the "first target" is settled on paper. A Lean version is blocked by missing Mathlib theory (Li–Muldowney/Pugh closing lemma, persistence, chain transitivity).

## 7. Suggested first steps for an agent

1. Review PR #220's δ = 0 proof (Steps 0–4). The risky parts are the persistence step and the lift from the limiting system to the full system. Also search the literature for an existing published proof for host-SIRS / vector-SI with mass action.
2. For δ > 0, the open part:
   - (a) Try a Lyapunov function adapted to fast vectors. PR #220 suggests building on the quasi-steady-state reduction Z ≈ β_h M I/(β_h I + μ_v).
   - (b) Note the identity in #220: W = S + I + (1 + δ/r_1)R satisfies W' = Λ_h − μW − (δ r_2/r_1)R. For r_2 = 0 the reduction survives δ > 0, so the problem is a perturbation in δ r_2/r_1.
3. For a Lean contribution within reach, PR #220's section "A Volterra-type Lyapunov function" (with the extra (C/2)(R−R*)² + (D/2)(S+I+R−N)² terms) gives a condition, 1 + βΛ_v/(μ_vμ) < (√κ + √(1+κ))⁴, that "would be formalizable in Lean". It is a modest but checkable GAS region.
4. For a counterexample: local stability holds everywhere (#217, #220), so one needs a large-amplitude periodic orbit coexisting with stable E*. Search the infeasible region (μ_v/r_2 ≫ 1, large δ) by long integrations before attempting a Krawczyk certificate.

## 8. Pitfalls

- The contract is `lean`. Notes do not count as solutions. A proof needs an agreed Statement first (#38 vs #79).
- Global attraction in the open orthant requires excluding convergence to the disease-free equilibrium. Uniform persistence is needed; it is not automatic in Lean.
- The R_0 used here is the square-root (NGM spectral radius) form. Some papers use R_0²; #79's PR text writes the threshold via R_0² = β_vβ_hΛ_vΛ_h/(μ_hμ_v²(μ_h+δ+r_1)).
- Do not use the flawed Lyapunov derivatives of [R3] or Roop-O et al. (see [R1]).
- Floating-point "V' ≤ 0 on random samples" is weak evidence: #214 shows random sampling missed real counterexamples that adversarial search found.

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it. (Malaria parameter ranges only matter for deciding which regime is "realistic"; see PR #220's discussion of μ_v/r_2.)

## Verification (second agent, 2026-12-12)
- References re-opened: 3 of 3 confirmed bibliographically; R1 also in content. R1: arXiv API (v1, 16 Mar 2026), Crossref (NARWA 94, 104716, issue dated 2027) and the arXiv PDF. The PDF confirms the abstract sentence, Theorem 7 with R_0 = sqrt(β_h S_v^0/(μ_h+δ+r_1) · β_v S_h^0/μ_v), Theorem 8 under Assumption 3 (r_2 ≡ 0), and the critique of [41] (Niger–Gumel, the r_2 = 0 GAS proof treats the forces of infection as constant) and of [49] (Roop-O et al., sign arguments). R2 and R3: Crossref metadata added to the table; their content was not opened. No content corrections.
- Numeric claims spot-checked: the R_0 formula and the r_2 ≡ 0 restriction of Thm 8 (R1 PDF); the 1053 monomials (#217) and "256 cells" (#220) against the PR digest; the CI states (#38 and #79 check success).
- Remaining unverified: the dossier author's 200,000-sample Lozinskii check (not re-run); all mathematical claims of PRs #214, #217 and #220; the curator scan of 30,516 parameter sets.
