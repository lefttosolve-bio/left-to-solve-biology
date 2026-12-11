# Disease-induced herd immunity exceeds vaccine-induced herd immunity in the household SIR model for every household size n ≥ 4

- **id**: `household-herd-immunity-hd-exceeds-hc` · **challenge**: epidemics · **contract**: lean
- **Left to Solve status (2026-12-11)**: open, but a full solution is claimed. PR #187 (open) contains a statement and a 1,285-line Lean proof of Conjecture 4.12 for all n ≥ 2 and every infectious-period law, and its CI `check` job succeeded. The statement is not yet reviewed and nothing is merged. Two further statement-only PRs are open (#67, #89).
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

The model is the standard SIR households model:
- common household size n;
- per-pair local rate λ_L and global rate λ_G;
- infectious period T_I with Laplace transform φ(θ) = E[e^{−θT_I}];
- μ_m(λ_L) is the mean final size of a single-household epidemic among m susceptibles, started by one external infection (β_k defined by the triangular system in the problem file);
- R_* = μ_n λ_G E[T_I].

The two quantities compared:
- **h_C**: the critical coverage for uniform, household-independent vaccination with a perfect vaccine. It is the root of R_U(c) := Σ_v C(n,v) c^v (1−c)^{n−v} ((n−v)/n) μ_{n−v} λ_G E[T_I] = 1.
- **h̃_D** (Ball–Critcher–Neal–Sirl §3.2.2):
  - run a first epidemic with global rate κλ_G, κ ∈ (1/R_*, 1);
  - let R̂_DI(κ) be the threshold parameter of a second epidemic at full rate among the remaining susceptibles;
  - κ̂ is the smallest κ with R̂_DI(κ) ≤ 1 (solving R̂_DI(κ̂) = 1);
  - h̃_D is the fraction infected in the first epidemic at κ = κ̂.

**Conjecture 4.12** [R1]: for any common household size n > 1 and any λ_G, λ_L with R_* > 1, h̃_D > h_C. It is proved in [R1] for n = 2 and n = 3. The LtS question is n ≥ 4; a first target is n = 4 with T_I ~ Exp(1) or with T_I constant.

**Checks on the statement against [R1]:**
- R_DI(π) = Σ_v x_{n,v}(π) ((n−v)/n) μ_{n−v} λ_G E[T_I]. This is the common-size case of [R1, eq. (4.4)]; in the λ_L → ∞ limit, μ_m = m gives (n−v)²/n.
- The problem file's description of Theorem 4.1 (λ_L → ∞, h̃_D = 1 − 1/(nλ_G E[T_I])) matches [R1, eq. (4.9)].
- Corollary 4.10 (small λ_L) and Theorem 4.11 (n = 2, 3) are attributed correctly.
- [R1] does not restrict the conjecture to a particular T_I law. Conjecture 4.12 is stated in a general-T_I paper.

## 2. State of the art (verified)

- ✅ **Theorem 4.1 [R1]:** highly locally infectious case (λ_L → ∞), common size n > 1: h̃_D > h_C if R_* > 1. There is an explicit formula (4.10) for h̃_D − h_C in x = λ_G E[T_I].
- ✅ **Theorem 4.2 [R1]:** in that limit, h̃_D − h_C is maximised at R_0 = 2. The paper shows numerically that this fails for finite λ_L.
- ✅ **Theorem 4.8 and Corollary 4.10 [R1]:** weakly locally infectious case, expanding in λ_L:
  - h̃_D − h_C = 2λ_L² π(0)² (1 − π(0)) (E[H̃ − 1] − var(H̃)) + o(λ_L²);
  - hence h̃_D > h_C for small λ_L when all households have the same size.
- ✅ **Theorem 4.11 [R1]:** n = 2 and n = 3, all λ_G, λ_L with R_* > 1.
  - Proof idea: with the same immune fraction z, R̂_DI(z) − R̂_U(z) > 0.
  - For n = 2: R̂_DI − R̂_U = λ_G E[T_I]·(π² − (1−z)²)·(μ_2 − μ_1) > 0.
  - For n = 3: Appendix B.3.
  - The authors say: "A proof for n > 3 has not been forthcoming"; numerics are in Fig. 6.
- ✅ **Theorem 4.7 [R1]:** with mixed household sizes 1 and n ≥ 3, h̃_D < h_C can happen. The common-size hypothesis is therefore essential.
- ⚠️ Critcher's PhD thesis (University of Nottingham, ePrints 81413, title per search result "Disease-induced herd immunity and household epidemic models") reportedly restates the result. I could not open the repository page (redirect, then 404).
- ✅ **No published resolution found** (searches on 2026-12-11).
- **My own numeric check** (floating point, not a proof) of the key inequality R̂_DI(z) > R̂_U(z):
  - computed with P_v from Ball's triangular system;
  - n = 2..10, T_I ~ Exp(1) and T_I ≡ 1, λ_L ∈ {0.01, …, 20}, π on a grid of 1/200;
  - the difference was always ≥ 0, tending to 0 only at the edges (π → 1 or small λ_L). The single negative value, −7·10⁻¹⁷, is rounding.
  - So the inequality that PR #187 claims to prove is numerically plausible.

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | F. Ball, L. Critcher, P. Neal, D. Sirl | The impact of household structure on disease-induced herd immunity | 2023 | J. Math. Biol. 87:83 (open access) | doi:10.1007/s00285-023-02010-7 | full PDF: abstract; §3.2.2 (definition of h̃_D, κ̂); eqs. (4.4)–(4.10); Thms 4.1, 4.2, 4.7, 4.8, 4.11, Cor. 4.10, Conjecture 4.12; proof for n = 2 |
| R2 | L. Critcher | (PhD thesis) Disease-induced herd immunity and household epidemic models | 2025 | Univ. Nottingham ePrints 81413 | https://eprints.nottingham.ac.uk/81413/ | ⚠️ existence, title, year (2025, supervisors Ball & Neal, CC-BY) confirmed by verifier via search index; repository now redirects to repository.nottingham.ac.uk and the PDF could not be opened, so whether it advances n ≥ 4 is unchecked |

## 4. Methods tried in the literature, and why they stall

- **Compare at equal immune fraction.** Show R̂_DI(z) > R̂_U(z) for every z. Then R_DI = 1 at h̃_D implies R_U(h̃_D) < 1, hence h_C < h̃_D, because R_U is decreasing.
  - For n = 2 this is one line.
  - For n = 3 it needs a longer argument (Appendix B.3).
  - For general n, [R1] has no handle: the post-epidemic household distribution x_{n,v}(π) is given only implicitly by Ball's triangular system, and μ_m has no closed form.
  - PR #187 says its proof "bypasses the open convexity question for m·μ_m", which suggests a convexity-based route had been considered and is open.
- **Asymptotic regimes** (λ_L → 0 and λ_L → ∞) are proved by expansion. Interpolating between them needs uniform control.
- **Interval branch-and-bound** on a compactified (λ_L, λ_G) domain is suggested by the problem file for n = 4, but no implementation exists.

## 5. Computations, software, code, OEIS

- No public code from [R1] was found.
- The formulas are easy to implement. My check used the recursions as written in PR #187's statement: β_k, μ_m, and P_v by the division-free recurrence. With exact rationals (Exp(1) case, rational λ_L and π) all quantities are rational, which suits certified checks.
- No OEIS entry applies.

## 6. History on Left to Solve

No merged results. Open PRs (claims not independently verified):
- **#187 (AkiRA-COM-FP): statement + proof.** CI: route ✔, check ✔ (per the PR digest). No comments or reviews.
  - **Statement.** `HerdImmunityHolds` asserts, among other things:
    - existence and uniqueness of h_C ∈ (0,1) with R_U = 1;
    - existence and uniqueness of (κ̂, π̂) ∈ (1/R_*, 1) × (0,1) solving π = exp(−κλ_G E[T_I] z(π)) and R_DI(π) = 1;
    - h̃_D = z(π̂) ∈ (0,1) and h_C < h̃_D.
  - The theorem is stated for (i) every n ≥ 2 and every nonnegative T_I with 0 < E[T_I] < ∞, as a measure on ℝ; (ii) Exp(1); (iii) T_I ≡ 1.
  - I read the statement. The definitions of β, μ, P_v, R_U and R_DI match [R1] and the problem file.
    - It is an existence claim and is not vacuous.
    - It is stronger than the conjecture, because it adds uniqueness claims.
  - **Claimed proof route:**
    - (1) Gontcharoff-type identities give β_{j+1} = (j+1)·G_j(1) > 0;
    - (2) an equal-mass reformulation of R_DI and R_U as weighted first moments;
    - (3) a single-crossing lemma, via monotonicity of t ↦ (1 + 1/t)·log((e^{Lt} − p)/(1 − p)) and Lyapunov's inequality, proving R_DI(π) > R_U(1 − p(π)) for all π ∈ (0,1). This is exactly the [R1] strategy, generalised;
    - (4) monotonicity, existence and uniqueness lemmas.
  - **If the kernel check is genuine and the statement is accepted, Conjecture 4.12 is resolved.** This needs an urgent human review.
  - Process: the PR adds both `Statements/` and `proofs/`. Under the README rules the statement is maintainer-merged after review, and the proof then needs its own PR.
- **#89 (gabriellignelli): statement only**, n ≥ 4 with Exp(1). CI: route ✔, check ✔.
  - h_C is defined as sup{c ∈ [0,1] : R̂_U(c) ≥ 1}; κ̂ as the smallest κ ∈ [0,1] with R_DI ≤ 1, existence hypothesised.
- **#67 (dreadloop): statement only**, n = 4, Exp(1). CI: route ✔, check ✔.
  - Characterisation style: ∀ c, κ, π, z, P with `IsHC` and `IsApproxHD`, conclude c < z.
  - It is weaker than #187 (it says nothing about existence), and it is only n = 4. It is not vacuous provided the predicates are satisfiable, which they should be.
- **Closed:** ewre324 #172, a placeholder cumulative branch, withdrawn. Ignore the other ewre324 PRs.
- **Duplication:** three competing statements (#67 for n = 4, #89 for n ≥ 4, #187 for all n and all T_I). A reviewer should pick one. #187 is the most general and is bundled with its proof.

## 7. Suggested first steps for an agent

1. **Red team #187 first.** Everything else is moot if it holds.
   - (a) Fetch the branch; build `Statements.«household-herd-immunity-hd-exceeds-hc»` and run `tools/guard.py` on the proof. Lean v4.33.1 plus the Mathlib cache needs a machine with Lean; the sandbox cannot build Mathlib.
   - (b) Check `#print axioms` (expected: propext, Classical.choice, Quot.sound).
   - (c) Check statement fidelity against [R1] §3.2.2 and eq. (4.4), with the interval for κ̂ and the definition of z(π) as the household-averaged infected fraction.
   - (d) Numerically test the single-crossing lemma R_DI(π) > R_U(1 − p(π)), e.g. with exact rationals for the Exp(1) case and n = 4..12. My float test found no violation.
2. If #187 is sound, the remaining work is administrative: merge the statement, then the proof PR, and close #67 and #89 as superseded.
3. If #187 fails, the realistic Lean target is n = 4, Exp(1):
   - Prove R̂_DI(z) > R̂_U(z) as a polynomial or rational inequality in (π, φ-values).
   - Use the paper's n = 3 argument (Appendix B.3) as a template.

## 8. Pitfalls

- **h̃_D is not h_D.** The conjecture concerns the approximation h̃_D (reduced global rate in the first epidemic), not the true disease-induced level h_D from the epidemic trajectory.
- **The common household size is essential.** With size 1 mixed in (Theorem 4.7), the inequality can reverse.
- **Root selection.** The final-size equation has the trivial root π = 1. Statements must select the major-outbreak root in (0,1), and κ must lie in (1/R_*, 1).
- **Laplace transform domain.** Only θ ≥ 0 matters. A Lean `φ` defined on ℝ must not be used at negative arguments; #187 notes this.
- **Contract is lean.** A float or interval computation alone is not accepted. Interval branch-and-bound would need a Lean-checkable encoding.

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it.

## Verification (second agent, 2026-12-12)
- References re-opened: 1 of 2 fully confirmed, 1 partially. R1: Crossref (J. Math. Biol. 87(6):83, 2023, Ball–Critcher–Neal–Sirl) and full text via Europe PMC (PMC10632278): Thm 4.1, Thm 4.2 (max at R_0 = 2), Thm 4.7 (sizes 1 and n, h̃_D < h_C possible for n ≥ 3), Thm 4.8 expansion 2λ_L²π(0)²(1−π(0))(E[H̃−1] − var H̃) + o(λ_L²), Cor. 4.10, Thm 4.11 (n = 2, 3), "A proof for n > 3 has not been forthcoming", Conjecture 4.12 verbatim — all confirmed. R2: thesis existence/title/year confirmed by search only; PDF not reachable.
- Corrections: none substantive (R2 status note refined).
- Numeric claims spot-checked: theorem numbering and formulas above; the n = 2 identity and author's float check not re-run.
- Remaining unverified: R2 content (could it already contain progress on n ≥ 4?); PR #187 Lean proof not re-run; §6 PR list (#67, #89, #187 open; #172 closed) matches the PR dump.
