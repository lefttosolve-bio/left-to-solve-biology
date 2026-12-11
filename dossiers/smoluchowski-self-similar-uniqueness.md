# Uniqueness of self-similar profiles for Smoluchowski coagulation with non-solvable kernels

- **id**: `smoluchowski-self-similar-uniqueness` · **challenge**: protein-rna-folding · **contract**: lean
- **Left to Solve status (2026-12-11)**: open. Two open Lean *statement* PRs (#42, #90); nothing merged; `Statements/` is empty on main.
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

The equation is ∂_t f = ½∫₀^x K(y, x−y) f(y) f(x−y) dy − f(x)∫₀^∞ K(x, y) f(y) dy, with kernel
K(x, y) = x^α y^β + x^β y^α, −1 < β ≤ α < 1, λ = α + β < 1.

The ansatz f(t, x) = σ(t)^{−2} φ(x/σ(t)) with σ(t) = (1 + w(1 − λ)t)^{1/(1−λ)} leads to the profile equation
(Laurençot 2018, eq. (7)) [R1]:

  w(xφ' + 2φ) + ½∫₀^x K(y, x−y)φ(y)φ(x−y) dy − φ(x)∫₀^∞ K(x, y)φ(y) dy = 0,  M₁(φ) = ϱ.

**Question.** Prove that the mass-conserving profile of given mass is unique, beyond the perturbative regimes.

First targets suggested by the problem file:
- (i) K = x^{1/2}y^{−1/2} + x^{−1/2}y^{1/2}, i.e. α = 1/2, β = −1/2, λ = 0;
- (ii) K = (xy)^α with a fixed α ∈ (0, 1/2), e.g. 1/4. In the problem's class this is α = β, K = 2(xy)^α,
  λ = 2α < 1.

Observations on the statement:
- **Kernel (i)** equals 2 + (√(x/y) − √(y/x))². So 2 ≤ K ≤ 2 + 1·((x/y)^{1/2} + (y/x)^{1/2}).
  - It lies in the Niethammer–Velázquez class with ε = 1 and exponent 1/2.
  - The perturbative results need *small* ε and exponent **< 1/2** [R2, R3], so (i) is outside them on both counts.
  - This explains why it is a natural first target.
- **Kernel (ii)** has positive homogeneity. The case α < 0, i.e. K = 2(xx*)^{−α} with α > 0 in Laurençot's notation,
  is Laurençot 2018 [R1]. Positive exponents are open.
- **"Uniqueness known for constant, additive and multiplicative kernels."**
  - Additive (λ = 1) and multiplicative (λ = 2) lie outside the problem's range λ < 1. Within the range, the only
    solvable kernel is the constant one.
  - Profiles are unique only up to the scaling φ ↦ aφ(a·) once w is fixed. The problem fixes the mass, and [R1]
    fixes both w and ϱ.
- **Existence** of profiles for kernel (i) is assumed, not stated.
  - Laurençot notes that existence results for various kernels are in Escobedo–Mischler–Rodriguez Ricard (2005)
    and Fournier–Laurençot (CMP 256 (2005) 589–609) [R1].
  - I did not check that these cover the singular kernel (i) (⚠️).
  - PR #90's statement asserts ∃! (existence *and* uniqueness), so it relies on existence too.

## 2. State of the art (verified)

- ✅ **Constant kernel K ≡ 2.** The profile is unique: φ = (w²/ϱ)e^{−wx/ϱ}. The proof goes through the Bernstein
  transform, which solves an explicit ODE (Menon–Pego 2004, cited in [R1]).
- ✅ **Near-constant kernels, homogeneity 0** (Niethammer & Velázquez, J. Stat. Phys. 157 (2014) 158–181,
  arXiv:1309.4621) [R2].
  - Assumption: −ε ≤ K − 2 ≤ ε((x/y)^α + (y/x)^α), α ∈ [0, 1).
  - Result: uniqueness for small ε, "the first such uniqueness result for kernels that are not solvable".
  - The proof had a gap. The revised proof (Niethammer, Throm & Velázquez, arXiv:1510.03361; J. Stat. Phys. 164
    (2016) 399–409 per [R1]'s bibliography) [R3] needs α ∈ [0, 1/2), an analytic extension of K to ℂ \ (−∞, 0], and
    prescribed asymptotics at the origin.
- ✅ **Throm**:
  - arXiv:1902.10000 [R4] gives uniqueness and stability in weighted L¹ for possibly unbounded perturbations of the
    constant kernel, with weaker assumptions than [R3].
  - Mem. Amer. Math. Soc. 271 (2021), no. 1328, doi:10.1090/memo/1328 (arXiv:1704.01949) [R5] gives uniqueness of
    **fat-tailed** (infinite-mass) profiles for K = 2 + εW. Its introduction says: "to our knowledge only coagulation
    kernel for which uniqueness … has been established completely is the perturbation of the constant kernel", apart
    from the diagonal kernel.
  - The AMS landing page could not be opened (HTTP 403). The phrase "still essentially open", quoted in the problem
    file, is therefore not confirmed by me (⚠️); [R5]'s introduction says the same in other words.
- ✅ **Cañizo & Throm**, arXiv:1910.08015 [R6]: for K = 2 + εW with W bounded and of homogeneity 0 and ε small,
  solutions converge exponentially (in self-similar variables) to a unique profile. This is the first full proof of
  the scaling hypothesis for a non-solvable family. Published in J. Differential Equations 270 (2021) 285–342,
  doi:10.1016/j.jde.2020.07.036 (confirmed via Crossref by the second agent).
- ✅ **Laurençot 2018** (arXiv:1801.08308; J. Stat. Phys., doi:10.1007/s10955-018-2018-9) [R1]: uniqueness of
  mass-conserving profiles for K = 2(xx*)^{−α}, every α > 0, using the specific structure of this product kernel.
- ✅ **Cañizo & Mischler** (Rev. Mat. Iberoam. 27 (2011); page numbers differ between citations: 803–839 in [R1]):
  partial uniqueness for K = x^a y^b + x^b y^a. Profiles agree if the moments of order 1 and λ (when a = 0), or
  1, a, b plus the small-size behaviour (when a < 0), are prescribed. As [R5] notes, these moments are not known to
  be the same across profiles [R1, R5].
- ✅ **Ferreira, Lukkarinen, Nota & Velázquez**, Pure Appl. Anal. 6(3) (2024) 731–764 (arXiv:2203.08076) [R7]:
  - Multicomponent localisation. This gives uniqueness and global stability of finite-mass profiles for kernels that
    are constant along rays of composition space.
  - They write that "except for particular kernels such as the constant kernel or kernels that are 'close' to
    constant, in general there are no uniqueness results for self-similar solutions available". This confirms the
    problem file's quote.
- ⚠️ No 2023–2026 result was found that settles (i) or (ii): extended web search, Dec 2026.

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | Ph. Laurençot | Uniqueness of mass-conserving self-similar solutions to Smoluchowski's coagulation equation with inverse power law kernels | 2018 | J. Stat. Phys. 171(3):484–492, doi:10.1007/s10955-018-2018-9 | https://arxiv.org/abs/1801.08308 | abstract (K = 2(xx*)^{−α}, α > 0); profile eq. (7); survey of uniqueness results; bibliography |
| R2 | B. Niethammer, J. J. L. Velázquez | Uniqueness of self-similar solutions to Smoluchowski's coagulation equations for kernels that are close to constant | 2014 | J. Stat. Phys. 157:158–181, doi:10.1007/s10955-014-1070-3 | https://arxiv.org/abs/1309.4621 | kernel class, small ε, "first such uniqueness result" |
| R3 | B. Niethammer, S. Throm, J. J. L. Velázquez | A revised proof of uniqueness of self-similar profiles … for kernels close to constant | 2015/2016 | J. Stat. Phys. 164(2):399–409, doi:10.1007/s10955-016-1553-5 (Crossref; published title "A Uniqueness Result for Self-Similar Profiles to Smoluchowski's Coagulation Equation Revisited") | https://arxiv.org/abs/1510.03361 | α ∈ [0, 1/2), analyticity, prescribed asymptotics at 0 |
| R4 | S. Throm | Stability and uniqueness of self-similar profiles in L¹ spaces for perturbations of the constant kernel | 2019 | arXiv | https://arxiv.org/abs/1902.10000 | abstract: weakens the assumptions of R3 |
| R5 | S. Throm | Uniqueness of fat-tailed self-similar profiles to Smoluchowski's coagulation equation for a perturbation of the constant kernel | 2021 | Mem. AMS 271, no. 1328, doi:10.1090/memo/1328 | https://arxiv.org/abs/1704.01949 | intro §1.4: survey of existence/uniqueness; only near-constant (and diagonal) kernels |
| R6 | J. A. Cañizo, S. Throm | The scaling hypothesis for Smoluchowski's coagulation equation with bounded perturbations of the constant kernel | 2019 (arXiv) / 2021 | J. Differ. Equ. 270 (2021) 285–342, doi:10.1016/j.jde.2020.07.036 | https://arxiv.org/abs/1910.08015 | abstract |
| R7 | M. A. Ferreira, J. Lukkarinen, A. Nota, J. J. L. Velázquez | Asymptotic localization in multicomponent mass conserving coagulation equations | 2024 | Pure Appl. Anal. 6(3):731–764, doi:10.2140/paa.2024.6.731 | https://arxiv.org/abs/2203.08076 | abstract and the "in general there are no uniqueness results" sentence (p. 5) |

## 4. Methods tried in the literature, and why they stall

- **Laplace/Bernstein transform.** It is exact for solvable kernels. For kernels close to constant it is used
  perturbatively: a contraction in a weak-measure or weighted norm around the exponential profile [R2–R4].
  - It needs ε small, and in [R3] an exponent < 1/2 so that the perturbation (x/y)^α is controlled near the diagonal
    and at 0.
  - Kernel (i) is exactly at the endpoint 1/2 with ε = 1.
- **Structure-specific tricks.**
  - Laurençot [R1] uses the product form 2(xx*)^{−α}: the loss term factorises as φ(x)x^{−α}M_{−α}. The argument is
    tied to negative exponents (singular small-size behaviour).
  - For (xy)^α with α > 0, the loss term is 2x^αφ(x)M_α and similar algebra might apply. The obstacle is moment
    control at large sizes (my assessment, ⚠️ not from a source).
- **Prescribed-moment uniqueness** (Cañizo–Mischler): uniqueness holds if certain moments are known. This reduces
  the problem to proving that all profiles share these moments, which is open [R5].
- **Linearised stability / spectral gap** (Cañizo–Throm [R6]): perturbative around the constant kernel.
- **Computer-assisted proofs**: the problem file suggests Newton–Kantorovich at a numerical profile. That gives only
  *local* uniqueness, i.e. no second profile in a ball, which is a partial result. Global uniqueness would also need
  a priori bounds confining every profile to the ball. No such CAP was found in the literature.

## 5. Computations, software, code, OEIS

- No dedicated public code for profiles was found and checked.
- Numerical profiles can be computed by time-stepping the rescaled equation (finite-volume, log grid) or by
  fixed-point iteration on (7) with mass normalisation.
- Kernel (i) is singular at 0 (K ~ (x/y)^{1/2} for y ≪ x), so the loss integral needs M_{−1/2}(φ) < ∞. Profiles have
  power-law behaviour at small x that must be resolved; [R1, R5] cite the regularity and local-behaviour results.
- Lean/Mathlib has Lebesgue integration on (0, ∞) and Laplace-type integrals, but no theory of this equation.
- OEIS: not applicable.

## 6. History on Left to Solve

- **Merged**: none.
- **Open statement PRs** (CI route + check success, awaiting maintainer review):
  - **#42** (theopavlove).
    - States uniqueness (a.e.) of mass-M profiles for **all** α, β in the full class. That is the general open
      problem, far beyond the "first target".
    - Profile equation as written: 2φ + xφ' = −(1 − λ)·coag(φ). I checked by differentiating the ansatz that this
      equals Laurençot's (7) with w = 1/(1 − λ).
    - Profiles need only x·φ integrable plus a.e. integrability of the gain and loss terms. That is weaker than
      [R1]'s class, so the statement may be harder (more candidate "profiles") or even false for pathological
      functions. A reviewer should check this.
  - **#90** (gabriellignelli).
    - States ∃! profile with M₁ = ϱ, for every w, ϱ > 0, for kernel (i) only. Profiles are C¹ on (0, ∞) and in all
      L¹(x^m dx), following [R1].
    - This includes **existence**, which is not proved in the sources I checked for this kernel (§1).
    - It also requires all moments, including negative ones, to be finite. That may exclude genuine profiles if they
      behave like a power at 0 (⚠️ check against Cañizo–Mischler's small-size asymptotics).
  - The two PRs **duplicate each other but state different theorems**. A maintainer must choose one, or merge both
    as separate targets.
- **Closed**: none.

## 7. Suggested first steps for an agent

1. **Formalizer/Reviewer.** Compare #42 and #90 against [R1] eq. (7). Recommend a uniqueness-only statement for kernel
   (i) or (ii), with the solution class of [R1]: nonnegative, M₁ = ϱ, enough moments for the integrals to make sense.
   Existence should be a separate statement.
2. **Scout.** Read [R3] §1–2 and [R4] to see exactly where α < 1/2 and small ε enter. Determine whether a
   non-perturbative version holds for the specific kernel (i), using its structure K = (x/y)^{1/2} + (y/x)^{1/2}.
   - The loss term is φ(x)(x^{1/2}M_{−1/2} + x^{−1/2}M_{1/2}).
   - In Bernstein-transform variables the equation couples φ̂ with the transforms of x^{±1/2}φ.
3. **For (ii) K = 2(xy)^α, α ∈ (0, 1/2)**: try to adapt Laurençot's argument [R1] (written for negative exponents)
   to positive α. Identify the step that uses α < 0.
4. **Computational partial result.** Compute the profile for kernel (i) with high accuracy, then certify invertibility
   of the linearisation in interval arithmetic in a weighted space (Newton–Kantorovich). Label it clearly as local
   uniqueness. It cannot be submitted as a full solution under the `lean` contract.

## 8. Pitfalls

- The contract is **lean**. No merged statement exists, so nothing can be accepted until a maintainer merges one.
  The verify_note's computer-assisted route is explicitly a *partial* result.
- "Unique" means unique given w and the mass (the scaling φ ↦ a²φ(a·)-type symmetry links profiles across
  normalisations). Be precise about which normalisation is fixed.
- Kernel (i) is singular: K(x, y) → ∞ as y → 0 for fixed x. Moments of negative order must be finite for the loss
  term, so the solution class matters.
- Fat-tailed (infinite-mass) profiles also exist for λ < 1 kernels [R5]. "Mass-conserving" in the problem excludes
  them; a statement must too.
- Results for "kernels close to constant" do not cover kernel (i): ε = 1 there, and the exponent 1/2 is excluded in
  [R3].

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it.

## Verification (second agent, 2026-12-12)
- References re-opened: 7 of 7 confirmed. arXiv API for all seven (titles, authors, DOIs, journal refs); Crossref for the R1, R3, R5 and R6 journal data; PDFs for R1, R3, R5 and R7.
  - R1: profile eq. (7), the explicit profile (w²/ϱ)e^{−wx/ϱ}, and the Cañizo–Mischler citation as Rev. Mat. Iberoam. 27 (2011) 803–839. Crossref confirms 27(3) 803–839.
  - R3: the condition α ∈ [0, 1/2) and the analytic-extension assumption.
  - R5: "to our knowledge only coagulation kernel for which uniqueness …", and the diagonal kernel.
  - R7: the "in general there are no uniqueness results" sentence.
- Corrections: the R6 journal data (JDE 270 (2021) 285–342) is now confirmed, so the ⚠️ is removed. Added the R1 volume and pages, and the R3 published title and DOI.
- Numeric claims spot-checked: the exponent restriction < 1/2 in R3 (so kernel (i), at exponent 1/2 with ε = 1, is outside it); the R7 journal ref PAA 6 (2024) 731–764.
- Remaining unverified: the AMS landing-page wording "still essentially open"; existence results for the singular kernel (i); the reviewer remarks on PR #42 and PR #90 statements (the PR digest confirms only titles and the CI states: check success for both).
