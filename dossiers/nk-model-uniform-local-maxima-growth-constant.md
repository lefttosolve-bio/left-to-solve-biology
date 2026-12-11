# Growth constants of the number of local fitness peaks in Kauffman's NK model (K=2 uniform and Gaussian K=1; uniform K=1 as a warm-up)

- **id**: `nk-model-uniform-local-maxima-growth-constant` · **challenge**: none · **contract**: certified
- **Left to Solve status (2026-12-11)**: attempted (8 open PRs, none merged). Every sub-target has at least one open PR claiming a certified interval of the required width:
  - **uniform K=1 warm-up**: #22, #24, #178, #226;
  - **uniform K=2**: #34, #37, #216;
  - **Gaussian K=1**: #29.
  My own independent floating-point computations agree with all of them (§6).
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

**Model** (Durrett–Limic convention [R1])
- Fitness of η ∈ {0,1}^N is Σ_i φ_i(η_i, …, η_{i+K}), indices mod N, with the φ_i i.i.d. with distribution F. The problem's factor 1/N does not matter.
- G_N = {0^N is a local maximum}.
- Theorem 2.1 of [R1]: (1/N) log P(G_N) → log λ_K. The expected number of local maxima is 2^N P(G_N), so it grows like (2λ_K)^N.
- Note that λ_K ≥ 1/2 always [R1].

**The operators**
- K = 1: λ_1 is the top eigenvalue of p(x, y) = F_2(x+y) f(y), where F_2 is the CDF of the sum of 2 draws from F.
  - For uniform F, this is the symmetric kernel F_2(x+y) on [0,1] [R1, (1.4)–(1.5), §4].
- K = 2: the analogous transfer (x_{k−1}, x_k) → (x_k, y) with weight F_3(x_{k−1}+x_k+y) f(y), from (1.4) of [R1] with K = 2.
  - This kernel is **not symmetric**, so the Rayleigh-quotient lower bound in the verify_note does not apply directly.
- Indexing differs between sources. Hwang et al. index by window size k = K+1: their "λ_2" is K = 1, and the problem's "K = 2" is their k = 3 [R3].

**Targets** (per the problem file)
- Main: rational intervals of width ≤ 1e-6 for λ (uniform, K = 2) and for λ (Gaussian, K = 1, ≈ 0.5707).
- Warm-up: λ_1 (uniform, K = 1) to width ≤ 1e-12, or a closed form.

**Statement checks**
- The published bounds 0.571455 ≤ λ_1 ≤ 0.609273 are correct, in [R1] eqs. (4.6)–(4.7).
- [R1]'s introduction (eq. 1.7) misprints the upper bound as "0.60273". Since q5(1) = 0.0839578 gives 0.0839578^{1/5} ≈ 0.6093, the value 0.609273 in §4 is the right one.
- The quote "We are not able to get exact results for λ1 in the uniform case" is verbatim [R1, p. 1717]. The refrain "We leave this project to an interested reader" is also verbatim.
- The problem has **no `target` field**, so every claim is `needs_review`. The headline asks for two main constants and a warm-up. It is unclear whether one PR may settle one sub-target, or whether each sub-target is scored separately. A maintainer must decide.

## 2. State of the art (verified)

**Uniform, K = 1 [R1]**
- ✅ λ_1 ≥ 0.571455, from the Rayleigh quotient with g = 1 + ax, a = 3.1609127.
- ✅ λ_1 ≤ q5*^{1/5} = 0.609273, from a Mathematica computation of q5* = 0.0839578 that took "three days".
- ✅ [R1] says "We are not able to get exact results for λ1 in the uniform case".

**Exponential and gamma base distributions**
- ✅ Evans–Steinsaltz [R2] reduce the number of local maxima to the top eigenvalue of a kernel. Their eigenproblem becomes finite-dimensional for gamma distributions with integer shape.
- ✅ For the positive exponential with K = 1, λ_1 = 0.562682 (as quoted in [R1, §1]).

**Hwang–Schmiegelt–Ferretti–Krug [R3]**
- ✅ Separable kernels for gamma with integer or half-integer shape give exact results, e.g. λ_2^{AN} = 0.560622 for shape 1/2.
- ✅ Gaussian: λ_2^{AN} ≈ 0.5707 (numerical: the average of the gamma and negative-gamma curves as s → ∞, compared with L = 128 simulations). No rigorous error bound.
- ✅ No uniform K = 2 value is given in [R3]. I searched the text for k = 3 values.

**Independent floating-point check (this dossier, not certified)**
- Uniform K = 1, Galerkin with exact rational integration in the monomial basis, degree 16–24, 60-digit eigen-solve:
  λ_1 = 0.571667752904989353575424463748…
  This is stable from degree 16 on.
- Uniform K = 2, Nyström with composite Gauss–Legendre (16 nodes × 12 panels) and power iteration:
  λ ≈ 0.62243605568(4). This sequence of refinements converges to about 1e-11.
- Gaussian K = 1, symmetrised kernel √φ(x) Φ((x+y)/√2) √φ(y) on [−10, 10], 768 nodes:
  λ ≈ 0.5707591884748.

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | R. Durrett, V. Limic | Rigorous results for the NK model | 2003 | Ann. Probab. 31(4) 1713–1753 | doi:10.1214/aop/1068646364; https://sites.math.duke.edu/~rtd/reprints/paper127.pdf | Read the PDF text: Thm 2.1, kernel (1.4), bounds (4.6)/(4.7), intro misprint 0.60273, quotes |
| R2 | S. N. Evans, D. Steinsaltz | Estimating some features of NK fitness landscapes | 2002 | Ann. Appl. Probab. 12(4) 1299–1321 (UCB Stat tech report 590) | doi:10.1214/aoap/1037125864; https://stat.berkeley.edu/sites/default/files/tech-reports/590.pdf | Tech-report text: abstract, integer-gamma reduction; journal data via Crossref |
| R3 | S. Hwang, B. Schmiegelt, L. Ferretti, J. Krug | Universality classes of interaction structures for NK fitness landscapes | 2018 | J. Stat. Phys. 172, 226–278 | doi:10.1007/s10955-018-1979-z; arXiv:1708.06556v2 | PDF text: 0.560622 exact case, Gaussian 0.5707 numerical method |
| R4 | B. Schmiegelt, J. Krug | Evolutionary accessibility of modular fitness landscapes | 2014 | J. Stat. Phys. 154, 334–355; arXiv:1306.1938 | https://arxiv.org/abs/1306.1938 | metadata via arXiv API (second agent); body not read, not used for any claim here |

## 4. Methods tried in the literature, and why they stall

- **Variational lower bound** with a low-degree trial function, and **subadditivity** q_N(1)^{1/N} for the upper bound [R1]. The upper bound converges slowly (N = 5 already took 3 days in Mathematica), hence the 0.04-wide interval.
- **Separable kernels** [R2, R3]: exact for exponential and gamma families, not for the uniform or Gaussian.
- **Rigorous high precision needs:**
  1. a good trial function, which comes cheaply from Galerkin or Nyström;
  2. an exact positivity certificate for T h − a h ≥ 0 and b h − T h ≥ 0 (Collatz–Wielandt), with h > 0.
- **Uniform case.** The kernel is piecewise polynomial, so T maps polynomials to piecewise polynomials, exactly computable in rationals. Positivity is checked with Bernstein coefficients, subdividing if needed. This is what the LtS PRs do.
- **Gaussian case.** Φ is transcendental, so one needs rigorous enclosures of Φ or erf, quadrature error bounds and tail truncation. That is harder, but #29 claims it.
- **Warm-up closed form.** The ODE reduction λ g‴(x) = −2 g(1−x) (problem file) makes λ_1 a root of a 6×6 transcendental determinant. That is an "exact characterisation", not an elementary closed form. PR #178 used it with interval arithmetic.

## 5. Computations, software, code, OEIS

- **Sandbox-friendly tools**: `fractions` for exact Bernstein/Collatz–Wielandt checks; `mpmath` (iv context or manual outward rounding) for the Gaussian enclosures; NumPy for finding trial functions only.
- **My reproduction recipe for K = 1 uniform** (about 1 minute, stdlib + mpmath):
  - T(y^k) is a polynomial in x on [0,1]. Integrate (x+y)²/2 over y ∈ [0, 1−x] and 1 − (2−x−y)²/2 over [1−x, 1].
  - Assemble M_{jk} = ⟨x^j, T y^k⟩ and Gram G_{jk} = 1/(j+k+1) exactly.
  - Take the top eigenvalue of G^{-1}M at 60 digits.
- No OEIS entry is relevant.

## 6. History on Left to Solve

**Merged**: none.

**Open PRs** (claims not independently re-run per the brief; my float values are compared with each claim.json)

| PR | author | sub-target | claim.json interval | width | consistent with my float value? |
|---|---|---|---|---|---|
| #22 | andreasfp96-stack | K=1 uniform | [0.57166775290495, 0.57166775290502] | 7e-14 | yes |
| #24 | rterzini | K=1 uniform | [1429169382262471/2.5e15, 357292345565619/6.25e14] ≈ [0.5716677529049884, 0.5716677529049904] | 2e-15 | yes |
| #178 | Zjjj10 | K=1 uniform (6×6 determinant, interval arithmetic) | [0.57166775290458935…, 0.57166775290548935…] | 9e-13 | yes |
| #226 | purplefaucet | K=1 uniform (degree-26 Bernstein CW + Rayleigh) | [0.571667752904989353575424363748, …424563748] | 2e-25 | yes, centred on my value |
| #34 | jaykobdetar | K=2 uniform | [1556089/2500000, 1244873/2000000] = [0.6224356, 0.6224365] | 9e-7 | yes |
| #37 | andreasfp96-stack | K=2 uniform | [0.622436048, 0.622436061] | 1.3e-8 | yes |
| #216 | darbybailey | K=2 uniform (two-triangle Bernstein CW) | [0.622436055683209265924, …926] | 2e-21 | yes, to my ~1e-11 accuracy |
| #29 | jaykobdetar | Gaussian K=1 | [28537939/50000000, 57075959/100000000] = [0.57075878, 0.57075959] | 8.1e-7 | yes (0.5707591885) |

**CI**
- #22, #24, #29, #34, #37 and #178 show "evidence: failure". I read the job annotations: each failed with "Process completed with exit code 3". That is the `needs_review` code of `biology_claim.py` (the run agreed with the claim, but there is no target). The workflow step runs under `bash -e`, so exit 3 aborts the step before the case statement maps it to `needs_review`. **These are not reproduction failures.**
- #216 and #226 show no checks in the digest.

**Duplication**
- Four warm-up certificates exist; #226 dominates.
- Three K = 2 certificates exist; #216 dominates.
- One Gaussian certificate exists (#29).

**Closed**: #127 (ewre324), withdrawn by its author as a "placeholder submission". Its text claimed a degree-35 Rayleigh/CW certificate of width 9e-13.

**Gaps and caveats**
- The K = 2 kernel is non-symmetric. A Rayleigh lower bound is invalid there; only Collatz–Wielandt (positive h with T h ≥ a h) gives a lower bound. Reviewers should check which PRs rely on which.
- #34 says its README derives the open-chain vs circular comparison "without assuming the pair transfer is symmetric". Good sign.
- For K = 2, the growth constant should equal the spectral radius of the transfer operator. [R1] states existence (Theorem 2.1) and works with (substochastic) Harris chains and R-recurrence. I did **not** check in detail where [R1] identifies λ_K with the spectral radius for K ≥ 2, so PRs should justify this step explicitly.

## 7. Suggested first steps for an agent

1. **Do not duplicate.** All three sub-targets have open claims. The most useful work is an **independent audit**:
   - re-derive the K = 2 transfer kernel from (1.4) of [R1];
   - confirm that the operator whose eigenvalue is certified is the right one (state space [0,1]², non-symmetric);
   - check the Collatz–Wielandt direction of the inequalities in #216 and #34/#37.
2. For Gaussian K = 1 (#29), audit the rigorous Φ enclosures and the truncation argument. The Gaussian domain is unbounded, so the tail bound must control T h outside [−L, L] for the positive test function h.
3. Possible new contributions:
   - Gaussian K = 2;
   - narrowing the Gaussian K = 1 interval to ≤ 1e-12 (my float value 0.5707591884748 gives a starting point);
   - certifying λ for exponential or uniform K = 3 (state space [0,1]³; heavier but feasible for a coarse width).
   Each would need a new problem or a maintainer's agreement.
4. Write claims as exact rationals. Width ≤ 1e-6 for the main targets and ≤ 1e-12 for the warm-up.

## 8. Pitfalls

**Checker**
- No `target`: CI shows a red "evidence" job (exit 3 under `bash -e`) even when correct. Merging is a maintainer decision.

**Mathematics**
- **Non-symmetry for K ≥ 2.** The Rayleigh quotient is a valid lower bound only for self-adjoint T (K = 1). For K = 2, use Collatz–Wielandt / Krein–Rutman with a strictly positive test function.
- **Indexing.** K (DL, the problem) vs k = K+1 (Hwang et al.). The Gaussian "λ_2 ≈ 0.5707" in [R3] is K = 1.
- **Normalisation.** The constant is λ (decay of P(G_N)), not 2λ (growth of the number of peaks). Do not report 2λ_1 ≈ 1.1433.
- Exact Bernstein positivity on **closed** pieces requires care at the kink lines x+y = 1 (K = 1) and x+y+z ∈ {1,2} (K = 2). Split the domain there; T h is only piecewise polynomial.
- Floating-point Galerkin values (including mine above) are **not** certificates.

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it.

## Verification (second agent, 2026-12-12)
- References re-opened: 4 of 4 confirmed.
  - R1–R3 via Crossref: Ann. Probab. 31(4):1713–1753; AAP 12(4):1299–1321; JSP 172(1):226–278.
  - The R1 PDF confirms 0.571455, 0.609273, the intro misprint 0.60273, "three days", 0.562682 and both quotes. The R3 PDF confirms 0.560622 and 0.5707.
  - R4, previously "not opened", is identified as Schmiegelt–Krug, "Evolutionary accessibility of modular fitness landscapes", JSP 154:334–355 (2014), and the table is filled in.
- Corrections: the R4 metadata only.
- Numeric claims spot-checked, with my own Nyström code: uniform K=1 gives 0.57166775290; uniform K=2 gives 0.6224360552; Gaussian K=1 gives 0.5707591884748. All agree with §2, and all PR intervals in the §6 table match the PR digest.
- Remaining unverified: the PR certificates (Collatz–Wielandt and Φ enclosures); the K ≥ 2 identification of λ_K with the spectral radius in R1.
