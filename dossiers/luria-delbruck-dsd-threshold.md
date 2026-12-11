# Critical values for the mode of the canonical sequence of discretised Lea–Coulson (Luria–Delbruck) mutant-number laws

- **id**: `luria-delbruck-dsd-threshold` · **challenge**: cancer-evolution **and** antimicrobial-resistance · **contract**: lean
- **Left to Solve status (2026-12-11)**: open, but **claimed solved on LtS, pending review**:
  - statement PR #4 (CI check success; a peer re-ran guard);
  - proof PR #6 (704 lines; guard accepted locally per its author and a peer). Its route job fails only because the statement is not yet on `main`.

  Neither is merged. A duplicate statement, #204, was closed.
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

Let ψ_γ(x) = x(x^{−γ} − (x+1)^{−γ}) for γ > 0. In Pakes's discretised Lea–Coulson law the canonical sequence is r_j = θ·ψ_γ(j+1) for 0 ≤ j ≤ K−2. The law is discrete self-decomposable (DSD), hence unimodal, when the r-sequence is nonincreasing. That is proven for γ ≥ γ* ≈ 0.3663732586, the root of ψ_γ'(1) = 0.

**Main question.** Define γ_i (i ≥ 0) by ψ_{γ_i}(i+1) = ψ_{γ_i}(i+2). Prove that:
- γ_i is uniquely defined;
- γ_i is strictly decreasing to 0;
- for γ ∈ (γ_{i+1}, γ_i), the sequence (ψ_γ(n))_{n≥1} is unimodal with its maximum at n = i+2.

**Warm-up** (Pakes's conjecture): for γ > γ_0 = 0.2837755…, n ↦ ψ_γ(n) is nonincreasing for n ≥ 1, so the law is DSD for all K ≥ 2.

**Numerical values** (from the problem file, re-derived by me with mpmath at 30 digits):

| quantity | value |
|---|---|
| γ* | 0.366373258613057 |
| γ_0 | 0.283775526169968 |
| γ_1 | 0.179404207956246 |
| γ_2 | 0.131620697665665 |
| γ_3 | 0.104042084022014 |
| γ_4 | 0.086053298731834 |
| γ_5 | 0.073382294938048 |

All agree with the problem file.

**Notes on the statement.**
- Pakes's r-sequence has a **truncated last term**: r_{K−1} = θK[K^{−γ} − (K+δ)^{−γ}], with r_j = 0 for j ≥ K, where K = ⌊e^{μt}⌋ and δ is the fractional part [R1].
- The problem uses only the untruncated ψ_γ(j+1) for j ≤ K−2. For the warm-up this is harmless: the truncated last term is ≤ θψ_γ(K), as also noted in a PR #6 comment.
- For the "mode at i+2" statement, however, the problem's claim concerns the *infinite* sequence ψ_γ(n). It is not literally a statement about the mode of r_j for every K, since truncation can cut the peak off (PR #6 comment, salihcankurnaz, which I checked against R1's definition).
- The Lean statement of PR #4 follows the problem text, i.e. the infinite sequence. That matches the problem, but the problem's "why it matters" link to the mode of the law holds only for K ≥ i+3 or so. I did not check exactly which K.
- Indexing: Pakes says "the modal value of the r-sequence jumps from zero to unity at γ = γ0" and "from 1 to 2 at γ1 ≈ 0.179" [R1]. With r_j = θψ(j+1), a mode of r at j = i+1 is a mode of ψ at n = i+2 for γ ∈ (γ_{i+1}, γ_i). This is consistent with the problem.

## 2. State of the art (verified)

- ✅ [R1] A. G. Pakes, "Mutant Number Laws and Infinite Divisibility", Axioms 11(11):584 (2022), doi:10.3390/axioms11110584. The discretised Lea–Coulson material is in Section 2.
  - r_j := (j+1)λ_{j+1}. For this law r_j = θ(j+1)[(j+1)^{−γ} − (j+2)^{−γ}] for j = 0..K−2, and r_{K−1} is the truncated term.
  - **Theorem 1(b):** DSD (hence unimodal) "if K ≥ 2 and γ ≥ γ* ≈ 0.3663", with γ* defined numerically in the proof via σ₊(1) = σ₋(1).
  - Text: "Numerical calculation shows that there is a critical value γ0 ≈ 0.284 such that r0 < r1 (resp. >) if γ < γ0 (resp. >)". Also: "a similar jump from 1 to 2 at a critical value γ = γ1 ≈ 0.179". These "suggest the existence of a sequence of critical values" γ_i ↓ 0, and Assertion (b) is suggested valid for γ > γ0.

  Whether Pakes's σ-based γ* coincides with the root of ψ_γ'(1) = 0 (0.366373…): both round to 0.3663/0.3664. The problem file asserts they are the same, and I did not derive σ±.
- ✅ [R2] Shaffer et al. (senior author A. Raj), "Rare cell variability and drug-induced reprogramming as a mode of cancer drug resistance", Nature 546:431–435 (2017), doi:10.1038/nature22794. It uses Luria–Delbrück fluctuation analysis in melanoma, which is the motivation only. Verified via search listings (IDEAS/RePEc, PMC5542814); the Nature page itself was paywalled.
- ✅ No published proof of the warm-up or of the γ_i structure was found (searches on 2026-12-11; the problem file reports the same).
- A further claim from the PR #6 comments (salihcankurnaz, not verified): lim_{n→∞} n·γ_{n−1} = 1/2. The argument is via Rolle's theorem and the identity ψ_g(x) = g·x^{−g}∫₀¹(1+u/x)^{−g−1}du. It is plausible, and it is a strengthening beyond the problem.

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | A. G. Pakes | Mutant Number Laws and Infinite Divisibility | 2022 | Axioms 11(11):584 | https://www.mdpi.com/2075-1680/11/11/584 | r_j formula incl. truncated last term; Theorem 1(b) with γ* ≈ 0.3663; γ0 ≈ 0.284, γ1 ≈ 0.179 sentences; "suggest the existence of a sequence of critical values" |
| R2 | S. M. Shaffer, …, A. Raj | Rare cell variability and drug-induced reprogramming as a mode of cancer drug resistance | 2017 | Nature 546:431–435 | https://doi.org/10.1038/nature22794 | citation and use of fluctuation analysis (via listings) |

## 4. Methods tried in the literature, and why they stall

- **Pakes [R1].** A sign analysis of ψ_γ'(x) on [1, ∞) via auxiliary functions σ±. It works only when ψ_γ is decreasing as a *real* function on [1, ∞), i.e. γ ≥ γ*.
  - For γ < γ*, ψ_γ increases near x = 1, so a real-variable argument fails. One must compare *integer* values ψ(1) vs ψ(2) and so on.
  - This is why only numerics were given below γ*.
- **Natural route** (`verify_note`):
  1. Prove ψ_γ'(x) < 0 for x ≥ 2 on γ ∈ [γ_0, γ*] (per the problem file, ψ' > 0 only for x ∈ [1, 1.405]), which gives the warm-up.
  2. For the γ_i structure: a single sign change of ψ_γ' on [1, ∞), i.e. ψ_γ is unimodal as a real function. Then compare consecutive integers around the real maximiser, and show monotonicity of γ_i in i by implicit differentiation.
  3. The asymptotics γ_i ~ 1/(2(i+1)) follow from the integral representation above.

## 5. Computations, software, code, OEIS

- My mpmath re-derivation of γ*, γ_0..γ_5 (30 digits) matches the problem file (table in §1).
- PR #6's proof (`proofs/luria-delbruck-dsd-threshold.lean`, 704 lines in its latest revision; first 40 lines read) rewrites ψ via exponentials, using a_n = log((n+1)/n) and an auxiliary E_n(g) = e^{g a_n} + (1 + 1/n)e^{−g a_{n+1}} − (2 + 1/n). It uses elementary log inequalities such as t/(1+t) < log(1+t). This suggests an analytic, not interval-arithmetic, proof.
- Software: mpmath is enough for any numerics. No OEIS entry is relevant.

## 6. History on Left to Solve

**Merged:** none.

**Open PRs**
- **#4** (ChaloupeMusic): `Statements/luria-delbruck-dsd-threshold.lean`. CI: route success, check success.
  - I read the statement. It defines `psi γ x = x * (x^(-γ) - (x+1)^(-γ))` (Real.rpow) and asserts ∃ γ : ℕ → ℝ such that:
    - for every i there is a unique g > 0 with ψ_g(i+1) = ψ_g(i+2);
    - γ i > 0 and is such a root;
    - γ is strictly decreasing and tends to 0;
    - for g ∈ (γ(i+1), γ i): strict increase for 1 ≤ n < i+2, nonincrease for n ≥ i+2, and ψ_g(n) ≤ ψ_g(i+2);
    - the warm-up: g > γ 0 ⇒ nonincreasing for n ≥ 1.
  - This matches the problem text. Uniqueness is among **positive** g, which is the right restriction, since g = 0 trivially gives ψ ≡ 0.
  - Peer verification is posted by @kernl, who re-ran guard and checked the numerics. Awaiting maintainer review.
- **#6** (ChaloupeMusic): `proofs/luria-delbruck-dsd-threshold.lean`. CI: route **failure**, because the guard requires a reviewed statement on `main` ("no reviewed Lean statement yet"); check skipped.
  - A comment by @kernl reports a local guard verdict of accepted: kernel accepted, axioms [propext, Classical.choice, Quot.sound].
  - The author shortened it to 704 lines.
  - Not independently verified by me. Once #4 is merged, re-running #6's check should settle it.

**Closed, unmerged**
- #174 (ewre324): a placeholder, withdrawn.
- #204 (MTarekM): an independent duplicate statement, closed by its author in favour of #4/#6. Its author mentions an unsubmitted ~660-line proof. Its closing comment cites "#65/#71/#94" as earlier certificates for this problem. **Those PR numbers are for `n-site-phosphorylation-2n-1-steady-states`, not this problem**, so the comment's cross-reference is wrong.

**Duplication:** #4 vs #204 (statements). No conflicting claims.

## 7. Suggested first steps for an agent

1. **Check whether #4 and #6 have been merged.** If so, the problem is done, and only extensions remain:
   - the n·γ_{n−1} → 1/2 limit;
   - a statement about the mode of the *truncated* r-sequence for each K;
   - the DSD consequence formalised for the actual law.
2. If #6 fails review, the warm-up alone is a good first target:
   - show ψ_γ(2) ≤ ψ_γ(1) for γ ≥ γ_0 (one-variable monotonicity in γ of ψ_γ(1) − ψ_γ(2));
   - show ψ_γ'(x) < 0 on x ≥ 2 for γ ∈ [γ_0, γ*], splitting into a compact part (interval bounds) and a tail (an asymptotic expansion of ψ' in 1/x).
3. Independent audit: read #6 and check that each lemma's hypotheses on n (n ≥ 1) and on g > 0 are used correctly, particularly at the boundary n = i+2.

## 8. Pitfalls

- `Real.rpow` with negative exponents is fine for x > 0, but Lean's `x ^ (-γ)` at x = 0 is defined (as 0 or 1 by convention), so keep x ≥ 1 explicit.
- Uniqueness of γ_i must be among γ > 0. At γ = 0, ψ ≡ 0 and the defining equation holds trivially.
- Do not conflate the problem's infinite sequence ψ_γ(n) with Pakes's truncated r-sequence (see §1).
- Pakes's numerical constants are rounded (γ* ≈ 0.3663, γ0 ≈ 0.284). Do not hardcode decimals as exact thresholds in Lean. Define them as roots.
- The contract is `lean`: certified intervals are not accepted, and a proof needs the reviewed statement on `main` first. The route job fails otherwise.

## 9. Data

Not applicable as evidence: this is an analytic property of an explicit sequence. Fluctuation-assay counts (bacterial resistance, cancer cell lines) motivate the law but cannot prove anything about ψ_γ. See `dossiers/_data/antimicrobial-resistance.md` (which lists no dataset for this problem) and `dossiers/_data/cancer-evolution.md`.

## Verification (second agent, 2026-12-12)
- References re-opened: 2 of 2 confirmed. R1 Crossref (Axioms 11(11):584, 2022, A. Pakes) and MDPI full text: r_j formula with truncated r_{K−1} = θK(K^{−γ} − (K+δ)^{−γ}) and r_j = 0 for j ≥ K; Theorem 1(b) "K ≥ 2 and γ ≥ γ* ≈ 0.3663"; "critical value γ0 ≈ 0.284 such that r0 < r1 …"; "a similar jump from 1 to 2 … γ1 ≈ 0.179"; "suggest the existence of a sequence of critical values". R2 Crossref (Nature 546(7658):431–435, 2017; Shaffer … Raj).
- Corrections: none.
- Numeric claims spot-checked (own mpmath, 30 digits): γ* = 0.366373258613057, γ_0..γ_5 = 0.283775526169968, 0.179404207956246, 0.131620697665665, 0.104042084022014, 0.086053298731834, 0.073382294938048 — all match §1. Confirmed that #65/#71/#94 cited in PR #204's closing comment belong to `n-site-phosphorylation-2n-1-steady-states` (PR dump). §6 PR list (#4, #6 open; #174, #204 closed) matches.
- Remaining unverified: identity of Pakes's σ-based γ* with the root of ψ_γ'(1) = 0 (numerically agree to 4 digits); PR #6 Lean proof not re-run; n·γ_{n−1} → 1/2 claim.
