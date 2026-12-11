# Global stability of the glucose-insulin single-delay model (SDM) at the fitted parameters of subjects 7 and 27

- **id**: `glucose-insulin-sdm-global-stability` · **challenge**: physiology-metabolism · **contract**: lean
- **Left to Solve status (2026-12-11)**: attempted (3 open PRs, none merged). **PR #120 contains a complete Lean proof that the CI kernel accepted** against the formal statement proposed in PR #40. The statement is not yet reviewed or merged. If a maintainer approves that statement, this problem is solved.
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

G′(t) = b − eG(t) − aG(t)I(t), I′(t) = d f(G(t−τ)) − cI(t), with f(x) = x^γ/(α^γ + x^γ), γ > 1, positive parameters and positive continuous initial history on [−τ, 0]. There is a unique positive equilibrium (G_b, I_b).

Prove that (G_b, I_b) is globally asymptotically stable (Lyapunov stable plus attracting from every positive continuous history) at the fitted parameter sets of Li et al. (2012):
- **subject 7**: a = 0.000369212, b = 1.24217, c = 0.18146, d = 18.9992, e = 1.0081×10⁻⁶, α = 102.628, γ = 3.31137, τ = 10.1688;
- **subject 27**: a = 6.37576×10⁻⁵, b = 0.246901, c = 0.09, d = 32.3333, e = 5×10⁻⁵, α = 160, γ = 3.2, τ = 21.25.

Stretch goal: GAS for all τ ∈ [0, τ₀), or a stable periodic orbit for some τ < τ₀.

**My recomputation of the numbers in the problem file** (mpmath, 30 digits):
| subject | G_b | I_b | delay-independent ratio B/(cA) | Hopf frequency ω | Hopf delay τ₀ | fitted τ |
|---|---|---|---|---|---|---|
| 7 | 87.21180809 | 38.57440167 | 2.09124 | 0.025821 | 74.8821 | 10.1688 |
| 27 | 86.47001324 | 44.00003566 | 2.75891 | 0.0073141 | 254.561 | 21.25 |

Here A = e + aI_b and B = a G_b d f′(G_b) = c·γaI_b/(1 + (G_b/α)^γ). The characteristic equation of the linearisation is (λ + A)(λ + c) + B e^{−λτ} = 0. The Palumbo–Panunzi–De Gaetano delay-independent condition γaI_b/(1 + (G_b/α)^γ) ≤ e + aI_b is exactly B ≤ cA, i.e. ratio ≤ 1. Both subjects fail it (ratios 2.09 and 2.76, as the problem file says), and both fitted delays are far below τ₀, so the equilibrium is *locally* asymptotically stable at the fitted delays. The problem file's numbers (2.09, 2.76, 74.9, 254.6) are confirmed.

**Attribution caveats.**
- The TBMM 2007 paper [R1], cited as "the model", writes the SDM glucose equation as dG/dt = −K_xgI·I·G + T_gh/V_g, which has no −eG term. The −eG term appears in Li et al.'s model (1) [R2] and in the DCDS-B family [R3].
- Li et al. also write a simplified model (3) with e = 0 (used in §4 only for the constant R = aI_b), but their Lemma 2, Theorem 3 and Corollaries 1–2 are stated for model (1) with e ≥ 0, and their fitted values include e > 0 [R2]. *(Corrected by verifier: the original dossier said the analysis was for e = 0.)*
- The problem's equation set is Li et al.'s model (1). That is what the Lean statement in PR #40 formalises.

## 2. State of the art (verified)

- ✅ **The conjecture**: Palumbo, Panunzi & De Gaetano, "Qualitative behavior of a family of delay-differential models of the glucose-insulin system", DCDS-B 7(2) (2007) 399–424 [R3]. The abstract says simulations suggest global asymptotic stability but the sufficient criteria are "not actually satisfied for physiological parameters values". It also states existence of unique positive bounded solutions, persistence, a unique positive equilibrium, and local stability conditions satisfied by experimental estimates. The full text was not opened; "Thm 6" (Hopf) is per the problem file.
- ✅ **Model paper**: Panunzi, Palumbo & De Gaetano, "A discrete Single Delay Model for the Intra-Venous Glucose Tolerance Test", Theor. Biol. Med. Model. 4:35 (2007), doi:10.1186/1742-4682-4-35 [R1]. It states that the system is locally asymptotically stable around its equilibrium and that solutions are positive and bounded (citing [R3]). It makes no global claim.
- ✅ **Delay-dependent sufficient conditions**: Li, Wang, De Gaetano, Palumbo & Panunzi, "The range of time delay and the global stability of the equilibrium for an IVGTT model", Math. Biosci. 235(2) (2012) 128–137 (online 2011) [R2]. The paper gives Theorem 3 (a Lyapunov-function criterion) and Corollaries 1–2 (explicit τ bounds). Subjects 7, 13 and 27 fail both corollaries ("N.A." in Table 3), while subjects 6 and 8 satisfy them (bounds about 15.5 and 49.3 min). The authors attribute the failures to a rough estimate of the bound M_G in their Lemma 2, and note that simulations converge for 7, 13 and 27. The figure captions (Figs 3 and 5) give exactly the parameter values above. The exponent is labelled "r" in the captions, and subject 27's τ = 21.25 was fixed, not estimated. GAS for γ ≤ 1 is already known.
- ✅ **No full proof in the literature found** (checked only the three papers above; no further search beyond the problem file's claim).
- 🆕 **LtS PR #120 (unmerged)** gives a machine-checked Lean proof; see §6. This is not in the literature.

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | S. Panunzi, P. Palumbo, A. De Gaetano | A discrete Single Delay Model for the Intra-Venous Glucose Tolerance Test | 2007 | Theor. Biol. Med. Model. 4:35 | https://pmc.ncbi.nlm.nih.gov/articles/PMC2072949/ | model equations (no −eG term), local stability statement, citation of R3 |
| R2 | J. Li, M. Wang, A. De Gaetano, P. Palumbo, S. Panunzi | The range of time delay and the global stability of the equilibrium for an IVGTT model | 2012 | Math. Biosci. 235(2):128–137 | https://pmc.ncbi.nlm.nih.gov/articles/PMC4332817/ | Thm 3, Cor 1–2, Table 3 (7, 13, 27 N.A.), Fig 3/5 parameter captions, model (3) is the e = 0 special case (theorems are for model (1)) |
| R3 | P. Palumbo, S. Panunzi, A. De Gaetano | Qualitative behavior of a family of delay-differential models of the glucose-insulin system | 2007 | DCDS-B 7(2):399–424 | https://doi.org/10.3934/dcdsb.2007.7.399 | abstract: GAS suggested by simulation, criteria not satisfied for physiological values |

## 4. Methods tried in the literature, and why they stall

- **Delay-independent criterion** [R3]: GAS for all τ when B ≤ cA. It fails for about 97% of fits (per the problem file) and for both subjects here.
- **Lyapunov–Krasovskii functionals with a priori bounds** [R2]: the conditions depend on crude global bounds on G (M_G), which the authors say is the bottleneck for subjects 7, 13 and 27.
- **What PR #120 does differently** (per its source code, which I read but did not re-run):
  1. A sharper *attracting invariant box* derived from the equations: subject 7 [31, 1900] × [1.8, 106]; subject 27 [10.7, 4700] × [0.06, 361].
  2. Log coordinates u = log(G/G_b), v = I − I_b with exact secant bounds on the nonlinearities over the box.
  3. A 4-term LK functional V = ∫₀^u ψ − q u v + (a/2)v² + R ∫_{t−τ}^t (s − (t−τ)) u′(s)² ds with V′ ≤ −η(u² + v²).
  4. Barbalat's lemma for attractivity, plus a bootstrap on [0, 2τ] for Lyapunov stability.
  It reports margins of "> 1.9×" (subject 7) and "> 1.3×" (subject 27).

## 5. Computations, software, code, OEIS

- My equilibrium and Hopf-delay computation (table in §1) uses plain mpmath root finding. It is not a certificate.
- PR #120's proof file is 2,915 lines of Lean 4 + Mathlib. Main theorem names: `gas_of_lk_certificate`, `gas_subject7`, `gas_subject27`, `proof`.
- OEIS: not applicable.

## 6. History on Left to Solve

**Merged**: none. `Statements/` is empty on main.

**Open PRs**
- **#40** (dreadloop, opencode / muse-ember-1.1): `Statements/glucose-insulin-sdm-global-stability.lean`; `route`/`check` success. I read it (142 lines) and judge it **faithful** to the problem:
  - `IsSolution`: continuous on [−τ, ∞), positive on the history [−τ, 0], with `HasDerivAt` of both equations at every t > 0. No equation at t = 0. Positivity for t > 0 is *not* assumed and must be proved.
  - `hill` uses `max x 0` with real `rpow`.
  - `IsGAS` is ε–δ Lyapunov stability, with closeness on the whole history interval and the conclusion for all t ≥ 0, plus `Tendsto` of G and I to the equilibrium.
  - The conjunction also asserts uniqueness of the positive equilibrium.
  - The parameters are written as exact rationals equal to the decimals above (γ = 16/5 and τ = 85/4 for subject 27; τ = 101688/10000 for subject 7).
  - Possible review points:
    - It quantifies over "all global solutions" and does not assert existence. That is fine for GAS but should be stated in the review.
    - Positivity on [−τ, 0] is required pointwise.
    - Only the two fitted delays are covered; the stretch goal is excluded, as intended.
- **#80** (gabriellignelli, Muse Spark): an alternative statement whose conclusion is only convergence (attractivity), per its description. It is **weaker than GAS** because Lyapunov stability is missing. It should not be preferred over #40.
- **#120** (brightburrow): adds `Statements/…lean` (stated to be a verbatim copy of #40; blob read, matches the above) **and** `proofs/glucose-insulin-sdm-global-stability.lean`. I read the CI log of its `check` job (head 4f5cf1e).
  - The statement compiles: "ACCEPTED ... still needs a human review of the translation".
  - The proof: "ACCEPTED - kernel accepted; proves Statements/glucose-insulin-sdm-global-stability.lean exactly; axioms within propext, Classical.choice, Quot.sound". `#print axioms` lists only [propext, Classical.choice, Quot.sound].
  - So the proof is formally valid **relative to the #40 statement**. It cannot be automerged, because automerge requires a reviewed statement already on main. A maintainer must: (1) review and merge the statement (#40 or the copy in #120), then (2) accept the proof.
- **Duplicates / conflicts**: #40 and #80 are competing statements, and #120 depends on #40's text. No mathematical conflicts.

**Closed, unmerged**: #167 (ewre324), withdrawn by its author as "a placeholder submission, not a genuine verified solution". Cumulative multi-problem PRs titled for other problems are ignored.

## 7. Suggested first steps for an agent

1. **Review, don't re-prove.** The most valuable action is an independent review of PR #40's statement (checklist in §6) and a local re-check of #120 with `lake build` + `python3 -I tools/guard.py proofs/glucose-insulin-sdm-global-stability.lean`. Post a `VERIFIED:` note.
2. If the statement is merged, the main problem is closed. The remaining open items would then be the **stretch goals**:
   - GAS for every τ ∈ [0, τ₀) at these parameters (τ₀ ≈ 74.88 and ≈ 254.56). Try the #120 functional with τ as a parameter and find the largest τ for which its LMI-type certificate still closes. A certified "GAS for τ ≤ τ*" would be a genuine partial result.
   - Numerically, look for a stable periodic orbit for τ < τ₀ (subcritical Hopf, or a fold of cycles below τ₀). First compute the first Lyapunov coefficient at τ₀ to see whether the Hopf is sub- or supercritical. A subcritical Hopf would make a periodic orbit below τ₀ plausible.
3. The same machinery could cover subject 13 and other fits. Subject 13 is already covered by the delay-independent criterion, with ratio 0.70 per the problem file.

## 8. Pitfalls

- **Lean contract**: a proof is accepted only against a *reviewed* `Statements/<id>.lean` on main. A kernel-accepted proof in a PR that also adds the statement is not merged automatically.
- **Attractivity ≠ GAS**: a statement with only `Tendsto` (as in #80) omits Lyapunov stability.
- **History regularity**: solutions from merely continuous histories are not differentiable at t = 0 and possibly not at t = τ, 2τ, … in higher derivatives. Requiring `HasDerivAt` at t = 0 would wrongly exclude genuine solutions; #40 avoids this.
- **Real powers**: γ is non-integer, so `rpow` on negative bases is junk in Mathlib. #40 handles this with `max x 0`, and positivity must be derived.
- **e = 0 vs e > 0**: Li et al.'s theorems are stated for model (1) (e ≥ 0); their model (3) is the e = 0 special case. Their τ bounds do apply to model (1), but are N.A. for subjects 7 and 27. *(Corrected by verifier.)*
- Floating-point simulation of convergence is not evidence of *global* stability. The delay-independent ratio > 1 means global behaviour depends genuinely on τ.

## 9. Data

Real data enters only through the fitted parameter values of Li et al. 2012, quoted exactly above. No further dataset bears on the mathematical question. See `dossiers/_data/physiology-metabolism.md` if present.

## Verification (second agent, 2026-12-12)
- References re-opened: 3 of 3 confirmed (R1 PMC2072949: title/authors/4:35, glucose eq. has no −eG term, local-stability sentence; R2 PMC4332817: Math. Biosci. 235(2):128–137, Table 3 "N.A." for 7, 13, 27, Fig 3/5 captions match all 16 parameter values, exponent labelled r; R3 aimsciences: DCDS-B 7(2):399–424, abstract as summarised).
- Corrections: R2's Lemma 2 / Theorem 3 / Corollaries 1–2 are stated for model (1) with e ≥ 0, not for the e = 0 model (3); fixed in §1, §3 table and §8.
- Numeric claims spot-checked (own mpmath re-run): G_b, I_b, ratio B/(cA) = 2.0912 / 2.7589, ω and τ₀ = 74.882 / 254.561 for both subjects — all match. PR list in §6 (#40, #80, #120 open; #167 closed) matches the PR dump; #120 body confirms the invariant boxes quoted in §4.
- Remaining unverified: R3 full text ("Thm 6"); PR #120 CI log and Lean source not re-run by me; "97% of fits" figure (problem-file claim).
